/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */

#pragma once
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTypedefs.h"

/**
 * @file PerezFougetSubstepperMarkII.h
 * @brief Sub-stepper for implicit return-mapping algorithms (Pérez-Foguet algorithm, Mark II).
 */

namespace Marmot::ContinuumMechanics::Algorithms {

  /**
   * @brief Sub-stepper for linear-elastic/elastoplastic materials using an implicit return-mapping.
   *
   * Implements the Pérez-Foguet (CPPM) sub-stepping strategy: if the return mapping does not converge for the whole
   * strain increment, the increment is split into subincrements. Their size is controlled by the convergence of the
   * return mapping, not by an estimate of the integration error (for the latter, see AdaptiveSubstepper). The
   * consistent algorithmic tangent is assembled from the contributions of the subincrements.
   *
   * The substepper only keeps track of the progress, the subincrement size and the tangent. The loop, the stress and
   * the state variables belong to the material:
   * @code
   * while ( !substepper.isFinished() ) {
   *   const double fraction = substepper.getNextSubstep(); // of the strain increment
   *
   *   // return mapping for fraction * dStrain, starting from the last accepted stress and state variables
   *
   *   if ( !converged ) {
   *     if ( !substepper.decreaseSubstepSize() )
   *       throw StressUpdateFailed( "minimum subincrement size reached" );
   *     continue; // the last accepted stress and state variables are unchanged: try the smaller size
   *   }
   *
   *   // accept the new stress and state variables
   *
   *   substepper.finishSubstep( dXdY ); // or finishElasticSubstep(), if the subincrement is elastic
   * }
   * dStress_dStrain = substepper.consistentStiffness();
   * @endcode
   *
   * @tparam nSizeMatTangent Size of the square material tangent matrix.
   */
  template < int nSizeMatTangent >
  class PerezFougetSubstepper {

  public:
    /// Square matrix of size `nSizeMatTangent` used for the incremental tangent assembly
    typedef Eigen::Matrix< double, nSizeMatTangent, nSizeMatTangent > TangentSizedMatrix;

    /**
     * @brief Construct a PerezFougetSubstepper.
     * @param initialStepSize   Initial sub-step size as a fraction of the total increment (0, 1].
     * @param minimumStepSize   Minimum allowable sub-step size; decreaseSubstepSize() fails below it.
     * @param scaleUpFactor     Factor by which the sub-step size is increased after @p nPassesToIncrease successes.
     * @param scaleDownFactor   Factor applied to the sub-step size when convergence fails.
     * @param nPassesToIncrease Number of successful sub-steps before the step size may be increased.
     * @param Cel               Linear-elastic stiffness matrix (6×6).
     */
    PerezFougetSubstepper( double                        initialStepSize,
                           double                        minimumStepSize,
                           double                        scaleUpFactor,
                           double                        scaleDownFactor,
                           int                           nPassesToIncrease,
                           const Marmot::Math::Matrix6d& Cel );

    /// check if the subincrement process has finished
    bool isFinished();

    /// get the next subincrement size
    double getNextSubstep();

    /**
     * @brief Reject the current subincrement: take back its progress and reduce the size of the next one.
     *
     * The substepper does not know the stress and the state variables; the caller restores them to the last accepted
     * subincrement.
     * @return false if the reduced size falls below the minimum step size: the subincrementation has failed, and the
     *         caller must stop. True otherwise: the caller continues with getNextSubstep().
     */
    [[nodiscard]] bool decreaseSubstepSize();

    /// finish an elastic only subincrement
    void finishElasticSubstep();

    /// finish a subincrement, pass the inverse material tangent
    void finishSubstep( const TangentSizedMatrix& dXdY );

    /// get the overall consistent algorithmic tangent
    Marmot::Math::Matrix6d consistentStiffness();

  private:
    const double initialStepSize, minimumStepSize, scaleUpFactor, scaleDownFactor;
    const int    nPassesToIncrease;

    double currentProgress;
    double currentSubstepSize;
    int    passedSubsteps;

    const Marmot::Math::Matrix6d& Cel;

    TangentSizedMatrix consistentTangent;
  };
} // namespace Marmot::ContinuumMechanics::Algorithms

namespace Marmot::ContinuumMechanics::Algorithms {
  template < int n >
  PerezFougetSubstepper< n >::PerezFougetSubstepper( double                        initialStepSize,
                                                     double                        minimumStepSize,
                                                     double                        scaleUpFactor,
                                                     double                        scaleDownFactor,
                                                     int                           nPassesToIncrease,
                                                     const Marmot::Math::Matrix6d& Cel )
    :

      initialStepSize( initialStepSize ),
      minimumStepSize( minimumStepSize ),
      scaleUpFactor( scaleUpFactor ),
      scaleDownFactor( scaleDownFactor ),
      nPassesToIncrease( nPassesToIncrease ),
      currentProgress( 0.0 ),
      currentSubstepSize( initialStepSize ),
      passedSubsteps( 0 ),
      Cel( Cel )
  {
    consistentTangent = TangentSizedMatrix::Zero();
  }

  template < int n >
  bool PerezFougetSubstepper< n >::isFinished()
  {
    // this is due to numerical accuracy ...
    return ( 1.0 - currentProgress ) <= 2e-16;
  }

  template < int n >
  double PerezFougetSubstepper< n >::getNextSubstep()
  {
    if ( passedSubsteps >= nPassesToIncrease )
      currentSubstepSize *= scaleUpFactor;

    const double remainingProgress = 1.0 - currentProgress;
    if ( remainingProgress < currentSubstepSize )
      currentSubstepSize = remainingProgress;

    passedSubsteps++;
    currentProgress += currentSubstepSize;

    return currentSubstepSize;
  }

  template < int n >
  bool PerezFougetSubstepper< n >::decreaseSubstepSize()
  {
    currentProgress -= currentSubstepSize;
    passedSubsteps = 0;

    currentSubstepSize *= scaleDownFactor;

    return currentSubstepSize >= minimumStepSize;
  }

  template < int n >
  void PerezFougetSubstepper< n >::finishElasticSubstep()
  {
    consistentTangent += currentSubstepSize * TangentSizedMatrix::Identity();
  }

  template < int n >
  void PerezFougetSubstepper< n >::finishSubstep( const TangentSizedMatrix& dXdY )
  {
    finishElasticSubstep();
    consistentTangent.applyOnTheLeft( dXdY );

    for ( int i = 0; i < consistentTangent.rows(); i++ )
      for ( int j = 0; j < consistentTangent.cols(); j++ )
        if ( std::abs( consistentTangent( i, j ) ) < 1e-12 )
          consistentTangent( i, j ) = 0.0;
  }

  template < int n >
  Marmot::Math::Matrix6d PerezFougetSubstepper< n >::consistentStiffness()
  {
    return consistentTangent.topLeftCorner( 6, 6 ) * Cel;
  }
} // namespace Marmot::ContinuumMechanics::Algorithms
