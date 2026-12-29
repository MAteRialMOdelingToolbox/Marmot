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
#include "Marmot/MarmotTypedefs.h"

/**
 * @file PerezFougetSubstepperExplicitMarkII.h
 * @brief Sub-stepper for semi-explicit return-mapping algorithms (Pérez-Foguet algorithm, Mark II).
 */

/// \cond DOXYGEN_SKIP
// This file defines a class also named PerezFougetSubstepper in the same
// namespace as PerezFougetSubstepperMarkII.h.  Having two Doxygen-documented
// classes with the same fully-qualified name produces CRITICAL "Duplicate ID"
// errors during the Sphinx build.  The semi-explicit variant is therefore
// excluded from the generated API documentation; see PerezFougetSubstepperMarkII.h
// for the documented interface.

namespace Marmot::ContinuumMechanics::Algorithms {

  /**
   * @brief Sub-stepper for linear-elastic/elastoplastic materials using a semi-explicit return-mapping.
   *
   * Implements the Pérez-Foguet (CPPM) sub-stepping strategy for semi-explicit
   * (forward-Euler-based) integration schemes. It is used in the same loop as the implicit substepper, which is shown
   * in PerezFougetSubstepperMarkII.h; only finishSubstep() takes a further argument.
   *
   * @tparam nSizeMatTangent Size of the square material tangent matrix.
   */
  template < int nSizeMatTangent >
  class PerezFougetSubstepper {

  public:
    typedef Eigen::Matrix< double, nSizeMatTangent, nSizeMatTangent > TangentSizedMatrix;
    typedef Eigen::Matrix< double, nSizeMatTangent, 6 >               MatrixStateStrain;
    PerezFougetSubstepper( double                        initialStepSize,
                           double                        minimumStepSize,
                           double                        scaleUpFactor,
                           double                        scaleDownFactor,
                           int                           nPassesToIncrease,
                           const Marmot::Math::Matrix6d& Cel );

    /// check if subincrementation process has finished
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

    /// finish an elastoplastic subincremnt
    /// \param dXdY inverse of the material tangent
    /// \param dXdYOld inverse of the previous material tangent
    void finishSubstep( const TangentSizedMatrix& dXdY, const TangentSizedMatrix& dYdXOld );

    /// get the consistent algorithmic tangent
    Marmot::Math::Matrix6d consistentStiffness();

  private:
    const double initialStepSize, minimumStepSize, scaleUpFactor, scaleDownFactor;
    const int    nPassesToIncrease;

    double currentProgress;
    double currentSubstepSize;
    int    passedSubsteps;

    const Marmot::Math::Matrix6d& Cel;
    MatrixStateStrain             I76;
    TangentSizedMatrix            I77;

    MatrixStateStrain consistentTangent;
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
    consistentTangent = MatrixStateStrain::Zero();
    I76.setZero();
    I76.topLeftCorner( 6, 6 ) = Marmot::Math::Matrix6d::Identity();
    I77                       = TangentSizedMatrix::Identity();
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
    consistentTangent += currentSubstepSize * I76 * Cel;
  }

  template < int n >
  void PerezFougetSubstepper< n >::finishSubstep( const TangentSizedMatrix& dXdY, const TangentSizedMatrix& dYdXOld )
  {
    consistentTangent.applyOnTheLeft( I77 - dYdXOld );
    consistentTangent += currentSubstepSize * I76 * Cel;
    consistentTangent.applyOnTheLeft( dXdY );
  }

  template < int n >
  Marmot::Math::Matrix6d PerezFougetSubstepper< n >::consistentStiffness()
  {
    return consistentTangent.topLeftCorner( 6, 6 );
  }
} // namespace Marmot::ContinuumMechanics::Algorithms
/// \endcond
