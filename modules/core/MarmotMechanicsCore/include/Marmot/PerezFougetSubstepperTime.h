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
 * @file PerezFougetSubstepperTime.h
 * @brief Time-variant variant of the Pérez-Foguet sub-stepper.
 *
 * A modified version of the Pérez-Foguet sub-stepper that accounts for a
 * time-variant elastic stiffness tensor \f$ \mathbb{C}^\mathrm{el}(t_{n+1}) \f$.
 * The algorithmic formulation is unchanged; the only difference is that the
 * current elastic tangent must be supplied when extending the consistent tangent.
 */

namespace Marmot::ContinuumMechanics::Algorithms {
  /**
   * @brief Pérez-Foguet sub-stepper with time-dependent elastic stiffness.
   *
   * Compared to @ref PerezFougetSubstepper, this variant does not require the
   * elastic stiffness @c Cel at construction time; instead it is passed
   * explicitly to @c extendConsistentTangent at each sub-step.
   *
   * It is used in the loop shown at @ref PerezFougetSubstepper, with @c extendConsistentTangent in place of
   * @c finishSubstep and @c finishElasticSubstep.
   *
   * @tparam sizeMaterialState  Total size of the material state vector.
   */
  template < int sizeMaterialState >
  class PerezFougetSubstepperTime {

  public:
    /// Matrix to carry the Jacobian of a material state
    typedef Eigen::Matrix< double, sizeMaterialState, sizeMaterialState > TangentSizedMatrix;

    /**
     * @brief Construct a PerezFougetSubstepperTime.
     * @param initialStepSize   Initial sub-step size as a fraction of the total increment (0, 1].
     * @param minimumStepSize   Minimum allowable sub-step size; decreaseSubstepSize() fails below it.
     * @param scaleUpFactor     Factor by which the sub-step size is increased after @p nPassesToIncrease successes.
     * @param scaleDownFactor   Factor applied to the sub-step size when convergence fails.
     * @param nPassesToIncrease Number of successful sub-steps before the step size may be increased.
     */
    PerezFougetSubstepperTime( double initialStepSize,
                               double minimumStepSize,
                               double scaleUpFactor,
                               double scaleDownFactor,
                               int    nPassesToIncrease );
    /// Check if the subincrementation has finished
    bool isFinished();
    /// get the next subincrement size
    double getNextSubstep();
    /// get the total finished progress of the subincrementation process
    double getFinishedProgress();
    /**
     * @brief Reject the current subincrement: take back its progress and reduce the size of the next one.
     *
     * The substepper does not know the stress and the state variables; the caller restores them to the last accepted
     * subincrement.
     * @return false if the reduced size falls below the minimum step size: the subincrementation has failed, and the
     *         caller must stop. True otherwise: the caller continues with getNextSubstep().
     */
    [[nodiscard]] bool decreaseSubstepSize();

    /**
     * @brief Accumulate the consistent tangent for an elastic sub-step.
     * @param CelT  Elastic stiffness matrix (6×6) at the current (end-of-sub-step) time.
     */
    void extendConsistentTangent( const Marmot::Math::Matrix6d& CelT );

    /**
     * @brief Accumulate the consistent tangent for an elastoplastic sub-step.
     * @param CelT        Elastic stiffness matrix (6×6) at the current time.
     * @param matTangent  Inverse algorithmic tangent (`TangentSizedMatrix`); left-applied to the current accumulation.
     */
    void extendConsistentTangent( const Marmot::Math::Matrix6d& CelT, const TangentSizedMatrix& matTangent );

    /**
     * @brief Return the assembled consistent algorithmic stiffness after all sub-steps are finished.
     * @return  The 6×6 consistent tangent operator.
     */
    Marmot::Math::Matrix6d consistentStiffness();

  private:
    const double initialStepSize, minimumStepSize, scaleUpFactor, scaleDownFactor;
    const int    nPassesToIncrease;

    double currentProgress;
    double currentSubstepSize;
    int    passedSubsteps;

    TangentSizedMatrix elasticTangent;
    TangentSizedMatrix consistentTangent;
  };
} // namespace Marmot::ContinuumMechanics::Algorithms

namespace Marmot::ContinuumMechanics::Algorithms {
  template < int s >
  PerezFougetSubstepperTime< s >::PerezFougetSubstepperTime( double initialStepSize,
                                                             double minimumStepSize,
                                                             double scaleUpFactor,
                                                             double scaleDownFactor,
                                                             int    nPassesToIncrease )
    : initialStepSize( initialStepSize ),
      minimumStepSize( minimumStepSize ),
      scaleUpFactor( scaleUpFactor ),
      scaleDownFactor( scaleDownFactor ),
      nPassesToIncrease( nPassesToIncrease ),
      currentProgress( 0.0 ),
      currentSubstepSize( initialStepSize ),
      passedSubsteps( 0 )

  {
    elasticTangent    = TangentSizedMatrix::Identity();
    consistentTangent = TangentSizedMatrix::Zero();
  }

  template < int s >
  bool PerezFougetSubstepperTime< s >::isFinished()
  {
    return currentProgress >= 1.0;
  }

  template < int s >
  double PerezFougetSubstepperTime< s >::getNextSubstep()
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

  template < int s >
  double PerezFougetSubstepperTime< s >::getFinishedProgress()
  {
    return currentProgress - currentSubstepSize;
  }

  template < int s >
  bool PerezFougetSubstepperTime< s >::decreaseSubstepSize()
  {
    currentProgress -= currentSubstepSize;
    passedSubsteps = 0;

    currentSubstepSize *= scaleDownFactor;

    return currentSubstepSize >= minimumStepSize;
  }

  template < int s >
  void PerezFougetSubstepperTime< s >::extendConsistentTangent( const Marmot::Math::Matrix6d& CelT )
  {

    elasticTangent.topLeftCorner( 6, 6 ) = CelT;
    consistentTangent += currentSubstepSize * elasticTangent;
  }

  template < int s >
  void PerezFougetSubstepperTime< s >::extendConsistentTangent( const Marmot::Math::Matrix6d& CelT,
                                                                const TangentSizedMatrix&     matTangent )
  {
    extendConsistentTangent( CelT );
    consistentTangent.applyOnTheLeft( matTangent );
  }

  template < int s >
  Marmot::Math::Matrix6d PerezFougetSubstepperTime< s >::consistentStiffness()
  {
    return consistentTangent.topLeftCorner( 6, 6 );
  }
} // namespace Marmot::ContinuumMechanics::Algorithms
