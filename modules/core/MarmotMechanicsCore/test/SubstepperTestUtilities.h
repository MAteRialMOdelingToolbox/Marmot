#pragma once
#include "Marmot/MarmotTesting.h"
#include <string>

/**
 * @file SubstepperTestUtilities.h
 * @brief Settings and the check of the minimum step size shared by the tests of the substeppers.
 */

namespace Marmot::Testing {

  /// Size of the first subincrement: the whole increment
  inline constexpr double initialStepSize = 1.0;
  /// Smallest admissible size of a subincrement
  inline constexpr double minimumStepSize = 0.1;
  /// Factor for the subincrement size after several successful subincrements
  inline constexpr double scaleUpFactor = 2.0;
  /// Factor for the subincrement size after a failure
  inline constexpr double scaleDownFactor = 0.5;
  /// Number of successful subincrements before the size is increased
  inline constexpr int nPassesToIncrease = 2;

  /**
   * @brief Checks that a substepper reports when the subincrement size falls below the minimum.
   *
   * A failed subincrement is retried at half the size: 1, 0.5, 0.25, 0.125 are admissible, 0.0625 falls below the
   * minimum step size of 0.1, and the substepper must say so: it is the only way the caller learns that the
   * subincrementation has failed.
   * @tparam Substepper Type of the substepper.
   * @tparam Reject Type of the callable @p reject.
   * @param substepper Substepper with the settings of this file.
   * @param reject Rejects the current subincrement, halves the size and returns what the substepper returns.
   * @param name Name of the tested function for the error message.
   */
  template < typename Substepper, typename Reject >
  void checkThatReducingBelowTheMinimumStepSizeFails( Substepper&        substepper,
                                                      const Reject&      reject,
                                                      const std::string& name )
  {
    for ( double expectedSize : { 1.0, 0.5, 0.25, 0.125 } ) {
      throwExceptionOnFailure( checkIfEqual( substepper.getNextSubstep(), expectedSize ),
                               name + ": unexpected subincrement size" );
      const bool canContinue = reject();
      throwExceptionOnFailure( canContinue == ( expectedSize * scaleDownFactor >= minimumStepSize ),
                               name + ": the rejection of a subincrement of " + std::to_string( expectedSize ) +
                                 " returned " + std::to_string( canContinue ) );
    }
  }

} // namespace Marmot::Testing
