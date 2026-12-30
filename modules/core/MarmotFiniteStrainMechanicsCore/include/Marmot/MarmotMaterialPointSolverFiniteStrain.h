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
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace Marmot::Materials {
  /**
   * @class Marmot::Materials::MaterialPointSolverFiniteStrain
   * @brief Solver for material point problems with finite strain materials
   * @details This class implements a solver for material point problems
   * using finite strain material models. It supports loading steps with
   * controlled displacement gradient and stress components, adaptive time stepping,
   * and history recording.
   */
  class MaterialPointSolverFiniteStrain {

  public:
    /**
     * @struct Step
     * @brief Struct to define a loading step
     * @details Each step contains targets for displacement gradient and stress states,
     * time information and time step control parameters.
     */
    struct Step {
      Marmot::Math::Tensors::FastorTensors::Tensor33d
        gradUIncrementTarget;             ///< Target displacement gradient increment for the step
      Marmot::Math::Tensors::FastorTensors::Tensor33d
        stressIncrementTarget;            ///< Target Kirchhoff stress increment for the step
      Marmot::Math::Tensors::FastorTensors::Tensor33t< bool >
        isGradUComponentControlled;       ///< Flags to indicate which displacement
                                          ///< gradient components are controlled
      Marmot::Math::Tensors::FastorTensors::Tensor33t< bool >
             isStressComponentControlled; ///< Flags to indicate which stress components are controlled
      double timeStart     = 0.0;         ///< Start time of the step
      double timeEnd       = 1.0;         ///< End time of the step
      double dTStart       = 0.1;         ///< Initial time step size
      double dTMin         = 1e-6;        ///< Minimum time step size
      double dTMax         = 0.5;         ///< Maximum time step size
      int    maxIncrements = 100;         ///< Maximum number of increments in the step

      /**
       * @brief Check that for each component, either deformation or stress is controlled
       * @throws std::runtime_error if the condition is not met
       */
      void checkControl() const
      {
        for ( int i = 0; i < 9; i++ ) {
          if ( reshape< 9 >( isGradUComponentControlled )[i] == reshape< 9 >( isStressComponentControlled )[i] ) {
            throw std::runtime_error(
              "exactly one of displacement gradient or stress component must be controlled for each component." );
          }
        }
      }
    };
    /**
     * @struct Increment
     * @brief Struct to define a loading increment
     * @details Each increment contains displacement gradient and stress increments,
     * control flags, time information, and iteration limits.
     */
    struct Increment {
      Marmot::Math::Tensors::FastorTensors::Tensor9d
        gradUIncrement;                   ///< Target displacement gradient increment for the step
      Marmot::Math::Tensors::FastorTensors::Tensor9d
        stressIncrement;                  ///< Target Kirchhoff stress increment for the step
      Marmot::Math::Tensors::FastorTensors::Tensor9t< bool >
        isGradUComponentControlled;       ///< Flags to indicate which displecement
                                          ///< gradient components are controlled
      Marmot::Math::Tensors::FastorTensors::Tensor9t< bool >
             isStressComponentControlled; ///< Flags to indicate which stress components are controlled
      double timeOld;                     ///< Old time at the beginning of the increment
      double dT;                          ///< Time step size for the increment
    };
    /**
     * @struct HistoryEntry
     * @brief Struct to record the history of the simulation
     * @details Each entry contains time, stress, deformation, and state variables.
     */
    struct HistoryEntry {
      double                                            time;      ///< Time at the history entry
      Marmot::Math::Tensors::FastorTensors::Tensor33d   stress;    ///< Stress at the history entry
      Marmot::Math::Tensors::FastorTensors::Tensor33d   F;         ///< deformation gradient at the history entry
      Marmot::Math::Tensors::FastorTensors::Tensor3333d dTau_dF;   ///< Material tangent at the history entry
      Eigen::VectorXd                                   stateVars; ///< State variables at the history entry

      /**
       * @brief Print the history entry to the console
       */
      void print() const
      {
        std::cout.precision( 6 );
        std::cout << std::scientific << "  Material state for time: " << time << std::endl;
        std::cout << "  tau:" << std::endl;
        std::cout << "   [" << stress( 0, 0 ) << ", " << stress( 0, 1 ) << ", " << stress( 0, 2 ) << std::endl;
        std::cout << "    " << stress( 1, 0 ) << ", " << stress( 1, 1 ) << ", " << stress( 1, 2 ) << std::endl;
        std::cout << "    " << stress( 2, 0 ) << ", " << stress( 2, 1 ) << ", " << stress( 2, 2 ) << "]" << std::endl;

        std::cout << "\n  F:" << std::endl;
        std::cout << "   [" << F( 0, 0 ) << ", " << F( 0, 1 ) << ", " << F( 0, 2 ) << std::endl;
        std::cout << "    " << F( 1, 0 ) << ", " << F( 1, 1 ) << ", " << F( 1, 2 ) << std::endl;
        std::cout << "    " << F( 2, 0 ) << ", " << F( 2, 1 ) << ", " << F( 2, 2 ) << "]" << std::endl;
        if ( stateVars.size() > 0 ) {
          std::cout << "\n  state variables: " << std::endl;
          // print 3 per line
          std::cout << "   [";
          for ( int i = 0; i < stateVars.size(); i++ ) {
            std::cout << stateVars[i];
            if ( ( i + 1 ) % 3 == 0 )
              std::cout << "," << std::endl << "    ";
            else if ( i != stateVars.size() - 1 )
              std::cout << ", ";
          }
          std::cout << "]" << std::endl;
        }
      }
      /**
       * @brief Constructor for HistoryEntry
       * @param time Time at the history entry
       * @param stress Stress tensor at the history entry
       * @param F Deformation gradient at the history entry
       * @param dTau_dF Material tangent at the history entry
       * @param stateVars State variables at the history entry
       */
      HistoryEntry( double                                                   time,
                    const Marmot::Math::Tensors::FastorTensors::Tensor33d&   stress,
                    const Marmot::Math::Tensors::FastorTensors::Tensor33d&   F,
                    const Marmot::Math::Tensors::FastorTensors::Tensor3333d& dTau_dF,
                    const Eigen::VectorXd&                                   stateVars )
        : time( time ), stress( stress ), F( F ), dTau_dF( dTau_dF ), stateVars( stateVars )
      {
      }
      // default constructor
      HistoryEntry()
        : time( 0.0 ),
          stress( Marmot::Math::Tensors::FastorTensors::Tensor33d( 0.0 ) ),
          F( Marmot::Math::Tensors::FastorTensors::Tensor33d( 0.0 ) ),
          dTau_dF( Marmot::Math::Tensors::FastorTensors::Tensor3333d( 0.0 ) ),
          stateVars( Eigen::VectorXd() )
      {
      }
    };

    /**
     * @struct SolverOptions
     * @brief Struct to define solver options
     * @details Contains parameters for controlling the solver's behavior.
     */
    struct SolverOptions {
      int    maxIterations       = 25;    ///< Maximum number of iterations per increment (default: 25)
      double residualTolerance   = 1e-10; ///< Convergence tolerance (default: 1e-10)
      double correctionTolerance = 1e-10; ///< Correction tolerance (default: 1e-10)
      /// Characteristic element length assigned to the material
      /// (MaterialFiniteStrain::setCharacteristicElementLength()) before initializeYourself(): a material point has no
      /// element, but softening laws regularized with the element length need one (default: 1)
      double characteristicElementLength = 1.0;
    };

    /**
     * @brief Constructor for the MaterialPointSolverFiniteStrain class
     * @param materialName Name of the finite strain material model
     * @param materialProperties Array of material properties
     * @param nMaterialProperties Number of material properties
     * @param options Solver options controlling nonlinear iteration settings and the characteristic element length
     */
    MaterialPointSolverFiniteStrain( const std::string&   materialName,
                                     const double*        materialProperties,
                                     const int            nMaterialProperties,
                                     const SolverOptions& options );

    /**
     * @brief Add a loading step to the solver
     * @param step The Step to be added
     */
    void addStep( const Step& step );

    /**
     * @brief Get the list of added loading steps
     * @return A vector of Step containing the added steps
     */
    std::vector< Step > getSteps() const { return steps; }

    /**
     * @brief Clear all added loading steps
     */
    void clearSteps() { steps.clear(); }

    /**
     * @brief Set the initial state of the material model
     * @param initialStress The initial stress in Voigt notation
     * @param initialStateVars The initial state variables
     */
    void setInitialState( const Marmot::Math::Tensors::FastorTensors::Tensor33d& initialStress,
                          const Eigen::VectorXd&                                 initialStateVars );

    /**
     * @brief Get the number of state variables in the material model
     * @return The number of state variables
     */
    int getNumberOfStateVariables() const { return nStateVars; }

    /**
     * @brief Reset the solver to the initial state
     * @details This function resets the initial stress
     * and state variables of the material model.
     */
    void resetToInitialState();

    /**
     * @brief Solve the material point problem for all added steps
     */
    void solve();

    /**
     * @brief Get the recorded history of the simulation
     * @return A vector of HistoryEntry containing the recorded history
     */
    const std::vector< HistoryEntry >& getHistory() const { return history; }

    /**
     * @brief Clear the recorded history
     */
    void clearHistory() { history.clear(); }

    /**
     * @brief Print the recorded history to the console
     */
    void printHistory();

    /**
     * @brief Export the recorded history to a CSV file
     * @param filename The name of the CSV file to export to
     */
    void exportHistoryToCSV( const std::string& filename );

  private:
    /**
     * @brief Solve a single loading step
     * @param step The Step to be solved
     *
     * @details This function iterates over the increments
     * defined in the step, calling solveIncrement for each increment.
     * It manages time stepping and ensures that the entire step
     * is covered.
     */
    void solveStep( const Step& step );

    /**
     * @brief Solve a single increment within a loading step
     * @param increment The Increment to be solved
     * @throws std::runtime_error if the solver does not converge
     *
     * @details This function implements a Newton-Raphson iterative
     * solver to compute the stress and deformation state for the given increment.
     * It updates the material state variables and records the history
     * after convergence.
     */
    void solveIncrement( const Increment& increment );

    /**
     * @brief Compute the residual for the current increment
     * @param stressIncrement The computed stress increment
     * @param target The target (mixed) stress/strain increment
     * @param increment The Increment containing control information
     * @return The computed residual vector
     *
     * @details This function calculates the residual vector
     * based on the difference between the computed stress increment
     * and the target increment, taking into account which components
     * are controlled by strain or stress.
     */
    Marmot::Math::Tensors::FastorTensors::Tensor9d computeResidual(
      const Marmot::Math::Tensors::FastorTensors::Tensor9d& stressIncrement,
      const Marmot::Math::Tensors::FastorTensors::Tensor9d& target,
      const Increment&                                      increment );

    /**
     * @brief Modify the material tangent matrix based on control type
     * @param tangent The material tangent matrix to be modified
     * @param increment The Increment containing control information
     *
     * @details This function adjusts the tangent matrix to account for
     * the components that are controlled by displacement gradient  or stress, ensuring
     * that the solver correctly handles mixed control scenarios.
     * This is done by zeroing out rows corresponding to displacement gradient controlled
     * components and setting their diagonal entries to one.
     */
    void modifyTangent( Marmot::Math::Tensors::FastorTensors::Tensor99d& tangent, const Increment& increment );

    /// @brief The finite strain material model
    std::unique_ptr< Marmot::Materials::MaterialFiniteStrain > material;

    /// @brief Number of state variables in the material model
    int nStateVars;

    /// @brief Current state variables
    Eigen::VectorXd stateVars;

    /// @brief Initial state variables
    Eigen::VectorXd _initialStateVars;

    /// @brief Temporary state variables for computations
    Eigen::VectorXd stateVarsTemp;

    /// @brief The Kirchhoff stress
    Marmot::Math::Tensors::FastorTensors::Tensor33d stress = Marmot::Math::Tensors::FastorTensors::Tensor33d( 0.0 );

    /// @brief The initial Kirchhoff stress
    Marmot::Math::Tensors::FastorTensors::Tensor33d _initialStress = Marmot::Math::Tensors::FastorTensors::Tensor33d(
      0.0 );

    /// @brief The displacement gradient
    Marmot::Math::Tensors::FastorTensors::Tensor33d gradU = Marmot::Math::Tensors::FastorTensors::Tensor33d( 0.0 );

    /// @brief The material tangent dTau/dF
    Marmot::Math::Tensors::FastorTensors::Tensor3333d dTau_dF = Marmot::Math::Tensors::FastorTensors::Tensor3333d(
      0.0 );

    /// @brief List of loading steps
    std::vector< Step > steps;

    /// @brief History of the simulation
    std::vector< HistoryEntry > history = std::vector< HistoryEntry >();

    /// @brief Solver options
    const SolverOptions options;
  };

} // namespace Marmot::Materials
