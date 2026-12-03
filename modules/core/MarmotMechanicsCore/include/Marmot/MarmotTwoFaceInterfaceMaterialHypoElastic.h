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
 * Alexandros Stathas alexandros.stathas@boku.ac.at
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

/**
 * @file MarmotTwoFaceInterfaceMaterialHypoElastic.h
 * @brief Common base of the hypoelastic interface materials whose two faces carry their own state.
 */
#pragma once

#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotInterfaceLayerMaterialHypoElastic.h"
#include "Marmot/MarmotMaterialHypoElastic.h"
#include "Marmot/MarmotStateHelpers.h"
#include "Marmot/MarmotTypedefs.h"

#include <Eigen/Core>

#include <memory>
#include <string>
#include <vector>

namespace Marmot::Materials {

  /**
   * @brief Common base of the hypoelastic interface materials whose two faces carry their own state.
   *
   * The interface layer of thickness @f$h@f$ is represented by its two faces, the face @f$+@f$ (the top face of the
   * element) and the face @f$-@f$ (the bottom face). Their surface gradients @f$A^+@f$ and @f$A^-@f$ drive two
   * embedded bulk materials, one per face, created from the same registered hypoelastic material. Each face carries
   * its own state variables and its own committed Cauchy stress.
   *
   * The displacement gradient of a face is
   * @f[
   *   G^\pm = A^\pm + g^\pm \otimes n , \qquad g^\pm = \bar{g} \pm \tfrac{1}{2} z ,
   *   \qquad \bar{g} = \frac{1}{\ell} \left( w - \bar{A} \, d_\tau \right) ,
   * @f]
   * with the displacement jump @f$w = u^+ - u^-@f$, the average surface gradient @f$\bar{A} = (A^+ + A^-)/2@f$,
   * the normal separation @f$\ell@f$ and the tangential separation @f$d_\tau@f$ of the connector from the face
   * @f$-@f$ to the face @f$+@f$, and the jump @f$z@f$ of the normal gradient between the faces. All of them are
   * increments of the current increment. The derived materials determine @f$z@f$ from the equilibrium of the
   * tractions of the two faces and condense it.
   *
   * The class provides what the derived materials have in common: the two face materials, the layout of the state
   * variables, the kinematics of the layer, the trial evaluation of the faces, the local solve for @f$z@f$, the commit
   * of their state, the generalized stress and the static condensation of @f$z@f$. It is not used on its own. The
   * derived materials differ in the part of the stress that has to be in equilibrium: the whole stress, or its
   * deviator if the pressure is an independent field.
   *
   * @par Local solve
   * The increment @f$z@f$ is determined from the traction equilibrium @f$r(z) = t^+(z) - t^-(z) = 0@f$ of the faces,
   * by a Newton iteration with the averaged acoustic tensor @f$\langle Q \rangle = \tfrac{1}{2}(n C^+ n + n C^- n)@f$
   * as Jacobian. @f$\langle Q \rangle@f$ stays invertible where the acoustic tensor of one face degenerates, for
   * instance at yield. The policy is the same for all derived materials:
   * - The iteration starts from @f$z = 0@f$ in every increment. @f$z@f$ is an increment, like @f$\bar g@f$; the
   *   @f$z@f$ of the last increment has the wrong sign at a load reversal, and applied to a zero increment it would
   *   move faces that should not move.
   * - Each step is shortened by a backtracking line search, because a full step can cross a kink of the yield surface
   *   and increase the residual. Past such a kink the residual need not decrease along the Newton direction,
   *   although the iteration converges, so if no trial step reduces it the smallest trial step is taken.
   * - Once the residual is below the tolerance, one more Newton step takes it to round-off. Since every evaluation
   *   starts from zero, the solution would otherwise vary within the tolerance between evaluations at nearly the
   *   same deformation, and the global Newton iteration would see this variation as noise.
   * - If the residual has not reached the tolerance, the best iterate is accepted. Near perfect plasticity both faces
   *   sit on the yield surface, their deviatoric tractions stop responding to @f$z@f$, and the nonlinear condition
   *   may have no solution. The condensed tangent still imposes the linearized condition, and the global Newton
   *   iteration carries the remaining imbalance.
   *
   * The material properties are [E, nu, h, properties of the base material...]. Both faces receive E, nu and the
   * properties after h.
   */
  class TwoFaceInterfaceMaterialHypoElastic : public InterfaceLayerMaterialHypoElastic {

  public:
    /**
     * @brief Tangent after the static condensation of the normal-gradient jump z.
     *
     * The tangent is given over the generalized strain x = (w, A+, A-) and the generalized stress p = (f, S+, S-).
     * No major symmetry is assumed and the cross blocks between A+ and A- are in general nonzero. A block of a vector
     * and a tensor is stored row major as a tensor of the next higher rank, for instance Q_wAp(i, j, k) =
     * d(f_i)/d(A+_jk), which is a 3x9 matrix, and Q_Apw(i, j, k) = d(S+_ij)/d(w_k), which is a 9x3 matrix.
     */
    struct Tangents {
      Tensor33d   Q_ww;   ///< d(f)/d(w), 3x3
      Tensor333d  Q_wAp;  ///< d(f)/d(A+), 3x9
      Tensor333d  Q_wAm;  ///< d(f)/d(A-), 3x9
      Tensor333d  Q_Apw;  ///< d(S+)/d(w), 9x3
      Tensor3333d Q_ApAp; ///< d(S+)/d(A+), 9x9
      Tensor3333d Q_ApAm; ///< d(S+)/d(A-), 9x9
      Tensor333d  Q_Amw;  ///< d(S-)/d(w), 9x3
      Tensor3333d Q_AmAp; ///< d(S-)/d(A+), 9x9
      Tensor3333d Q_AmAm; ///< d(S-)/d(A-), 9x9
    };

    /// Increment of the interface kinematics.
    struct Deformation {
      Tensor6d  dU;             ///< displacement increment of the faces, [du+, du-]
      Tensor18d dSurfaceStrain; ///< surface displacement gradient increment of the faces, [dA+, dA-]
      Tensor3d  normal;         ///< interface normal
      /// connector from the face - to the face +; zero for coincident faces, for which the material uses the normal
      /// separation h and the tangential separation 0
      Tensor3d connector;
    };

    /**
     * @brief Set the characteristic element length at the considered quadrature point.
     *
     * It is handed to the base materials of both faces.
     *
     * @param[in] length characteristic length, assigned to characteristicElementLength
     */
    void setCharacteristicElementLength( double length );

    /**
     * @brief Get a view to the state variables.
     *
     * A state variable of the interface itself is looked up first. Otherwise, a name that ends in Plus or Minus is
     * handed, without the suffix, to the base material of that face: kappaPlus is the kappa of the face +.
     *
     * @param[in] stateName name of the state variable
     * @param[in] stateVars pointer to the state variable array
     * @return StateView to access the requested state variable
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, double* stateVars ) const;

    /**
     * @brief Get the total number of required state variables.
     *
     * @return the number of state variables of the base materials of both faces and of the interface itself
     */
    int getNumberOfRequiredStateVars() const { return stateLayout.totalSize(); }

    /**
     * @brief Initialize the state variables at a material point.
     *
     * Zeroes the state variables and initializes those of the base materials of both faces.
     *
     * @param[in,out] stateVars state variables of the material point
     * @param[in] nStateVars number of state variables
     */
    void initializeYourself( double* stateVars, int nStateVars );

    /**
     * @brief Get the density of the material.
     *
     * @return the density of the base material
     */
    double getDensity();

  protected:
    using Tensor39d = Marmot::Math::Tensors::FastorTensors::Tensor39d; ///< map of a second order tensor to a vector
    using Tensor93d = Marmot::Math::Tensors::FastorTensors::Tensor93d; ///< map of a vector to a second order tensor
    using Tensor99d = Marmot::Math::Tensors::FastorTensors::Tensor99d; ///< map of second order tensors

    /// number of components of the generalized strain x = (w, A+, A-) and of the generalized stress p = (f, S+, S-)
    static constexpr int nGeneralizedStrain = 3 + 9 + 9;
    static constexpr int offsetAPlus        = 3;     ///< offset of A+ in x, and of S+ in p
    static constexpr int offsetAMinus       = 3 + 9; ///< offset of A- in x, and of S- in p

    // The maps of x are Eigen matrices, stored row by row as the Fastor tensors they are combined with; neither
    // Fastor nor MarmotTypedefs.h has a type of 21 components.
    using Vector21d          = Eigen::Matrix< double, nGeneralizedStrain, 1 >; ///< generalized strain or stress
    using Matrix9x21RowMajor = Eigen::Matrix< double, 9, nGeneralizedStrain, Eigen::RowMajor >; ///< x to a gradient
    using Matrix3x21RowMajor = Eigen::Matrix< double, 3, nGeneralizedStrain, Eigen::RowMajor >; ///< x to a vector
    using Matrix21x3RowMajor = Eigen::Matrix< double, nGeneralizedStrain, 3, Eigen::RowMajor >; ///< a vector to p
    using Matrix21dRowMajor  = Eigen::Matrix< double,
                                             nGeneralizedStrain,
                                             nGeneralizedStrain,
                                             Eigen::RowMajor >; ///< tangent over x

    std::unique_ptr< MaterialHypoElastic > plusMaterial;         ///< hypoelastic material of the face +
    std::unique_ptr< MaterialHypoElastic > minusMaterial;        ///< hypoelastic material of the face -

    /**
     * @brief Construct the two face materials from a registered hypoelastic material.
     *
     * Adds the state variables the derived materials have in common: those of both faces, the increment of the
     * normal-gradient jump and the committed Cauchy stress of each face. The derived material adds its own and
     * finalizes the layout.
     *
     * @param[in] materialName name of the base material, registered in the MaterialHypoElasticFactory
     * @param[in] matProperties_ material properties
     * @param[in] nMaterialProperties_ number of material properties, at least three
     * @param[in] materialNumber_ number of the material
     *
     * @throws std::invalid_argument if fewer than three properties are given, if h is not positive, or if the base
     * material is not registered
     */
    TwoFaceInterfaceMaterialHypoElastic( const std::string& materialName,
                                         const double*      matProperties_,
                                         int                nMaterialProperties_,
                                         int                materialNumber_ );

    /// Destroyed only through the derived materials.
    ~TwoFaceInterfaceMaterialHypoElastic() = default;

    /**
     * @brief Kinematics of the layer in an increment, independent of z and of the state of the faces.
     *
     * Second order tensors are vectorized row by row, as Fastor stores them.
     */
    struct Layer {
      Tensor3d           normal;               ///< unit normal of the interface
      double             normalSeparation;     ///< normal separation of the two faces
      Tensor3d           tangentialSeparation; ///< tangential part of the connector between the faces
      Tensor33d          APlus;                ///< increment of the surface gradient of the face +
      Tensor33d          AMinus;               ///< increment of the surface gradient of the face -
      Tensor3d           gBar;                 ///< average increment of the normal gradient
      Tensor39d          Rt;                   ///< map of vec(sigma) to the traction sigma n
      Tensor93d          Bn;                   ///< map of g to vec(g (x) n)
      Matrix9x21RowMajor BxPlus;               ///< map of x = (w, A+, A-) to vec(G+) at z = 0
      Matrix9x21RowMajor BxMinus;              ///< map of x = (w, A+, A-) to vec(G-) at z = 0

      /**
       * @brief Evaluate the kinematics of the layer in an increment.
       *
       * @param[in] deformation increment of the interface kinematics
       * @param[in] thickness thickness h of the layer, the normal separation of coincident faces
       *
       * @throws std::invalid_argument if the interface normal is zero, or if the connector between the faces has
       * no positive normal component
       */
      Layer( const Deformation& deformation, double thickness );
    };

    /**
     * @brief Trial response of one face, evaluated from a scratch copy of its state at the beginning of the
     * increment. The state variables of the material point are not modified by a trial.
     */
    struct FaceTrial {
      Tensor33d             stress;         ///< updated Cauchy stress
      Tensor3333d           C;              ///< tangent d(sigma_ij)/d(G_kl)
      std::vector< double > trialStateVars; ///< updated state variables of the base material
    };

    /// Trial responses of both faces at one value of z.
    struct FaceTrials {
      FaceTrial plus;  ///< face +
      FaceTrial minus; ///< face -
    };

    /**
     * @brief Evaluate the trial response of both faces at an increment of the normal-gradient jump.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] z increment of the normal-gradient jump
     * @param[in] stateVars state variables of the material point, at the beginning of the increment
     * @param[in] timeIncrement time and time increment
     * @return the trial responses of both faces
     */
    FaceTrials evaluateFaces( const Layer&         layer,
                              const Tensor3d&      z,
                              double*              stateVars,
                              const TimeIncrement& timeIncrement ) const;

    /**
     * @brief Commit the increment of the normal-gradient jump, the state variables and the Cauchy stress of both
     * faces.
     *
     * @param[in,out] stateVars state variables of the material point
     * @param[in] z increment of the normal-gradient jump
     * @param[in] faces accepted trial responses of both faces
     */
    void commitFaces( double* stateVars, const Tensor3d& z, const FaceTrials& faces ) const;

    /**
     * @brief Acoustic tensor \f$ Q_{ik} = n_j C_{ijkl} n_l \f$ of a face.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] C tangent of the stress of the face
     * @return the acoustic tensor
     */
    static Tensor33d acousticTensor( const Layer& layer, const Tensor3333d& C );

    /**
     * @brief Tangent @f$P : C@f$ of the projected stress of a face.
     *
     * @param[in] tractionProjection the projection P
     * @param[in] C tangent of the stress of the face
     * @return the projected tangent
     */
    static Tensor3333d projectedTangent( const Tensor3333d& tractionProjection, const Tensor3333d& C );

    /**
     * @brief Averaged acoustic tensor @f$\langle Q \rangle = \tfrac{1}{2}(n (P : C^+) n + n (P : C^-) n)@f$, the
     * Jacobian of the traction mismatch with respect to z.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] faces trial responses of both faces
     * @param[in] tractionProjection the projection P
     * @return the averaged acoustic tensor
     */
    static Marmot::Math::Matrix3d averagedAcousticTensor( const Layer&       layer,
                                                          const FaceTrials&  faces,
                                                          const Tensor3333d& tractionProjection );

    /**
     * @brief Blocks of the static condensation of z, for the tangents CPlus and CMinus of the face stresses.
     *
     * The condensed tangent over x is @f$K = p_x - p_z \langle Q \rangle^{-1} r_x@f$, see condensedTangent().
     */
    struct CondensationBlocks {
      Matrix3x21RowMajor rx; ///< derivative of the traction mismatch with respect to x
      Matrix21dRowMajor  px; ///< derivative of the generalized stress with respect to x at fixed z
      Matrix21x3RowMajor pz; ///< derivative of the generalized stress with respect to z
    };

    /**
     * @brief Compute the blocks of the static condensation of z.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] CPlus tangent of the stress of the face + with respect to its gradient
     * @param[in] CMinus tangent of the stress of the face - with respect to its gradient
     * @return the blocks
     */
    CondensationBlocks condensationBlocks( const Layer&       layer,
                                           const Tensor3333d& CPlus,
                                           const Tensor3333d& CMinus ) const;

    /// The increment of the normal-gradient jump found by the local solve, and the trial responses of the faces there.
    struct EquilibratedFaces {
      Tensor3d   z;     ///< increment of the normal-gradient jump
      FaceTrials faces; ///< trial responses of both faces at z
    };

    /**
     * @brief Solve the traction equilibrium of the faces for the increment z of the normal-gradient jump.
     *
     * See the local solve in the description of the class. The traction of a face is @f$(P : \sigma) n@f$, where the
     * projection @f$P@f$ selects the part of the stress that has to be in equilibrium.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] stateVars state variables of the material point, at the beginning of the increment
     * @param[in] timeIncrement time and time increment
     * @param[in] tractionProjection the projection P, the identity I4 or the deviatoric projection
     * @return z and the trial responses of the faces at z
     */
    EquilibratedFaces solveTractionEquilibrium( const Layer&         layer,
                                                double*              stateVars,
                                                const TimeIncrement& timeIncrement,
                                                const Tensor3333d&   tractionProjection ) const;

    /**
     * @brief Tangent over x after the static condensation of z, @f$K = p_x - p_z \langle Q \rangle^{-1} r_x@f$, for the
     * tangents @f$P : C^\pm@f$ of the faces.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] faces trial responses of both faces at the solution of the local solve
     * @param[in] tractionProjection the projection P of solveTractionEquilibrium()
     * @return the condensed tangent
     */
    Matrix21dRowMajor condensedTangent( const Layer&       layer,
                                        const FaceTrials&  faces,
                                        const Tensor3333d& tractionProjection ) const;

    /**
     * @brief Generalized stress p = (f, S+, S-) of the stresses of both faces.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] stressPlus stress of the face +
     * @param[in] stressMinus stress of the face -
     * @return the generalized stress
     */
    Vector21d generalizedStress( const Layer& layer, const Tensor33d& stressPlus, const Tensor33d& stressMinus ) const;

    /**
     * @brief Write a generalized stress p = (f, S+, S-) to its three parts.
     *
     * @param[in] p generalized stress
     * @param[out] generalizedForce f
     * @param[out] surfaceStressPlus S+
     * @param[out] surfaceStressMinus S-
     */
    static void writeGeneralizedStress( const Vector21d& p,
                                        Tensor3d&        generalizedForce,
                                        Tensor33d&       surfaceStressPlus,
                                        Tensor33d&       surfaceStressMinus );

    /**
     * @brief Write a condensed tangent over x to its nine blocks.
     *
     * @param[in] K condensed tangent
     * @param[out] tangents the nine blocks
     */
    static void writeTangents( const Matrix21dRowMajor& K, Tangents& tangents );
  };

} // namespace Marmot::Materials
