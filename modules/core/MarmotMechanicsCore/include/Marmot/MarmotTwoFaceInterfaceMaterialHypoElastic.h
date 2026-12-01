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

#pragma once

#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotInterfaceMaterialHypoElastic.h"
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
   * The interface layer of thickness @f$h@f$ is represented by its two faces. The surface gradients @f$A^+@f$ and
   * @f$A^-@f$ of the top and of the bottom face drive two embedded bulk materials, one per face, created from the
   * same registered hypoelastic material. Each face carries its own state variables and its own committed Cauchy
   * stress.
   *
   * The displacement gradient of a face is
   * @f[
   *   G^\pm = A^\pm + g^\pm \otimes n , \qquad g^\pm = \bar{g} \pm \tfrac{1}{2} z ,
   *   \qquad \bar{g} = \frac{1}{\ell} \left( w - \bar{A} \, d_\tau \right) ,
   * @f]
   * with the displacement jump @f$w = [\![u]\!]@f$, the average surface gradient @f$\bar{A} = (A^+ + A^-)/2@f$,
   * the normal separation @f$\ell@f$ and the tangential separation @f$d_\tau@f$ of the connector between the faces,
   * and the jump @f$z@f$ of the normal gradient between the faces. The derived materials determine @f$z@f$ from the
   * equilibrium of the tractions of the two faces and condense it.
   *
   * The class provides what the derived materials have in common: the two face materials, the layout of the state
   * variables, the kinematics of the layer, the trial evaluation of the faces, the commit of their state, the
   * generalized stress and the blocks of the static condensation of @f$z@f$. It is not used on its own.
   *
   * The material properties are [E, nu, h, properties of the base material...]. Both faces receive E, nu and the
   * properties after h.
   */
  class TwoFaceInterfaceMaterialHypoElastic {

  public:
    using Tensor3d    = Marmot::Math::Tensors::FastorTensors::Tensor3d;    ///< first order tensor in 3D
    using Tensor33d   = Marmot::Math::Tensors::FastorTensors::Tensor33d;   ///< second order tensor in 3D
    using Tensor333d  = Marmot::Math::Tensors::FastorTensors::Tensor333d;  ///< third order tensor in 3D
    using Tensor3333d = Marmot::Math::Tensors::FastorTensors::Tensor3333d; ///< fourth order tensor in 3D
    using Tensor6d  = Marmot::Math::Tensors::FastorTensors::Tensor6d;  ///< vector of six components, one block per side
    using Tensor18d = Marmot::Math::Tensors::FastorTensors::Tensor18d; ///< vector of 18 components, one block per side

    /// number of the material
    const int materialNumber;

    /// Layout of the state variables
    Marmot::Utilities::StateLayoutDynamic stateLayout;

    /// Characteristic element length
    double characteristicElementLength = 0.0;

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
      Tensor6d  dU;             ///< displacement increment of the two interface sides, the top side first
      Tensor18d dSurfaceStrain; ///< surface displacement gradient increment of the two sides, the top side first
      Tensor3d  normal;         ///< interface normal
      /// connector between the two faces, from the bottom to the top; zero for coincident faces, for which the
      /// material uses the normal separation h and the tangential separation 0
      Tensor3d separationVector;
    };

    /// Time at the beginning of the increment and time increment, as for the single-face interface material.
    using TimeIncrement = InterfaceMaterialHypoElastic::TimeIncrement;

    /// Default destructor
    virtual ~TwoFaceInterfaceMaterialHypoElastic() = default;

    /**
     * @brief Set the characteristic element length at the considered quadrature point.
     *
     * It is handed to the base materials of both faces.
     *
     * @param[in] length characteristic length, assigned to characteristicElementLength
     */
    void setCharacteristicElementLength( double length );

    /// @return the thickness h of the interface layer
    double getInterfaceThickness() const { return h; }

    /**
     * @brief Get a view to the state variables.
     *
     * A name that ends in Top or Bottom is handed to the base material of that face.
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
    virtual int getNumberOfRequiredStateVars() const { return stateLayout.totalSize(); }

    /**
     * @brief Initialize the state variables at a material point.
     *
     * Zeroes the state variables and initializes those of the base materials of both faces.
     *
     * @param[in,out] stateVars state variables of the material point
     * @param[in] nStateVars number of state variables
     */
    virtual void initializeYourself( double* stateVars, int nStateVars );

    /**
     * @brief Get the density of the material.
     *
     * @return the density of the base material
     */
    virtual double getDensity();

  protected:
    // Second-order tensors are stored row by row, as Fastor stores them, so that they are mapped without copies.
    using Vector3d           = Marmot::Math::Vector3d;                           ///< vector in 3D
    using Vector9d           = Marmot::Math::Vector9d;                           ///< second order tensor, row by row
    using Vector21d          = Eigen::Matrix< double, 21, 1 >;                   ///< generalized strain or stress
    using Matrix3dRowMajor   = Eigen::Matrix< double, 3, 3, Eigen::RowMajor >;   ///< second order tensor
    using Matrix9dRowMajor   = Eigen::Matrix< double, 9, 9, Eigen::RowMajor >;   ///< map of tensors
    using Matrix9x3RowMajor  = Eigen::Matrix< double, 9, 3, Eigen::RowMajor >;   ///< map of a vector to a tensor
    using Matrix3x9RowMajor  = Eigen::Matrix< double, 3, 9, Eigen::RowMajor >;   ///< map of a tensor to a vector
    using Matrix9x21RowMajor = Eigen::Matrix< double, 9, 21, Eigen::RowMajor >;  ///< map of x to a face gradient
    using Matrix3x21RowMajor = Eigen::Matrix< double, 3, 21, Eigen::RowMajor >;  ///< map of x to a vector
    using Matrix21x3RowMajor = Eigen::Matrix< double, 21, 3, Eigen::RowMajor >;  ///< map of a vector to p
    using Matrix21dRowMajor  = Eigen::Matrix< double, 21, 21, Eigen::RowMajor >; ///< tangent over x

    const double*         materialProperties;  ///< material properties [E, nu, h, properties of the base material...]
    const int             nMaterialProperties; ///< number of material properties
    const double          h;                   ///< thickness of the interface layer, the third material property
    std::vector< double > baseMaterialProperties;          ///< properties handed to the base materials of both faces
    std::unique_ptr< MaterialHypoElastic > topMaterial;    ///< hypoelastic material of the top face
    std::unique_ptr< MaterialHypoElastic > bottomMaterial; ///< hypoelastic material of the bottom face

    /**
     * @brief Construct the two face materials from a registered hypoelastic material.
     *
     * Adds the state variables the derived materials have in common: those of both faces, the normal-gradient jump
     * and the committed Cauchy stress of each face. The derived material adds its own and finalizes the layout.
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

    /**
     * @brief Kinematics of the layer in an increment, independent of z and of the state of the faces.
     *
     * The surface gradients map the deformation, which has to outlive the layer.
     */
    struct Layer {
      Vector3d                             normal;               ///< unit normal of the interface
      double                               normalSeparation;     ///< normal separation of the two faces
      Vector3d                             tangentialSeparation; ///< tangential part of the connector
      Eigen::Map< const Matrix3dRowMajor > APlus;                ///< increment of the surface gradient of the top face
      Eigen::Map< const Matrix3dRowMajor > AMinus;  ///< increment of the surface gradient of the bottom face
      Vector3d                             gBar;    ///< average increment of the normal gradient
      Matrix3x9RowMajor                    Rt;      ///< map of vec(sigma) to the traction sigma n
      Matrix9x3RowMajor                    Bn;      ///< map of g to vec(g (x) n)
      Matrix9x21RowMajor                   BxPlus;  ///< map of x = (w, A+, A-) to vec(G+) at z = 0
      Matrix9x21RowMajor                   BxMinus; ///< map of x = (w, A+, A-) to vec(G-) at z = 0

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
      Matrix3dRowMajor      stress;               ///< updated Cauchy stress
      Matrix9dRowMajor      CFull;                ///< tangent d(sigma_ij)/d(G_kl)
      std::vector< double > trialStateVars;       ///< updated state variables of the base material
      bool                  stateChanged = false; ///< the base material updated its state variables
    };

    /// Trial responses of both faces at one value of z.
    struct FaceTrials {
      FaceTrial plus;  ///< top face
      FaceTrial minus; ///< bottom face
    };

    /**
     * @brief Evaluate the trial response of both faces at a normal-gradient jump.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] z normal-gradient jump
     * @param[in] stateVars state variables of the material point, at the beginning of the increment
     * @param[in] timeIncrement time and time increment
     * @return the trial responses of both faces
     */
    FaceTrials evaluateFaces( const Layer&         layer,
                              const Vector3d&      z,
                              double*              stateVars,
                              const TimeIncrement& timeIncrement ) const;

    /**
     * @brief Commit the normal-gradient jump, the state variables and the Cauchy stress of both faces.
     *
     * @param[in,out] stateVars state variables of the material point
     * @param[in] z normal-gradient jump
     * @param[in] faces accepted trial responses of both faces
     */
    void commitFaces( double* stateVars, const Vector3d& z, const FaceTrials& faces ) const;

    /**
     * @brief Blocks of the static condensation of z, for the tangents CPlus and CMinus of the face stresses.
     *
     * The condensed tangent over x is @f$K = p_x - p_z \langle Q \rangle^{-1} r_x@f$, where the derived material
     * chooses how @f$\langle Q \rangle@f$ is inverted.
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
     * @param[in] CPlus tangent of the stress of the top face with respect to its gradient
     * @param[in] CMinus tangent of the stress of the bottom face with respect to its gradient
     * @return the blocks
     */
    CondensationBlocks condensationBlocks( const Layer&            layer,
                                           const Matrix9dRowMajor& CPlus,
                                           const Matrix9dRowMajor& CMinus ) const;

    /**
     * @brief Generalized stress p = (f, S+, S-) of the stresses of both faces.
     *
     * @param[in] layer kinematics of the layer
     * @param[in] stressPlus stress of the top face, row by row
     * @param[in] stressMinus stress of the bottom face, row by row
     * @return the generalized stress
     */
    Vector21d generalizedStress( const Layer& layer, const Vector9d& stressPlus, const Vector9d& stressMinus ) const;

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
