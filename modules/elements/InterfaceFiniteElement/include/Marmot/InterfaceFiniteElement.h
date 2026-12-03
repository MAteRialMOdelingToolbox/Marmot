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
 * @file InterfaceFiniteElement.h
 * @brief Interface finite element formulation for displacement-jump based interface mechanics.
 *
 * This file defines the formulation `Marmot::Discretizations::Elements::DisplacementJumpFormulation` and the element
 * `Marmot::Discretizations::Elements::InterfaceFiniteElement`, which is the common base of the interface elements
 * (InterfaceFiniteElementBase.h) with this formulation. The element evaluates interface traction-like
 * quantities from displacement jumps and average surface kinematics and assembles
 * residual/tangent contributions at quadrature points.
 */
#pragma once

#include "Marmot/InterfaceFiniteElementBase.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotStateVarVectorManager.h"

#include <Eigen/Dense>

namespace Marmot::Discretizations::Elements {

  /**
   * @struct DisplacementJumpFormulation
   * @tparam nDim Spatial embedding dimension.
   * @tparam nNodes Number of element nodes.
   * @brief Formulation of the interface element with displacement-jump kinematics.
   *
   * The interface material (`Marmot::Materials::InterfaceMaterialHypoElastic`) receives the increments of the
   * displacement jump and of the surface gradient of both interface sides and returns the traction and the surface
   * stress together with the tangents Q, Z, H and Y. The formulation uses linearized, small-deformation kinematics. The
   * residual and the tangent are assembled with the jump operator and the operator of the average surface gradient of
   * the quadrature point.
   */
  template < int nDim, int nNodes >
  struct DisplacementJumpFormulation {

    static constexpr int nTensor = nDim * nDim; ///< number of components of a second-order tensor

    /// traction vector
    using ForceSized                = Eigen::Matrix< double, nDim, 1 >;
    using SurfaceStressSized        = Eigen::Matrix< double, nTensor, 1 >;     ///< surface stress
    using InterfaceDisplSized       = Eigen::Matrix< double, 2 * nDim, 1 >;    ///< displacements of both sides
    using InterfaceSurfaceGradSized = Eigen::Matrix< double, 2 * nTensor, 1 >; ///< surface gradients of both sides

    /// tangent term acting on the displacement jump
    using QMatrixSized = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;
    /// tangent term acting on the average surface gradient
    using ZMatrixSized = Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor >;
    /// coupling term between the displacement jump and the average surface gradient
    using HMatrixSized = Eigen::Matrix< double, nDim, nTensor, Eigen::RowMajor >;
    /// additional tangent term acting on the average surface gradient
    using YMatrixSized = Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor >;

    using Material = Marmot::Materials::InterfaceMaterialHypoElastic; ///< interface material of the element

    /// This formulation keeps no data at the quadrature points besides the state variables.
    struct QuadraturePointData {};

    /**
     * @brief Complete the geometry of a quadrature point; nothing is to be done in this formulation.
     *
     * @tparam Element type of the element
     * @tparam QuadraturePoint type of the quadrature point
     */
    template < class Element, class QuadraturePoint >
    static void initializeQuadraturePoint( const Element&, QuadraturePoint& )
    {
    }

    /**
     * @brief Named state-variable manager for interface quadrature points.
     */
    class QPStateVarManager : public Marmot::Utilities::StateVarVectorManager {

      /*
       * Persistent state layout for accumulated force, surface stress,
       * displacement, surface strain, and material state variables.
       *
       * The displacement and surface strain entries store the accumulated
       * quantities of the faces + (top) and - (bottom):
       *
       *   displacement   = [u+, u-]
       *   surface strain = [grad_s u+, grad_s u-]
       */
      /// @cond INTERNAL (designated initializers are not parseable by the Sphinx C++ domain)
      inline const static auto layout = makeLayout( {
        { .name = "force", .length = nDim },
        { .name = "alignment padding", .length = nDim % 2 },
        { .name = "surface stress", .length = nDim * nDim },
        { .name = "displacement", .length = 2 * nDim },
        { .name = "surface strain", .length = 2 * nDim * nDim },
        // For nDim == 3, the material state starts after 40 entries.
        { .name   = "state block alignment padding",
          .length = ( 4 - ( ( nDim + ( nDim % 2 ) + nDim * nDim + 2 * nDim + 2 * nDim * nDim ) % 4 ) ) % 4 },
        { .name = "begin of material state", .length = 0 },
      } );
      /// @endcond

    public:
      Eigen::Map< ForceSized >                force;         ///< accumulated traction
      Eigen::Map< SurfaceStressSized >        surfaceStress; ///< accumulated surface stress
      Eigen::Map< InterfaceDisplSized >       displacement;  ///< accumulated displacements, [u+, u-]
      Eigen::Map< InterfaceSurfaceGradSized > surfaceStrain; ///< accumulated surface gradients, [A+, A-]

      Eigen::Map< Eigen::VectorXd > materialStateVars;       ///< state variables of the material

      /**
       * @brief Number of state variables of the quadrature point itself, without the material state variables.
       *
       * @return the number of state variables up to the begin of the material state
       */
      static int getNumberOfRequiredStateVarsQuadraturePointOnly() { return layout.nRequiredStateVars; }

      /**
       * @brief Map the state variables of one quadrature point.
       *
       * @param[in] theStateVarVector first state variable of the quadrature point
       * @param[in] nStateVars number of state variables of the quadrature point, including the material state
       */
      QPStateVarManager( double* theStateVarVector, int nStateVars )
        : Marmot::Utilities::StateVarVectorManager( theStateVarVector, layout ),
          force( &find( "force" ) ),
          surfaceStress( &find( "surface stress" ) ),
          displacement( &find( "displacement" ) ),
          surfaceStrain( &find( "surface strain" ) ),
          materialStateVars( &find( "begin of material state" ),
                             nStateVars - getNumberOfRequiredStateVarsQuadraturePointOnly() )
      {
      }
    };

    /**
     * @brief Evaluate the element: its quadrature points are independent.
     *
     * @tparam Element type of the element
     * @tparam QType type of the nodal values
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in,out] element the element, whose quadrature points hold the state
     * @param[in] QTotal total nodal displacements of the element, which this formulation does not need
     * @param[in] dQ increment of the nodal displacements of the element
     * @param[in] time time at the beginning of the increment
     * @param[in] dT time increment
     * @param[in,out] Pe element residual, to which the contribution is added
     * @param[in,out] Ke element tangent, to which the contribution is added
     */
    template < class Element, class QType, class PeType, class KeType >
    static void computeElementKernels( Element&     element,
                                       const QType& QTotal,
                                       const QType& dQ,
                                       double       time,
                                       double       dT,
                                       PeType&      Pe,
                                       KeType&      Ke )
    {
      (void)QTotal;
      integrateQuadraturePoints< DisplacementJumpFormulation >( element, dQ, time, dT, Pe, Ke );
    }

    /**
     * @brief Evaluate the material at a quadrature point and add its contributions to the element.
     *
     * Updates the state variables of the quadrature point and adds the contributions of the quadrature point to
     * the residual and to the tangent of the element.
     *
     * @tparam Element type of the element
     * @tparam QuadraturePoint type of the quadrature point
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in] element the element, which holds the material
     * @param[in,out] qp quadrature point, whose state variables are updated
     * @param[in] dU_GPs increment of the displacements of both interface sides at the quadrature point
     * @param[in] dSurface_strain_GPs increment of the surface gradient of both interface sides at the quadrature
     * point
     * @param[in] time time at the beginning of the increment
     * @param[in] dT time increment
     * @param[in,out] Pe element residual, to which the contribution is added
     * @param[in,out] Ke element tangent, to which the contribution is added
     */
    template < class Element, class QuadraturePoint, class PeType, class KeType >
    static void integrate( Element&                         element,
                           QuadraturePoint&                 qp,
                           const InterfaceDisplSized&       dU_GPs,
                           const InterfaceSurfaceGradSized& dSurface_strain_GPs,
                           double                           time,
                           double                           dT,
                           PeType&                          Pe,
                           KeType&                          Ke )
    {
      using Marmot::Math::Tensors::mapEigenToFastor;

      const auto& Njump    = qp.NmatJump;
      const auto& Bavg     = qp.BmatAverage;
      auto&       material = element.material;

      ForceSized         force          = qp.managedStateVars->force;
      SurfaceStressSized surface_stress = qp.managedStateVars->surfaceStress;

      // Marmot::Materials::InterfaceMaterialHypoElastic is fixed to 3D Fastor tensor types, so a 2D element embeds its
      // quadrature-point state into the 3D layout and reduces the response.
      const Marmot::Math::Vector6d         dU3d             = expandSidesTo3D< nDim, 1 >( dU_GPs );
      const Eigen::Matrix< double, 18, 1 > dSurfaceStrain3d = expandSidesTo3D< nDim, 2 >( dSurface_strain_GPs );

      Material::State         materialState{ embedVectorIn3D< nDim >( force.data() ),
                                     embedTensorIn3D< nDim >( surface_stress.data() ),
                                     qp.managedStateVars->materialStateVars.data() };
      Material::Tangents      materialTangents{ Material::Tensor33d( 0.0 ),
                                           Material::Tensor3333d( 0.0 ),
                                           Material::Tensor333d( 0.0 ),
                                           Material::Tensor3333d( 0.0 ) };
      Material::Deformation   materialDeformation{ Material::Tensor6d( dU3d.data() ),
                                                 Material::Tensor18d( dSurfaceStrain3d.data() ),
                                                 embedVectorIn3D< nDim >( qp.normal.data() ) };
      Material::TimeIncrement materialTimeIncrement{ time, dT };

      material->computeStress( materialState, materialTangents, materialDeformation, materialTimeIncrement );

      force          = mapEigenToFastor( reduceFrom3D< nDim >( materialState.force ) );
      surface_stress = Eigen::Map< const SurfaceStressSized >(
        reduceFrom3D< nDim >( materialState.surfaceStress ).data() );
      const QMatrixSized Q_ij   = mapEigenToFastor( reduceFrom3D< nDim >( materialTangents.Q_ij ) );
      const HMatrixSized H_ijk  = mapEigenToFastor( reduceFrom3D< nDim >( materialTangents.H_ijk ) );
      const ZMatrixSized Z_ijkl = mapEigenToFastor( reduceFrom3D< nDim >( materialTangents.Z_ijkl ) );
      const YMatrixSized Y_ijkl = mapEigenToFastor( reduceFrom3D< nDim >( materialTangents.Y_ijkl ) );

      qp.managedStateVars->force         = force;
      qp.managedStateVars->surfaceStress = surface_stress;
      qp.managedStateVars->displacement += dU_GPs;
      qp.managedStateVars->surfaceStrain += dSurface_strain_GPs;

      Pe += Njump.transpose() * force * qp.J0xW;
      Pe += Bavg.transpose() * surface_stress * qp.J0xW;

      Ke += ( Njump.transpose() * Q_ij * Njump + Bavg.transpose() * Z_ijkl * Bavg + Bavg.transpose() * Y_ijkl * Bavg +
              Njump.transpose() * H_ijk * Bavg + Bavg.transpose() * H_ijk.transpose() * Njump ) *
            qp.J0xW;
    }
  };

  /**
   * @brief Interface finite element with displacement-jump kinematics.
   *
   * @tparam nDim Spatial embedding dimension.
   * @tparam nNodes Number of element nodes.
   */
  template < int nDim, int nNodes >
  using InterfaceFiniteElement = InterfaceFiniteElementBase< nDim,
                                                             nNodes,
                                                             DisplacementJumpFormulation< nDim, nNodes > >;

} // namespace Marmot::Discretizations::Elements
