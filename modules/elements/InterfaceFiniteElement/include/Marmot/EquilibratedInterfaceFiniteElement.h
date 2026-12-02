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
 * @file EquilibratedInterfaceFiniteElement.h
 * @brief Equilibrated two-face interface finite element.
 *
 * This file defines the formulation `Marmot::Discretizations::Elements::EquilibratedTwoFaceFormulation` and the
 * element `Marmot::Discretizations::Elements::EquilibratedInterfaceFiniteElement` (YILINE2, YIQUAD4), which is the
 * common base of the interface elements (InterfaceFiniteElementBase.h) with this formulation. The element passes the
 * surface gradients of the faces + and - separately to the equilibrated interface material
 * (Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic), which solves a local traction-equilibrium problem
 * and returns a fully populated 3x3 block tangent over the jump and the two surface gradients, including the cross
 * blocks between them. The element assembly therefore uses all nine blocks. What it shares with the other two-face
 * formulation is in TwoFaceInterfaceFormulation.h.
 */
#pragma once

#include "Marmot/InterfaceFiniteElementBase.h"
#include "Marmot/MarmotEquilibratedInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotStateVarVectorManager.h"
#include "Marmot/TwoFaceInterfaceFormulation.h"

#include <Eigen/Dense>

namespace Marmot::Discretizations::Elements {

  /**
   * @struct EquilibratedTwoFaceFormulation
   * @tparam nDim Spatial embedding dimension.
   * @tparam nNodes Number of element nodes.
   * @brief Formulation of the interface element with equilibrated two-face kinematics.
   *
   * The equilibrated interface material receives the increment of the displacement of both interface sides and of
   * the surface gradients of both sides, together with the normal of the interface and the connector between the
   * two faces at the quadrature point. It returns the generalized force, conjugate to the displacement jump, the
   * generalized surface stresses, conjugate to the two surface gradients, and the condensed block tangent. The
   * formulation uses linearized, small-deformation kinematics.
   */
  template < int nDim, int nNodes >
  struct EquilibratedTwoFaceFormulation {
    static constexpr int nTensor = nDim * nDim; ///< number of components of a second-order tensor

    /// displacements of both faces, [u+, u-]
    using InterfaceDisplSized       = Eigen::Matrix< double, 2 * nDim, 1 >;
    using InterfaceSurfaceGradSized = Eigen::Matrix< double, 2 * nTensor, 1 >;    ///< surface gradients, [A+, A-]

    using Material = Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic; ///< interface material

    /**
     * @brief Named state-variable manager for interface quadrature points.
     */
    class QPStateVarManager : public Marmot::Utilities::StateVarVectorManager {

      /// @cond INTERNAL (designated initializers are not parseable by the Sphinx C++ domain)
      /*
       * Persistent state layout of the accumulated generalized force, the two generalized surface stresses, the
       * displacement and the surface strain of both sides, and the material state variables:
       *
       *   displacement   = [u+, u-]
       *   surface strain = [grad_s u+, grad_s u-]
       */
      inline const static auto layout = makeLayout( {
        { .name = "generalizedForce", .length = nDim },
        { .name = "surfaceStressPlus", .length = nDim * nDim },
        { .name = "surfaceStressMinus", .length = nDim * nDim },
        { .name = "displacement", .length = 2 * nDim },
        { .name = "surfaceStrain", .length = 2 * nDim * nDim },
        // The material state starts at a multiple of four entries.
        { .name   = "state block alignment padding",
          .length = ( 4 - ( ( nDim + nDim * nDim + nDim * nDim + 2 * nDim + 2 * nDim * nDim ) % 4 ) ) % 4 },
        { .name = "begin of material state", .length = 0 },
      } );
      /// @endcond

    public:
      Eigen::Map< Eigen::Matrix< double, nDim, 1 > >    generalizedForce;   ///< f
      Eigen::Map< Eigen::Matrix< double, nTensor, 1 > > surfaceStressPlus;  ///< S+
      Eigen::Map< Eigen::Matrix< double, nTensor, 1 > > surfaceStressMinus; ///< S-
      Eigen::Map< InterfaceDisplSized >                 displacement;       ///< displacement of both faces
      Eigen::Map< InterfaceSurfaceGradSized >           surfaceStrain;      ///< surface gradient of both faces
      Eigen::Map< Eigen::VectorXd >                     materialStateVars;  ///< state variables of the material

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
          generalizedForce( &find( "generalizedForce" ) ),
          surfaceStressPlus( &find( "surfaceStressPlus" ) ),
          surfaceStressMinus( &find( "surfaceStressMinus" ) ),
          displacement( &find( "displacement" ) ),
          surfaceStrain( &find( "surfaceStrain" ) ),
          materialStateVars( &find( "begin of material state" ),
                             nStateVars - getNumberOfRequiredStateVarsQuadraturePointOnly() )
      {
      }
    };

    /// Data of the formulation at a quadrature point, besides the state variables: the connector of the faces.
    using QuadraturePointData = TwoFaceGeometryData< nDim >;

    /**
     * @brief Complete the geometry of a quadrature point with the connector between the two faces.
     *
     * @tparam Element type of the element
     * @tparam QuadraturePoint type of the quadrature point
     * @param[in] element the element, which holds the coordinates of the nodes
     * @param[in,out] qp quadrature point, whose normal and projections may be reoriented
     *
     * @throws std::invalid_argument if the connector has no positive component along the normal
     */
    template < class Element, class QuadraturePoint >
    static void initializeQuadraturePoint( const Element& element, QuadraturePoint& qp )
    {
      initializeTwoFaceQuadraturePoint( element, qp, "EquilibratedInterfaceFiniteElement" );
    }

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
      integrateQuadraturePoints< EquilibratedTwoFaceFormulation >( element, dQ, time, dT, Pe, Ke );
    }

    /**
     * @brief Evaluate the material at a quadrature point and add its contributions to the element.
     *
     * Updates the state variables of the quadrature point and adds the contributions of the quadrature point to
     * the residual and to the tangent of the element. The residual is the internal force, so that the tangent is
     * its derivative.
     *
     * @tparam Element type of the element
     * @tparam QuadraturePoint type of the quadrature point
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in] element the element, which holds the material
     * @param[in,out] qp quadrature point, whose state variables are updated
     * @param[in] dU_GPs increment of the displacements of both faces at the quadrature point, [du+, du-]
     * @param[in] dSurface_strain_GPs increment of the surface gradients of both faces at the quadrature point,
     * [dA+, dA-]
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
      auto& managed = *qp.managedStateVars;

      // the generalized stress is an output of the material
      Material::State    state{ Material::Tensor3d( 0.0 ),
                             Material::Tensor33d( 0.0 ),
                             Material::Tensor33d( 0.0 ),
                             managed.materialStateVars.data() };
      Material::Tangents tangents{};

      // the materials are fixed to three dimensions, a two-dimensional element embeds its kinematics
      const Marmot::Math::Vector6d         dU3d             = expandSidesTo3D< nDim, 1 >( dU_GPs );
      const Eigen::Matrix< double, 18, 1 > dSurfaceStrain3d = expandSidesTo3D< nDim, 2 >( dSurface_strain_GPs );

      const Material::Deformation deformation{ Material::Tensor6d( dU3d.data() ),
                                               Material::Tensor18d( dSurfaceStrain3d.data() ),
                                               embedVectorIn3D< nDim >( qp.normal.data() ),
                                               embedVectorIn3D< nDim >( qp.formulationData.separationVector.data() ) };

      element.material->computeStress( state, tangents, deformation, Material::TimeIncrement{ time, dT } );

      managed.displacement += dU_GPs;
      managed.surfaceStrain += dSurface_strain_GPs;

      const TwoFaceResponse< nDim >               response( state, tangents );
      const FaceGradientOperators< nDim, nNodes > B( qp );

      managed.generalizedForce   = response.generalizedForce;
      managed.surfaceStressPlus  = response.surfaceStressPlus;
      managed.surfaceStressMinus = response.surfaceStressMinus;

      Pe += qp.NmatJump.transpose() * response.generalizedForce * qp.J0xW;
      Pe += B.BPlus.transpose() * response.surfaceStressPlus * qp.J0xW;
      Pe += B.BMinus.transpose() * response.surfaceStressMinus * qp.J0xW;
      Ke += response.template stiffness< nNodes >( qp.NmatJump, B ) * qp.J0xW;
    }
  };

  /**
   * @brief Equilibrated two-face interface finite element.
   *
   * @tparam nDim Spatial embedding dimension.
   * @tparam nNodes Number of element nodes.
   */
  template < int nDim, int nNodes >
  using EquilibratedInterfaceFiniteElement = InterfaceFiniteElementBase<
    nDim,
    nNodes,
    EquilibratedTwoFaceFormulation< nDim, nNodes > >;

} // namespace Marmot::Discretizations::Elements
