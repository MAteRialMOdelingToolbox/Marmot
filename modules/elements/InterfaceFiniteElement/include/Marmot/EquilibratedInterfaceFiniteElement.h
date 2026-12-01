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
 * surface gradients of the top and of the bottom face separately to the equilibrated interface material
 * (Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic), which solves a local traction-equilibrium problem
 * and returns a fully populated 3x3 block tangent over the jump and the two surface gradients, including the cross
 * blocks between them. The element assembly therefore uses all nine blocks.
 *
 * The file also holds what the two-face formulations have in common: the geometry of the paired faces at a
 * quadrature point, the operators of the surface gradients of the faces, and the extraction and assembly of the
 * response of a two-face material.
 */
#pragma once

#include "Marmot/InterfaceFiniteElementBase.h"
#include "Marmot/MarmotEquilibratedInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotStateVarVectorManager.h"

#include <Eigen/Dense>
#include <stdexcept>
#include <string>

namespace Marmot::Discretizations::Elements {

  /**
   * @brief Geometry of the paired faces at a quadrature point, which the two-face formulations keep.
   *
   * @tparam nDim spatial dimension of the element
   */
  template < int nDim >
  struct TwoFaceGeometryData {
    /// connector between the two faces at the quadrature point, from the bottom to the top face
    Eigen::Matrix< double, nDim, 1 > separationVector = Eigen::Matrix< double, nDim, 1 >::Zero();
    /// component of the connector along the normal
    double normalSeparation = 0.0;
    /// component of the connector in the tangent plane
    Eigen::Matrix< double, nDim, 1 > tangentialSeparation = Eigen::Matrix< double, nDim, 1 >::Zero();
  };

  /**
   * @brief Complete the geometry of a quadrature point of a two-face formulation with the connector of the faces.
   *
   * The connector is the difference of the positions of the top and of the bottom face at the quadrature point. The
   * normal is oriented along the connector, from the bottom to the top face, and the normal and the tangential
   * separation follow from it. Coincident faces have no connector.
   *
   * @tparam Element type of the element
   * @tparam QuadraturePoint type of the quadrature point, whose formulation data derives from TwoFaceGeometryData
   * @param[in] element the element, which holds the coordinates of the nodes
   * @param[in,out] qp quadrature point, whose normal and projections may be reoriented
   * @param[in] elementName name of the element, for the error message
   *
   * @throws std::invalid_argument if the connector has no positive component along the normal
   */
  template < class Element, class QuadraturePoint >
  void initializeTwoFaceQuadraturePoint( const Element& element, QuadraturePoint& qp, const char* elementName )
  {
    using VectorDim                    = typename Element::VectorDim;
    using TensorDim                    = typename Element::TensorDim;
    constexpr double geometryTolerance = 1.0e-12;

    const VectorDim xBottom = qp.NmatSide * element.getSideCoordinates( 0 );
    const VectorDim xTop    = qp.NmatSide * element.getSideCoordinates( 1 );

    auto& data            = qp.formulationData;
    data.separationVector = xTop - xBottom;

    if ( data.separationVector.norm() > geometryTolerance && data.separationVector.dot( qp.normal ) < 0.0 ) {
      qp.normal *= -1.0;
    }
    qp.normalProjection  = qp.normal * qp.normal.transpose();
    qp.tangentProjection = TensorDim::Identity() - qp.normalProjection;

    data.normalSeparation     = data.separationVector.dot( qp.normal );
    data.tangentialSeparation = qp.tangentProjection * data.separationVector;

    if ( data.separationVector.norm() > geometryTolerance && data.normalSeparation <= geometryTolerance ) {
      throw std::invalid_argument( std::string( elementName ) +
                                   ": paired faces have no positive separation in the interface-normal direction." );
    }
  }

  /**
   * @brief Embed a vector of the element in the 3D layout of the interface materials.
   *
   * @tparam nDim spatial dimension of the element
   * @param[in] data the nDim entries of the vector
   * @return the vector in 3D
   */
  template < int nDim >
  Fastor::Tensor< double, 3 > embedVectorIn3D( const double* data )
  {
    if constexpr ( nDim == 3 )
      return Fastor::Tensor< double, 3 >( data );
    else
      return Marmot::Math::Tensors::expandTo3D( Fastor::Tensor< double, nDim >( data ) );
  }

  /**
   * @brief Embed a second-order tensor of the element in the 3D layout of the interface materials.
   *
   * @tparam nDim spatial dimension of the element
   * @param[in] data the nDim x nDim entries of the tensor
   * @return the tensor in 3D
   */
  template < int nDim >
  Fastor::Tensor< double, 3, 3 > embedTensorIn3D( const double* data )
  {
    if constexpr ( nDim == 3 )
      return Fastor::Tensor< double, 3, 3 >( data );
    else
      return Marmot::Math::Tensors::expandTo3D( Fastor::Tensor< double, nDim, nDim >( data ) );
  }

  /**
   * @brief Operators that map the displacements of the element to the surface gradients of its two faces.
   *
   * @tparam nDim spatial dimension of the element
   * @tparam nNodes number of nodes of the element
   */
  template < int nDim, int nNodes >
  struct FaceGradientOperators {
    /// operator of the surface gradient of one face, over all displacements of the element
    using BFullSized = Eigen::Matrix< double, nDim * nDim, nNodes * nDim >;

    BFullSized BPlus;  ///< surface gradient of the top face
    BFullSized BMinus; ///< surface gradient of the bottom face

    /**
     * @brief Build the operators of a quadrature point.
     *
     * @tparam QuadraturePoint type of the quadrature point
     * @param[in] qp the quadrature point, whose operator of the surface gradient of one side is used
     */
    template < class QuadraturePoint >
    explicit FaceGradientOperators( const QuadraturePoint& qp )
      : BPlus( BFullSized::Zero() ), BMinus( BFullSized::Zero() )
    {
      constexpr int nTensor                                    = nDim * nDim;
      constexpr int halfSize                                   = nNodes * nDim / 2;
      BMinus.template block< nTensor, halfSize >( 0, 0 )       = qp.BmatSide;
      BPlus.template block< nTensor, halfSize >( 0, halfSize ) = qp.BmatSide;
    }
  };

  /**
   * @brief Response of a two-face interface material in the dimension of the element.
   *
   * The materials are fixed to three dimensions, so that a two-dimensional element pulls the response back with
   * reduceTo2D.
   *
   * @tparam nDim spatial dimension of the element
   */
  template < int nDim >
  struct TwoFaceResponse {
    static constexpr int nTensor = nDim * nDim;            ///< number of entries of a second-order tensor

    Eigen::Matrix< double, nDim, 1 >    generalizedForce;  ///< f, conjugate to the jump
    Eigen::Matrix< double, nTensor, 1 > surfaceStressPlus; ///< S+, conjugate to the surface gradient of the top face
    Eigen::Matrix< double, nTensor, 1 >
      surfaceStressMinus;                                  ///< S-, conjugate to the surface gradient of the bottom face

    Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >       Q_ww;   ///< d(f)/d(w)
    Eigen::Matrix< double, nDim, nTensor, Eigen::RowMajor >    Q_wAp;  ///< d(f)/d(A+)
    Eigen::Matrix< double, nDim, nTensor, Eigen::RowMajor >    Q_wAm;  ///< d(f)/d(A-)
    Eigen::Matrix< double, nTensor, nDim, Eigen::RowMajor >    Q_Apw;  ///< d(S+)/d(w)
    Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor > Q_ApAp; ///< d(S+)/d(A+)
    Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor > Q_ApAm; ///< d(S+)/d(A-)
    Eigen::Matrix< double, nTensor, nDim, Eigen::RowMajor >    Q_Amw;  ///< d(S-)/d(w)
    Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor > Q_AmAp; ///< d(S-)/d(A+)
    Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor > Q_AmAm; ///< d(S-)/d(A-)

    /**
     * @brief Take the generalized stress and the nine blocks of the tangent of a two-face material.
     *
     * @tparam MaterialState type of the state of the material
     * @tparam MaterialTangents type of the tangents of the material
     * @param[in] state generalized stress of the material
     * @param[in] tangents condensed block tangent of the material
     */
    template < class MaterialState, class MaterialTangents >
    TwoFaceResponse( const MaterialState& state, const MaterialTangents& tangents )
    {
      using namespace Marmot::Math::Tensors;
      using QAwMatrixSized = Eigen::Matrix< double, nTensor, nDim, Eigen::RowMajor >;

      if constexpr ( nDim == 3 ) {
        generalizedForce   = mapEigenToFastor( state.generalizedForce );
        surfaceStressPlus  = Eigen::Map< const Eigen::Matrix< double, nTensor, 1 > >( state.surfaceStressPlus.data() );
        surfaceStressMinus = Eigen::Map< const Eigen::Matrix< double, nTensor, 1 > >( state.surfaceStressMinus.data() );

        Q_ww   = mapEigenToFastor( tangents.Q_ww );
        Q_wAp  = mapEigenToFastor( tangents.Q_wAp );
        Q_wAm  = mapEigenToFastor( tangents.Q_wAm );
        Q_Apw  = Eigen::Map< const QAwMatrixSized >( tangents.Q_Apw.data() );
        Q_Amw  = Eigen::Map< const QAwMatrixSized >( tangents.Q_Amw.data() );
        Q_ApAp = mapEigenToFastor( tangents.Q_ApAp );
        Q_ApAm = mapEigenToFastor( tangents.Q_ApAm );
        Q_AmAp = mapEigenToFastor( tangents.Q_AmAp );
        Q_AmAm = mapEigenToFastor( tangents.Q_AmAm );
      }
      else {
        const Fastor::Tensor< double, 2 >    force2d              = reduceTo2D< U >( state.generalizedForce );
        const Fastor::Tensor< double, 2, 2 > surfaceStressPlus2d  = reduceTo2D< U, U >( state.surfaceStressPlus );
        const Fastor::Tensor< double, 2, 2 > surfaceStressMinus2d = reduceTo2D< U, U >( state.surfaceStressMinus );
        generalizedForce                                          = mapEigenToFastor( force2d );
        surfaceStressPlus  = Eigen::Map< const Eigen::Matrix< double, nTensor, 1 > >( surfaceStressPlus2d.data() );
        surfaceStressMinus = Eigen::Map< const Eigen::Matrix< double, nTensor, 1 > >( surfaceStressMinus2d.data() );

        const Fastor::Tensor< double, 2, 2 >       Qww2d   = reduceTo2D< U, U >( tangents.Q_ww );
        const Fastor::Tensor< double, 2, 2, 2 >    QwAp2d  = reduceTo2D< U, U, U >( tangents.Q_wAp );
        const Fastor::Tensor< double, 2, 2, 2 >    QwAm2d  = reduceTo2D< U, U, U >( tangents.Q_wAm );
        const Fastor::Tensor< double, 2, 2, 2 >    QApw2d  = reduceTo2D< U, U, U >( tangents.Q_Apw );
        const Fastor::Tensor< double, 2, 2, 2 >    QAmw2d  = reduceTo2D< U, U, U >( tangents.Q_Amw );
        const Fastor::Tensor< double, 2, 2, 2, 2 > QApAp2d = reduceTo2D< U, U, U, U >( tangents.Q_ApAp );
        const Fastor::Tensor< double, 2, 2, 2, 2 > QApAm2d = reduceTo2D< U, U, U, U >( tangents.Q_ApAm );
        const Fastor::Tensor< double, 2, 2, 2, 2 > QAmAp2d = reduceTo2D< U, U, U, U >( tangents.Q_AmAp );
        const Fastor::Tensor< double, 2, 2, 2, 2 > QAmAm2d = reduceTo2D< U, U, U, U >( tangents.Q_AmAm );

        Q_ww   = mapEigenToFastor( Qww2d );
        Q_wAp  = mapEigenToFastor( QwAp2d );
        Q_wAm  = mapEigenToFastor( QwAm2d );
        Q_Apw  = Eigen::Map< const QAwMatrixSized >( QApw2d.data() );
        Q_Amw  = Eigen::Map< const QAwMatrixSized >( QAmw2d.data() );
        Q_ApAp = mapEigenToFastor( QApAp2d );
        Q_ApAm = mapEigenToFastor( QApAm2d );
        Q_AmAp = mapEigenToFastor( QAmAp2d );
        Q_AmAm = mapEigenToFastor( QAmAm2d );
      }
    }

    /**
     * @brief Tangent of the displacements of the element, with all nine blocks.
     *
     * The cross blocks between the two surface gradients are in general nonzero after the equilibrium condensation
     * and must not be omitted.
     *
     * The tangent is returned as an unevaluated expression, so that the caller decides how it is evaluated. All its
     * operands are this response, @p Njump and @p B, which have to outlive the expression.
     *
     * @tparam NJump type of the jump operator
     * @param[in] Njump operator of the displacement jump
     * @param[in] B operators of the surface gradients of the two faces
     * @return the tangent, not yet weighted by the quadrature
     */
    template < int nNodes, class NJump >
    auto stiffness( const NJump& Njump, const FaceGradientOperators< nDim, nNodes >& B ) const
    {
      return Njump.transpose() * Q_ww * Njump + Njump.transpose() * Q_wAp * B.BPlus +
             Njump.transpose() * Q_wAm * B.BMinus + B.BPlus.transpose() * Q_Apw * Njump +
             B.BPlus.transpose() * Q_ApAp * B.BPlus + B.BPlus.transpose() * Q_ApAm * B.BMinus +
             B.BMinus.transpose() * Q_Amw * Njump + B.BMinus.transpose() * Q_AmAp * B.BPlus +
             B.BMinus.transpose() * Q_AmAm * B.BMinus;
    }
  };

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
    static constexpr int nTensor = nDim * nDim;

    using InterfaceDisplSized       = Eigen::Matrix< double, 2 * nDim, 1 >;
    using InterfaceSurfaceGradSized = Eigen::Matrix< double, 2 * nTensor, 1 >;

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
       *   displacement   = [u_top, u_bottom]
       *   surface strain = [grad_s u_top, grad_s u_bottom]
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
      Eigen::Map< InterfaceDisplSized >                 displacement;       ///< displacement of both sides
      Eigen::Map< InterfaceSurfaceGradSized >           surfaceStrain;      ///< surface gradient of both sides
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

    /**
     * @brief Data of the formulation at a quadrature point, besides the state variables.
     */
    struct QuadraturePointData : TwoFaceGeometryData< nDim > {
      /**
       * @brief Memory of the material that has to survive the iterations of an increment.
       *
       * The state variables are restored at the beginning of every iteration, so this memory is kept outside of
       * them, see Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic::IncrementMemory.
       */
      Material::IncrementMemory gaugeMemory;
    };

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
     * @brief Evaluate the material at a quadrature point and add its contributions to the element.
     *
     * Updates the state variables of the quadrature point and adds the contributions of the quadrature point to
     * the residual and to the tangent of the element. The residual is the internal force, so that the tangent is
     * its derivative.
     *
     * @tparam Element type of the element
     * @tparam QuadraturePoint type of the quadrature point
     * @tparam QType type of the nodal values
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in] element the element, which holds the material
     * @param[in,out] qp quadrature point, whose state variables are updated
     * @param[in] QTotal total nodal displacements of the element, which this formulation does not need
     * @param[in] dU_GPs increment of the displacements of both interface sides at the quadrature point
     * @param[in] dSurface_strain_GPs increment of the surface gradient of both interface sides at the quadrature
     * point
     * @param[in] time time at the beginning of the increment
     * @param[in] dT time increment
     * @param[in,out] Pe element residual, to which the contribution is added
     * @param[in,out] Ke element tangent, to which the contribution is added
     */
    template < class Element, class QuadraturePoint, class QType, class PeType, class KeType >
    static void integrate( Element&                         element,
                           QuadraturePoint&                 qp,
                           const QType&                     QTotal,
                           const InterfaceDisplSized&       dU_GPs,
                           const InterfaceSurfaceGradSized& dSurface_strain_GPs,
                           double                           time,
                           double                           dT,
                           PeType&                          Pe,
                           KeType&                          Ke )
    {
      (void)QTotal;

      auto& managed = *qp.managedStateVars;

      Material::State    state{ embedVectorIn3D< nDim >( managed.generalizedForce.data() ),
                             embedTensorIn3D< nDim >( managed.surfaceStressPlus.data() ),
                             embedTensorIn3D< nDim >( managed.surfaceStressMinus.data() ),
                             managed.materialStateVars.data(),
                             &qp.formulationData.gaugeMemory };
      Material::Tangents tangents{};

      // the materials are fixed to three dimensions, a two-dimensional element embeds its kinematics
      const Eigen::Matrix< double, 6, 1 >  dU3d             = expandSidesTo3D< nDim, 1 >( dU_GPs );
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
