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
 * @file TwoFaceInterfaceFormulation.h
 * @brief What the two-face formulations of the interface elements have in common.
 *
 * The two-face formulations (EquilibratedTwoFaceFormulation, StabilizedPressureFormulation) hand the surface gradients
 * of both faces separately to a two-face interface material (Marmot::Materials::TwoFaceInterfaceMaterialHypoElastic).
 * This file holds what they share: the connector between the faces at a quadrature point, the operators of the
 * surface gradients of the faces, and the response of a two-face material with the assembly of its tangent. It
 * mirrors Marmot::Materials::TwoFaceInterfaceMaterialHypoElastic on the side of the element.
 *
 * The face - is the first half of the nodes (the bottom face), the face + the second half (the top face).
 */
#pragma once

#include "Marmot/InterfaceFiniteElementBase.h"
#include "Marmot/MarmotFastorTensorBasics.h"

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
    /// connector between the two faces at the quadrature point, from the face - to the face +
    Eigen::Matrix< double, nDim, 1 > separationVector = Eigen::Matrix< double, nDim, 1 >::Zero();
  };

  /**
   * @brief Complete the geometry of a quadrature point of a two-face formulation with the connector of the faces.
   *
   * The connector is the difference of the positions of the face + and of the face - at the quadrature point. The
   * normal is oriented along the connector, from the face - to the face +. Coincident faces have no connector.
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

    const VectorDim xMinus = qp.NmatSide * element.getSideCoordinates( 0 );
    const VectorDim xPlus  = qp.NmatSide * element.getSideCoordinates( 1 );

    auto& data            = qp.formulationData;
    data.separationVector = xPlus - xMinus;

    if ( data.separationVector.norm() > geometryTolerance && data.separationVector.dot( qp.normal ) < 0.0 ) {
      qp.normal *= -1.0;
    }
    qp.normalProjection  = qp.normal * qp.normal.transpose();
    qp.tangentProjection = TensorDim::Identity() - qp.normalProjection;

    if ( data.separationVector.norm() > geometryTolerance &&
         data.separationVector.dot( qp.normal ) <= geometryTolerance ) {
      throw std::invalid_argument( std::string( elementName ) +
                                   ": paired faces have no positive separation in the interface-normal direction." );
    }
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

    BFullSized BPlus;  ///< surface gradient of the face +
    BFullSized BMinus; ///< surface gradient of the face -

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
   * @tparam nDim spatial dimension of the element
   */
  template < int nDim >
  struct TwoFaceResponse {
    static constexpr int nTensor = nDim * nDim;                    ///< number of entries of a second-order tensor

    using VectorSized       = Eigen::Matrix< double, nDim, 1 >;    ///< vector
    using TensorSized       = Eigen::Matrix< double, nTensor, 1 >; ///< second-order tensor
    using VectorVectorSized = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;       ///< map of a vector
    using VectorTensorSized = Eigen::Matrix< double, nDim, nTensor, Eigen::RowMajor >;    ///< tensor to a vector
    using TensorVectorSized = Eigen::Matrix< double, nTensor, nDim, Eigen::RowMajor >;    ///< vector to a tensor
    using TensorTensorSized = Eigen::Matrix< double, nTensor, nTensor, Eigen::RowMajor >; ///< map of a tensor

    VectorSized generalizedForce;                                                         ///< f, conjugate to the jump
    TensorSized surfaceStressPlus;  ///< S+, conjugate to the surface gradient of the face +
    TensorSized surfaceStressMinus; ///< S-, conjugate to the surface gradient of the face -

    VectorVectorSized Q_ww;         ///< d(f)/d(w)
    VectorTensorSized Q_wAp;        ///< d(f)/d(A+)
    VectorTensorSized Q_wAm;        ///< d(f)/d(A-)
    TensorVectorSized Q_Apw;        ///< d(S+)/d(w)
    TensorTensorSized Q_ApAp;       ///< d(S+)/d(A+)
    TensorTensorSized Q_ApAm;       ///< d(S+)/d(A-)
    TensorVectorSized Q_Amw;        ///< d(S-)/d(w)
    TensorTensorSized Q_AmAp;       ///< d(S-)/d(A+)
    TensorTensorSized Q_AmAm;       ///< d(S-)/d(A-)

    /**
     * @brief Take the generalized stress and the nine blocks of the tangent of a two-face material, reduced to the
     * dimension of the element.
     *
     * @tparam MaterialState type of the state of the material
     * @tparam MaterialTangents type of the tangents of the material
     * @param[in] state generalized stress of the material
     * @param[in] tangents condensed block tangent of the material
     */
    template < class MaterialState, class MaterialTangents >
    TwoFaceResponse( const MaterialState& state, const MaterialTangents& tangents )
    {
      using Marmot::Math::Tensors::mapEigenToFastor;

      generalizedForce   = mapEigenToFastor( reduceFrom3D< nDim >( state.generalizedForce ) );
      surfaceStressPlus  = Eigen::Map< const TensorSized >( reduceFrom3D< nDim >( state.surfaceStressPlus ).data() );
      surfaceStressMinus = Eigen::Map< const TensorSized >( reduceFrom3D< nDim >( state.surfaceStressMinus ).data() );

      Q_ww   = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_ww ) );
      Q_wAp  = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_wAp ) );
      Q_wAm  = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_wAm ) );
      Q_Apw  = Eigen::Map< const TensorVectorSized >( reduceFrom3D< nDim >( tangents.Q_Apw ).data() );
      Q_Amw  = Eigen::Map< const TensorVectorSized >( reduceFrom3D< nDim >( tangents.Q_Amw ).data() );
      Q_ApAp = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_ApAp ) );
      Q_ApAm = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_ApAm ) );
      Q_AmAp = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_AmAp ) );
      Q_AmAm = mapEigenToFastor( reduceFrom3D< nDim >( tangents.Q_AmAm ) );
    }

    /**
     * @brief Tangent of the displacements of the element, with all nine blocks.
     *
     * The cross blocks between the two surface gradients are in general nonzero after the equilibrium condensation
     * and must not be omitted.
     *
     * @tparam nNodes number of nodes of the element
     * @tparam NJump type of the jump operator
     * @param[in] Njump operator of the displacement jump
     * @param[in] B operators of the surface gradients of the two faces
     * @return the tangent, not yet weighted by the quadrature
     */
    template < int nNodes, class NJump >
    Eigen::Matrix< double, nNodes * nDim, nNodes * nDim > stiffness(
      const NJump&                                 Njump,
      const FaceGradientOperators< nDim, nNodes >& B ) const
    {
      return Njump.transpose() * Q_ww * Njump + Njump.transpose() * Q_wAp * B.BPlus +
             Njump.transpose() * Q_wAm * B.BMinus + B.BPlus.transpose() * Q_Apw * Njump +
             B.BPlus.transpose() * Q_ApAp * B.BPlus + B.BPlus.transpose() * Q_ApAm * B.BMinus +
             B.BMinus.transpose() * Q_Amw * Njump + B.BMinus.transpose() * Q_AmAp * B.BPlus +
             B.BMinus.transpose() * Q_AmAm * B.BMinus;
    }
  };

} // namespace Marmot::Discretizations::Elements
