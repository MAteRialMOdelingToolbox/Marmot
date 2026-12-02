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
 * @file StabilizedPressureInterfaceFiniteElement.h
 * @brief Equilibrated two-face interface element with a mixed nodal pressure, stabilized by a bubble.
 *
 * This file defines the formulation `Marmot::Discretizations::Elements::StabilizedPressureFormulation` and the
 * element `Marmot::Discretizations::Elements::StabilizedPressureInterfaceFiniteElement` (YIQUAD4_STABP_MINI), which
 * is built on InterfaceFiniteElementBase like the other interface elements.
 *
 * @par Motivation
 * Near perfect plasticity the von Mises layer reaches the incompressible limit (@f$K/\mu_\mathrm{p} \sim 10^7@f$).
 * A displacement-only formulation evaluates the pressure @f$p = K \operatorname{tr}\varepsilon@f$ from a trace that
 * is driven to zero, so that it multiplies the discretisation error by @f$K@f$ and produces a pressure checkerboard,
 * while the deviatoric stress is uniform.
 *
 * @par Formulation
 * The pressure is an independent, @f$C^0@f$-continuous nodal field with one scalar per node of the midsurface,
 * @f$p_h = N \hat p@f$. The equilibrium of the displacements uses @f$\tilde\sigma = \operatorname{dev}\sigma - p_h
 * I@f$, and the volumetric law is enforced weakly,
 * @f[
 *   R_u = N_\mathrm{jump}^T f + B_+^T S^+ + B_-^T S^- ,\qquad
 *   R_p = h \, N^T r_p ,
 * @f]
 * see Marmot::Materials::StabilizedPressureInterfaceMaterialHypoElastic. The unknowns of the element are
 * @f$q_e = [u (24); \hat p (4)]@f$.
 *
 * @par Bubble
 * The displacement of the midsurface is enriched with the bubble @f$b = (1 - \xi^2)(1 - \eta^2)@f$, which vanishes
 * on the boundary of the element, with a vector amplitude @f$\beta@f$, as in the MINI element. The bubble stabilizes
 * the equal-order pairing of the displacement and the pressure. The amplitude is internal to the element. It enters
 * the surface gradient of both faces equally, and it is condensed at every call: an inner Newton iteration solves
 * @f$R_\beta(\beta) = 0@f$ with a backtracking line search, because @f$\beta@f$ enters the return map and
 * @f$R_\beta@f$ is nonlinear in it. @f$\beta@f$ is the increment of the amplitude in the increment, like the
 * normal-gradient jump of the material, and the iteration starts from @f$\beta = 0@f$, as the local solve of the
 * material starts from @f$z = 0@f$.
 *
 * @par State of the trial evaluations
 * The material commits its state in every evaluation, so every trial of the bubble iteration restarts from the
 * state at the beginning of the increment, and a rejected trial of the line search is undone before the next one is
 * evaluated. Otherwise the retry starts from the plastic state of the rejected trial, which makes the local
 * traction-equilibrium solve fail at a hardening modulus that is small against the yield stress.
 *
 * @par Restriction
 * Overriding the pressure of the material is admissible only for a yield surface that is independent of the
 * pressure, see Marmot::Materials::StabilizedPressureInterfaceMaterialHypoElastic.
 */
#pragma once

#include "Marmot/InterfaceFiniteElementBase.h"
#include "Marmot/MarmotDofLayoutTools.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotStabilizedPressureInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotStateVarVectorManager.h"
#include "Marmot/TwoFaceInterfaceFormulation.h"

#include <Eigen/Dense>
#include <algorithm>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace Marmot::Discretizations::Elements {

  /**
   * @struct StabilizedPressureFormulation
   * @tparam nDim Spatial embedding dimension, 3.
   * @tparam nNodes Number of element nodes, 8.
   * @brief Formulation of the equilibrated two-face interface element with a mixed pressure and a bubble.
   *
   * It supplies the material, the state of a quadrature point, the nodal pressure as additional degree of freedom
   * and the evaluation of the whole element, see the file documentation.
   */
  template < int nDim, int nNodes >
  struct StabilizedPressureFormulation {

    static_assert( nDim == 3 && nNodes == 8, "YIQUAD4_STABP_MINI is a three-dimensional element with 8 nodes" );

    static constexpr int nTensor         = nDim * nDim;   ///< number of components of a second-order tensor
    static constexpr int nInterfaceNodes = nNodes / 2;    ///< number of nodes of one interface side
    static constexpr int nDofU           = nNodes * nDim; ///< number of displacement degrees of freedom
    static constexpr int halfU           = nDofU / 2;     ///< number of displacement degrees of freedom of one side

    /// the pressure is the additional field, one scalar per node of the midsurface
    static constexpr int nDofP          = nInterfaceNodes;
    static constexpr int nExtraDofs     = nDofP;              ///< number of pressure degrees of freedom
    static constexpr int sizeLoadVector = nDofU + nExtraDofs; ///< number of degrees of freedom of the element

    /// offsets of the displacements and of the pressure in the vectors of the element
    static constexpr int offU = 0;
    static constexpr int offP = nDofU; ///< offset of the pressure degrees of freedom

    /// maximum number of iterations and of line-search trials of the inner iteration on the bubble
    static constexpr int maxBubbleIterations = 20;
    static constexpr int maxBubbleTrials     = 10; ///< maximum number of line-search trials

    /// displacements of both faces, [u+, u-]
    using InterfaceDisplSized       = Eigen::Matrix< double, 2 * nDim, 1 >;
    using InterfaceSurfaceGradSized = Eigen::Matrix< double, 2 * nTensor, 1 >;    ///< surface gradients, [A+, A-]
    using BubbleOperatorSized       = Eigen::Matrix< double, nTensor, nDim >;     ///< bubble gradient operator
    using VectorSized               = Eigen::Matrix< double, nDim, 1 >;           ///< vector
    using TensorSized               = Eigen::Matrix< double, nTensor, 1 >;        ///< second-order tensor
    using VectorRowSized            = Eigen::Matrix< double, 1, nDim >;           ///< vector as a row
    using TensorRowSized            = Eigen::Matrix< double, 1, nTensor >;        ///< second-order tensor as a row
    using RhsSized                  = Eigen::Matrix< double, sizeLoadVector, 1 >; ///< element vector
    using KeSized                   = Eigen::Matrix< double, sizeLoadVector, sizeLoadVector >; ///< element matrix

    using Material = Marmot::Materials::StabilizedPressureInterfaceMaterialHypoElastic;        ///< interface material

    /**
     * @brief Named state-variable manager for interface quadrature points.
     */
    class QPStateVarManager : public Marmot::Utilities::StateVarVectorManager {

      /// @cond INTERNAL (designated initializers are not parseable by the Sphinx C++ domain)
      /*
       * Persistent state layout of a quadrature point. The increment of the amplitude of the bubble in the last
       * increment is a quantity of the element, an output, which is stored at every quadrature point.
       */
      inline const static auto layout = makeLayout( {
        { .name = "generalizedForce", .length = nDim },
        { .name = "surfaceStressPlus", .length = nTensor },
        { .name = "surfaceStressMinus", .length = nTensor },
        { .name = "volumetricResidual", .length = 1 },
        { .name = "bubbleAmplitudeIncrement", .length = nDim },
        // The material state starts at a multiple of four entries.
        { .name = "state block alignment padding", .length = ( 4 - ( ( nDim + 2 * nTensor + 1 + nDim ) % 4 ) ) % 4 },
        { .name = "begin of material state", .length = 0 },
      } );
      /// @endcond

    public:
      Eigen::Map< Eigen::Matrix< double, nDim, 1 > >    generalizedForce;   ///< f
      Eigen::Map< Eigen::Matrix< double, nTensor, 1 > > surfaceStressPlus;  ///< S+
      Eigen::Map< Eigen::Matrix< double, nTensor, 1 > > surfaceStressMinus; ///< S-
      Eigen::Map< Eigen::Matrix< double, 1, 1 > >       volumetricResidual; ///< r_p
      /// increment of the amplitude beta of the bubble in the last increment, the same at every quadrature point
      Eigen::Map< Eigen::Matrix< double, nDim, 1 > > bubbleAmplitudeIncrement;
      Eigen::Map< Eigen::VectorXd >                  materialStateVars; ///< state variables of the material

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
          volumetricResidual( &find( "volumetricResidual" ) ),
          bubbleAmplitudeIncrement( &find( "bubbleAmplitudeIncrement" ) ),
          materialStateVars( &find( "begin of material state" ),
                             nStateVars - getNumberOfRequiredStateVarsQuadraturePointOnly() )
      {
      }
    };

    /**
     * @brief Data of the formulation at a quadrature point, besides the state variables.
     */
    struct QuadraturePointData : TwoFaceGeometryData< nDim > {
      /// map of the amplitude beta to the surface gradient beta (x) grad_s b of the bubble
      BubbleOperatorSized Bbubble = BubbleOperatorSized::Zero();
    };

    /**
     * @brief Sizes of the nodal fields: the displacement on every node and the pressure on the nodes of the face -.
     *
     * The pressure is a field of the midsurface, which has no nodes of its own. It is interpolated with the shape
     * functions of one face, which are those of the midsurface, so its values are carried by the nodes of one face,
     * the face - (the bottom face).
     *
     * @return the number of components and the number of nodes of each field
     */
    static std::map< std::string, std::pair< int, int > > fieldSizes()
    {
      return { { "displacement", { nDim, nNodes } }, { "interfacePressure", { 1, nInterfaceNodes } } };
    }

    /**
     * @brief Nodal fields: the displacement on every node, and the pressure on the nodes of the face -.
     *
     * @return the names of the fields of every node
     */
    static std::vector< std::vector< std::string > > nodeFields() { return makeNodeFieldLayout( fieldSizes() ); }

    /**
     * @brief Place of the degrees of freedom of the element in the degrees of freedom of the nodes.
     *
     * The vectors of the element hold the displacements of all nodes first and then the pressures, while a node of
     * the face - holds [u(3), p(1)] and a node of the face + u(3).
     *
     * @return the position of every degree of freedom of the element
     */
    static std::vector< int > dofIndicesPermutationPattern()
    {
      return makeBlockedLayoutPermutationPattern( nodeFields(), fieldSizes() );
    }

    /**
     * @brief Complete the geometry of a quadrature point with the connector between the two faces and the operator
     * of the bubble.
     *
     * The surface gradient of the bubble follows from its derivative with respect to the parent coordinates with
     * the metric of the midsurface, @f$\nabla_s b = J G^{-1} \partial b / \partial \xi@f$.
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
      initializeTwoFaceQuadraturePoint( element, qp, "StabilizedPressureInterfaceFiniteElement" );

      using namespace Marmot::Math::Tensors::FastorIndices;
      using Marmot::Math::Tensors::mapEigenToFastor;
      using Marmot::Math::Tensors::FastorTensors::Spatial3D::I;

      const Eigen::Matrix< double, nDim, 1 > gradBubble = qp.J * qp.G.inverse() * Spatial2D::Quad4::dBubbleDXi( qp.xi );

      // Bbubble_(ij,k) = delta_ik (grad_s b)_j, the map of beta to beta (x) grad_s b
      const Marmot::Math::Tensors::FastorTensors::Tensor93d Bbubble = Fastor::reshape< nTensor, nDim >(
        Marmot::Math::Tensors::FastorTensors::Tensor333d(
          Fastor::einsum< ik, j, to_ijk >( I, Marmot::Math::Tensors::FastorTensors::Tensor3d( gradBubble.data() ) ) ) );
      qp.formulationData.Bbubble = mapEigenToFastor( Bbubble );
    }

    /// copies of the material state variables of all quadrature points
    using MaterialStates = std::vector< std::vector< double > >;

    /**
     * @brief Everything one evaluation of the element at an amplitude of the bubble produces.
     *
     * The residual and the tangent are those of the displacements and the pressure at fixed amplitude; the blocks
     * with the index b are those of the amplitude, which is condensed by condenseBubble().
     */
    struct ElementEvaluationAtBubble {
      RhsSized                             Pe;                 ///< residual of the displacements and the pressure
      KeSized                              Ke;                 ///< their tangent at fixed amplitude
      VectorSized                          Rb;                 ///< residual of the amplitude
      Eigen::Matrix< double, nDim, nDim >  Kbb;                ///< d(Rb)/d(beta)
      Eigen::Matrix< double, nDim, nDofU > Kbu;                ///< d(Rb)/d(u)
      Eigen::Matrix< double, nDofU, nDim > Kub;                ///< d(Ru)/d(beta)
      Eigen::Matrix< double, nDim, nDofP > Kbp;                ///< d(Rb)/d(p)
      Eigen::Matrix< double, nDofP, nDim > Kpb;                ///< d(Rp)/d(beta)
      std::vector< VectorSized >           force;              ///< f at every quadrature point
      std::vector< TensorSized >           surfacePlus;        ///< S+ at every quadrature point
      std::vector< TensorSized >           surfaceMinus;       ///< S- at every quadrature point
      std::vector< double >                volumetricResidual; ///< r_p at every quadrature point
      MaterialStates                       materialStates;     ///< material state left by this evaluation
    };

    /**
     * @brief Evaluate the element: the inner iteration on the bubble, its condensation, the residual and the
     * tangent.
     *
     * The residual is the internal force, so that the tangent is its derivative. The residual of the bubble is
     * @f$R_\beta = \sum_q B_\beta^T (S^+ + S^-) J_0 W@f$. It is solved to zero by solveBubbleAmplitude(), and then
     * the amplitude is condensed by condenseBubble().
     *
     * @tparam Element type of the element
     * @tparam QType type of the nodal values
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in,out] element the element, whose quadrature points hold the state
     * @param[in] QTotal total nodal values of the element, displacements first and then the pressure
     * @param[in] dQ increment of the nodal values of the element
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
      // The material commits its state in every evaluation, so every evaluation starts from the state at the
      // beginning of the increment.
      const MaterialStates stateAtStart = saveMaterialStates( element );

      VectorSized beta = VectorSized::Zero();
      const ElementEvaluationAtBubble
        evaluation = solveBubbleAmplitude( element, QTotal, dQ, stateAtStart, beta, time, dT );

      commitQuadraturePoints( element, evaluation, beta );
      condenseBubble( evaluation, Pe, Ke );
    }

    /**
     * @brief Copy the material state variables of all quadrature points.
     *
     * @tparam Element type of the element
     * @param[in] element the element
     * @return the copies
     */
    template < class Element >
    static MaterialStates saveMaterialStates( const Element& element )
    {
      MaterialStates states;
      for ( const auto& qp : element.qps ) {
        const auto& state = qp.managedStateVars->materialStateVars;
        states.emplace_back( state.data(), state.data() + state.size() );
      }
      return states;
    }

    /**
     * @brief Write copies of the material state variables back to the quadrature points.
     *
     * @tparam Element type of the element
     * @param[in,out] element the element
     * @param[in] states the copies, one per quadrature point
     */
    template < class Element >
    static void restoreMaterialStates( Element& element, const MaterialStates& states )
    {
      for ( size_t iq = 0; iq < element.qps.size(); ++iq )
        std::copy( states[iq].begin(), states[iq].end(), element.qps[iq].managedStateVars->materialStateVars.data() );
    }

    /**
     * @brief Evaluate the material at all quadrature points at an amplitude of the bubble, from the state at the
     * beginning of the increment, and assemble the residuals and the tangents of the displacements, the pressure and
     * the amplitude.
     *
     * The bubble perturbs the mean in-plane displacement: @f$A_{ij} \mathrel{+}= \beta_i (\nabla_s b)_j@f$, equally
     * on both faces.
     *
     * @tparam Element type of the element
     * @tparam QType type of the nodal values
     * @param[in,out] element the element, whose material state is overwritten by this evaluation
     * @param[in] QTotal total nodal values of the element, of which the pressure is used
     * @param[in] dQ increment of the nodal values of the element
     * @param[in] beta increment of the amplitude of the bubble
     * @param[in] stateAtStart material state at the beginning of the increment
     * @param[in] time time at the beginning of the increment
     * @param[in] dT time increment
     * @return the evaluation
     *
     * @throws Marmot::Utilities::StressUpdateFailed if the material fails at a quadrature point
     */
    template < class Element, class QType >
    static ElementEvaluationAtBubble evaluateAtBubbleAmplitude( Element&              element,
                                                                const QType&          QTotal,
                                                                const QType&          dQ,
                                                                const VectorSized&    beta,
                                                                const MaterialStates& stateAtStart,
                                                                double                time,
                                                                double                dT )
    {
      auto&        qps       = element.qps;
      const size_t nQp       = qps.size();
      const auto   P         = QTotal.template segment< nDofP >( offP );
      const auto   dP        = dQ.template segment< nDofP >( offP );
      const double thickness = element.material->getInterfaceThickness();

      ElementEvaluationAtBubble pass;
      pass.Pe.setZero();
      pass.Ke.setZero();
      pass.Rb.setZero();
      pass.Kbb.setZero();
      pass.Kbu.setZero();
      pass.Kub.setZero();
      pass.Kbp.setZero();
      pass.Kpb.setZero();
      pass.force.resize( nQp );
      pass.surfacePlus.resize( nQp );
      pass.surfaceMinus.resize( nQp );
      pass.volumetricResidual.resize( nQp );

      for ( size_t iq = 0; iq < nQp; ++iq ) {
        auto&       qp      = qps[iq];
        auto&       data    = qp.formulationData;
        const auto& Njump   = qp.NmatJump;
        const auto& Np      = qp.N;
        const auto& Bbubble = data.Bbubble;

        std::copy( stateAtStart[iq].begin(), stateAtStart[iq].end(), qp.managedStateVars->materialStateVars.data() );

        const InterfaceDisplSized dUSides  = qp.interpolateToSides( dQ );
        InterfaceSurfaceGradSized dSurface = qp.surfaceGradientsAtSides( dQ );
        dSurface.template segment< nTensor >( 0 ) += Bbubble * beta;
        dSurface.template segment< nTensor >( nTensor ) += Bbubble * beta;

        element.material->setCharacteristicElementLength( qp.characteristicLength );

        typename Material::State             state{ Material::Tensor3d( 0.0 ),
                                        Material::Tensor33d( 0.0 ),
                                        Material::Tensor33d( 0.0 ),
                                        0.0,
                                        qp.managedStateVars->materialStateVars.data() };
        typename Material::Tangents          tangents{};
        const typename Material::Deformation deformation{ { Material::Tensor6d( dUSides.data() ),
                                                            Material::Tensor18d( dSurface.data() ),
                                                            Material::Tensor3d( qp.normal.data() ),
                                                            Material::Tensor3d( data.connector.data() ) },
                                                          ( Np * P )( 0, 0 ),
                                                          ( Np * dP )( 0, 0 ) };

        element.material->computeStress( state, tangents, deformation, typename Material::TimeIncrement{ time, dT } );

        const TwoFaceResponse< nDim >               response( state, tangents );
        const FaceGradientOperators< nDim, nNodes > B( qp );
        const VectorSized&                          f  = response.generalizedForce;
        const TensorSized&                          Sp = response.surfaceStressPlus;
        const TensorSized&                          Sm = response.surfaceStressMinus;
        const double                                rp = state.volumetricResidual;

        // the blocks of the pressure, purely geometric
        const Eigen::Map< const VectorSized >    Qwp( tangents.Q_wp.data() );
        const Eigen::Map< const TensorSized >    QApp( tangents.Q_App.data() );
        const Eigen::Map< const TensorSized >    QAmp( tangents.Q_Amp.data() );
        const Eigen::Map< const VectorRowSized > Qpw( tangents.Q_pw.data() );
        const Eigen::Map< const TensorRowSized > QpAp( tangents.Q_pAp.data() );
        const Eigen::Map< const TensorRowSized > QpAm( tangents.Q_pAm.data() );
        const double                             Qpp = tangents.Q_pp;

        pass.force[iq]              = f;
        pass.surfacePlus[iq]        = Sp;
        pass.surfaceMinus[iq]       = Sm;
        pass.volumetricResidual[iq] = rp;

        const Eigen::Matrix< double, nDofU, 1 > Ru = Njump.transpose() * f + B.BPlus.transpose() * Sp +
                                                     B.BMinus.transpose() * Sm;
        const Eigen::Matrix< double, nDofP, 1 > Rp = thickness * ( Np.transpose() * rp );

        pass.Pe.template segment< nDofU >( offU ) += Ru * qp.J0xW;
        pass.Pe.template segment< nDofP >( offP ) += Rp * qp.J0xW;
        pass.Rb += ( Bbubble.transpose() * ( Sp + Sm ) ) * qp.J0xW;

        const Eigen::Matrix< double, nDofU, nDofU > Kuu = response.template stiffness< nNodes >( Njump, B );
        const Eigen::Matrix< double, nDofU, nDofP > Kup = ( Njump.transpose() * Qwp + B.BPlus.transpose() * QApp +
                                                            B.BMinus.transpose() * QAmp ) *
                                                          Np;
        const Eigen::Matrix< double, nDofP, nDofU > Kpu = thickness *
                                                          ( Np.transpose() *
                                                            ( Qpw * Njump + QpAp * B.BPlus + QpAm * B.BMinus ) );
        // evaluated before the scaling, so that Eigen does not fold the thickness into the product
        const Eigen::Matrix< double, nDofP, nDofP > NpQppNp = Np.transpose() * Qpp * Np;
        const Eigen::Matrix< double, nDofP, nDofP > Kpp     = thickness * NpQppNp;

        pass.Ke.template block< nDofU, nDofU >( offU, offU ) += Kuu * qp.J0xW;
        pass.Ke.template block< nDofU, nDofP >( offU, offP ) += Kup * qp.J0xW;
        pass.Ke.template block< nDofP, nDofU >( offP, offU ) += Kpu * qp.J0xW;
        pass.Ke.template block< nDofP, nDofP >( offP, offP ) += Kpp * qp.J0xW;

        // the coupling of the bubble with the displacements and the pressure
        const Eigen::Matrix< double, nTensor, nDim > dSpdb = ( response.Q_ApAp + response.Q_ApAm ) * Bbubble;
        const Eigen::Matrix< double, nTensor, nDim > dSmdb = ( response.Q_AmAp + response.Q_AmAm ) * Bbubble;
        const Eigen::Matrix< double, nDim, nDim >    dfdb  = ( response.Q_wAp + response.Q_wAm ) * Bbubble;

        pass.Kbb += ( Bbubble.transpose() * ( dSpdb + dSmdb ) ) * qp.J0xW;
        pass.Kbu += ( Bbubble.transpose() *
                      ( ( response.Q_Apw + response.Q_Amw ) * Njump + ( response.Q_ApAp + response.Q_AmAp ) * B.BPlus +
                        ( response.Q_ApAm + response.Q_AmAm ) * B.BMinus ) ) *
                    qp.J0xW;
        pass.Kub += ( Njump.transpose() * dfdb + B.BPlus.transpose() * dSpdb + B.BMinus.transpose() * dSmdb ) * qp.J0xW;
        pass.Kbp += ( Bbubble.transpose() * ( QApp + QAmp ) * Np ) * qp.J0xW;
        pass.Kpb += ( thickness * ( Np.transpose() * ( QpAp + QpAm ) * Bbubble ) ) * qp.J0xW;
      }

      pass.materialStates = saveMaterialStates( element );
      return pass;
    }

    /**
     * @brief Inner Newton iteration on the amplitude of the bubble, @f$R_\beta(\beta) = 0@f$.
     *
     * The amplitude enters the strain and therefore the return map, so that @f$R_\beta@f$ is nonlinear in it. The
     * backtracking line search is required for robustness: a full step can increase the residual at the onset of
     * yield, drive the strain to a state in which the local solve of the material cannot converge, and the failure
     * propagates as a cutback of the increment. A trial whose stress update fails is treated like a trial that does
     * not improve. Without an improving trial the iteration stops at the last accepted amplitude; the global
     * iteration continues from there.
     *
     * @tparam Element type of the element
     * @tparam QType type of the nodal values
     * @param[in,out] element the element, whose material state is overwritten by the evaluations
     * @param[in] QTotal total nodal values of the element
     * @param[in] dQ increment of the nodal values of the element
     * @param[in] stateAtStart material state at the beginning of the increment
     * @param[in,out] beta starting amplitude on entry, the accepted amplitude on exit
     * @param[in] time time at the beginning of the increment
     * @param[in] dT time increment
     * @return the evaluation at the accepted amplitude
     */
    template < class Element, class QType >
    static ElementEvaluationAtBubble solveBubbleAmplitude( Element&              element,
                                                           const QType&          QTotal,
                                                           const QType&          dQ,
                                                           const MaterialStates& stateAtStart,
                                                           VectorSized&          beta,
                                                           double                time,
                                                           double                dT )
    {
      ElementEvaluationAtBubble
        evaluation = evaluateAtBubbleAmplitude( element, QTotal, dQ, beta, stateAtStart, time, dT );

      for ( int iteration = 0; iteration < maxBubbleIterations; ++iteration ) {
        const double residualNorm = evaluation.Rb.norm();
        const double tolerance    = 1.0e-10 * std::max( 1.0, evaluation.Pe.norm() );
        if ( residualNorm <= tolerance ) {
          // One more Newton step reaches round-off, so that the amplitude does not vary within the tolerance with
          // the path of the iteration, which the global Newton method would see as noise.
          if ( residualNorm > 0.0 ) {
            const VectorSized polishedBeta = beta - evaluation.Kbb.fullPivLu().solve( evaluation.Rb );
            try {
              ElementEvaluationAtBubble
                polished = evaluateAtBubbleAmplitude( element, QTotal, dQ, polishedBeta, stateAtStart, time, dT );
              if ( polished.Rb.norm() < residualNorm ) {
                beta       = polishedBeta;
                evaluation = std::move( polished );
              }
            }
            catch ( const Marmot::Utilities::StressUpdateFailed& ) {
            }
          }
          break;
        }

        const VectorSized dBeta = -evaluation.Kbb.fullPivLu().solve( evaluation.Rb );

        auto step = Marmot::Math::backtrackingLineSearch(
          [&]( double stepLength ) -> std::optional< ElementEvaluationAtBubble > {
            try {
              return evaluateAtBubbleAmplitude( element,
                                                QTotal,
                                                dQ,
                                                VectorSized( beta + stepLength * dBeta ),
                                                stateAtStart,
                                                time,
                                                dT );
            }
            catch ( const Marmot::Utilities::StressUpdateFailed& ) {
              return std::nullopt;
            }
          },
          []( const ElementEvaluationAtBubble& trial ) { return trial.Rb.norm(); },
          residualNorm,
          tolerance,
          maxBubbleTrials );

        if ( !step.accepted ) {
          break;
        }
        beta += step.stepLength * dBeta;
        evaluation = std::move( step.evaluation );
      }
      return evaluation;
    }

    /**
     * @brief Write the state of the accepted evaluation to the quadrature points.
     *
     * The material state is the one the accepted evaluation left, which undoes a rejected trial that ran afterwards.
     *
     * @tparam Element type of the element
     * @param[in,out] element the element
     * @param[in] evaluation the accepted evaluation
     * @param[in] beta the accepted increment of the amplitude of the bubble
     */
    template < class Element >
    static void commitQuadraturePoints( Element&                         element,
                                        const ElementEvaluationAtBubble& evaluation,
                                        const VectorSized&               beta )
    {
      restoreMaterialStates( element, evaluation.materialStates );
      for ( size_t iq = 0; iq < element.qps.size(); ++iq ) {
        auto& managed                    = *element.qps[iq].managedStateVars;
        managed.generalizedForce         = evaluation.force[iq];
        managed.surfaceStressPlus        = evaluation.surfacePlus[iq];
        managed.surfaceStressMinus       = evaluation.surfaceMinus[iq];
        managed.volumetricResidual( 0 )  = evaluation.volumetricResidual[iq];
        managed.bubbleAmplitudeIncrement = beta;
      }
    }

    /**
     * @brief Condense the amplitude of the bubble and add the residual and the tangent of the displacements and the
     * pressure.
     *
     * @f$K \leftarrow K_{xx} - K_{x\beta} K_{\beta\beta}^{-1} K_{\beta x}@f$, and the residual keeps the term of the
     * remainder of @f$R_\beta@f$, so that it stays consistent with the tangent if the iteration stopped early.
     *
     * @tparam PeType type of the element residual
     * @tparam KeType type of the element tangent
     * @param[in] evaluation the accepted evaluation
     * @param[in,out] Pe element residual, to which the contribution is added
     * @param[in,out] Ke element tangent, to which the contribution is added
     */
    template < class PeType, class KeType >
    static void condenseBubble( const ElementEvaluationAtBubble& evaluation, PeType& Pe, KeType& Ke )
    {
      // one factorisation for the three right-hand sides
      const auto                                 KbbFactorisation = evaluation.Kbb.fullPivLu();
      const VectorSized                          KbbInvRb         = KbbFactorisation.solve( evaluation.Rb );
      const Eigen::Matrix< double, nDim, nDofU > KbbInvKbu        = KbbFactorisation.solve( evaluation.Kbu );
      const Eigen::Matrix< double, nDim, nDofP > KbbInvKbp        = KbbFactorisation.solve( evaluation.Kbp );

      Pe.template segment< nDofU >( offU ) += evaluation.Pe.template segment< nDofU >( offU ) -
                                              evaluation.Kub * KbbInvRb;
      Pe.template segment< nDofP >( offP ) += evaluation.Pe.template segment< nDofP >( offP ) -
                                              evaluation.Kpb * KbbInvRb;
      Ke += evaluation.Ke;
      Ke.template block< nDofU, nDofU >( offU, offU ) -= evaluation.Kub * KbbInvKbu;
      Ke.template block< nDofU, nDofP >( offU, offP ) -= evaluation.Kub * KbbInvKbp;
      Ke.template block< nDofP, nDofU >( offP, offU ) -= evaluation.Kpb * KbbInvKbu;
      Ke.template block< nDofP, nDofP >( offP, offP ) -= evaluation.Kpb * KbbInvKbp;
    }
  };

  /**
   * @brief Equilibrated two-face interface element with a mixed nodal pressure, stabilized by a bubble.
   *
   * @tparam nDim Spatial embedding dimension, 3.
   * @tparam nNodes Number of element nodes, 8.
   */
  template < int nDim, int nNodes >
  using StabilizedPressureInterfaceFiniteElement = InterfaceFiniteElementBase<
    nDim,
    nNodes,
    StabilizedPressureFormulation< nDim, nNodes > >;

} // namespace Marmot::Discretizations::Elements
