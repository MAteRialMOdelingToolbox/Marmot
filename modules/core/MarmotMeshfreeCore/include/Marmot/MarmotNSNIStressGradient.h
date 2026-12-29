/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck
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
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotUtils.h"
#include <array>
#include <concepts>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
/* Fastor/Fastor.h ends with `#pragma warning( default : ... )`; scope it so it neither overrides the build's warning
 * flags nor leaks into consumers. */
#ifdef _MSC_VER
#  pragma warning( push )
#endif
#include <Fastor/Fastor.h>
#ifdef _MSC_VER
#  pragma warning( pop )
#endif

/**
 * @file MarmotNSNIStressGradient.h
 * @brief The stress gradient of the naturally stabilized nodal integration (NSNI): what all methods share. The methods
 * are in MarmotNSNIStoredStressGradient.h and MarmotNSNIViscousStressGradient.h.
 *
 * @details NSNI adds to the force of a node the second-order term of a Taylor expansion about the particle center,
 * which needs the gradient of the Kirchhoff stress in the particle (ParticleSQCNIxNSNI),
 * @f[
 *   g_{ijK} = \frac{\partial \tau_{ij}}{\partial Y_K} .
 * @f]
 * The methods differ in this gradient only. There is one class per method:
 *  - SummedStressGradient (NSNI, and GE-NSNI with the nonlocal fields) adds up its increments.
 *  - DegradedStressGradient (DH-NSNI) adds up those of the effective stress, and applies the damage to the sum.
 *  - ViscousStressGradient (V-NSNI) stores nothing and takes the rate of the deformation.
 *
 * A further method is a further class with the same members (the concept StressGradientMethod). Its
 * evaluateIncrement() takes the increment of the particle (IncrementOfParticle) and returns the stress gradient at its
 * end, with its derivatives (StressGradientOfIncrement). A method keeps what it needs in a later increment in its state
 * variables only: the particle puts them back after a zero increment that describes its stiffness, and a host saves
 * them and restarts from them.
 */
namespace Marmot::Discretizations::Meshfree::NSNI {

  /**
   * @brief What a stress gradient may take from the undeformed particle.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct UndeformedParticle {
    /// The tangent of the undeformed material, @f$ \partial \tau_{ij} / \partial \Delta F_{kL} @f$.
    Fastor::Tensor< double, nDim, nDim, nDim, nDim > dTau_dDeltaF;
    /// The second moments @f$ \boldsymbol{M}_0 @f$ of the undeformed domain about its centroid.
    Fastor::Tensor< double, nDim, nDim > secondMoments;
    double                               density; ///< the density @f$ \rho_0 @f$
    double                               volume;  ///< the volume @f$ V_0 @f$ of the domain
  };

  /**
   * @brief @p n tensors of zeros.
   * @tparam Tensor A Fastor tensor.
   * @tparam n Their number.
   * @return The tensors.
   */
  template < typename Tensor, int n >
  std::array< Tensor, n > zeroTensors()
  {
    std::array< Tensor, n > zeros;
    zeros.fill( Tensor( 0.0 ) );
    return zeros;
  }

  /**
   * @brief What a stress gradient may take from an increment of the particle, from the last accepted configuration @f$
   * \boldsymbol{Y} @f$ to the current one @f$ \boldsymbol{x} @f$.
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields @f$ \bar{N}_K @f$ the stress depends on.
   */
  template < int nDim, int nNonlocal = 0 >
  struct IncrementOfParticle {
    using Tensor1 = Fastor::Tensor< double, nDim >;                   ///< first-order tensor
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

    // --- the material in the current state

    const Tensor2& tau;          ///< the Kirchhoff stress @f$ \tau_{ij} @f$
    const Tensor4& dTau_dDeltaF; ///< its tangent @f$ \partial \tau_{ij} / \partial \Delta F_{mM} @f$

    // --- the increment of the particle

    /// The deformation gradient of the increment, @f$ \Delta\boldsymbol{F} = \partial \boldsymbol{x} / \partial
    /// \boldsymbol{Y} @f$.
    const Tensor2& dx_dY;
    /// Its inverse, @f$ \partial \boldsymbol{Y} / \partial \boldsymbol{x} @f$.
    const Tensor2& dY_dx;
    /// The second gradient of the displacement increment, @f$ H_{mMK} = \partial^2 \Delta u_m / \partial Y_M\,
    /// \partial Y_K @f$.
    const Tensor3& H;
    /// The stress gradient of the last accepted state, @f$ \boldsymbol{g}_n @f$.
    const Tensor3& g_n;
    double         dT; ///< the time increment @f$ \Delta t @f$

    // --- the nonlocal fields and the damage

    /// The derivatives of the stress with respect to the nonlocal fields, @f$ \partial \tau_{ij} / \partial \bar{N}_K
    /// @f$.
    std::array< Tensor2, nNonlocal > dTau_dN = zeroTensors< Tensor2, nNonlocal >();
    /// The gradients of the increments of the nonlocal fields, @f$ \partial \Delta\bar{N}_K / \partial Y_L @f$.
    std::array< Tensor1, nNonlocal > dDeltaN_dY = zeroTensors< Tensor1, nNonlocal >();
    /// The gradients of the nonlocal fields in the current state, @f$ \partial \bar{N}_K / \partial Y_L @f$.
    std::array< Tensor1, nNonlocal > dN_dY = zeroTensors< Tensor1, nNonlocal >();
    /// The damage @f$ \omega @f$ of the material in the current state; 0 for a method that does not need it (its member
    /// `needsDamage`).
    double damage = 0.0;
  };

  /**
   * @brief The stress gradient @f$ \boldsymbol{g} @f$ at the end of an increment, and its derivatives for the tangent
   * of the stabilization.
   * @details A method sets #g and #modulus, and what else its equation contains: a derivative that is not set is zero.
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields @f$ \bar{N}_K @f$ the stress depends on.
   */
  template < int nDim, int nNonlocal = 0 >
  struct StressGradientOfIncrement {
    using Tensor1 = Fastor::Tensor< double, nDim >;                   ///< first-order tensor
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

    /// @f$ g_{ijK} @f$, for the forces.
    Tensor3 g = Tensor3( 0.0 );
    /// The same with the tangents of the current state, which the particle stores if the increment is accepted. Only
    /// set if the forces take other tangents (HeldTangents); otherwise, #g is stored.
    std::optional< Tensor3 > g_withCurrentTangents;
    /// @f$ \mathbb{C}_{ijmM} @f$, the modulus: @f$ \partial g_{ijK} / \partial H_{mML} = \mathbb{C}_{ijmM}\,
    /// \delta_{KL}
    /// @f$.
    Tensor4 modulus = Tensor4( 0.0 );
    /// @f$ S^K_{ij} @f$, for each nonlocal field: @f$ \partial g_{ijL} / \partial (\partial \Delta\bar{N}_K / \partial
    /// Y_M) = S^K_{ij}\, \delta_{LM} @f$.
    std::array< Tensor2, nNonlocal > dg_dNonlocalGradient = zeroTensors< Tensor2, nNonlocal >();
    /// @f$ \partial g_{ijL} / \partial \Delta\bar{N}_K @f$, for each nonlocal field.
    std::array< Tensor3, nNonlocal > dg_dNonlocalField = zeroTensors< Tensor3, nNonlocal >();
    /// @f$ \boldsymbol{q} = \nabla\omega / (1 - \omega) @f$, the gradient of the damage relative to the integrity, of a
    /// method whose stress gradient contains @f$ -\boldsymbol{\tau} \otimes \boldsymbol{q} @f$: @f$ \partial g_{ijL} /
    /// \partial \Delta F_{mM} = -\partial \tau_{ij} / \partial \Delta F_{mM}\, q_L @f$.
    Tensor1 relativeDamageGradient = Tensor1( 0.0 );
  };

  /**
   * @brief What a method provides, i.e. the class of a stress gradient.
   * @tparam Method The class.
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields.
   */
  template < typename Method, int nDim, int nNonlocal >
  concept StressGradientMethod = requires( Method                                        method,
                                           const Method                                  constMethod,
                                           double*                                       state,
                                           const std::string&                            name,
                                           double                                        value,
                                           const UndeformedParticle< nDim >&             undeformed,
                                           const IncrementOfParticle< nDim, nNonlocal >& increment ) {
    // whether the stabilization is a damping, and whether the method needs the damage of the material
    {
      Method::isDamping
    } -> std::convertible_to< bool >;
    {
      Method::needsDamage
    } -> std::convertible_to< bool >;
    // the state variables: their number, their names, and their values for the undeformed particle
    {
      Method::nStateVars
    } -> std::convertible_to< int >;
    {
      Method::getStateView( state, name )
    } -> std::same_as< std::optional< Marmot::Utilities::StateView > >;
    method.initialize( state, undeformed );
    // the properties
    {
      Method::getPropertyNames()
    } -> std::same_as< std::vector< std::string > >;
    method.setProperty( name, value );
    constMethod.checkPropertiesOfImplicitScheme();
    constMethod.checkPropertiesOfExplicitScheme();
    // the tangents that are held in an implicit increment (Particle::holdsTangents())
    {
      constMethod.holdsTangents()
    } -> std::same_as< bool >;
    method.holdTangentsOfAcceptedState();
    method.holdTangentsOfCurrentState( state );
    method.releaseTangents();
    // the stress gradient itself
    {
      constMethod.evaluateIncrement( state, increment )
    } -> std::same_as< StressGradientOfIncrement< nDim, nNonlocal > >;
  };

  /// Name of the state of the stress gradient, @f$ \partial \tau_{ij} / \partial x_k @f$.
  inline const std::string stressGradientName = "NSNI stress gradient";

  /// Name of the state of the work of the stabilization.
  inline const std::string workName = "NSNI work";

  /// Name of the state of the material tangents of the last accepted state; their layout is up to the method.
  inline const std::string tangentsName = "NSNI tangent";

  /// Name of the property that chooses the state of the material tangents.
  inline const std::string currentTangentName = "NSNI current tangent";

  /**
   * @brief The value of the property #currentTangentName.
   * @param[in] value 1 for the tangents of the current state, 0 for those of the last accepted state.
   * @return Whether it is the current state.
   * @throws std::invalid_argument for another value.
   */
  inline bool choosesCurrentTangent( double value )
  {
    if ( value != 0.0 && value != 1.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": the property \"" << currentTangentName
                                   << "\" must be 0 or 1, but is " << value );
    return value == 1.0;
  }

  /**
   * @brief The base class of a method that holds no tangents while Newton's method iterates
   * (Particle::holdsTangents()).
   */
  class NoHeldTangents {
  public:
    /// @brief Whether tangents are held in the passes of an implicit increment. @return No.
    bool holdsTangents() const { return false; }

    /// @brief Nothing to hold.
    void holdTangentsOfAcceptedState() {}

    /// @brief Nothing to hold.
    void holdTangentsOfCurrentState( const double* ) {}

    /// @brief Nothing to release.
    void releaseTangents() {}
  };

} // namespace Marmot::Discretizations::Meshfree::NSNI
