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
#include "Marmot/MarmotNSNIStressGradient.h"
#include "Marmot/MarmotUtils.h"
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * @file MarmotNSNIStoredStressGradient.h
 * @brief The methods of the naturally stabilized nodal integration that store the stress gradient from increment to
 * increment: NSNI, GE-NSNI and DH-NSNI. See MarmotNSNIStressGradient.h for what all methods share.
 */
namespace Marmot::Discretizations::Meshfree::NSNI {

  /**
   * @brief The rotation of the polar decomposition, @f$ \boldsymbol{F} = \boldsymbol{R}\,\boldsymbol{U} @f$.
   * @tparam nDim Spatial dimension.
   * @param[in] F The gradient of a motion, with a positive determinant.
   * @return @f$ \boldsymbol{R} @f$.
   */
  template < int nDim >
  Fastor::Tensor< double, nDim, nDim > rotationOf( const Fastor::Tensor< double, nDim, nDim >& F )
  {
    using Matrix = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;
    const Eigen::JacobiSVD< Matrix, Eigen::ComputeFullU | Eigen::ComputeFullV > svd( Matrix( F.data() ) );
    const Matrix R = svd.matrixU() * svd.matrixV().transpose();
    return Fastor::Tensor< double, nDim, nDim >( R.data() );
  }

  /**
   * @brief A stored stress gradient, rotated with the increment, @f$ \Delta R_{ik}\, g_{klK}\, \Delta R_{jl} @f$.
   * @tparam nDim Spatial dimension.
   * @param[in] g The stress gradient.
   * @param[in] dx_dY The deformation gradient of the increment; its rotation (rotationOf()) is @f$ \Delta\boldsymbol{R}
   * @f$.
   * @return The rotated one.
   */
  template < int nDim >
  Fastor::Tensor< double, nDim, nDim, nDim > rotatedStressGradient( const Fastor::Tensor< double, nDim, nDim, nDim >& g,
                                                                    const Fastor::Tensor< double, nDim, nDim >& dx_dY )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    const Fastor::Tensor< double, nDim, nDim >       R     = rotationOf< nDim >( dx_dY );
    const Fastor::Tensor< double, nDim, nDim, nDim > R_x_g = Fastor::einsum< ik, klK >( R, g );
    return Fastor::einsum< jl, ilK, to_ijK >( R, R_x_g );
  }

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::HeldTangents
   * @brief The base class of a method that stores the stress gradient: which tangents of the material the forces of an
   * increment take.
   *
   * @details A material that yields or softens changes its tangents abruptly between loading and unloading. The stress
   * is continuous there, but the stress gradient, and with it the force of the stabilization, jumps with the tangents.
   * Newton's method can then alternate between two states. Two properties prevent this in the implicit scheme.
   *
   * "NSNI current tangent" is set by the user:
   *  - 1 (default): the tangents of the current state.
   *  - 0: those of the last accepted state, for the whole increment. For the implicit scheme only: the explicit one
   *    evaluates the forces after the increment was accepted, with the stress gradient that is stored. The tangents are
   *    taken as they are, without the rotation and the deformation since then, so the increments have to be small.
   *
   * "NSNI held tangent" is set by a solver that works in passes, while an increment is solved. The tangents are then
   * *held*, whatever the current state is. The solver renews them from time to time until they are those of the state
   * it has found, and sets the property back to 0 at the end:
   *  - 0 (default): none are held;
   *  - 1: hold those of the last accepted state;
   *  - 2: hold those of the state evaluated last, which are read from the state variables when the property is set.
   *
   * What is stored for the next increment always follows from the tangents of the current state.
   * @tparam Tangents The tangents a method takes: a struct with a static member `read( const double* )`.
   * @tparam positionInState The position of the tangents of the last accepted state in the state variables of the
   * method.
   */
  template < typename Tangents, int positionInState = 0 >
  class HeldTangents {
  public:
    /// @brief Names of the properties. @return "NSNI current tangent" and "NSNI held tangent".
    static std::vector< std::string > getPropertyNames() { return { currentTangentName, heldTangentName }; }

    /**
     * @brief Set a property.
     * @param[in] name Its name.
     * @param[in] value Its value, see the class.
     * @param[in] state The state variables of the method, after the last evaluation; a null pointer if they have not
     * been assigned yet.
     * @throws std::invalid_argument for a value that is not listed there.
     * @throws std::logic_error if the tangents of the state evaluated last are to be held, but there is no such state.
     */
    void setProperty( const std::string& name, double value, const double* state )
    {
      if ( name == currentTangentName ) {
        _takesCurrentState = choosesCurrentTangent( value );
        return;
      }
      if ( value != 0.0 && value != 1.0 && value != 2.0 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": the property \"" << heldTangentName
                                     << "\" must be 0, 1 or 2, but is " << value );
      if ( value == 2.0 && !state )
        throw std::logic_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": the property \"" << heldTangentName
                                << "\" = 2 needs a state that was evaluated, but no state variables are assigned" );
      _holdsAcceptedState = value == 1.0;
      _held               = value == 2.0 ? std::optional< Tangents >( readTangents( state ) ) : std::nullopt;
    }

    /// @brief Check the properties before an evaluation in the implicit scheme: it takes both tangents.
    void checkPropertiesOfImplicitScheme() const {}

    /**
     * @brief Check the properties before an evaluation in the explicit scheme.
     * @throws std::logic_error for the tangents of the last accepted state.
     */
    void checkPropertiesOfExplicitScheme() const
    {
      if ( !_takesCurrentState )
        throw std::logic_error(
          Marmot::Utilities::MakeString()
          << "the property \"" << currentTangentName
          << "\" = 0 of a particle that stores its stress gradient is made for the implicit scheme. "
             "The explicit scheme takes the tangents of the current state: set it to 1" );
    }

  protected:
    /// @brief The tangents in the state variables of the method. @param[in] state The first one. @return The tangents.
    static Tangents readTangents( const double* state ) { return Tangents::read( state + positionInState ); }

    /// @brief Whether the forces take the tangents of the current state. @return False if others are held or chosen.
    bool forcesTakeCurrentTangents() const { return _takesCurrentState && !_holdsAcceptedState && !_held; }

    /**
     * @brief The tangents for the forces.
     * @param[in] accepted Those of the last accepted state.
     * @param[in] current Those of the current state.
     * @return One of the two, or the held ones.
     */
    const Tangents& tangentsForForces( const Tangents& accepted, const Tangents& current ) const
    {
      if ( forcesTakeCurrentTangents() )
        return current;
      return _held && _takesCurrentState ? *_held : accepted;
    }

  private:
    bool                      _takesCurrentState  = true;  ///< the property "NSNI current tangent"
    bool                      _holdsAcceptedState = false; ///< whether those of the last accepted state are held
    std::optional< Tangents > _held;                       ///< the held tangents of a state that was evaluated
  };

  /**
   * @brief The tangents of the stress that SummedStressGradient takes.
   * @tparam nDim Spatial dimension.
   * @tparam nFields Number of nonlocal fields in which the stress is expanded.
   */
  template < int nDim, int nFields >
  struct TangentsOfStress {
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

    Tensor4                        dTau_dDeltaF; ///< @f$ \partial \tau_{ij} / \partial \Delta F_{mM} @f$
    std::array< Tensor2, nFields > dTau_dN;      ///< @f$ \partial \tau_{ij} / \partial \bar{N}_K @f$

    /// The number of values of the tangent.
    static constexpr int sizeOfTangent = nDim * nDim * nDim * nDim;
    /// The number of values.
    static constexpr int size = sizeOfTangent + nFields * nDim * nDim;

    /// @brief Read them. @param[in] values The #size values. @return The tangents.
    static TangentsOfStress read( const double* values )
    {
      TangentsOfStress t{ Tensor4( values ), zeroTensors< Tensor2, nFields >() };
      for ( int K = 0; K < nFields; K++ )
        t.dTau_dN[K] = Tensor2( values + sizeOfTangent + K * nDim * nDim );
      return t;
    }

    /// @brief Write them. @param[out] values The #size values.
    void write( double* values ) const
    {
      std::copy_n( dTau_dDeltaF.data(), sizeOfTangent, values );
      for ( int K = 0; K < nFields; K++ )
        std::copy_n( dTau_dN[K].data(), nDim * nDim, values + sizeOfTangent + K * nDim * nDim );
    }
  };

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::SummedStressGradient
   * @brief NSNI, the stress gradient of Hillman and Chen (IJNME 107, 2016), a state that follows the material; and
   * GE-NSNI, its extension to the nonlocal fields of a gradient-enhanced material.
   *
   * @details
   * @f[
   *   \boldsymbol{g}_{n+1} = \underbrace{\Delta\boldsymbol{R}\, \boldsymbol{g}_n\, \Delta\boldsymbol{R}^\mathsf{T} +
   *   \frac{\partial \boldsymbol{\tau}}{\partial \Delta\boldsymbol{F}} : \boldsymbol{H}}_{\text{NSNI}} + \sum_K
   *   \frac{\partial \boldsymbol{\tau}}{\partial \bar{N}_K} \otimes \frac{\partial \Delta\bar{N}_K}{\partial
   *   \boldsymbol{Y}} ,
   * @f]
   * with the rotation @f$ \Delta\boldsymbol{R} @f$ of the increment (rotationOf()). NSNI
   * (SummedStressGradientOfDeformation) expands the stress in the deformation gradient only, GE-NSNI
   * (SummedStressGradientOfAllFields) in the nonlocal fields as well. For a particle without nonlocal fields, both are
   * the same.
   *
   * The stabilization is a stiffness: it stores energy and pushes a zero-energy mode back. The method is made for
   * elastic and hardening materials under monotonic loading. The stored stress gradient does not follow the yield
   * surface: what was stored with the elastic tangent @f$ \mathbb{C}^\mathrm{e} @f$ and is released with the
   * elastoplastic one @f$ \mathbb{C}^\mathrm{ep} @f$ returns @f$ \frac{1}{2} \boldsymbol{H} : (\mathbb{C}^\mathrm{e} -
   * \mathbb{C}^\mathrm{ep}) : \boldsymbol{H} @f$ more work than was put in.
   *
   * **Not for softening materials.** The stress decreases there, the stored gradient does not. The stabilization then
   * transmits forces the damaged material cannot bear, and the response is too stiff, with either expansion. Use
   * DegradedStressGradient or ViscousStressGradient. NSNI and GE-NSNI are available for softening materials to show
   * this.
   *
   * The tangents can be held in the passes of an implicit increment (HeldTangents).
   *
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields.
   * @tparam expandsNonlocalFields Whether the stress is expanded in the nonlocal fields, too.
   */
  template < int nDim, int nNonlocal, bool expandsNonlocalFields >
  class SummedStressGradient : public HeldTangents< TangentsOfStress< nDim, expandsNonlocalFields ? nNonlocal : 0 > > {
    static constexpr int nFields = expandsNonlocalFields ? nNonlocal : 0; ///< nonlocal fields of the expansion

    using Tensor3  = Fastor::Tensor< double, nDim, nDim, nDim >;          ///< third-order tensor
    using Tangents = TangentsOfStress< nDim, nFields >;                   ///< the tangents

  public:
    /// The stabilization is a stiffness, not a damping (StiffnessVisitor::setNumberOfDampedRowsPerNode()).
    static constexpr bool isDamping = false;

    /// The damage of the material is not needed.
    static constexpr bool needsDamage = false;

    /// The number of own state variables: the tangents of the last accepted state. The particle keeps the stress
    /// gradient.
    static constexpr int nStateVars = Tangents::size;

    /**
     * @brief The state variables by their name.
     * @param[in] state The nStateVars state variables.
     * @param[in] name #tangentsName, or another name.
     * @return The view, none for another name.
     */
    static std::optional< Marmot::Utilities::StateView > getStateView( double* state, const std::string& name )
    {
      if ( name == tangentsName )
        return Marmot::Utilities::StateView{ state, nStateVars };
      return std::nullopt;
    }

    /**
     * @brief Take the undeformed tangent as the one of the last accepted state. The undeformed particle has no stress,
     * so the stress does not depend on the nonlocal fields.
     * @param[out] state The nStateVars state variables.
     * @param[in] undeformed The undeformed particle.
     */
    void initialize( double* state, const UndeformedParticle< nDim >& undeformed )
    {
      Tangents{ undeformed.dTau_dDeltaF, zeroTensors< typename Tangents::Tensor2, nFields >() }.write( state );
    }

    /**
     * @brief The stress gradient at the end of the increment, see the class.
     * @param[in,out] state The nStateVars state variables: the tangents of the last accepted state, replaced by those
     * of the current one.
     * @param[in] increment The increment.
     * @return The stress gradient and its derivatives. The derivative of the rotation is omitted; with held tangents,
     * nothing else is.
     */
    StressGradientOfIncrement< nDim, nNonlocal > evaluateIncrement(
      double*                                       state,
      const IncrementOfParticle< nDim, nNonlocal >& increment ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;

      const Tangents accepted = this->readTangents( state );
      Tangents       current{ increment.dTau_dDeltaF, zeroTensors< typename Tangents::Tensor2, nFields >() };
      for ( int K = 0; K < nFields; K++ )
        current.dTau_dN[K] = increment.dTau_dN[K];
      current.write( state ); // for the next increment

      const Tensor3 rotated_g_n = rotatedStressGradient< nDim >( increment.g_n, increment.dx_dY );
      const auto    with        = [&]( const Tangents& t ) {
        Tensor3 g = rotated_g_n + Fastor::einsum< ijmM, mMK >( t.dTau_dDeltaF, increment.H );
        for ( int K = 0; K < nFields; K++ )
          g += Fastor::einsum< ij, L >( t.dTau_dN[K], increment.dDeltaN_dY[K] );
        return g;
      };

      const Tangents&                              tangents = this->tangentsForForces( accepted, current );
      StressGradientOfIncrement< nDim, nNonlocal > result;
      result.g       = with( tangents );
      result.modulus = tangents.dTau_dDeltaF;
      if ( !this->forcesTakeCurrentTangents() )
        result.g_withCurrentTangents = with( current );
      for ( int K = 0; K < nFields; K++ )
        result.dg_dNonlocalGradient[K] = tangents.dTau_dN[K];
      return result;
    }
  };

  /// NSNI: the stress is expanded in the deformation gradient only.
  template < int nDim, int nNonlocal = 0 >
  using SummedStressGradientOfDeformation = SummedStressGradient< nDim, nNonlocal, false >;

  /// GE-NSNI: the stress is expanded in the deformation gradient and in the nonlocal fields.
  template < int nDim, int nNonlocal = 0 >
  using SummedStressGradientOfAllFields = SummedStressGradient< nDim, nNonlocal, true >;

  /**
   * @brief The tangents that DegradedStressGradient takes.
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields.
   */
  template < int nDim, int nNonlocal >
  struct TangentsOfEffectiveStress {
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

    /// The tangent of the effective stress, @f$ \partial \bar\tau_{ij} / \partial \Delta F_{mM} @f$.
    Tensor4 dEffectiveTau_dDeltaF;
    /// The derivative of the damage relative to the integrity, @f$ r_K = (\partial\omega / \partial \bar{N}_K) / (1 -
    /// \omega)
    /// @f$.
    std::array< double, nNonlocal > dDamage_dN_perIntegrity;

    /// The number of values of the tangent of the effective stress.
    static constexpr int sizeOfTangent = nDim * nDim * nDim * nDim;
    /// The number of values.
    static constexpr int size = sizeOfTangent + nNonlocal;

    /// @brief Read them. @param[in] values The #size values. @return The tangents.
    static TangentsOfEffectiveStress read( const double* values )
    {
      TangentsOfEffectiveStress t{ Tensor4( values ), {} };
      std::copy_n( values + sizeOfTangent, nNonlocal, t.dDamage_dN_perIntegrity.begin() );
      return t;
    }

    /// @brief Write them. @param[out] values The #size values.
    void write( double* values ) const
    {
      std::copy_n( dEffectiveTau_dDeltaF.data(), sizeOfTangent, values );
      std::copy_n( dDamage_dN_perIntegrity.begin(), nNonlocal, values + sizeOfTangent );
    }
  };

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::DegradedStressGradient
   * @brief DH-NSNI, the degraded history of the effective stress gradient: a stored stress gradient for materials that
   * soften by damage.
   *
   * @details The stress of such a material is @f$ \boldsymbol{\tau} = (1 - \omega)\, \bar{\boldsymbol{\tau}} @f$, with
   * the damage @f$ \omega @f$ and the effective stress @f$ \bar{\boldsymbol{\tau}} @f$, which does not soften. The
   * stress gradient is built in the same way. The gradient @f$ \bar{\boldsymbol{g}} @f$ of the effective stress is
   * stored as in NSNI, and the damage is applied with its current value (product rule):
   * @f{align*}{
   *   \bar{\boldsymbol{g}}_{n+1} &= \Delta\boldsymbol{R}\, \bar{\boldsymbol{g}}_n\, \Delta\boldsymbol{R}^\mathsf{T} +
   *   \frac{\partial \bar{\boldsymbol{\tau}}}{\partial \Delta\boldsymbol{F}} : \boldsymbol{H} , &
   *   \boldsymbol{g}_{n+1} &= (1 - \omega)\, \bar{\boldsymbol{g}}_{n+1} - \bar{\boldsymbol{\tau}} \otimes \sum_K
   *   \frac{\partial \omega}{\partial \bar{N}_K}\, \frac{\partial \bar{N}_K}{\partial \boldsymbol{Y}} .
   * @f}
   * The second term takes the gradient of the nonlocal field itself, not of its increment, so nothing that depends on
   * the damage is added up: with growing damage, the stress gradient vanishes together with the stress. It has no
   * parameter. Without damage, it is NSNI (SummedStressGradient), with the same limits for a material that yields.
   *
   * **The material** has to offer its damage as the state `omega`, and the damage has to depend on the deformation
   * through the nonlocal fields only. The method then needs no more than the tangents every gradient-enhanced material
   * gives: @f$ \partial \bar{\boldsymbol{\tau}} / \partial \Delta\boldsymbol{F} = (\partial \boldsymbol{\tau} /
   * \partial \Delta\boldsymbol{F}) / (1 - \omega) @f$, and from @f$ \partial \boldsymbol{\tau} / \partial \bar{N}_K =
   * -r_K\, \boldsymbol{\tau} @f$ the relative derivative @f$ r_K = (\partial\omega / \partial \bar{N}_K) / (1 - \omega)
   * @f$. While the damage does not grow, the material gives @f$ r_K = 0 @f$, and the second term is zero.
   *
   * The tangent of the effective stress and @f$ r_K @f$ can be held in the passes of an implicit increment
   * (HeldTangents). The stress and the damage are always the current ones.
   *
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields.
   */
  template < int nDim, int nNonlocal >
  class DegradedStressGradient
    : public HeldTangents< TangentsOfEffectiveStress< nDim, nNonlocal >, nDim * nDim * nDim > {
    using Tensor1  = Fastor::Tensor< double, nDim >;                   ///< first-order tensor
    using Tensor3  = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4  = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor
    using Tangents = TangentsOfEffectiveStress< nDim, nNonlocal >;     ///< the tangents

    static constexpr int nStressGradient = nDim * nDim * nDim;         ///< components of a stress gradient

    /**
     * @brief The tangents of the current state, from those of the stress.
     * @param[in] increment The increment.
     * @param[in] accepted Those of the last accepted state, which are kept by a material without any integrity: it has
     * no stress, from which the effective one could be found.
     * @return The tangents.
     */
    static Tangents ofCurrentState( const IncrementOfParticle< nDim, nNonlocal >& increment, const Tangents& accepted )
    {
      const double integrity = 1.0 - increment.damage;
      if ( !( integrity > 0.0 ) )
        return accepted;
      Tangents     t{ ( 1.0 / integrity ) * increment.dTau_dDeltaF, {} };
      const double tau_x_tau = Fastor::inner( increment.tau, increment.tau );
      for ( int K = 0; K < nNonlocal; K++ )
        t.dDamage_dN_perIntegrity[K] = tau_x_tau > 0.0
                                         ? -Fastor::inner( increment.dTau_dN[K], increment.tau ) / tau_x_tau
                                         : 0.0;
      return t;
    }

  public:
    /// The stabilization is a stiffness, not a damping (StiffnessVisitor::setNumberOfDampedRowsPerNode()).
    static constexpr bool isDamping = false;

    /// The damage of the material is needed.
    static constexpr bool needsDamage = true;

    /// The number of own state variables: the gradient of the effective stress and the tangents of the last accepted
    /// state.
    static constexpr int nStateVars = nStressGradient + Tangents::size;

    /// Name of the state of the gradient of the effective stress, @f$ \partial \bar\tau_{ij} / \partial x_k @f$.
    inline static const std::string effectiveStressGradientName = "NSNI effective stress gradient";

    /**
     * @brief The state variables by their name.
     * @param[in] state The nStateVars state variables.
     * @param[in] name #effectiveStressGradientName, #tangentsName, or another name.
     * @return The view, none for another name.
     */
    static std::optional< Marmot::Utilities::StateView > getStateView( double* state, const std::string& name )
    {
      if ( name == effectiveStressGradientName )
        return Marmot::Utilities::StateView{ state, nStressGradient };
      if ( name == tangentsName )
        return Marmot::Utilities::StateView{ state + nStressGradient, Tangents::size };
      return std::nullopt;
    }

    /**
     * @brief Start without a stress gradient, and take the undeformed tangent as the one of the last accepted state.
     * @param[out] state The nStateVars state variables.
     * @param[in] undeformed The undeformed particle, without damage.
     */
    void initialize( double* state, const UndeformedParticle< nDim >& undeformed )
    {
      std::fill_n( state, nStressGradient, 0.0 );
      Tangents{ undeformed.dTau_dDeltaF, {} }.write( state + nStressGradient );
    }

    /**
     * @brief The stress gradient at the end of the increment, see the class.
     * @param[in,out] state The nStateVars state variables of the last accepted state, replaced by those of the current
     * one.
     * @param[in] increment The increment.
     * @return The stress gradient and its derivatives. The derivative of the rotation is omitted; with held tangents,
     * nothing else is.
     */
    StressGradientOfIncrement< nDim, nNonlocal > evaluateIncrement(
      double*                                       state,
      const IncrementOfParticle< nDim, nNonlocal >& increment ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;

      const double   integrity = std::max( 1.0 - increment.damage, 0.0 );
      const Tangents accepted  = this->readTangents( state );
      const Tangents current   = ofCurrentState( increment, accepted );

      // the gradient of the effective stress, and that of the damage over the integrity
      const Tensor3 rotated_gEff_n = rotatedStressGradient< nDim >( Tensor3( static_cast< const double* >( state ) ),
                                                                    increment.dx_dY );
      const auto    gEffWith       = [&]( const Tangents& t ) {
        return Tensor3( rotated_gEff_n + Fastor::einsum< ijmM, mMK >( t.dEffectiveTau_dDeltaF, increment.H ) );
      };
      const auto qWith = [&]( const Tangents& t ) {
        Tensor1 q( 0.0 );
        for ( int K = 0; K < nNonlocal; K++ )
          q += t.dDamage_dN_perIntegrity[K] * increment.dN_dY[K];
        return q;
      };
      // g = ( 1 - omega ) gEff - tau (x) q
      const auto gWith = [&]( const Tensor3& gEff, const Tensor1& q ) {
        return Tensor3( integrity * gEff - Fastor::einsum< ij, L >( increment.tau, q ) );
      };

      const Tangents&                              tangents = this->tangentsForForces( accepted, current );
      StressGradientOfIncrement< nDim, nNonlocal > result;
      result.relativeDamageGradient = qWith( tangents );
      result.g                      = gWith( gEffWith( tangents ), result.relativeDamageGradient );
      result.modulus                = integrity * tangents.dEffectiveTau_dDeltaF;
      for ( int K = 0; K < nNonlocal; K++ ) {
        result.dg_dNonlocalGradient[K] = -tangents.dDamage_dN_perIntegrity[K] * increment.tau;
        // the damage and the stress are the current ones, with d( 1 - omega ) = -r_K ( 1 - omega ) dN_K and
        // d tau = -r_K tau dN_K
        result.dg_dNonlocalField[K] = -current.dDamage_dN_perIntegrity[K] * result.g;
      }

      // for the next increment, whose Y is the current x
      const Tensor3 gEff_np = gEffWith( current );
      if ( !this->forcesTakeCurrentTangents() )
        result.g_withCurrentTangents = gWith( gEff_np, qWith( current ) );
      const Tensor3 gEff_x = Fastor::einsum< ijK, Kk >( gEff_np, increment.dY_dx );
      std::copy_n( gEff_x.data(), nStressGradient, state );
      current.write( state + nStressGradient );
      return result;
    }
  };

} // namespace Marmot::Discretizations::Meshfree::NSNI
