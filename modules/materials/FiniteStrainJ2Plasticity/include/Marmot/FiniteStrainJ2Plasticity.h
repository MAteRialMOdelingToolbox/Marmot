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
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotFiniteStrainPlasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTypedefs.h"
#include <stdexcept>
#include <string>
#include <tuple>

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::FiniteStrainJ2Plasticity
   * @brief Finite-strain hyperelastic-plastic J2 model with isotropic hardening.
   *
   * Elastic law: hyperelastic, compressible Neo-Hookean (Pence–Gou potential, variant B).
   *
   *
   * @par Material parameters
   * - @b #K   — bulk modulus
   * - @b #G   — shear modulus
   * - @b #fy   — initial yield stress (reference)
   * - @b #fyInf  — saturated (asymptotic) yield stress
   * - @b #eta — saturation rate parameter
   * - @b #H    — linear hardening modulus
   * - @b #implementationType  — algorithm selector (see below)
   * - @b #density (optional) — density
   *
   * @par State variables
   * - @b Fp  — plastic deformation gradient
   * - @b alphaP  — strain-like hardening variable
   *
   * @par Implementation variants (implementationType)
   * - @b 0: scalar return mapping (not yet implemented)
   * - @b 1: Full return mapping; all derivatives computed analytically
   * - @b 2: FDAF — Full return mapping; derivatives approximated via forward finite differences
   * - @b 3: FDAC — Full return mapping; derivatives approximated via central finite differences
   * - @b 4: CSDA — Full return mapping; derivatives via complex-step differentiation
   * Plasticity material model.
   */

  class FiniteStrainJ2Plasticity : public Marmot::Materials::MaterialFiniteStrain {
  public:
    using Marmot::Materials::MaterialFiniteStrain::MaterialFiniteStrain;

    // elastic constants
    /** Bulk modulus (read from @c materialProperties[0]) */
    const double K;
    /** Shear modulus (read from @c materialProperties[1]) */
    const double G;

    // plasticity parameters
    /** Initial yield stress (read from @c materialProperties[2]) */
    const double fy;
    /** Saturated (asymptotic) yield stress (read from @c materialProperties[3]) */
    const double fyInf;
    /** Saturation rate parameter (read from @c materialProperties[4]) */
    const double eta;
    /** Linear hardening modulus (read from @c materialProperties[5]) */
    const double H;

    // implementation
    /** Algorithm variant selector (read from @c materialProperties[6]). */
    const int implementationType;
    // mass properties;
    /** Density (read from @c materialProperties[7]) (if provided). */
    const double density;

    /**
     * @brief Construct the finite-strain J2 plasticity model.
     * @param materialProperties Array with parameters: #K, #G, #fy, #fyInf, #eta, #H, #implementationType, #density
     * (optional).
     * @param nMaterialProperties Length of @c materialProperties.
     * @param materialLabel Material label.
     */
    FiniteStrainJ2Plasticity( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the Kirchhoff stress and the algorithmic tangent for the current step.  Performs an elastic trial;
     * if yielding occurs, return mapping is performed.
     *
     * @param[in,out] response
     *   - @c tau - Kirchhoff stress tensor @f$\boldsymbol{\tau}@f$.
     *   - @c elasticEnergyDensity - elastic energy density  @f$\psi@f$.
     *   - @c rho - density (from material parameters if provided).
     * @param[in,out] tangents
     *   - @c dTau_dF - algorithmic tangent @f$\partial\boldsymbol{\tau}/\partial\boldsymbol{F}@f$.
     * @param[in]  deformation
     *   - @c F - deformation gradient @f$\boldsymbol{F}@f$.
     * @param[in]  timeIncrement
     *   - @c t - old (pseudo-)time.
     *   - @c dT- (pseudo-)time increment.
     *
     * Template parameter @c <3> indicates 3D.
     */
    void computeStress( ConstitutiveResponse< 3 >& response,
                        AlgorithmicModuli< 3 >&    tangents,
                        const Deformation< 3 >&    deformation,
                        const TimeIncrement&       timeIncrement ) const override;

    /**
     * @brief Scalar-return mapping variant; would solve a 1D consistency equation for @f$\Delta\lambda@f$.
     * @note Not yet implemented.
     * */

    void computeStressWithScalarReturnMapping( ConstitutiveResponse< 3 >& response,
                                               AlgorithmicModuli< 3 >&    tangents,
                                               const Deformation< 3 >&    deformation,
                                               const TimeIncrement&       timeIncrement ) const;

    /** @brief Full return mapping; all derivatives computed analytically.  */

    void computeStressWithFullReturnMapping( ConstitutiveResponse< 3 >& response,
                                             AlgorithmicModuli< 3 >&    tangents,
                                             const Deformation< 3 >&    deformation,
                                             const TimeIncrement&       timeIncrement ) const;

    /** @brief Full return mapping; derivatives via forward finite differences (FDAF).
     *  Approximates @f$\partial \boldsymbol{R}/\partial \boldsymbol{X}@f$ and @f$\partial^{2}\Psi/\partial
     * \boldsymbol{C}^{\mathrm e}\,\partial \boldsymbol{C}^{\mathrm e}@f$.
     */
    void computeStressFDAF( ConstitutiveResponse< 3 >& response,
                            AlgorithmicModuli< 3 >&    tangents,
                            const Deformation< 3 >&    deformation,
                            const TimeIncrement&       timeIncrement ) const;

    /** @brief Full return mapping; derivatives via central finite differences (FDAC).
     *  Approximates @f$\partial \boldsymbol{R}/\partial \boldsymbol{X}@f$ and @f$\partial^{2}\Psi/\partial
     * \boldsymbol{C}^{\mathrm e}\,\partial \boldsymbol{C}^{\mathrm e}@f$.
     */

    void computeStressFDAC( ConstitutiveResponse< 3 >& response,
                            AlgorithmicModuli< 3 >&    tangents,
                            const Deformation< 3 >&    deformation,
                            const TimeIncrement&       timeIncrement ) const;

    /** @brief Full return mapping; derivatives via complex-step differentiation approximation (CSDA).
     *  Evaluates @f$\partial \boldsymbol{R}/\partial \boldsymbol{X}@f$ and @f$\partial^{2}\Psi/\partial
     * \boldsymbol{C}^{\mathrm e}\,\partial \boldsymbol{C}^{\mathrm e}@f$ using complex-step.
     */

    void computeStressCSDA( ConstitutiveResponse< 3 >& response,
                            AlgorithmicModuli< 3 >&    tangents,
                            const Deformation< 3 >&    deformation,
                            const TimeIncrement&       timeIncrement ) const;

    /**
     * @brief Get material density.
     * @return Density value.
     */
    double getDensity( const double* stateVars ) const override
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      if ( this->nMaterialProperties < 8 ) {
        throw std::runtime_error( std::string(
          Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": No density given! nMaterialProperties < 8." ) );
      }
      return this->density;
    }

    /** @brief Initialize state (sets @f$\boldsymbol F^{\mathrm p} = \boldsymbol I@f$) */
    void initializeYourself( double* stateVars, int nStateVars ) override;

    /** @brief Yield function @f$f(\boldsymbol F^{\mathrm e},\beta_{\mathrm p})@f$ and first derivatives.
     *  @param Fe     Elastic deformation gradient \f$\boldsymbol F^{\mathrm e}\f$.
     *  @param betaP  Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     *  @return \f$\{\,f,\;\partial f/\partial \boldsymbol F^{\mathrm e},\;\partial f/\partial \beta_{\mathrm p}\,\}\f$.
     */

    std::tuple< double, Math::Tensors::FastorTensors::Tensor33d, double > yieldFunction(
      const Math::Tensors::FastorTensors::Tensor33d& Fe,
      const double                                   betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;

      Math::Tensors::FastorTensors::Tensor33d   mandelStress;
      Math::Tensors::FastorTensors::Tensor3333d dMandel_dFe;
      std::tie( mandelStress, dMandel_dFe ) = computeMandelStress( Fe );

      double                                    f;
      Math::Tensors::FastorTensors::Tensor33d   df_dMandel;
      Math::Tensors::FastorTensors::Tensor3333d d2f_dMandel_dMandel;
      Math::Tensors::FastorTensors::Tensor33d   df_dFe;
      double                                    df_dBetaP;

      std::tie( f, df_dMandel, d2f_dMandel_dMandel, df_dBetaP ) = yieldFunctionFromStress( mandelStress, betaP );

      df_dFe = einsum< IJ, IJKL >( df_dMandel, dMandel_dFe );

      return { f, df_dFe, df_dBetaP };
    }

    /** @brief Yield function \f$f(\boldsymbol M,\beta_p)\f$ w.r.t. Mandel stress (templated).
     *  @tparam T Scalar type (double, hyper-dual, complex).
     *  @param mandelStress Mandel stress \f$\boldsymbol M\f$.
     *  @param betaP        Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     *  @return \f$f\f$.
     */

    template < typename T >
    T yieldFunctionFromStress( const Math::Tensors::FastorTensors::Tensor33t< T >& mandelStress, const T betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Math::Tensors::FastorTensors::Tensor33t< T > dev = Marmot::Math::Tensors::deviatoric( mandelStress );
      T                                                  rho = sqrt( Fastor::inner( dev, dev ) );
      if ( double( rho ) == 0.0 )
        rho += 1e-15;
      const T f = 1. / fy * ( rho - Marmot::Math::Constants::sqrt2_3 * betaP );
      return f;
    }

    /** @brief Yield function w.r.t. Mandel stress (double version).
     *  @param mandelStress Mandel stress \f$\boldsymbol M\f$.
     *  @param betaP        Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     *  @return \f$\{\,f,\;\partial f/\partial \boldsymbol M,\;\partial^2 f/\partial \boldsymbol M\partial \boldsymbol
     * M,\;\partial f/\partial \beta_{\mathrm p}\,\}\f$.
     */
    std::tuple< double, Math::Tensors::FastorTensors::Tensor33d, Math::Tensors::FastorTensors::Tensor3333d, double > yieldFunctionFromStress(
      const Math::Tensors::FastorTensors::Tensor33d& mandelStress,
      const double                                   betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      Math::Tensors::FastorTensors::Tensor33d dev = Marmot::Math::Tensors::deviatoric( mandelStress );
      const double                            rho = std::max( sqrt( Fastor::inner( dev, dev ) ), 1e-15 );
      const double                            f   = 1. / fy * ( rho - Marmot::Math::Constants::sqrt2_3 * betaP );

      Math::Tensors::FastorTensors::Tensor33d dRho_dMandel = 1. / rho * dev;

      Math::Tensors::FastorTensors::Tensor3333d
        d2Rho_dMandel_dMandel = -1.0 / std::pow( rho, 3 ) * outer( dev, dev ) +
                                1. / rho *
                                  ( einsum< ik, jl, to_ijkl >( Math::Tensors::FastorTensors::Spatial3D::I,
                                                               Math::Tensors::FastorTensors::Spatial3D::I ) -
                                    1. / 3 *
                                      einsum< ij, IK, IL, to_ijKL >( Math::Tensors::FastorTensors::Spatial3D::I,
                                                                     Math::Tensors::FastorTensors::Spatial3D::I,
                                                                     Math::Tensors::FastorTensors::Spatial3D::I ) );

      Math::Tensors::FastorTensors::Tensor3333d d2f_dMandel_dMandel = 1. / fy * d2Rho_dMandel_dMandel;
      Math::Tensors::FastorTensors::Tensor33d   df_dMandel          = 1. / fy * dRho_dMandel;

      return { f, df_dMandel, d2f_dMandel_dMandel, -Marmot::Math::Constants::sqrt2_3 / fy };
    }

    /** @brief First-order derivatives of \f$f(\boldsymbol M,\beta_{\mathrm p})\f$ w.r.t. \f$\boldsymbol M \f$.
     *  @tparam T Scalar type (double, hyper-dual, complex).
     *  @param mandelStress Mandel stress \f$\boldsymbol M\f$.
     *  @param betaP        Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     *  @return \f$\{\,f,\;\partial f/\partial \boldsymbol M,\;\partial f/\partial \beta_{\mathrm p}\,\}\f$.
     */

    template < typename T >
    std::tuple< T, Math::Tensors::FastorTensors::Tensor33t< T >, T > yieldFunctionFromStressFirstOrderDerived(
      const Math::Tensors::FastorTensors::Tensor33t< T >& mandelStress,
      const T                                             betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      Math::Tensors::FastorTensors::Tensor33t< T > dev = Marmot::Math::Tensors::deviatoric( mandelStress );
      T                                            rho = sqrt( Fastor::inner( dev, dev ) );
      if ( Math::Tensors::makeReal( rho ) == 0.0 )
        rho += 1e-15;
      const T f = 1. / fy * ( rho - Marmot::Math::Constants::sqrt2_3 * betaP );

      const Math::Tensors::FastorTensors::Tensor33t< T >
        dRho_dMandel = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( dev, 1. / rho );

      const Math::Tensors::FastorTensors::Tensor33t< T >
        df_dMandel = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( dRho_dMandel, T( 1. / fy ) );

      return { f, df_dMandel, T( -Marmot::Math::Constants::sqrt2_3 / fy ) };
    }

    /** The yield function, normalized by #fy, above which a trial state yields. The return mapping meets \f$f=0\f$ up
     * to its tolerance 1e-12 only, so a converged plastic state lies on either side of the yield surface. The margin is
     * larger than this tolerance: a zero increment from such a state is elastic, and round-off does not choose between
     * the elastic and the elastoplastic tangent. */
    static constexpr double yieldMargin = 1e-10;

    /** @brief Check whether a trial state yields, \f$f(\boldsymbol F^{\mathrm e},\beta_{\mathrm p})\f$ > #yieldMargin.
     *  @param Fe    Elastic deformation gradient \f$\boldsymbol F^{\mathrm e}\f$.
     *  @param betaP Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     *  @return True if yielding occurs.
     */

    bool isYielding( const Math::Tensors::FastorTensors::Tensor33d& Fe, const double betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      double                                  f, df_dBetaP;
      Math::Tensors::FastorTensors::Tensor33d df_dFe;
      std::tie( f, df_dFe, df_dBetaP ) = yieldFunction( Fe, betaP );
      return f > yieldMargin;
    }

    /** @brief Compute Mandel stress \f$\boldsymbol M\f$ and its derivative w.r.t. \f$\boldsymbol F^{\mathrm e}\f$.
     *  @param Fe Elastic deformation gradient \f$\boldsymbol F^{\mathrm e}\f$.
     *  @return \f$\{\,\boldsymbol M,\;\partial \boldsymbol M/\partial \boldsymbol F^{\mathrm e}\,\}\f$.
     */

    std::tuple< Math::Tensors::FastorTensors::Tensor33d, Math::Tensors::FastorTensors::Tensor3333d > computeMandelStress(
      const Math::Tensors::FastorTensors::Tensor33d& Fe ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      using namespace Marmot::ContinuumMechanics;
      Math::Tensors::FastorTensors::Tensor33d   Ce;
      Math::Tensors::FastorTensors::Tensor3333d dCe_dFe;
      std::tie( Ce, dCe_dFe ) = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::FirstOrder::
        rightCauchyGreen( Fe );

      double                                    psi_;
      Math::Tensors::FastorTensors::Tensor33d   dPsi_dCe;
      Math::Tensors::FastorTensors::Tensor3333d d2Psi_dCedCe, dMandel_dCe;

      std::tie( psi_, dPsi_dCe, d2Psi_dCedCe ) = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::
        SecondOrder::PenceGouPotentialB( Ce, K, G );
      Math::Tensors::FastorTensors::Tensor33d       PK2    = 2.0 * dPsi_dCe;
      const Math::Tensors::FastorTensors::Tensor33d mandel = Ce % PK2;
      /* const Math::Tensors::FastorTensors::Tensor33d mandel = einsum< Ii, iJ >( Ce, PK2 ); */
      dMandel_dCe = einsum< Ii, iJKL, to_IJKL >( Ce, 2. * d2Psi_dCedCe ) +
                    einsum< IK, iL, iJ, to_IJKL >( Math::Tensors::FastorTensors::Spatial3D::I,
                                                   Math::Tensors::FastorTensors::Spatial3D::I,
                                                   PK2 );
      Math::Tensors::FastorTensors::Tensor3333d dMandel_dFe = einsum< IJKL, KLMN >( dMandel_dCe, dCe_dFe );
      return { mandel, dMandel_dFe };
    }

    /** @brief Compute Mandel stress only (templated scalar type).
     * @tparam T Scalar type (double, hyper-dual, complex).
     * @param Fe Elastic deformation gradient \f$\boldsymbol F^{\mathrm e}\f$.
     * @return Mandel stress \f$\boldsymbol M\f$.
     * */

    template < typename T >
    Math::Tensors::FastorTensors::Tensor33t< T > computeMandelStressOnly(
      const Math::Tensors::FastorTensors::Tensor33t< T >& Fe ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      using namespace Marmot::ContinuumMechanics;
      Math::Tensors::FastorTensors::Tensor33t< T >
        Ce = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( Fe );

      T                                            psi_;
      Math::Tensors::FastorTensors::Tensor33t< T > dPsi_dCe;

      std::tie( psi_, dPsi_dCe ) = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::FirstOrder::
        PenceGouPotentialB( Ce, K, G );
      Math::Tensors::FastorTensors::Tensor33t< T >
        PK2 = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( dPsi_dCe, T( 2.0 ) );
      const Math::Tensors::FastorTensors::Tensor33t< T > mandel = Ce % PK2;
      return mandel;
    }

    /** @brief Isotropic hardening law
     * @param alphaP Strain-like hardening variable \f$\alpha_{\mathrm p}\f$.
     * @return Stress-like hardening variable \f$\beta_{\mathrm p}\f$.
     * */

    template < typename T >
    T computeBetaPOnly( const T alphaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      const T beta = fyInf + ( fy - fyInf ) * exp( -alphaP * eta ) + alphaP * H;
      return beta;
    }

    /**  @brief Isotropic hardening law and its derivative.
     * @param alphaP Strain-like hardening variable \f$\alpha_{\mathrm p}\f$.
     * @return \f$\{\,\beta_{\mathrm p},\;\partial\beta_{\mathrm p}/\partial\alpha_{\mathrm p}\,\}\f$
     */

    std::tuple< double, double > computeBetaP( const double alphaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      const double beta           = fyInf + ( fy - fyInf ) * exp( -alphaP * eta ) + alphaP * H;
      const double dBetaP_dAlphaP = -eta * ( fy - fyInf ) * exp( -alphaP * eta ) + H;
      return { beta, dBetaP_dAlphaP };
    }

    /** @brief Scalar consistency function \f$g(\Delta\lambda)\f$ and its derivative for the scalar-return mapping. */

    std::tuple< double, double > g( const Math::Tensors::FastorTensors::Tensor33d& Fe_trial,
                                    const Math::Tensors::FastorTensors::Tensor33d& df_dS,
                                    double                                         dLambda,
                                    double                                         betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;
      Math::Tensors::FastorTensors::Tensor33d dFp, ddFp_ddLambda;
      std::tie( dFp, ddFp_ddLambda ) = computePlasticIncrement( df_dS, dLambda );

      double                                  f, df_dBetaP;
      Math::Tensors::FastorTensors::Tensor33d df_dFe;

      Math::Tensors::FastorTensors::Tensor33d   dFpInv   = Fastor::inverse( dFp );
      Math::Tensors::FastorTensors::Tensor3333d dFe_ddFp = einsum< iI, iJKL >( Fe_trial,
                                                                               einsum< LI, JK, to_IJKL >( -dFpInv,
                                                                                                          dFpInv ) );

      std::tie( f, df_dFe, df_dBetaP ) = yieldFunction( Math::Tensors::FastorTensors::Tensor33d( Fe_trial % dFpInv ),
                                                        betaP );

      double df_ddLambda = einsum< IJ, IJKL, KL >( df_dFe, dFe_ddFp, ddFp_ddLambda ).toscalar();

      return { f, df_ddLambda };
    }

    /** @brief Flow direction for return mapping, \f$\partial f/\partial \boldsymbol S\f$ (templated).
     *  @tparam T   Scalar type (double, hyper-dual, complex).
     *  @param Fe   Elastic deformation gradient \f$\boldsymbol F^{\mathrm e}\f$.
     *  @param betaP Stress-like hardening \f$\beta_{\mathrm p}\f$.
     *  @return \f$\partial f/\partial \boldsymbol S\f$.
     */
    template < typename T >
    Math::Tensors::FastorTensors::Tensor33t< T > computeReturnMappingDirection(
      Math::Tensors::FastorTensors::Tensor33t< T > Fe,
      T                                            betaP ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;

      Math::Tensors::FastorTensors::Tensor33d   mandelStressTrial;
      Math::Tensors::FastorTensors::Tensor3333d dMandel_dFe;
      std::tie( mandelStressTrial, dMandel_dFe ) = computeMandelStress( Fe );
      double                                  f, df_dBetaP;
      Math::Tensors::FastorTensors::Tensor33d df_dS;
      std::tie( f, df_dS, df_dBetaP ) = yieldFunctionFromStress( mandelStressTrial, betaP );

      return df_dS;
    }

    /** @brief Incremental plastic flow via exponential map.
     *  @tparam T    Scalar type (double, hyper-dual, complex).
     *  @param df_dS Flow direction in Mandel-stress space \f$\partial f/\partial \boldsymbol S\f$.
     *  @param dLambda Plastic multiplier increment \f$\Delta\lambda\f$.
     *  @return \f$\{\,\Delta\boldsymbol F^{\mathrm p},\;\partial\Delta\boldsymbol F^{\mathrm p}/\partial\boldsymbol
     * S:\partial f/\partial\boldsymbol S\,\}\f$.
     */
    template < typename T >
    std::tuple< Math::Tensors::FastorTensors::Tensor33d, Math::Tensors::FastorTensors::Tensor33d > computePlasticIncrement(
      Math::Tensors::FastorTensors::Tensor33t< T > df_dS,
      T                                            dLambda ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;

      Math::Tensors::FastorTensors::Tensor33d   dGp = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( df_dS,
                                                                                                           dLambda );
      Math::Tensors::FastorTensors::Tensor33d   dFp;
      Math::Tensors::FastorTensors::Tensor3333d ddFp_ddGp;
      std::tie( dFp, ddFp_ddGp ) = ContinuumMechanics::Plasticity::FlowIntegration::FirstOrder::exponentialMap( dGp );

      return { dFp, einsum< IJKL, KL >( ddFp_ddGp, df_dS ) };
    }

    /** @brief Residual vector \f$\boldsymbol R(\boldsymbol X)\f$ for the full return mapping (templated).
     *  @details Vector \f$\boldsymbol X\f$ has 11 unknowns: 9 for \f$\boldsymbol F^{\mathrm e}\f$, 1 for
     * \f$\alpha_{\mathrm p}\f$, 1 for \f$\Delta\lambda\f$. Residual components:
     *            - \f$R_{0..8}\f$: elastic consistency (updated \f$\boldsymbol F^{\mathrm e}\f$ vs trial),
     *            - \f$R_{9}\f$: \f$\alpha_{\mathrm p}\f$ update,
     *            - \f$R_{10}\f$: yield \f$f\f$.
     *  @tparam T         Scalar type (double, hyper-dual, complex).
     *  @param X          Current iterate \f$[\mathrm{vec}(\boldsymbol F^{\mathrm e}),\;\alpha_{\mathrm
     * p},\;\Delta\lambda]^\mathrm T\f$.
     *  @param FeTrial    Trial elastic deformation gradient \f$\boldsymbol F^\text{e,trial}\f$.
     *  @param alphaPTrial Trial strain-like hardening variable \f$\alpha_{\mathrm p}^\text{trial}\f$.
     *  @return \f$\boldsymbol R\f$.
     */

    template < typename T >
    Marmot::Math::VectorXt< T > computeResidualVector( const Marmot::Math::VectorXt< T >&             X,
                                                       const Math::Tensors::FastorTensors::Tensor33d& FeTrial,
                                                       const double alphaPTrial ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;

      const int idxA = 9;
      const int idxF = 10;
      using mV9t     = Eigen::Map< Eigen::Matrix< T, 9, 1 > >;
      Marmot::Math::VectorXt< T > R( 11 );
      // initialize residual
      /* R.segment< 9 >( 0 ) = -mV9t( Marmot::Math::Tensors::fastorTensorFromDoubleTensor< T >( FeTrial
       * ).data() ); */
      R( 9 ) = -alphaPTrial;

      const Math::Tensors::FastorTensors::Tensor33t< T > Fe( X.segment( 0, 9 ).data() );

      const T dLambda = X( 10 );
      const T alphaP  = X( 9 );

      const T betaP = computeBetaPOnly( alphaP );

      // compute mandel stress
      Math::Tensors::FastorTensors::Tensor33t< T > mandelStress = computeMandelStressOnly( Fe );

      T                                            f, df_dBetaP;
      Math::Tensors::FastorTensors::Tensor33t< T > df_dMandel;
      std::tie( f, df_dMandel, df_dBetaP ) = yieldFunctionFromStressFirstOrderDerived( mandelStress, betaP );

      const Math::Tensors::FastorTensors::Tensor33t< T >
        dGp = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( df_dMandel, dLambda );
      const Math::Tensors::FastorTensors::Tensor33t< T >
        dFp = ContinuumMechanics::Plasticity::FlowIntegration::exponentialMap( dGp );

      Marmot::Math::VectorXt< T >
        aux = mV9t( Math::Tensors::FastorTensors::Tensor33t< T >( einsum< iJ, JK >( Fe, dFp ) ).data() ) -
              mV9t( Marmot::Math::Tensors::fastorTensorFromDoubleTensor< T >( FeTrial ).data() );
      R( 0 )    = aux( 0 );
      R( 1 )    = aux( 1 );
      R( 2 )    = aux( 2 );
      R( 3 )    = aux( 3 );
      R( 4 )    = aux( 4 );
      R( 5 )    = aux( 5 );
      R( 6 )    = aux( 6 );
      R( 7 )    = aux( 7 );
      R( 8 )    = aux( 8 );
      R( idxA ) = ( alphaP + dLambda * df_dBetaP ) - alphaPTrial;
      R( idxF ) = f;

      return R;
    }

    /** @brief Residual \f$\boldsymbol R \f$ and Jacobian \f$\partial\boldsymbol R/\partial\boldsymbol X\f$  for the
     * full return mapping (double precision).
     *  @param X          Current iterate \f$[\mathrm{vec}(\boldsymbol F^{\mathrm e}),\;\alpha_{\mathrm
     * p},\;\Delta\lambda]^\mathrm T\f$.
     *  @param FeTrial     Trial elastic gradient \f$\boldsymbol F^\text{e,trial}\f$.
     *  @param alphaPTrial Trial strain-like hardening variable \f$\alpha_{\mathrm p}^\text{trial}\f$.
     *  @return \f$\{\,\boldsymbol R,\;\partial\boldsymbol R/\partial\boldsymbol X\,\}\f$.
     */

    std::tuple< Eigen::VectorXd, Eigen::MatrixXd > computeResidualVectorAndTangent(
      const Eigen::VectorXd&                         X,
      const Math::Tensors::FastorTensors::Tensor33d& FeTrial,
      const double                                   alphaPTrial ) const
    {
      using namespace Fastor;
      using namespace Eigen;
      using namespace Marmot::Math::Tensors::FastorIndices;

      const int idxA = 9;
      const int idxF = 10;
      using mV9d     = Eigen::Map< Eigen::Matrix< double, 9, 1 > >;
      using mM9d     = Eigen::Map< Eigen::Matrix< double, 9, 9 > >;
      VectorXd R( 11 );
      MatrixXd dR_dX( 11, 11 );
      dR_dX.setZero();
      // initialize residual
      R.segment< 9 >( 0 ) = -mV9d( FeTrial.data() );
      R( 9 )              = -alphaPTrial;

      Math::Tensors::FastorTensors::Tensor33d Fe( X.segment( 0, 9 ).data() );

      const double dLambda = X( 10 );
      const double alphaP  = X( 9 );

      /* std::cout << "dLambda: " << dLambda << std::endl; */
      double betaP, dBetaP_dAlphaP;
      std::tie( betaP, dBetaP_dAlphaP ) = computeBetaP( alphaP );

      // compute mandel stress
      Math::Tensors::FastorTensors::Tensor33d   mandelStress;
      Math::Tensors::FastorTensors::Tensor3333d dMandel_dFe, d2f_dMandel_dMandel;
      std::tie( mandelStress, dMandel_dFe ) = computeMandelStress( Fe );

      double                                  f, df_dBetaP;
      Math::Tensors::FastorTensors::Tensor33d df_dMandel;
      std::tie( f, df_dMandel, d2f_dMandel_dMandel, df_dBetaP ) = yieldFunctionFromStress( mandelStress, betaP );

      Math::Tensors::FastorTensors::Tensor33d   dGp = dLambda * df_dMandel;
      Math::Tensors::FastorTensors::Tensor33d   dFp;
      Math::Tensors::FastorTensors::Tensor3333d ddFp_ddGp;
      std::tie( dFp, ddFp_ddGp ) = ContinuumMechanics::Plasticity::FlowIntegration::FirstOrder::exponentialMap( dGp );

      Math::Tensors::FastorTensors::Tensor3333d ddGp_dFe = dLambda *
                                                           einsum< ijmn, mnkL >( d2f_dMandel_dMandel, dMandel_dFe );
      Math::Tensors::FastorTensors::Tensor33d ddFp_ddLambda = einsum< IJKL, KL >( ddFp_ddGp, df_dMandel );

      Math::Tensors::FastorTensors::Tensor3333d ddFp_dFe = einsum< iImn, mnkL >( ddFp_ddGp, ddGp_dFe );
      /* Math::Tensors::FastorTensors::Tensor3333d dFeTrial_dFe = einsum< iIkL, iJ, to_IJkL >( ddFp_dFe, Fe ) +
       */
      /*                            einsum< iI, ik, JL, to_IJkL >( dFp,
       * Math::Tensors::FastorTensors::Spatial3D::I, Math::Tensors::FastorTensors::Spatial3D::I ); */
      Math::Tensors::FastorTensors::Tensor3333d
        dFeTrial_dFe = einsum< iI, IJKL >( Fe, ddFp_dFe ) +
                       einsum< IK, JL, to_IJKL >( Math::Tensors::FastorTensors::Spatial3D::I,
                                                  transpose( Math::Tensors::FastorTensors::Spatial3D::I % dFp ) );

      /* std::cout << "ddFeTrial_dFe: " << dFeTrial_dFe << std::endl; */

      /* Math::Tensors::FastorTensors::Tensor33d dFe_ddLambda = einsum< iI, iJ >( ddFp_ddLambda, Fe ); */
      Math::Tensors::FastorTensors::Tensor33d dFe_ddLambda = einsum< Ii, iJ >( Fe, ddFp_ddLambda );

      df_dBetaP = -Marmot::Math::Constants::sqrt2_3 / fy;

      /* Math::Tensors::FastorTensors::Tensor33d df_dFe                 = einsum< IJ, IJKL >( df_dMandel,
       * dMandel_dFe ); */
      Math::Tensors::FastorTensors::Tensor33d df_dFe = einsum< IJ, IJKL >( df_dMandel, dMandel_dFe );
      std::tie( f, df_dFe, df_dBetaP )               = yieldFunction( Fe, betaP );
      df_dFe                                         = einsum< IJ, IJKL >( df_dMandel, dMandel_dFe );

      /* R.segment< 9 >( 0 ) += mV9d( Math::Tensors::FastorTensors::Tensor33d( einsum< iI, iJ >( dFp, Fe )
       * ).data() ); */
      R.segment< 9 >( 0 ) += mV9d( Math::Tensors::FastorTensors::Tensor33d( einsum< iJ, JK >( Fe, dFp ) ).data() );
      R( idxA ) += ( alphaP + dLambda * df_dBetaP );
      R( idxF ) = f;

      dR_dX.block< 9, 9 >( 0, 0 ) = mM9d( dFeTrial_dFe.data() ).transpose();

      dR_dX.block< 1, 9 >( idxF, 0 ) = mV9d( df_dFe.data() );
      dR_dX.block< 9, 1 >( 0, idxF ) = mV9d( dFe_ddLambda.data() );
      dR_dX( idxF, idxA )            = df_dBetaP * dBetaP_dAlphaP;
      dR_dX( idxA, idxF )            = df_dBetaP;
      dR_dX( idxA, idxA )            = 1.0;

      return { R, dR_dX };
    }
  };

} // namespace Marmot::Materials
