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
#include "Marmot/GradientEnhancedFiniteStrainParticleRegistration.h"
#include "Marmot/GradientEnhancedFiniteStrainParticleSQCNIxNSNI.h"
#include "Marmot/MarmotNSNIStoredStressGradient.h"
#include "Marmot/MarmotNSNIViscousStressGradient.h"
#include <string>

namespace {
  using namespace Marmot::Discretizations::Meshfree;

  /// register the particles with one method of the stabilization, by the naming convention
  /// <Formulation><IntegrationScheme>x<Method>/<Dimension>/<Shape>
  template < template < int, int > class StressGradient >
  bool registerParticles( const std::string& method )
  {
    using PlaneStrain  = GradientEnhancedFiniteStrainParticleSQCNIxNSNI< 2, 4, 1, StressGradient >;
    using Axisymmetric = GradientEnhancedFiniteStrainParticleSQCNIxNSNI< 2,
                                                                         4,
                                                                         1,
                                                                         StressGradient,
                                                                         Section::Axisymmetric >;
    using Solid        = GradientEnhancedFiniteStrainParticleSQCNIxNSNI< 3, 8, 1, StressGradient >;
    using Solid6       = GradientEnhancedFiniteStrainParticleSQCNIxNSNI< 3, 8, 6, StressGradient >;

    const std::string one = "GradientEnhancedFiniteStrain", six = "GradientEnhanced6FiniteStrain";
    const std::string planeStrain = method + "/PlaneStrain/Quad", solid = method + "/3D/Hexa";

    // the axisymmetric particle with the update DeformationGradient only, whose smoothing domains tile the body (see
    // ParticleSectionIntegrals)
    return registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain, PlaneStrain::DeformationGradient >(
             one + "SQCNIx" + planeStrain ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain, PlaneStrain::None >( one + "SNNIx" +
                                                                                                     planeStrain ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain, PlaneStrain::RotationOnly >(
             one + "SQCNI_Rx" + planeStrain ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain,
                                                                   PlaneStrain::RotationAndPrincipalStretch >(
             one + "SQCNI_RUx" + planeStrain ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Axisymmetric, Axisymmetric::DeformationGradient >(
             one + "SQCNIx" + method + "/Axisymmetric/Quad" ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::DeformationGradient >( one + "SQCNIx" +
                                                                                                        solid ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::None >( one + "SNNIx" + solid ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::RotationOnly >( one + "SQCNI_Rx" +
                                                                                                 solid ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::RotationAndPrincipalStretch >(
             one + "SQCNI_RUx" + solid ) &&
           registerGradientEnhancedFiniteStrainParticleWithDomain< Solid6, Solid6::DeformationGradient >(
             six + "SQCNIx" + solid );
  }

  const static bool registered = registerParticles< NSNI::SummedStressGradientOfDeformation >( "NSNI" ) &&
                                 registerParticles< NSNI::SummedStressGradientOfAllFields >( "GENSNI" ) &&
                                 registerParticles< NSNI::DegradedStressGradient >( "DHNSNI" ) &&
                                 registerParticles< NSNI::ViscousStressGradient >( "VNSNI" );

} // namespace
