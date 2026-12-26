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
#include "Marmot/GradientEnhancedFiniteStrainParticleSQCNI.h"
#include "Marmot/MarmotParticleSQCNIxNSNI.h"

namespace {
  using namespace Marmot::Discretizations::Meshfree;

  // the materials of these particles soften: V-NSNI, whose stress gradient is not stored (NSNI::ViscousStressGradient)
  template < int nDim, int nVertices, int nNonlocal, Section section = Section::Cartesian >
  using VNSNI = ParticleSQCNIxNSNI< GradientEnhancedFiniteStrainParticleSQCNI< nDim, nVertices, nNonlocal, section >,
                                    NSNI::ViscousStressGradient >;

  using PlaneStrain  = VNSNI< 2, 4, 1 >;
  using Axisymmetric = VNSNI< 2, 4, 1, Section::Axisymmetric >;
  using Solid        = VNSNI< 3, 8, 1 >;
  using Solid6       = VNSNI< 3, 8, 6 >;

  // the axisymmetric particle with the update DeformationGradient only, whose smoothing domains tile the body (see
  // ParticleSectionIntegrals)
  const static bool
    registered = registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain,
                                                                         PlaneStrain::DeformationGradient >(
                   "GradientEnhancedFiniteStrainSQCNIxVNSNI/PlaneStrain/Quad" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain, PlaneStrain::None >(
                   "GradientEnhancedFiniteStrainSNNIxVNSNI/PlaneStrain/Quad" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain, PlaneStrain::RotationOnly >(
                   "GradientEnhancedFiniteStrainSQCNI_RxVNSNI/PlaneStrain/Quad" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< PlaneStrain,
                                                                         PlaneStrain::RotationAndPrincipalStretch >(
                   "GradientEnhancedFiniteStrainSQCNI_RUxVNSNI/PlaneStrain/Quad" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Axisymmetric,
                                                                         Axisymmetric::DeformationGradient >(
                   "GradientEnhancedFiniteStrainSQCNIxVNSNI/Axisymmetric/Quad" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::DeformationGradient >(
                   "GradientEnhancedFiniteStrainSQCNIxVNSNI/3D/Hexa" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::None >(
                   "GradientEnhancedFiniteStrainSNNIxVNSNI/3D/Hexa" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::RotationOnly >(
                   "GradientEnhancedFiniteStrainSQCNI_RxVNSNI/3D/Hexa" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Solid, Solid::RotationAndPrincipalStretch >(
                   "GradientEnhancedFiniteStrainSQCNI_RUxVNSNI/3D/Hexa" ) &&
                 registerGradientEnhancedFiniteStrainParticleWithDomain< Solid6, Solid6::DeformationGradient >(
                   "GradientEnhanced6FiniteStrainSQCNIxVNSNI/3D/Hexa" );

} // namespace
