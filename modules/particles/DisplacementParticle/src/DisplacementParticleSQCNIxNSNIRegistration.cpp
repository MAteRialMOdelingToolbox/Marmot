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
#include "Marmot/DisplacementParticleSQCNI.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotParticleSQCNIxNSNI.h"

namespace {
  using namespace Marmot::Discretizations::Meshfree;

  using SQCNI2 = DisplacementParticleSQCNI< 2, 4 >;
  using SQCNI3 = DisplacementParticleSQCNI< 3, 8 >;

  /// NSNI, the stress gradient is stored
  using NSNI2 = ParticleSQCNIxNSNI< SQCNI2, NSNI::StoredStressGradient >;
  using NSNI3 = ParticleSQCNIxNSNI< SQCNI3, NSNI::StoredStressGradient >;

  /// V-NSNI, the stress gradient is viscous
  using VNSNI2 = ParticleSQCNIxNSNI< SQCNI2, NSNI::ViscousStressGradient >;
  using VNSNI3 = ParticleSQCNIxNSNI< SQCNI3, NSNI::ViscousStressGradient >;

  template < typename ParticleType, typename ParticleType::SmoothingDomainUpdateType updateType >
  Particle* create( int                  particleID,
                    const double*        vertexCoordinates,
                    int                  sizeVertexCoordinates,
                    double               volume,
                    const std::string&   materialName,
                    const double*        materialProperties,
                    int                  sizeMaterialProperties,
                    const Approximation& approximation )
  {
    return new ParticleType( particleID,
                             vertexCoordinates,
                             sizeVertexCoordinates,
                             volume,
                             materialName,
                             materialProperties,
                             sizeMaterialProperties,
                             approximation,
                             updateType );
  }

  using U2 = SQCNI2::SmoothingDomainUpdateType;
  using U3 = SQCNI3::SmoothingDomainUpdateType;

  /// register the particles with NSNI and V-NSNI for one update type of the smoothing domain, named by the naming
  /// convention <Formulation><IntegrationScheme>/<Dimension>/<Shape>; NSNI also under its former name, kept for
  /// existing input files
  template < U2 updateType2, U3 updateType3 >
  bool registerParticles( const std::string& smoothing, const std::string& formerSmoothing )
  {
    const std::string planeStrain = "/PlaneStrain/Quad", solid = "/3D/Hexa";
    using Factory = Marmot::Registry::ParticleFactory;
    return Factory::registerParticle( "Displacement" + smoothing + "xNSNI" + planeStrain,
                                      create< NSNI2, updateType2 > ) &&
           Factory::registerParticle( "Displacement" + smoothing + "xNSNI" + solid, create< NSNI3, updateType3 > ) &&
           Factory::registerParticle( "Displacement/" + formerSmoothing + "xNSNI" + planeStrain,
                                      create< NSNI2, updateType2 > ) &&
           Factory::registerParticle( "Displacement/" + formerSmoothing + "xNSNI" + solid,
                                      create< NSNI3, updateType3 > ) &&
           Factory::registerParticle( "Displacement" + smoothing + "xVNSNI" + planeStrain,
                                      create< VNSNI2, updateType2 > ) &&
           Factory::registerParticle( "Displacement" + smoothing + "xVNSNI" + solid, create< VNSNI3, updateType3 > );
  }

  const static bool
    registered = registerParticles< U2::DeformationGradient, U3::DeformationGradient >( "SQCNI", "SQCNI" ) &&
                 registerParticles< U2::None, U3::None >( "SNNI", "SNNI" ) &&
                 registerParticles< U2::RotationOnly, U3::RotationOnly >( "SQCNI_R", "R-SNNI" ) &&
                 registerParticles< U2::RotationAndPrincipalStretch, U3::RotationAndPrincipalStretch >( "SQCNI_RU",
                                                                                                        "RS-SNNI" );

} // namespace
