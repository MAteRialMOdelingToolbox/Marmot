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

#include "Marmot/MarmotEquilibratedInterfaceMaterialHypoElastic.h"

#include "Marmot/MarmotFastorTensorBasics.h"

namespace Marmot::Materials {

  EquilibratedInterfaceMaterialHypoElastic::EquilibratedInterfaceMaterialHypoElastic( const std::string& materialName,
                                                                                      const double*      matProperties_,
                                                                                      int nMaterialProperties_,
                                                                                      int materialNumber_ )
    : TwoFaceInterfaceMaterialHypoElastic( materialName, matProperties_, nMaterialProperties_, materialNumber_ )
  {
    stateLayout.finalize();
  }

  void EquilibratedInterfaceMaterialHypoElastic::computeStress( State&               state,
                                                                Tangents&            tangents,
                                                                const Deformation&   deformation,
                                                                const TimeIncrement& timeIncrement )
  {
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::I4;

    const Layer layer( deformation, h );

    // the whole stress is in equilibrium
    const auto [z, faces] = solveTractionEquilibrium( layer, state.stateVars, timeIncrement, I4 );

    commitFaces( state.stateVars, z, faces );
    writeTangents( condensedTangent( layer, faces, I4 ), tangents );
    writeGeneralizedStress( generalizedStress( layer, faces.plus.stress, faces.minus.stress ),
                            state.generalizedForce,
                            state.surfaceStressPlus,
                            state.surfaceStressMinus );
  }

} // namespace Marmot::Materials
