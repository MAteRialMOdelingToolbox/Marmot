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
 * @file MarmotInterfaceLayerMaterialHypoElastic.h
 * @brief Common base of the hypoelastic interface materials: a layer of thickness h on a registered bulk material.
 */
#pragma once

#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotStateHelpers.h"

#include <vector>

namespace Marmot::Materials {

  /**
   * @brief Interface layer of thickness h on a registered hypoelastic bulk material.
   *
   * The material properties of every interface material are [E, nu, h, properties of the base material...]. This
   * class keeps them, the thickness h and the properties [E, nu, ...] handed to the base materials, together with the
   * layout of the state variables and the characteristic element length. How many base materials the layer carries,
   * and how they are evaluated, is up to the derived material: InterfaceMaterialHypoElastic has one,
   * TwoFaceInterfaceMaterialHypoElastic one per face.
   */
  class InterfaceLayerMaterialHypoElastic {

  public:
    using Tensor3d    = Marmot::Math::Tensors::FastorTensors::Tensor3d;    ///< first order tensor in 3D
    using Tensor33d   = Marmot::Math::Tensors::FastorTensors::Tensor33d;   ///< second order tensor in 3D
    using Tensor333d  = Marmot::Math::Tensors::FastorTensors::Tensor333d;  ///< third order tensor in 3D
    using Tensor3333d = Marmot::Math::Tensors::FastorTensors::Tensor3333d; ///< fourth order tensor in 3D
    using Tensor6d  = Marmot::Math::Tensors::FastorTensors::Tensor6d;  ///< vector of six components, one block per side
    using Tensor18d = Marmot::Math::Tensors::FastorTensors::Tensor18d; ///< vector of 18 components, one block per side

    /// Time at the beginning of the increment and time increment.
    struct TimeIncrement {
      double timeOld; ///< time at the beginning of the increment
      double dT;      ///< time increment
    };

    /// number of the material
    const int materialNumber;

    /// Layout of the state variables
    Marmot::Utilities::StateLayoutDynamic stateLayout;

    /// Characteristic element length
    double characteristicElementLength = 0.0;

    /// @return the thickness h of the interface layer
    double getInterfaceThickness() const { return h; }

  protected:
    const std::vector< double > materialProperties; ///< material properties [E, nu, h, properties of the base
                                                    ///< material...], a copy owned by the material
    const int             nMaterialProperties;      ///< number of material properties
    const double          h;                        ///< thickness of the interface layer, the third material property
    std::vector< double > baseMaterialProperties;   ///< properties [E, nu, ...] handed to the base materials

    /**
     * @brief Keep the material properties and split off the thickness.
     *
     * @param[in] matProperties_ material properties [E, nu, h, properties of the base material...]
     * @param[in] nMaterialProperties_ number of material properties, at least three
     * @param[in] materialNumber_ number of the material
     *
     * @throws std::invalid_argument if fewer than three properties are given
     */
    InterfaceLayerMaterialHypoElastic( const double* matProperties_, int nMaterialProperties_, int materialNumber_ );

    /// Destroyed only through the derived materials.
    ~InterfaceLayerMaterialHypoElastic() = default;
  };

} // namespace Marmot::Materials
