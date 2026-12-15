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

#include "Marmot/MarmotInterfaceLayerMaterialHypoElastic.h"

#include "Marmot/MarmotInterfaceMaterialHelperFunctions.h"
#include "Marmot/MarmotUtils.h"

namespace Marmot::Materials {

  InterfaceLayerMaterialHypoElastic::InterfaceLayerMaterialHypoElastic( const double* matProperties_,
                                                                        int           nMaterialProperties_,
                                                                        int           materialNumber_ )
    : materialNumber( materialNumber_ ),
      materialProperties( matProperties_, matProperties_ + nMaterialProperties_ ),
      nMaterialProperties( nMaterialProperties_ ),
      h( Marmot::Utilities::checkedMaterialProperty( matProperties_, nMaterialProperties_, 2 ) ),
      baseMaterialProperties(
        InterfaceMaterialHelperFunctions::baseMaterialProperties( matProperties_, nMaterialProperties_ ) )
  {
  }

} // namespace Marmot::Materials
