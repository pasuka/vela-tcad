#pragma once

#include "vela/core/UnitScaling.h"
#include "vela/material/Material.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/BandToBandTunnelingModel.h"
#include <vector>

namespace vela::detail {

Real bandToBandGenerationRateInternal(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem& unitSystem,
    Real electricFieldInternal);

/**
 * Integrate local BTBT generation over semiconductor triangles and lump one
 * third of each cell source to its vertices.  Computing the field per
 * semiconductor cell is important at shared Si/oxide nodes: an unrestricted
 * nodal least-squares gradient mixes the oxide field into a silicon-only
 * material model and can exponentially over-predict E2 generation.
 */
std::vector<Real> bandToBandGenerationNodeSourceIntegrals(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem&       unitSystem,
    const DeviceMesh&               mesh,
    const std::vector<Material>&    cellMaterials,
    const VectorXd&                 psi,
    Real                            fieldFactor);

} // namespace vela::detail
