#pragma once

#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include <vector>

namespace vela::detail {

inline bool isTransportMaterial(const Material& material)
{
    return material.ni > 0.0 || material.mun > 0.0 || material.mup > 0.0;
}

/// Build one temperature-adjusted material per mesh cell for hot-path reuse.
inline std::vector<Material> buildCellMaterials(const DeviceMesh&       mesh,
                                                const MaterialDatabase& matdb,
                                                Real                    temperature_K)
{
    std::vector<Material> materials;
    materials.reserve(mesh.numCells());
    for (Index c = 0; c < mesh.numCells(); ++c) {
        const auto& region = mesh.getRegion(mesh.getCell(c).region_id);
        materials.push_back(matdb.getMaterial(region.material, temperature_K));
    }
    return materials;
}

} // namespace vela::detail
