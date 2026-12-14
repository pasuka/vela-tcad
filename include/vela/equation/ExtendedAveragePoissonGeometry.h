#pragma once

#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/equation/PoissonChargeVolume.h"

namespace vela {

// Physical AverageBox edge stiffness [F/m] and selected charge area in
// internal length units squared.
struct ExtendedAveragePoissonGeometry {
    std::vector<long double> edgeStiffness, chargeVolumes;
    long double permittivityReference_F_per_m;
    PoissonChargeVolumePolicy chargePolicy = PoissonChargeVolumePolicy::MaterialLocalBox;
};

using ExtendedPermittivities = std::unordered_map<std::string, long double>;
ExtendedPermittivities readExtendedPermittivities(
    const std::string& materialsFile, const MaterialDatabase& database);

ExtendedAveragePoissonGeometry buildExtendedAveragePoissonGeometry(
    const DeviceMesh& mesh, const MaterialDatabase& database, long double temperature_K);
ExtendedAveragePoissonGeometry buildExtendedAveragePoissonGeometry(
    const DeviceMesh& mesh, const MaterialDatabase& database, long double temperature_K,
    const ExtendedPermittivities& permittivities,
    PoissonChargeVolumePolicy chargePolicy = PoissonChargeVolumePolicy::MaterialLocalBox);

} // namespace vela
