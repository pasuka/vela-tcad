#pragma once

#include "vela/core/Types.h"
#include "vela/core/PhysicalConstants.h"

namespace vela {

struct PoissonNodeVolumes {
    Real electron, hole, dopant;

    // The same signed integrals act on a density or its tangent. Keep the
    // original multiply order, and scale the combined psi tangent only once.
    Real electronCharge(Real n, Real area = 1.0) const {
        return constants::q * n * electron * area;
    }
    Real holeCharge(Real p, Real area = 1.0) const {
        return -constants::q * p * hole * area;
    }
    Real dopantCharge(Real net, Real area) const {
        return -constants::q * net * dopant * area;
    }
};


/// Control-volume contract for semiconductor mobile and ionized-dopant charge
/// in the Poisson equation.  The legacy global policy uses the full geometric
/// node volume, including adjacent dielectric cells at a conforming interface.
enum class PoissonChargeVolumePolicy {
    Global,
    MaterialLocalBarycentric,
    MaterialLocalMixedVoronoi,
    MaterialLocalCircumcentric,
    MaterialLocalBox,
};

inline const char* poissonChargeVolumePolicyName(
    PoissonChargeVolumePolicy policy)
{
    switch (policy) {
        case PoissonChargeVolumePolicy::Global:
            return "global";
        case PoissonChargeVolumePolicy::MaterialLocalBarycentric:
            return "material_local";
    case PoissonChargeVolumePolicy::MaterialLocalMixedVoronoi:
        return "material_local_mixed_voronoi";
    case PoissonChargeVolumePolicy::MaterialLocalBox:
        return "material_local_box";
    case PoissonChargeVolumePolicy::MaterialLocalCircumcentric:
        return "material_local_circumcentric";
    }
    return "unknown";
}

} // namespace vela
