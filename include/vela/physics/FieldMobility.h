#pragma once

#include "vela/physics/MobilityModel.h"
#include <cmath>

namespace vela::detail {

// Scalar Canali law in the active units. Model entry points own parameter
// validation and decide whether to bypass the law at a zero drive.
// Element-specific cutoffs and differentiated arithmetic remain separate.
inline Real canaliMobility(Real mobility, Real fieldMagnitude,
                           const FieldMobilityParameters& params)
{
    const Real ratio = mobility * fieldMagnitude / params.saturationVelocity;
    return mobility / std::pow(1.0 + std::pow(ratio, params.beta), 1.0 / params.beta);
}

inline Real applyFieldMobilityLimit(
    Real lowFieldMobility,
    Real electricField,
    const FieldMobilityParameters& params)
{
    if (lowFieldMobility <= 0.0)
        return 0.0;
    const Real field = std::abs(electricField);
    if (field <= 0.0)
        return lowFieldMobility;
    return canaliMobility(lowFieldMobility, field, params);
}

} // namespace vela::detail
