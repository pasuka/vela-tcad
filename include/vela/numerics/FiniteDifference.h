#pragma once

#include "vela/core/Types.h"
#include <algorithm>

namespace vela::detail {

inline Real physicalPotentialCentralDifferenceStep(
    Real physicalValue, Real potentialScale, Real relativeStep)
{
    return relativeStep * std::max(potentialScale, std::abs(physicalValue));
}

} // namespace vela::detail
