#pragma once

#include "vela/core/Types.h"
#include <algorithm>
#include <cmath>

namespace vela::dg_detail {

inline Real safeExponential(Real argument)
{
    constexpr Real limit = 700.0;
    return std::exp(std::clamp(argument, -limit, limit));
}

inline Real safeExponentialMinusOne(Real argument)
{
    constexpr Real limit = 700.0;
    return std::expm1(std::clamp(argument, -limit, limit));
}

// GSS Eq. 9.128 in Vela's w=-Phi convention. For h=(w_j-w_i)/2,
// the decaying direction retains the exponential while the growing
// direction uses Wettstein's second-order branch to avoid overflow.
inline Real gssFittedJump(Real h)
{
    return h < 0.0 ? safeExponentialMinusOne(h) : h + 0.5 * h * h;
}

inline Real gssFittedJumpDerivative(Real h)
{
    return h < 0.0 ? safeExponential(h) : 1.0 + h;
}

} // namespace vela::dg_detail
