#pragma once

#include <algorithm>
#include <cmath>

namespace vela {

template<class Scalar>
struct ContinuityClosureMetric {
    Scalar mismatch, scale, ratio;
    bool relative, satisfied;
};

template<class Scalar>
ContinuityClosureMetric<Scalar> evaluateContinuityClosureMetric(
    Scalar flux, Scalar source, Scalar sourceFloor, Scalar relativeTolerance, Scalar absoluteTolerance)
{
    const auto mismatch = flux - source;
    const auto physicalScale = std::max(std::abs(flux), std::abs(source));
    const auto scale = std::max(physicalScale, sourceFloor);
    const bool relative = physicalScale >= sourceFloor;
    const auto ratio = scale > 0 ? std::abs(mismatch) / scale : Scalar{0};
    const bool satisfied = std::isfinite(flux) && std::isfinite(source) &&
        (relative ? ratio <= relativeTolerance : std::abs(mismatch) <= absoluteTolerance);
    return {mismatch, scale, ratio, relative, satisfied};
}

} // namespace vela
