#pragma once

#include "vela/core/Types.h"
#include <cmath>
#include <limits>
#include <string>

namespace vela {

// An outer audit can demote a configured gate, never promote an inactive one.
inline std::string effectiveGateMode(const std::string& configured, bool enforce) {
    return configured=="enforce" && !enforce ? "report" : configured;
}

struct PopulationRhsConvergence {
    bool enabled=false;
    Real minimum=1e-5, minimumFactor=1e-5;
    Real growth=std::numeric_limits<Real>::infinity();
    Real maximumQ=std::numeric_limits<Real>::infinity();
    Real updateMaximum=std::numeric_limits<Real>::infinity();
    Real updateGrowth=std::numeric_limits<Real>::infinity();
    bool requireBoth=false, checkAfterUpdate=false;
};

struct PopulationStopDecision {
    std::string reason, failure;
};

inline PopulationStopDecision populationStop(const PopulationRhsConvergence& c,
        Real rhs, Real error, Real lastRhs, Real lastError) {
    const bool mapped=std::isfinite(rhs) && rhs>=0.;
    const bool valid=std::isfinite(error) && error>=0.;
    if(c.enabled) {
        if(!mapped)return {"","native_rhs_mapping_unavailable"};
        if(rhs>c.maximumQ)return {"","native_rhs_max_q"};
        if(std::isfinite(lastRhs) && std::isfinite(c.growth) && rhs>lastRhs*c.growth)
            return {"","native_rhs_factor"};
        if(valid && error>c.updateMaximum)return {"","native_update_max"};
        if(valid && std::isfinite(lastError) && std::isfinite(c.updateGrowth) &&
           error>lastError*c.updateGrowth)return {"","native_update_increase"};
    }
    const bool update=valid && error<1.;
    const bool residual=mapped && rhs<c.minimum;
    if(update && residual)return {"native_approx_both",{}};
    if(c.requireBoth) {
        if(residual && rhs<c.minimum*c.minimumFactor)return {"native_approx_rhs_floor",{}};
        return {};
    }
    if(update)return {"native_approx_update",{}};
    if(residual)return {"native_approx_mapped_rhs",{}};
    return {};
}
} // namespace vela
