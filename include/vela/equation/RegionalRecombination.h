#pragma once

#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/RecombinationModel.h"

namespace vela::detail {

/// A shared node has one electrical state but may have several source laws.
/// Weights are fractions of its continuity control volume, never lifetimes.
class RegionalRecombination {
public:
    struct Share {
        Index region;
        Real fraction;
    };

    RegionalRecombination(const DeviceMesh& mesh, const RecombinationModelConfig& config);
    bool empty() const { return models_.empty(); }
    const RecombinationModel& model(Index region) const { return models_.at(region); }
    const std::vector<Share>& shares(Index node) const { return shares_.at(node); }

    Real localRate(Index node, const RecombinationModel& fallback,
                   const RecombinationPoint& point,
                   const GeneralizedSrhCarrierState* srh = nullptr,
                   const GeneralizedSrhCarrierState* auger = nullptr) const;

private:
    std::vector<RecombinationModel> models_;
    std::vector<std::vector<Share>> shares_;
};

} // namespace vela::detail
