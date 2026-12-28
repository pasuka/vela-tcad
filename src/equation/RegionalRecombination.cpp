#include "vela/equation/RegionalRecombination.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vela::detail {

RegionalRecombination::RegionalRecombination(
    const DeviceMesh& mesh, const RecombinationModelConfig& config)
{
    if (config.regions.empty()) return;
    if (config.volumePolicy != "legacy_node" || !config.activeMaterials.empty())
        throw std::invalid_argument("Regional sources require barycentric silicon volumes");

    RecombinationModelConfig base = config;
    base.regions.clear();
    base.regionalArithmetic = true;
    for (const auto& [name, law] : config.regions) {
        const auto count = std::count_if(mesh.regions().begin(), mesh.regions().end(),
            [&](const Region& r) { return r.name == name; });
        if (count != 1)
            throw std::invalid_argument("Unknown or ambiguous recombination region: " + name);
    }
    for (const auto& region : mesh.regions()) {
        if (region.material != "Si")
            throw std::invalid_argument("Regional sources require a silicon-only mesh");
        auto local = base;
        if (const auto it = config.regions.find(region.name); it != config.regions.end()) {
            const auto& law = it->second;
            local.mechanisms = law.mechanisms;
            local.taun = law.taun;
            local.taup = law.taup;
            local.srhDopingDependence = law.srhDopingDependence;
            local.augerCn = law.augerCn;
            local.augerCp = law.augerCp;
        }
        models_.emplace_back(std::move(local));
    }
    shares_.resize(mesh.numNodes());
    for (const auto& cell : mesh.cells()) {
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
            throw std::invalid_argument("Regional sources require Tri3 cells");
        const auto& a = mesh.getNode(cell.node_ids[0]);
        const auto& b = mesh.getNode(cell.node_ids[1]);
        const auto& c = mesh.getNode(cell.node_ids[2]);
        const Real third = std::abs((b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x)) / 6;
        for (int k = 0; k < 3; ++k) {
            auto& terms = shares_.at(cell.node_ids[k]);
            auto it = std::find_if(terms.begin(), terms.end(),
                [&](const Share& term) { return term.region == cell.region_id; });
            if (it == terms.end()) terms.push_back({cell.region_id, third});
            else it->fraction += third;
        }
    }
    for (Index i = 0; i < mesh.numNodes(); ++i) {
        Real total = 0;
        for (const Share& term : shares_[i]) total += term.fraction;
        if (!(total > 0) || !std::isfinite(total) ||
            std::abs(total - mesh.getNode(i).volume) > total * 1.e-10)
            throw std::invalid_argument("Regional source shares disagree with node volumes");
        for (Share& term : shares_[i]) term.fraction /= total;
    }
}

Real RegionalRecombination::localRate(
    Index node, const RecombinationModel& fallback, const RecombinationPoint& point,
    const GeneralizedSrhCarrierState* srh, const GeneralizedSrhCarrierState* auger) const
{
    if (empty()) return fallback.localRate(point, srh, auger);
    return integrate<1>(node, [&](const auto& law) {
        return std::array{law.localRate(point, srh, auger)};
    })[0];
}

} // namespace vela::detail
