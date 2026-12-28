#pragma once

#include "vela/equation/CellMaterials.h"
#include "vela/equation/RegionalRecombination.h"
#include "vela/io/VtuWriter.h"
#include <algorithm>
#include <numeric>

namespace vela {

/// Preserve a single PointData array only for a law defined across the mesh.
/// A subset or differing source laws use sorted, region-local vertex arrays.
class RegionalFields {
public:
    template<class Active>
    RegionalFields(const DeviceMesh& mesh, const std::vector<Material>& materials,
                   const RecombinationModelConfig& config, Active active)
        : local_(mesh, config)
    {
        bool global = local_.empty();
        std::vector<bool> covered(mesh.numNodes());
        for (const auto& cell : mesh.cells()) {
            const auto& region = mesh.getRegion(cell.region_id);
            if (!detail::isTransportMaterial(materials.at(cell.id)) || !active(region)) {
                global = false;
                continue;
            }
            for (const auto node : cell.node_ids)
                covered.at(node) = true;
        }
        if (global && std::find(covered.begin(), covered.end(), false) == covered.end()) {
            regions_.push_back({0, std::vector<Index>(mesh.numNodes())});
            std::iota(regions_.front().nodes.begin(), regions_.front().nodes.end(), Index{0});
            pointData_ = true;
            return;
        }
        for (const auto& region : mesh.regions()) {
            if (!active(region)) continue;
            std::vector<Index> nodes;
            for (const auto id : region.cell_ids) {
                if (!detail::isTransportMaterial(materials.at(id))) continue;
                const auto& ids = mesh.getCell(id).node_ids;
                nodes.insert(nodes.end(), ids.begin(), ids.end());
            }
            if (nodes.empty()) continue;
            std::sort(nodes.begin(), nodes.end());
            nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
            regions_.push_back({region.id, std::move(nodes)});
        }
    }

    template<class Enabled, class Value>
    void publish(VtuWriter& writer, TdrFieldSelection& fields, const RecombinationModel& base,
                 const std::string& name, Enabled enabled, Value value) const
    {
        if (!fields.wantsScalar(name)) return;
        const auto& unit = tdrFieldSpec(name)->unit;
        for (const auto& [region, nodes] : regions_) {
            const auto& model = local_.empty() ? base : local_.model(region);
            if (!enabled(model)) continue;
            std::vector<Real> values;
            values.reserve(nodes.size());
            for (const auto i : nodes)
                values.push_back(static_cast<Real>(value(model, i, region)));
            if (pointData_) writer.addPointScalar(name, unit, values);
            else writer.addRegionScalar(region, name, unit, std::move(values));
            fields.markProvided(name, false);
        }
    }

    Real nodeVolume(Index region, Index node, const DeviceMesh& mesh) const
    {
        for (const auto& share : local_.shares(node))
            if (share.region == region) return share.fraction * mesh.getNode(node).volume;
        throw std::invalid_argument("Missing regional source volume");
    }

    template<class Lifetime>
    void lifetimes(VtuWriter& writer, TdrFieldSelection& fields,
                   const RecombinationModel& base, Lifetime lifetime) const
    {
        for (const auto name : {"eLifetime", "hLifetime"})
            publish(writer, fields, base, name, [](const auto& model) { return model.srhEnabled(); },
                    [&](const auto& model, Index i, Index) { return lifetime(model, i)[name[0] == 'h']; });
    }

private:
    struct Vertices { Index region; std::vector<Index> nodes; };
    detail::RegionalRecombination local_;
    bool pointData_ = false;
    std::vector<Vertices> regions_;
};

} // namespace vela
