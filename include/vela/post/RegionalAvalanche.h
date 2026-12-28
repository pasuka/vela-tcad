#pragma once

#include "vela/equation/EdgeAvalanche.h"
#include <map>

namespace vela::detail {

/// Split each endpoint's existing SG integral by the same area-weighted
/// coefficient as the edge law. Preserve the directional carrier split.
/// Only the qualified regional density-gradient operator has this support.
inline std::map<std::pair<Index, Index>, Real> regionalAvalancheIntegrals(
    const DeviceMesh& mesh, const std::vector<std::vector<Index>>& edgeCells,
    const ImpactIonizationModelConfig& config, const ImpactIonizationModel& parent,
    const std::vector<SgEdgeCurrentAvalancheSourceRecord>& records)
{
    if (config.sourceVolumePolicy != "genius_truncated" || config.sourceVolumeFactor != 0 ||
        config.sourceMappingMode != "node_F_node_alpha_node_G" || config.currentApproximation != "density_gradient")
        throw std::invalid_argument("Unsupported regional avalanche output support");
    std::map<std::pair<Index, Index>, Real> result;
    for (const auto& edge : records) {
        if (edge.edgeSourceIntegral == 0.) continue;
        const auto total = geniusTruncatedEdgeSourceVolume(edgeCells, mesh, edge.edgeId);
        if (!(total > 0.)) throw std::invalid_argument("Missing regional avalanche edge volume");
        for (Index id : edgeCells.at(edge.edgeId)) {
            const auto& cell = mesh.getCell(id);
            const auto& law = cellIonizationLaw(config, parent, mesh, cell);
            const auto fraction = geniusTri3TruncatedPartialVolumeWithEdge(mesh, cell, edge.node0, edge.node1) / total;
            const auto n = edge.electronAlpha > 0. ?
                fraction * law.electronCoefficient(edge.electronImpactField) / edge.electronAlpha : 0.;
            const auto p = edge.holeAlpha > 0. ?
                fraction * law.holeCoefficient(edge.holeImpactField) / edge.holeAlpha : 0.;
            result[{cell.region_id, edge.node0}] +=
                n * edge.electronNode0SourceIntegral + p * edge.holeNode0SourceIntegral;
            result[{cell.region_id, edge.node1}] +=
                n * edge.electronNode1SourceIntegral + p * edge.holeNode1SourceIntegral;
        }
    }
    return result;
}

} // namespace vela::detail
