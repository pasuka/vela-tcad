#include "vela/equation/BandToBandSource.h"
#include "vela/equation/CellMaterials.h"
#include "vela/discretization/CellScalarGradient.h"
#include <cmath>
#include <unordered_set>

namespace vela::detail {

Real bandToBandGenerationRateInternal(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem& unitSystem,
    Real electricFieldInternal)
{
    const Real field_V_per_m =
        unitSystem.internalElectricFieldToVPerM(electricFieldInternal);
    const Real generation_m3_per_s = model.generationRate(field_V_per_m);
    return unitSystem.m3ToInternalConcentration(generation_m3_per_s);
}

/**
 * Integrate local BTBT generation over semiconductor triangles and lump one
 * third of each cell source to its vertices.  Computing the field per
 * semiconductor cell is important at shared Si/oxide nodes: an unrestricted
 * nodal least-squares gradient mixes the oxide field into a silicon-only
 * material model and can exponentially over-predict E2 generation.
 */
std::vector<Real> bandToBandGenerationNodeSourceIntegrals(
    const BandToBandTunnelingModel& model,
    const PhysicalUnitSystem&       unitSystem,
    const DeviceMesh&               mesh,
    const std::vector<Material>&    cellMaterials,
    const VectorXd&                 psi,
    Real                            fieldFactor)
{
    std::vector<Real> sources(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    if (!model.enabled())
        return sources;

    const CellScalarGradientCache gradients = computeCellScalarGradientCache(
        mesh, [&](Index node) { return psi(static_cast<int>(node)); });
    if (model.config().sourceIntegration == "transport_node_lumped") {
        std::vector<std::unordered_set<Index>> transportNeighbors(mesh.numNodes());
        std::vector<std::vector<Index>> transportNodeCells(mesh.numNodes());
        std::vector<Real> transportNodeAreas(mesh.numNodes(), 0.0);

        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId]) ||
                cellId >= gradients.valid.size() || !gradients.valid[cellId] ||
                gradients.areas[cellId] <= 0.0) {
                continue;
            }
            const Cell& cell = mesh.getCell(cellId);
            if (cell.node_ids.empty())
                continue;
            const Real lumpedArea = gradients.areas[cellId] /
                static_cast<Real>(cell.node_ids.size());
            for (const Index node : cell.node_ids) {
                transportNodeCells[node].push_back(cellId);
                transportNodeAreas[node] += lumpedArea;
                for (const Index neighbor : cell.node_ids) {
                    if (neighbor != node)
                        transportNeighbors[node].insert(neighbor);
                }
            }
        }

        for (Index nodeId = 0; nodeId < mesh.numNodes(); ++nodeId) {
            if (transportNodeAreas[nodeId] <= 0.0)
                continue;
            const Node& center = mesh.getNode(nodeId);
            const Real centerValue = psi(static_cast<int>(nodeId));
            Real sxx = 0.0;
            Real sxy = 0.0;
            Real syy = 0.0;
            Real sxv = 0.0;
            Real syv = 0.0;
            for (const Index neighborId : transportNeighbors[nodeId]) {
                const Node& neighbor = mesh.getNode(neighborId);
                const Real dx = neighbor.x - center.x;
                const Real dy = neighbor.y - center.y;
                const Real distance = std::hypot(dx, dy);
                if (distance <= 1.0e-30)
                    continue;
                const Real weight = 1.0 / distance;
                const Real dv = psi(static_cast<int>(neighborId)) - centerValue;
                sxx += weight * dx * dx;
                sxy += weight * dx * dy;
                syy += weight * dy * dy;
                sxv += weight * dx * dv;
                syv += weight * dy * dv;
            }

            Point2 gradient = Point2::Zero();
            const Real det = sxx * syy - sxy * sxy;
            if (std::abs(det) > 1.0e-60) {
                gradient.x() = (sxv * syy - syv * sxy) / det;
                gradient.y() = (sxx * syv - sxy * sxv) / det;
            } else {
                Real totalArea = 0.0;
                for (const Index cellId : transportNodeCells[nodeId]) {
                    const Real area = gradients.areas[cellId];
                    gradient += area * gradients.gradients[cellId];
                    totalArea += area;
                }
                if (totalArea > 0.0)
                    gradient /= totalArea;
            }
            const Real generation = bandToBandGenerationRateInternal(
                model, unitSystem, gradient.norm() * fieldFactor);
            sources[nodeId] = generation * transportNodeAreas[nodeId];
        }
        return sources;
    }

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId]) ||
            cellId >= gradients.valid.size() || !gradients.valid[cellId]) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty() || gradients.areas[cellId] <= 0.0)
            continue;
        const Real generation = bandToBandGenerationRateInternal(
            model, unitSystem, gradients.gradients[cellId].norm() * fieldFactor);
        const Real lumped = generation * gradients.areas[cellId] /
            static_cast<Real>(cell.node_ids.size());
        for (Index node : cell.node_ids)
            sources[node] += lumped;
    }
    return sources;
}

} // namespace vela::detail
