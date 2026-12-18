#pragma once

#include "vela/equation/CellMaterials.h"
#include "vela/physics/MobilityModel.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace vela::detail {

// Keep the signed projection until a scattering law requests a magnitude.
// Element profiles use the actual (possibly nonunit) P1 distance gradient.
inline Real normalProjection(Real x, Real y, Real nx, Real ny)
{
    return x * nx + y * ny;
}

inline Point2 parallelProjection(const Point2& field, const Point2& normal)
{
    return field - normal * normal.dot(field);
}

struct InterfaceSegment {
    Real ax;
    Real ay;
    Real bx;
    Real by;
    Real nx;
    Real ny;
    std::vector<std::string> regions;
};

inline std::vector<InterfaceSegment> surfaceSegments(
    const DeviceMesh& mesh, const std::vector<std::vector<Index>>& edgeCells,
    const MobilityModelConfig& config, const std::vector<Material>* cellMaterials)
{
    std::vector<bool> bound(config.surface.regionPairs.size(), false);
    std::vector<InterfaceSegment> interfaces;
    // Legacy surface_region can name an exposed surface on a mesh with
    // no dielectric. Prefer an actual interface whenever one exists.
    const auto& surface = config.surface;
    const bool allowExposed = !surface.surfaceRegion.empty() &&
        surface.surfaceInterface.empty() && surface.regionPairs.empty() &&
        surface.discretization == "legacy_cell_centroid";
    std::vector<InterfaceSegment> exposed;
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        const auto& adjacent = edgeCells.at(edgeId);
        const bool exterior = adjacent.size() == 1 && allowExposed;
        if (edge.length <= 1.0e-30 || (!exterior && (adjacent.size() != 2 ||
            mesh.getCell(adjacent[0]).region_id == mesh.getCell(adjacent[1]).region_id)))
            continue;
        std::vector<std::string> regions;
        for (Index adjacentCell : edgeCells.at(edgeId))
            regions.push_back(mesh.getRegion(
                mesh.getCell(adjacentCell).region_id).name);
        if (allowExposed && std::find(regions.begin(), regions.end(),
                                     surface.surfaceRegion) == regions.end())
            continue;
        // With no explicit selector, Sentaurus Enormal uses the nearest
        // semiconductor/insulator interface.  Do not treat boundaries
        // between two transport regions as surface-scattering geometry.
        if (!exterior && config.surface.surfaceInterface.empty() &&
            cellMaterials != nullptr) {
            bool hasTransport = false;
            bool hasInsulator = false;
            for (Index adjacentCell : edgeCells.at(edgeId)) {
                const Material& material = cellMaterials->at(
                    static_cast<std::size_t>(adjacentCell));
                const bool transport = material.mun > 0.0 || material.mup > 0.0;
                hasTransport = hasTransport || transport;
                hasInsulator = hasInsulator || !transport;
            }
            if (!hasTransport || !hasInsulator)
                continue;
        }
        // A configured interface is an exact physical selector, not only
        // a per-cell applicability test.  Filter the geometry candidates
        // here so internal same-region edges do not participate in the
        // nearest-interface search.  This also changes the preprocessing
        // cost from O(cells * all_edges) to O(cells * selected_interface).
        if (!config.surface.surfaceInterface.empty()) {
            if (config.surface.surfaceInterface.size() != 2)
                throw std::invalid_argument(
                    "surface mobility surface_interface must contain exactly two region names.");
            const std::string& interfaceA =
                config.surface.surfaceInterface.at(0);
            const std::string& interfaceB =
                config.surface.surfaceInterface.at(1);
            const bool hasA = std::find(
                regions.begin(), regions.end(), interfaceA) != regions.end();
            const bool hasB = std::find(
                regions.begin(), regions.end(), interfaceB) != regions.end();
            if (!hasA || !hasB)
                continue;
        }
        if (!config.surface.regionPairs.empty()) {
            bool matched = false;
            for (std::size_t i = 0; i < bound.size(); ++i) {
                const auto& pair = config.surface.regionPairs[i];
                const int side = regions[0] == pair[0] ? 0 : 1;
                if (regions[side] != pair[0] || regions[1-side] != pair[1]) continue;
                if (cellMaterials && (!isTransportMaterial(cellMaterials->at(adjacent[side])) ||
                                      isTransportMaterial(cellMaterials->at(adjacent[1-side]))))
                    throw std::invalid_argument("region_pairs requires semiconductor then insulator");
                bound[i] = true;
                matched = true;
            }
            if (!matched) continue;
        }
        const Node& a = mesh.getNode(edge.n0);
        const Node& b = mesh.getNode(edge.n1);
        (exterior ? exposed : interfaces).push_back({
            a.x, a.y, b.x, b.y,
            -(b.y - a.y) / edge.length,
             (b.x - a.x) / edge.length,
            std::move(regions)});
    }
    if (std::find(bound.begin(), bound.end(), false) != bound.end())
        throw std::invalid_argument("Unmatched surface region pair");
    if (interfaces.empty()) return exposed;
    return interfaces;
}

struct SurfaceFrame {
    Real distance = std::numeric_limits<Real>::infinity();
    Real nx = std::numeric_limits<Real>::quiet_NaN();
    Real ny = std::numeric_limits<Real>::quiet_NaN();

    void consider(const InterfaceSegment& s, Real x, Real y, bool radial)
    {
        const Real dx = s.bx - s.ax, dy = s.by - s.ay;
        const Real t = std::clamp(((x - s.ax) * dx + (y - s.ay) * dy) /
                                  (dx * dx + dy * dy), 0.0, 1.0);
        const Real rx = x - (s.ax + t * dx), ry = y - (s.ay + t * dy);
        const Real d = std::hypot(rx, ry);
        if (!(d < distance)) return;
        distance = d;
        // The IAL distance gradient beyond a finite segment is radial.
        nx = radial && d > 0.0 ? rx / d : s.nx;
        ny = radial && d > 0.0 ? ry / d : s.ny;
    }
};

} // namespace vela::detail
