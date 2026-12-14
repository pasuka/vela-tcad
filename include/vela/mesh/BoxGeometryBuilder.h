#pragma once

#include "vela/core/Types.h"
#include <array>
#include <vector>

namespace vela {

class DeviceMesh;
struct Cell;
struct Node;

// tan(1e-10 degrees). Keep the SDevice mesh import predicate in sync.
inline constexpr Real kRightAngleCotangentTolerance = 1.7453292519943296e-12;

inline constexpr Real clampNearRightCotangent(Real cotangent)
{
    return cotangent >= -kRightAngleCotangentTolerance &&
           cotangent <= kRightAngleCotangentTolerance ? 0.0 : cotangent;
}

/**
 * @brief Diagnostics gathered while computing box-method mesh geometry.
 */
struct GeometryBuildReport {
    Index totalCells = 0;
    Index degenerateCells = 0;
    Index negativeCotangentCount = 0;
    Index fallbackCount = 0;
    Index edgeAggregationRepairCount = 0;
    Index aggregatedNegativeEdgeCount = 0;
    Index clampedCotangentCount = 0;
    Real minAngleDegrees = 0.0;
    Real maxAngleDegrees = 0.0;
    Real minEdgeLength = 0.0;
    Real nodeVolumeSum = 0.0;
    Index transferredCellBoxEdges = 0;
};

/**
 * @brief Builds 2-D box-method geometric coefficients for Tri3 meshes.
 *
 * Node control-volume areas are computed with a barycentric control volume
 * (one third of each adjacent triangle area). Edge couplings use the
 * cotangent formula with an optional positive barycentric fallback for
 * obtuse/invalid local contributions.
 */
class BoxGeometryBuilder {
public:
    enum class PoissonPermittivityPolicy { LegacyAverage, CellMaterial };
    enum class CellBoxPolicy { LegacyPositive, DelaunayTransfer, AverageIntersection };

    // Dimensionless d/l, ordered along (0,1), (1,2), (2,0).
    // Node identity guards against accidentally reusing a reordered mesh.
    struct PoissonCellEdgeCoefficients {
        std::array<Index, 3> nodeIds{};
        std::array<Real, 3> coefficients{};
    };
    enum class NodeVolumePolicy {
        Barycentric,
        MixedVoronoi,
    };

    enum class EdgeCouplingPolicy {
        LocalPositiveFallback,
        AssembledDelaunayFallback,
    };

    struct Options {
        bool fallbackNegativeCotangent = true;
        bool warnOnNegativeCotangent = false;
        bool requireNonObtuse = false;
        NodeVolumePolicy nodeVolumePolicy = NodeVolumePolicy::Barycentric;
        EdgeCouplingPolicy edgeCouplingPolicy = EdgeCouplingPolicy::LocalPositiveFallback;
        PoissonPermittivityPolicy poissonPermittivityPolicy =
            PoissonPermittivityPolicy::LegacyAverage;
        std::vector<PoissonCellEdgeCoefficients> poissonCellEdgeCoefficients;
        CellBoxPolicy cellBoxPolicy = CellBoxPolicy::LegacyPositive;
    };

    static Real triangleArea(const Node& a, const Node& b, const Node& c);
    /// Exactly the local mixed-Voronoi shares used by buildWithReport.
    static std::array<Real,3> mixedVoronoiVertexVolumes(const DeviceMesh& mesh,const Cell& cell);
    static std::array<Real,3> clippedVoronoiVertexVolumes(const DeviceMesh& mesh, const Cell& cell);
    /// Signed circumcentric shares; callers must qualify assembled nodal measures.
    static std::array<Real,3> circumcentricVertexVolumes(const DeviceMesh& mesh,const Cell& cell);
    static void build(DeviceMesh& mesh);
    static void build(DeviceMesh& mesh, const Options& options);
    static GeometryBuildReport buildWithReport(DeviceMesh& mesh);
    static GeometryBuildReport buildWithReport(DeviceMesh& mesh, const Options& options);

private:
    static Real triangleArea(const DeviceMesh& mesh, const Cell& cell);
};

} // namespace vela
