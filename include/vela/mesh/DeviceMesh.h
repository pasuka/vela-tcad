#pragma once

#include "vela/mesh/MeshEntity.h"
#include "vela/core/ArithmeticPrecision.h"
#include <optional>
#include <utility>
#include "vela/mesh/BoxGeometryBuilder.h"
#include <vector>
#include <unordered_map>
#include <string>
#include <stdexcept>

namespace vela {

/**
 * @brief Container for the 2-D device mesh.
 *
 * Stores nodes, cells, edges, regions and contacts.
 * Edges are not stored explicitly in the input; call buildEdges() after
 * all nodes and cells have been added to generate them automatically.
 */
class DeviceMesh {
public:
    DeviceMesh() = default;

    // Geometry omitted by ideal-conductor projection. Vertex indices extend
    // the active node array. This data never contributes solver unknowns.
    struct FieldGeometry {
        std::vector<Point2> extraNodes;
        std::vector<std::array<Index, 3>> extraTriangles;
    };
    const FieldGeometry& fieldGeometry() const { return fieldGeometry_; }
    void setFieldGeometry(FieldGeometry geometry) { fieldGeometry_ = std::move(geometry); }

    // ------------------------------------------------------------------
    // Population helpers
    // ------------------------------------------------------------------
    using ArithmeticPoint = std::array<ArithmeticReal, 2>;
    void addNode(const Node& node);
    void addNode(const Node& node, ArithmeticPoint coordinates);
    void addCell   (const Cell&    cell);
    void addRegion (const Region&  region);
    void addContact(const Contact& contact);

    /**
     * @brief Generate unique edges, compute edge lengths, and build box geometry.
     *
     * Must be called after all nodes and cells have been added.
     */
    void buildEdges();

    /**
     * @brief Compute node control volumes and edge coupling lengths.
     *
     * Uses 2-D Tri3 barycentric node volumes and cotangent box edge
     * couplings. buildEdges() also invokes this after generating edges.
     */
    void buildBoxGeometry();
    void buildBoxGeometry(const BoxGeometryBuilder::Options& options);

    /// Install an explicit carrier-transport-only edge coupling. The
    /// electrostatic box coupling remains unchanged.
    void setTransportCouple(Index edgeId, Real couple);
    void clearTransportCoupleOverrides();

    /// Install an explicit electrostatic edge coupling. Carrier transport
    /// remains on its independent override when one has already been set.
    void setPoissonCouple(Index edgeId, Real couple);

    // ------------------------------------------------------------------
    // Queries
    // ------------------------------------------------------------------
    Index numNodes()    const { return nodes_.size();    }
    Index numEdges()    const { return edges_.size();    }
    Index numCells()    const { return cells_.size();    }
    Index numRegions()  const { return regions_.size();  }
    Index numContacts() const { return contacts_.size(); }

    const Node&    getNode   (Index id) const;
    bool hasDecimalCoordinates(Index id) const;
    ArithmeticPoint arithmeticCoordinates(Index id) const;
    ArithmeticReal arithmeticEdgeLength(Index edgeId) const;
    const Edge&    getEdge   (Index id) const;
    const Cell&    getCell   (Index id) const;
    const Region&  getRegion (Index id) const;
    const Contact& getContact(Index id) const;
    const GeometryBuildReport& lastGeometryBuildReport() const { return lastGeometryBuildReport_; }
    BoxGeometryBuilder::PoissonPermittivityPolicy poissonPermittivityPolicy() const
    { return poissonPermittivityPolicy_; }
    const std::array<Real, 3>& poissonCellEdgeCoefficients(Index cell) const
    { return poissonCellEdgeCoefficients_.at(cell); }

    // Accessors to full collections (read-only)
    const std::vector<Node>&    nodes()    const { return nodes_;    }
    const std::vector<Edge>&    edges()    const { return edges_;    }
    const std::vector<Cell>&    cells()    const { return cells_;    }
    const std::vector<std::vector<Index>>& edgeCells() const { return edgeCells_; }
    const std::vector<Region>&  regions()  const { return regions_;  }
    const std::vector<Contact>& contacts() const { return contacts_; }

private:
    friend class BoxGeometryBuilder;
    FieldGeometry fieldGeometry_;

    void buildEdgesOnly();

    std::vector<Node>    nodes_;
    // Allocated only when an input supplies coordinates in decimal form.
    std::vector<std::optional<ArithmeticPoint>> decimalCoordinates_;
    std::vector<Edge>    edges_;
    std::vector<std::vector<Index>> edgeCells_;
    std::vector<Cell>    cells_;
    std::vector<Region>  regions_;
    std::vector<Contact> contacts_;
    GeometryBuildReport lastGeometryBuildReport_;
    BoxGeometryBuilder::PoissonPermittivityPolicy poissonPermittivityPolicy_ =
        BoxGeometryBuilder::PoissonPermittivityPolicy::LegacyAverage;
    std::vector<std::array<Real, 3>> poissonCellEdgeCoefficients_;
};

} // namespace vela
