#pragma once

#include "vela/equation/AvalancheGeometry.h"
#include "vela/discretization/CellScalarGradient.h"
#include "vela/discretization/EdgeSource.h"
#include "vela/mesh/ContactCell.h"
#include "vela/physics/MobilityModel.h"
#include <algorithm>
#include <limits>
#include <unordered_set>

namespace vela::detail {

/// Return a per-node Sentaurus-like cell-gradient electric-field magnitude [V/m].
inline std::vector<Real> computeNodeElectricFields(const VectorXd& psi, const DeviceMesh& mesh, Real fieldFactor = 1.0);


inline bool cellTouchesContact(const DeviceMesh& mesh, const Cell& cell)
{
    for (const Contact& contact : mesh.contacts()) {
        for (Index contactNode : contact.node_ids) {
            for (Index cellNode : cell.node_ids) {
                if (contactNode == cellNode)
                    return true;
            }
        }
    }
    return false;
}

inline bool cellTouchesContactBoundaryFace(
    const DeviceMesh& mesh,
    const Cell& cell)
{
    for (const Contact& contact : mesh.contacts()) {
        std::size_t contactVertexCount = 0;
        for (Index cellNode : cell.node_ids) {
            for (Index contactNode : contact.node_ids) {
                if (cellNode == contactNode) {
                    ++contactVertexCount;
                    break;
                }
            }
        }
        if (contactVertexCount >= 2)
            return true;
    }
    return false;
}

struct ContactBoundaryFaceGeometry {
    std::array<std::size_t, 2> faceLocalNodes{};
    std::size_t oppositeLocalNode = 0;
    Point2 unitNormal = Point2::Zero();
    Point2 faceMidpoint = Point2::Zero();
    Real oppositeToFaceMidpointDistance = 0.0;
    Real normalHeight = 0.0;
    Real centroidElectricWeight = 0.0;
};

inline bool contactBoundaryFaceGeometry(
    const DeviceMesh& mesh,
    const Cell& cell,
    ContactBoundaryFaceGeometry& geometry)
{
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return false;
    for (const Contact& contact : mesh.contacts()) {
        std::array<bool, 3> onContact{};
        for (std::size_t local = 0; local < 3; ++local) {
            onContact[local] = std::find(
                contact.node_ids.begin(), contact.node_ids.end(),
                cell.node_ids[local]) != contact.node_ids.end();
        }
        for (std::size_t local = 0; local < 3; ++local) {
            const std::size_t next = (local + 1) % 3;
            if (!onContact[local] || !onContact[next])
                continue;
            if (!contact.edge_node_ids.empty()) {
                const Index first = cell.node_ids[local];
                const Index second = cell.node_ids[next];
                const bool exactEdge = std::any_of(
                    contact.edge_node_ids.begin(), contact.edge_node_ids.end(),
                    [&](const std::array<Index, 2>& edge) {
                        return (edge[0] == first && edge[1] == second) ||
                            (edge[0] == second && edge[1] == first);
                    });
                if (!exactEdge)
                    continue;
            }
            const std::size_t opposite = (local + 2) % 3;
            const Point2 face0 = meshPoint(mesh, cell.node_ids[local]);
            const Point2 face1 = meshPoint(mesh, cell.node_ids[next]);
            const Point2 oppositePoint =
                meshPoint(mesh, cell.node_ids[opposite]);
            const Point2 tangent = face1 - face0;
            const Real faceLength = tangent.norm();
            if (faceLength <= 1.0e-30)
                return false;
            geometry.faceLocalNodes = {local, next};
            geometry.oppositeLocalNode = opposite;
            geometry.unitNormal =
                Point2{-tangent.y() / faceLength, tangent.x() / faceLength};
            geometry.faceMidpoint = 0.5 * (face0 + face1);
            const Point2 oppositeOffset =
                oppositePoint - geometry.faceMidpoint;
            geometry.oppositeToFaceMidpointDistance = oppositeOffset.norm();
            geometry.normalHeight =
                std::abs(oppositeOffset.dot(geometry.unitNormal));
            if (geometry.oppositeToFaceMidpointDistance <= 1.0e-30 ||
                geometry.normalHeight <= 1.0e-30) {
                return false;
            }
            const Point2 centroid = (face0 + face1 + oppositePoint) / 3.0;
            const Real centroidDistance =
                std::abs((centroid - geometry.faceMidpoint)
                             .dot(geometry.unitNormal));
            geometry.centroidElectricWeight = std::clamp(
                1.0 - centroidDistance / geometry.normalHeight, 0.0, 1.0);
            return true;
        }
    }
    return false;
}

inline bool cellUsesContactElectricFieldFallback(
    const ImpactIonizationModelConfig& config,
    const DeviceMesh& mesh,
    const Cell& cell)
{
    return config.useElectricFieldAtGradQfContacts() &&
           (config.contactElectricFieldFallbackScope == "contact_boundary_face"
                ? cellTouchesContactBoundaryFace(mesh, cell)
                : cellTouchesContact(mesh, cell));
}

inline Real contactElectricFallbackImpactField(
    const ImpactIonizationModelConfig& config,
    const DeviceMesh& mesh,
    const Cell& cell,
    const Point2& electricGradient,
    Real quasiFermiField,
    const std::function<Real(Index)>& potential,
    Real fieldFactor)
{
    const Real electricMagnitude = electricGradient.norm() * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "cell_gradient_magnitude")
        return electricMagnitude;

    ContactBoundaryFaceGeometry geometry;
    if (!contactBoundaryFaceGeometry(mesh, cell, geometry))
        return quasiFermiField;
    const Real faceNormalField =
        std::abs(electricGradient.dot(geometry.unitNormal)) * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "face_normal")
        return faceNormalField;

    const Index face0 = cell.node_ids[geometry.faceLocalNodes[0]];
    const Index face1 = cell.node_ids[geometry.faceLocalNodes[1]];
    const Index opposite = cell.node_ids[geometry.oppositeLocalNode];
    const Real oneSidedField = std::abs(
        potential(opposite) - 0.5 * (potential(face0) + potential(face1))) /
        geometry.oppositeToFaceMidpointDistance * fieldFactor;
    if (config.contactElectricFieldFallbackMode == "one_sided")
        return oneSidedField;

    return geometry.centroidElectricWeight * faceNormalField +
           (1.0 - geometry.centroidElectricWeight) * quasiFermiField;
}


inline bool edgeTouchesContactElement(const DeviceMesh& mesh,
                                      const std::vector<std::vector<Index>>& edgeCells,
                                      Index edgeId,
                                      const std::vector<bool>& contactNodes)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (contactNodes[static_cast<std::size_t>(edge.n0)] ||
        contactNodes[static_cast<std::size_t>(edge.n1)]) {
        return true;
    }
    if (edgeId >= edgeCells.size())
        return false;
    for (Index cellId : edgeCells[edgeId]) {
        const Cell& cell = mesh.getCell(cellId);
        for (Index nodeId : cell.node_ids) {
            if (nodeId < mesh.numNodes() &&
                contactNodes[static_cast<std::size_t>(nodeId)]) {
                return true;
            }
        }
    }
    return false;
}

inline Real edgeHighFieldDrivingField(bool qfDrivingForce,
                                      Real qfField,
                                      Real electricField,
                                      const std::vector<std::vector<Index>>& edgeCells,
                                      const DeviceMesh& mesh,
                                      Index edgeId,
                                      const std::vector<bool>& contactNodes,
                                      bool useContactElectricField = true)
{
    if (!qfDrivingForce)
        return electricField;
    if (useContactElectricField && edgeTouchesContactElement(mesh, edgeCells, edgeId, contactNodes))
        return electricField;
    return qfField;
}

inline Real electronQfForAvalancheGradient(Real psi,
                                           Real phin,
                                           Real electronDensity,
                                           Real intrinsicDensity,
                                           Real Vt,
                                           const ImpactIonizationModelConfig& config)
{
    if (!usesQuasiFermiCarrierTruncation(config) || intrinsicDensity <= 0.0)
        return phin;
    const Real carrier = std::max(
        std::max(electronDensity, 0.0),
        config.quasiFermiCarrierTruncation * intrinsicDensity);
    return psi - Vt * std::log(carrier / intrinsicDensity);
}

inline Real holeQfForAvalancheGradient(Real psi,
                                       Real phip,
                                       Real holeDensity,
                                       Real intrinsicDensity,
                                       Real Vt,
                                       const ImpactIonizationModelConfig& config)
{
    if (!usesQuasiFermiCarrierTruncation(config) || intrinsicDensity <= 0.0)
        return phip;
    const Real carrier = std::max(
        std::max(holeDensity, 0.0),
        config.quasiFermiCarrierTruncation * intrinsicDensity);
    return psi + Vt * std::log(carrier / intrinsicDensity);
}

using EdgeAvalancheDirectionalWeights = EdgeSourceWeights;

struct NodalScalarGradientCache {
    std::vector<Point2> gradients;
    std::vector<bool> valid;
};

/// Recover a P1 nodal gradient over the complete transport-material vertex
/// star.  Sentaurus exposes vertex fields after this wider recovery rather
/// than retaining the two-cell stencil local to an individual edge.
inline NodalScalarGradientCache computeTransportNodalScalarGradientCache(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const std::vector<Material>&           cellMaterials,
    const CellScalarGradientCache&         cellCache)
{
    NodalScalarGradientCache output;
    output.gradients.assign(mesh.numNodes(), Point2::Zero());
    output.valid.assign(mesh.numNodes(), false);
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        if (node >= nodeCells.size())
            continue;
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : nodeCells[node]) {
            if (cellId >= cellMaterials.size() ||
                cellId >= cellCache.valid.size() ||
                !cellCache.valid[cellId] ||
                !isTransportMaterial(cellMaterials[cellId])) {
                continue;
            }
            const Real area = cellCache.areas[cellId];
            if (area <= 0.0)
                continue;
            weightedGradient += area * cellCache.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0) {
            output.gradients[node] = weightedGradient / totalArea;
            output.valid[node] = true;
        }
    }
    return output;
}

inline Point2 edgeAveragedNodalScalarGradient(
    const DeviceMesh&                mesh,
    Index                            edgeId,
    const NodalScalarGradientCache&  cache,
    bool&                            valid)
{
    valid = false;
    if (edgeId >= mesh.numEdges())
        return Point2::Zero();
    const Edge& edge = mesh.getEdge(edgeId);
    Point2 gradient = Point2::Zero();
    Real count = 0.0;
    for (const Index node : {edge.n0, edge.n1}) {
        if (node >= cache.valid.size() || !cache.valid[node])
            continue;
        gradient += cache.gradients[node];
        count += 1.0;
    }
    if (count <= 0.0)
        return Point2::Zero();
    valid = true;
    return gradient / count;
}

inline Point2 eparallelElectricGradientForEdge(
    const ImpactIonizationModelConfig&       config,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    Index                                    edgeId,
    const CellScalarGradientCache&           cellCache,
    const NodalScalarGradientCache&          nodalCache,
    bool&                                    valid)
{
    if (config.eparallelFieldRecovery == "nodal_vertex_star") {
        return edgeAveragedNodalScalarGradient(
            mesh, edgeId, nodalCache, valid);
    }
    return edgeAveragedCellScalarGradient(
        edgeCells, edgeId, cellCache, valid);
}

inline std::vector<Real> computeNodeCellGradientMagnitudes(
    const std::vector<std::vector<Index>>& nodeCells,
    const CellScalarGradientCache&         cache)
{
    std::vector<Point2> gradients(nodeCells.size(), Point2::Zero());
    for (std::size_t node = 0; node < nodeCells.size(); ++node) {
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : nodeCells[node]) {
            if (cellId >= cache.valid.size() || !cache.valid[cellId])
                continue;
            const Real area = cache.areas[cellId];
            if (area <= 0.0)
                continue;
            weightedGradient += area * cache.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0)
            gradients[node] = weightedGradient / totalArea;
    }
    std::vector<Real> fields(nodeCells.size(), 0.0);
    for (std::size_t node = 0; node < nodeCells.size(); ++node)
        fields[node] = gradients[node].norm();
    return fields;
}

template <typename ValueAt>
inline std::vector<Real> computeNodeCellGradientMagnitudes(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt)
{
    return computeNodeCellGradientMagnitudes(
        nodeCells, computeCellScalarGradientCache(mesh, valueAt));
}

template <typename ValueAt>
inline std::vector<Point2> computeNodeWeightedLeastSquaresGradients(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt,
    bool                                   siliconSideAtInsulator = false)
{
    std::vector<std::unordered_set<Index>> nodeNeighbors(mesh.numNodes());
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        nodeNeighbors[edge.n0].insert(edge.n1);
        nodeNeighbors[edge.n1].insert(edge.n0);
    }

    std::vector<Point2> fields(mesh.numNodes(), Point2::Zero());
    const CellScalarGradientCache fallbackCache = computeCellScalarGradientCache(
        mesh, [&](Index node) { return valueAt(node); });

    for (Index nodeId = 0; nodeId < mesh.numNodes(); ++nodeId) {
        const Node& center = mesh.getNode(nodeId);
        const Real centerValue = valueAt(nodeId);
        // VTU has one value per vertex. At Si/Gas and Si/SiO2 boundaries report the
        // Si-side field. Insulator carrier potentials have no transport meaning.
        const auto& incident = nodeCells[nodeId];
        auto materialIs = [&](Index c, const char* material) {
            return mesh.getRegion(mesh.getCell(c).region_id).material == material;
        };
        const bool oneSided = siliconSideAtInsulator &&
            std::any_of(incident.begin(), incident.end(), [&](Index c) {
                return materialIs(c, "Gas") || materialIs(c, "SiO2");
            }) &&
            std::any_of(incident.begin(), incident.end(), [&](Index c) { return materialIs(c, "Si"); });
        if (oneSided) {
            auto& neighbors = nodeNeighbors[nodeId];
            neighbors.clear();
            for (Index c : incident)
                if (materialIs(c, "Si"))
                    for (Index n : mesh.getCell(c).node_ids)
                        if (n != nodeId)
                            neighbors.insert(n);
        }
        Real sxx = 0.0;
        Real sxy = 0.0;
        Real syy = 0.0;
        Real sxv = 0.0;
        Real syv = 0.0;

        for (const Index neighborId : nodeNeighbors[nodeId]) {
            const Node& neighbor = mesh.getNode(neighborId);
            const Real dx = neighbor.x - center.x;
            const Real dy = neighbor.y - center.y;
            const Real distance = std::hypot(dx, dy);
            if (distance <= 1.0e-30)
                continue;
            const Real weight = 1.0 / distance;
            const Real dv = valueAt(neighborId) - centerValue;
            sxx += weight * dx * dx;
            sxy += weight * dx * dy;
            syy += weight * dy * dy;
            sxv += weight * dx * dv;
            syv += weight * dy * dv;
        }

        const Real det = sxx * syy - sxy * sxy;
        if (std::abs(det) <= 1.0e-60) {
            Point2 weightedGradient = Point2::Zero();
            Real totalArea = 0.0;
            for (const Index cellId : nodeCells[nodeId]) {
                if (oneSided && !materialIs(cellId, "Si"))
                    continue;
                if (cellId >= fallbackCache.valid.size() || !fallbackCache.valid[cellId])
                    continue;
                const Real area = fallbackCache.areas[cellId];
                if (area <= 0.0)
                    continue;
                weightedGradient += area * fallbackCache.gradients[cellId];
                totalArea += area;
            }
            if (totalArea > 0.0)
                fields[nodeId] = weightedGradient / totalArea;
            continue;
        }

        const Real gradX = (sxv * syy - syv * sxy) / det;
        const Real gradY = (sxx * syv - sxy * sxv) / det;
        fields[nodeId] = Point2{gradX, gradY};
    }
    return fields;
}

template <typename ValueAt>
inline std::vector<Real> computeNodeWeightedLeastSquaresGradientMagnitudes(
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    ValueAt&&                              valueAt)
{
    const std::vector<Point2> gradients = computeNodeWeightedLeastSquaresGradients(
        mesh, nodeCells, std::forward<ValueAt>(valueAt));
    std::vector<Real> fields(gradients.size(), 0.0);
    for (std::size_t node = 0; node < gradients.size(); ++node)
        fields[node] = gradients[node].norm();
    return fields;
}

inline std::vector<Real> computeNodeElectricFields(const VectorXd& psi, const DeviceMesh& mesh, Real fieldFactor)
{
    const std::vector<std::vector<Index>> nodeCells = buildNodeCellMap(mesh);
    std::vector<Real> fields = computeNodeWeightedLeastSquaresGradientMagnitudes(
        mesh, nodeCells, [&](Index node) { return psi(static_cast<int>(node)); });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}


inline void prepareCarrierFieldProjectors(MobilityModelConfig& config,
    const DeviceMesh& mesh, const std::vector<std::vector<Index>>& adjacency,
    const std::vector<Material>& materials)
{
    if (!config.usesBoxPartialLayer())
        return;
    if (mesh.poissonPermittivityPolicy() != BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Box partial layer requires cell_material geometry");
    auto projections = std::make_shared<MobilityModelConfig::CellProjectors>(
        mesh.numCells(), std::array<Real, 3>{1., 0., 1.});
    std::vector<Real> longest(mesh.numCells(), 0.);
    const auto contacts = contactNodeMask(mesh);
    // A transport boundary has exactly one semiconductor neighbor.
    // At corners retain the longest boundary edge (first on exact ties).
    for (Index e = 0; e < mesh.numEdges(); ++e) {
        Index cell = mesh.numCells();
        for (const Index id : adjacency[e]) {
            if (!isTransportMaterial(materials.at(id)))
                continue;
            if (cell != mesh.numCells()) {
                cell = mesh.numCells();
                break;
            }
            cell = id;
        }
        const auto& edge = mesh.getEdge(e);
        if (cell == mesh.numCells() || edge.length <= longest[cell])
            continue;
        if (config.useElectricFieldAtGradQfContacts() && cellTouchesContact(mesh.getCell(cell), contacts))
            continue;
        const auto& a = mesh.getNode(edge.n0);
        const auto& b = mesh.getNode(edge.n1);
        const Real x = (b.x - a.x) / edge.length;
        const Real y = (b.y - a.y) / edge.length;
        (*projections)[cell] = {x*x, x*y, y*y};
        longest[cell] = edge.length;
    }
    config.carrierFieldProjectors = std::move(projections);
}

inline Point2 mobilityGradient(const Point2& gradient, Index cell,
                               const MobilityModelConfig* projectionConfig)
{
    if (!projectionConfig || !projectionConfig->usesBoxPartialLayer())
        return gradient;
    if (!projectionConfig->carrierFieldProjectors)
        throw std::logic_error("Missing electron high-field boundary geometry");
    const auto& p = projectionConfig->carrierFieldProjectors->at(cell);
    return {p[0]*gradient.x()+p[1]*gradient.y(), p[1]*gradient.x()+p[2]*gradient.y()};
}

inline std::vector<Real> cellHighFieldMagnitudes(
    const CellScalarGradientCache& gradients, Real fieldFactor,
    const MobilityModelConfig* projectionConfig = nullptr)
{
    std::vector<Real> result(gradients.gradients.size(), 0.0);
    for (Index cell = 0; cell < result.size(); ++cell)
        if (gradients.valid[cell])
            result[cell] = mobilityGradient(gradients.gradients[cell], cell, projectionConfig).norm() * fieldFactor;
    return result;
}

template <typename ReferenceAt, typename IncrementAt>
inline std::vector<Real> cellReferencedHighFieldMagnitudes(
    const DeviceMesh& mesh,
    ReferenceAt&& referenceAt, IncrementAt&& incrementAt, Real fieldFactor,
    const MobilityModelConfig* projectionConfig = nullptr)
{
    CellScalarGradientCache gradients;
    gradients.gradients.resize(mesh.numCells());
    gradients.areas.resize(mesh.numCells());
    gradients.valid.resize(mesh.numCells());
    for (Index cell = 0; cell < mesh.numCells(); ++cell) {
        bool valid = false;
        Real area = 0.0;
        gradients.gradients[cell] = cellReferencedScalarGradient(
            mesh, mesh.getCell(cell), referenceAt, incrementAt, valid, area);
        gradients.areas[cell] = area;
        gradients.valid[cell] = valid;
    }
    return cellHighFieldMagnitudes(gradients, fieldFactor, projectionConfig);
}

template <typename ValueAt>
inline Real contactCellElectricFieldMagnitudeForMobility(
    const MobilityModelConfig&               config,
    const DeviceMesh&                        mesh,
    const std::vector<std::vector<Index>>&   edgeCells,
    const std::vector<Material>&             cellMaterials,
    Index                                    edgeId,
    ValueAt&&                                potentialAt,
    Real                                     fieldFactor,
    Real                                     fallbackField,
    bool*                                    applied = nullptr,
    const std::vector<bool>*                 contactNodes = nullptr)
{
    if (applied != nullptr)
        *applied = false;
    if (!config.useElectricFieldAtGradQfContacts() ||
        edgeId >= edgeCells.size()) {
        return fallbackField;
    }

    Point2 weightedGradient = Point2::Zero();
    Real totalArea = 0.0;
    for (const Index cellId : edgeCells[edgeId]) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId])) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        const bool touchesContact = contactNodes != nullptr
            ? cellTouchesContact(cell, *contactNodes)
            : cellTouchesContact(mesh, cell);
        if (!touchesContact)
            continue;
        bool valid = false;
        Real area = 0.0;
        const Point2 gradient = cellScalarGradient(
            mesh, cell, potentialAt, valid, area);
        if (!valid || area <= 0.0)
            continue;
        weightedGradient += area * gradient;
        totalArea += area;
    }
    if (totalArea <= 0.0)
        return fallbackField;
    if (applied != nullptr)
        *applied = true;
    return (weightedGradient / totalArea).norm() * fieldFactor;
}

inline std::vector<Real> contactCellElectricFieldEdgeMagnitudesForMobility(
    const MobilityModelConfig&               config,
    const DeviceMesh&                        mesh,
    const std::vector<std::vector<Index>>&   edgeCells,
    const std::vector<Material>&             cellMaterials,
    const VectorXd&                          potential,
    Real                                     fieldFactor)
{
    // A valid contact field can be exactly zero. A negative entry means no sample.
    std::vector<Real> fields(mesh.numEdges(), -1.0);
    if (!config.useElectricFieldAtGradQfContacts()) {
        return fields;
    }
    const std::vector<bool> contactNodes = contactNodeMask(mesh);
    const CellScalarGradientCache gradients = computeCellScalarGradientCache(
        mesh, [&](Index node) { return potential(static_cast<int>(node)); });
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        if (edgeId >= edgeCells.size())
            continue;
        Point2 weightedGradient = Point2::Zero();
        Real totalArea = 0.0;
        for (const Index cellId : edgeCells[edgeId]) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId]) ||
                cellId >= gradients.valid.size() || !gradients.valid[cellId] ||
                gradients.areas[cellId] <= 0.0 ||
                !cellTouchesContact(mesh.getCell(cellId), contactNodes)) {
                continue;
            }
            const Real area = gradients.areas[cellId];
            weightedGradient += area * gradients.gradients[cellId];
            totalArea += area;
        }
        if (totalArea > 0.0)
            fields[edgeId] = (weightedGradient / totalArea).norm() * fieldFactor;
    }
    return fields;
}

inline Real mobilityHighFieldDrivingField(
    const MobilityModelConfig& config,
    Index edgeId,
    Real quasiFermiField,
    Real electricField,
    const std::vector<Real>& contactElectricFields)
{
    if (config.highFieldDrivingForce != "quasi_fermi_gradient")
        return electricField;
    if (config.useElectricFieldAtGradQfContacts() &&
        edgeId < contactElectricFields.size() &&
        contactElectricFields[edgeId] >= 0.0) {
        return contactElectricFields[edgeId];
    }
    return quasiFermiField;
}

inline std::vector<Real> transportNodeLumpedAreas(
    const DeviceMesh& mesh,
    const std::vector<Material>& cellMaterials)
{
    std::vector<Real> areas(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const CellScalarGradientCache geometry = computeCellScalarGradientCache(
        mesh, [](Index) { return 0.0; });
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (cellId >= cellMaterials.size() ||
            !isTransportMaterial(cellMaterials[cellId]) ||
            cellId >= geometry.valid.size() || !geometry.valid[cellId]) {
            continue;
        }
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty())
            continue;
        const Real lumped = geometry.areas[cellId] /
            static_cast<Real>(cell.node_ids.size());
        for (Index node : cell.node_ids)
            areas[node] += lumped;
    }
    return areas;
}

inline Real edgeQuasiFermiCoefficientField(
    const ImpactIonizationModelConfig&     config,
    Real                                   edgeQfField,
    Real                                   electricField,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const std::vector<bool>&               contactNodes,
    const CellScalarGradientCache&         qfGradientCache,
    Real                                   fieldFactor)
{
    if (usesCellGradientQuasiFermiAvalancheDrive(config)) {
        if (config.useElectricFieldAtGradQfContacts() &&
            edgeTouchesContactElement(mesh, edgeCells, edgeId, contactNodes))
            return electricField;
        bool validGradient = false;
        const Point2 gradient = edgeAveragedCellScalarGradient(
            edgeCells, edgeId, qfGradientCache, validGradient);
        return validGradient ? gradient.norm() * fieldFactor : edgeQfField;
    }
    if (config.debugRawVanOverstraeten)
        return edgeQfField;
    return edgeHighFieldDrivingField(
        true, edgeQfField, electricField, edgeCells, mesh, edgeId, contactNodes,
        config.useElectricFieldAtGradQfContacts(true));
}

inline std::vector<Real> computeElectronAvalancheNodeQuasiFermiDrivingFields(
    const ImpactIonizationModelConfig&     config,
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const VectorXd&                        psi,
    const VectorXd&                        phin,
    const VectorXd&                        n,
    const std::vector<Real>&               ni,
    Real                                   Vt,
    Real                                   fieldFactor = 1.0)
{
    std::vector<Real> fields = !usesCellGradientQuasiFermiAvalancheDrive(config)
        ? computeNodeScalarGradientMagnitudes(phin, mesh)
        : computeNodeCellGradientMagnitudes(
            mesh, nodeCells, [&](Index node) {
                const int idx = static_cast<int>(node);
                return electronQfForAvalancheGradient(
                    psi(idx), phin(idx), n(idx), ni[node], Vt, config);
            });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}

inline std::vector<Real> computeHoleAvalancheNodeQuasiFermiDrivingFields(
    const ImpactIonizationModelConfig&     config,
    const DeviceMesh&                      mesh,
    const std::vector<std::vector<Index>>& nodeCells,
    const VectorXd&                        psi,
    const VectorXd&                        phip,
    const VectorXd&                        p,
    const std::vector<Real>&               ni,
    Real                                   Vt,
    Real                                   fieldFactor = 1.0)
{
    std::vector<Real> fields = !usesCellGradientQuasiFermiAvalancheDrive(config)
        ? computeNodeScalarGradientMagnitudes(phip, mesh)
        : computeNodeCellGradientMagnitudes(
            mesh, nodeCells, [&](Index node) {
                const int idx = static_cast<int>(node);
                return holeQfForAvalancheGradient(
                    psi(idx), phip(idx), p(idx), ni[node], Vt, config);
            });
    for (Real& field : fields)
        field *= fieldFactor;
    return fields;
}

template <typename ValueAt>
inline Real edgeMinusGradientUnitDot(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    ValueAt&&                              valueAt)
{
    const Edge& edge = mesh.getEdge(edgeId);
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    if (edge.length <= 1.0e-30)
        return 0.0;

    bool validGradient = false;
    const Point2 gradient = edgeAveragedCellScalarGradient(
        edgeCells, mesh, edgeId, valueAt, validGradient);
    if (!validGradient)
        return 0.0;

    const Point2 minusGradient = -gradient;
    const Real gradientNorm = minusGradient.norm();
    if (gradientNorm <= 1.0e-300)
        return 0.0;

    const Point2 edgeUnit{(n1.x - n0.x) / edge.length, (n1.y - n0.y) / edge.length};
    return std::clamp(edgeUnit.dot(minusGradient / gradientNorm), -1.0, 1.0);
}

inline Real edgeMinusGradientUnitDot(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const CellScalarGradientCache&         cache)
{
    const Edge& edge = mesh.getEdge(edgeId);
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    if (edge.length <= 1.0e-30)
        return 0.0;

    bool validGradient = false;
    const Point2 gradient = edgeAveragedCellScalarGradient(
        edgeCells, edgeId, cache, validGradient);
    if (!validGradient)
        return 0.0;

    const Point2 minusGradient = -gradient;
    const Real gradientNorm = minusGradient.norm();
    if (gradientNorm <= 1.0e-300)
        return 0.0;

    const Point2 edgeUnit{(n1.x - n0.x) / edge.length, (n1.y - n0.y) / edge.length};
    return std::clamp(edgeUnit.dot(minusGradient / gradientNorm), -1.0, 1.0);
}

inline EdgeAvalancheDirectionalWeights edgeAvalancheDirectionalWeights(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    const CellScalarGradientCache&         electronGradientCache,
    const CellScalarGradientCache&         holeGradientCache)
{
    const Real electronDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, electronGradientCache);
    const Real holeDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, holeGradientCache);
    return EdgeSourceWeights::fromProjections(electronDot, holeDot);
}

template <typename ElectronQfAt, typename HoleQfAt>
inline EdgeAvalancheDirectionalWeights edgeAvalancheDirectionalWeights(
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                      mesh,
    Index                                  edgeId,
    ElectronQfAt&&                         electronQfAt,
    HoleQfAt&&                             holeQfAt)
{
    const Real electronDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, electronQfAt);
    const Real holeDot = edgeMinusGradientUnitDot(
        edgeCells, mesh, edgeId, holeQfAt);
    return EdgeSourceWeights::fromProjections(electronDot, holeDot);
}

} // namespace vela::detail
