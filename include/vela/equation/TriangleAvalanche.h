#pragma once

#include "vela/equation/TransportMobility.h"
#include "vela/equation/DrivingFields.h"
#include "vela/discretization/ScharfetterGummel.h"

namespace vela::detail {

struct TriangleGssAvalancheSourceRecord {
    Index cellId = 0;
    int localEdge = -1;
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real edgeLength = 0.0;
    Real truncatedPartialVolume = 0.0;
    Real electronCellQfField = 0.0;
    Real holeCellQfField = 0.0;
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronEdgeQfField = 0.0;
    Real holeEdgeQfField = 0.0;
    Real electronMidpointDensity = 0.0;
    Real holeMidpointDensity = 0.0;
    Real electronMobilityDrivingField = 0.0;
    Real holeMobilityDrivingField = 0.0;
    Real electronLowFieldMobility = 0.0;
    Real holeLowFieldMobility = 0.0;
    Real electronMobility = 0.0;
    Real holeMobility = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    Real electronFluxProxy = 0.0;
    Real holeFluxProxy = 0.0;
    Real electronSourceIntegral = 0.0;
    Real holeSourceIntegral = 0.0;
    Real edgeSourceIntegral = 0.0;
    Real node0SourceIntegral = 0.0;
    Real node1SourceIntegral = 0.0;
};

inline Real triangleGssEndpointAveragedMobility(
    const MobilityModelConfig&    mobilityConfig,
    const MobilityModel&          mobility,
    const DeviceMesh&             mesh,
    const DopingModel&            doping,
    const std::vector<Material>&  cellMaterials,
    const VectorXd&               n,
    const VectorXd&               p,
    Index                         cellId,
    Index                         node0,
    Index                         node1,
    CarrierType                   carrier,
    Real                          drivingField,
    const VectorXd*               psi = nullptr,
    const std::vector<Index>*     cellEdgeIds = nullptr,
    Real                          fieldFactor = 1.0)
{
    const Material& material = cellMaterials.at(static_cast<std::size_t>(cellId));
    const auto [surfaceField, surfaceDistance] = [&]() -> std::pair<Real, Real> {
        if (!isSurfaceMobilityModel(mobilityConfig)) return {0.0, 0.0};
        const auto& surface = mobilityConfig.surface;
        if (cellId < surface.cellNormalFields.size() && cellId < surface.cellDistances.size()) {
            Real normalField = surface.cellNormalFields[cellId];
            // Geometry is invariant, but the trial potential must update Enormal.
            if (psi && cellId < surface.cellNormalX.size() && cellId < surface.cellNormalY.size()) {
                bool valid = false;
                Real area = 0.0;
                const Point2 gradient = cellScalarGradient(mesh, mesh.getCell(cellId),
                    [&](Index node) { return (*psi)(node); }, valid, area);
                if (valid)
                    normalField = std::abs(normalProjection(gradient.x(), gradient.y(),
                        surface.cellNormalX[cellId], surface.cellNormalY[cellId])) * surface.coordinateFieldFactor;
            }
            return {normalField, surface.cellDistances[cellId]};
        }
        return psi && cellEdgeIds ? nearestSurfaceFieldAndDistanceForCell(
            mesh, buildEdgeCellMap(mesh), *psi, cellId, mobilityConfig, fieldFactor, &cellMaterials)
            : std::pair<Real, Real>{0.0, 0.0};
    }();
    const auto atNode = [&](Index node) {
        const Real mobilityDoping = nodeMobilityDopingConcentration(
            mesh, doping, node, cellId, &mobilityConfig);
        const MobilityDopants dopants{doping.donors(node), doping.acceptors(node)};
        return carrier == CarrierType::Electron
            ? mobility.electronMobility(
                material, mobilityDoping, n(static_cast<int>(node)),
                p(static_cast<int>(node)), drivingField,
                surfaceField, surfaceDistance, dopants)
            : mobility.holeMobility(
                material, mobilityDoping, n(static_cast<int>(node)),
                p(static_cast<int>(node)), drivingField,
                surfaceField, surfaceDistance, dopants);
    };
    return 0.5 * (atNode(node0) + atNode(node1));
}

inline std::vector<TriangleGssAvalancheSourceRecord>
triangleGssAvalancheSourceRecordsForCell(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<Index>&          cellEdgeIds,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    Index                              cellId,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    Real                               Vt,
    Real                               fieldFactor = 1.0)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "triangle GSS avalanche source requires Tri3 cells; unsupported cell " +
            std::to_string(cellId));
    }

    // Keep the primal triangle-GSS source on exactly the same material
    // support as its local-AD/finite-difference Jacobian.  Doping-based
    // mobility models can otherwise return a finite mobility for an
    // insulator cell whose vertices are shared with silicon, which creates a
    // nonzero oxide-side avalanche residual with no corresponding Jacobian
    // contribution.
    const Material& material =
        cellMaterials.at(static_cast<std::size_t>(cellId));
    if (material.ni <= 0.0 ||
        (material.mun <= 0.0 && material.mup <= 0.0)) {
        return {};
    }

    bool electronGradientValid = false;
    bool holeGradientValid = false;
    Real electronDoubleArea = 0.0;
    Real holeDoubleArea = 0.0;
    const Point2 electronGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phin(static_cast<int>(node));
        }, electronGradientValid, electronDoubleArea);
    const Point2 holeGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return phip(static_cast<int>(node));
        }, holeGradientValid, holeDoubleArea);
    if (!electronGradientValid || !holeGradientValid)
        return {};

    const Real electronCellField = electronGradient.norm() * fieldFactor;
    const Real holeCellField = holeGradient.norm() * fieldFactor;
    Real electronImpactField = electronCellField;
    Real holeImpactField = holeCellField;
    if (cellUsesContactElectricFieldFallback(config, mesh, cell)) {
        bool electricGradientValid = false;
        Real electricDoubleArea = 0.0;
        const Point2 electricGradient =
            cellScalarGradient(mesh, cell, [&](Index node) {
                return psi(static_cast<int>(node));
            }, electricGradientValid, electricDoubleArea);
        if (!electricGradientValid)
            return {};
        const auto potential = [&](Index node) {
            return psi(static_cast<int>(node));
        };
        electronImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, electronCellField,
            potential, fieldFactor);
        holeImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, holeCellField,
            potential, fieldFactor);
    }
    const Real electronAlpha = impact.electronCoefficient(electronImpactField);
    const Real holeAlpha = impact.holeCoefficient(holeImpactField);
    std::vector<TriangleGssAvalancheSourceRecord> records;
    records.reserve(3);

    for (int localEdge = 0; localEdge < 3; ++localEdge) {
        const Index node0 = cell.node_ids[static_cast<std::size_t>(localEdge)];
        const Index node1 =
            cell.node_ids[static_cast<std::size_t>((localEdge + 1) % 3)];
        Index edgeId = mesh.numEdges();
        for (Index candidate : cellEdgeIds) {
            const Edge& edge = mesh.getEdge(candidate);
            if ((edge.n0 == node0 && edge.n1 == node1) ||
                (edge.n0 == node1 && edge.n1 == node0)) {
                edgeId = candidate;
                break;
            }
        }
        if (edgeId >= mesh.numEdges())
            throw std::runtime_error("triangle GSS avalanche source could not map a cell edge");
        const Edge& edge = mesh.getEdge(edgeId);
        if (edge.length <= 1.0e-30)
            continue;

        TriangleGssAvalancheSourceRecord record;
        record.cellId = cellId;
        record.localEdge = localEdge;
        record.edgeId = edgeId;
        record.node0 = node0;
        record.node1 = node1;
        record.edgeLength = edge.length;
        record.truncatedPartialVolume =
            geniusTri3TruncatedPartialVolumeWithEdge(
                mesh, cell, node0, node1) * config.sourceGeometryScale;
        record.electronCellQfField = electronCellField;
        record.holeCellQfField = holeCellField;
        record.electronImpactField = electronImpactField;
        record.holeImpactField = holeImpactField;
        record.electronEdgeQfField =
            std::abs(phin(static_cast<int>(node1)) - phin(static_cast<int>(node0))) /
            edge.length * fieldFactor;
        record.holeEdgeQfField =
            std::abs(phip(static_cast<int>(node1)) - phip(static_cast<int>(node0))) /
            edge.length * fieldFactor;
        record.electronMidpointDensity = gssElectronAvalancheMidpointDensity(
            n(static_cast<int>(node0)), n(static_cast<int>(node1)),
            psi(static_cast<int>(node0)), psi(static_cast<int>(node1)), Vt);
        record.holeMidpointDensity = gssHoleAvalancheMidpointDensity(
            p(static_cast<int>(node0)), p(static_cast<int>(node1)),
            psi(static_cast<int>(node0)), psi(static_cast<int>(node1)), Vt);
        record.electronMobilityDrivingField = record.electronEdgeQfField;
        record.holeMobilityDrivingField = record.holeEdgeQfField;
        record.electronLowFieldMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Electron, 0.0, &psi, &cellEdgeIds, fieldFactor);
        record.holeLowFieldMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Hole, 0.0, &psi, &cellEdgeIds, fieldFactor);
        record.electronMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Electron, record.electronEdgeQfField,
            &psi, &cellEdgeIds, fieldFactor);
        record.holeMobility = triangleGssEndpointAveragedMobility(
            mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId, node0, node1,
            CarrierType::Hole, record.holeEdgeQfField,
            &psi, &cellEdgeIds, fieldFactor);
        record.electronAlpha = electronAlpha;
        record.holeAlpha = holeAlpha;
        record.electronFluxProxy = record.electronMobility *
            record.electronMidpointDensity * record.electronEdgeQfField;
        record.holeFluxProxy = record.holeMobility *
            record.holeMidpointDensity * record.holeEdgeQfField;
        record.electronSourceIntegral = electronAlpha *
            record.electronFluxProxy * record.truncatedPartialVolume;
        record.holeSourceIntegral = holeAlpha *
            record.holeFluxProxy * record.truncatedPartialVolume;
        record.edgeSourceIntegral =
            record.electronSourceIntegral + record.holeSourceIntegral;
        record.node0SourceIntegral = 0.5 * record.edgeSourceIntegral;
        record.node1SourceIntegral = 0.5 * record.edgeSourceIntegral;
        records.push_back(record);
    }
    return records;
}

inline std::vector<TriangleGssAvalancheSourceRecord>
triangleGssAvalancheSourceRecords(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    const VectorXd&                    psi,
    const VectorXd&                    phin,
    const VectorXd&                    phip,
    const VectorXd&                    n,
    const VectorXd&                    p,
    const std::vector<Real>&,
    Real                               Vt,
    Real                               fieldFactor = 1.0)
{
    std::vector<TriangleGssAvalancheSourceRecord> records;
    const auto cellEdges = buildCellEdgeMap(edgeCells, mesh);
    records.reserve(static_cast<std::size_t>(mesh.numCells()) * 3);

    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        auto cellRecords = triangleGssAvalancheSourceRecordsForCell(
            config, impact, mobilityConfig, mobility,
            cellEdges.at(static_cast<std::size_t>(cellId)),
            mesh, doping, cellMaterials, cellId, psi, phin, phip, n, p, Vt,
            fieldFactor);
        records.insert(records.end(), cellRecords.begin(), cellRecords.end());
    }
    return records;
}

} // namespace vela::detail
