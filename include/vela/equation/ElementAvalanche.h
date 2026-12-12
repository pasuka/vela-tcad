#pragma once

#include "vela/equation/TriangleAvalanche.h"
#include "vela/equation/CurrentReconstruction.h"
#include "vela/core/PopulationDomainError.h"
#include "vela/equation/IalTransport.h"
#include "vela/equation/Tri3LocalForwardAD.h"
#include "vela/discretization/SgFluxArithmetic.h"
#include <type_traits>

namespace vela::detail {

inline std::optional<Point2> ialAvalancheBoundaryTangent(
    const ImpactIonizationModelConfig& impact,
    const MobilityModelConfig& mobility, Index cellId);

#include "vela/equation/ElementEdgeGssLauxAD.inl"
#include "vela/equation/IalElementAvalancheAssembly.inl"

struct ElementEdgeGssLauxAvalancheSourceRecord {
    Index cellId = 0;
    std::array<Index, 3> edgeIds{};
    std::array<Real, 3> edgeLengths{};
    std::array<Real, 3> edgePartialVolumes{};
    std::array<Real, 3> vertexMeasures{};
    std::array<Real, 3> electronMobilities{};
    std::array<Real, 3> holeMobilities{};
    std::array<Real, 3> electronLowFieldMobilities{};
    std::array<Real, 3> holeLowFieldMobilities{};
    std::array<Real, 3> electronMobilityDrivingFields{};
    std::array<Real, 3> holeMobilityDrivingFields{};
    std::array<Real, 3> electronSignedEdgeFlux{};
    std::array<Real, 3> holeSignedEdgeFlux{};
    Point2 electronCurrentVector = Point2::Zero();
    Point2 holeCurrentVector = Point2::Zero();
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    std::array<Real, 3> electronSourceIntegrals{};
    std::array<Real, 3> holeSourceIntegrals{};
    std::array<Real, 3> combinedSourceIntegrals{};
};

inline std::optional<Point2> ialAvalancheBoundaryTangent(
    const ImpactIonizationModelConfig& impact,
    const MobilityModelConfig& mobility, Index cellId)
{
    if (!impact.ialmobBoundaryFieldProjection) return std::nullopt;
    if (mobility.model != "ialmob" || !mobility.ialmobGeometry) {
        throw std::invalid_argument(
            "ialmob_boundary_field_projection requires prepared element IALMob geometry");
    }
    const auto& geometry = *mobility.ialmobGeometry;
    const int support = geometry.cellSupportIndex.at(cellId);
    if (support < 0) return std::nullopt;
    const auto& cell = geometry.cells.at(static_cast<std::size_t>(support)).geometry;
    if (!cell.partialBoundaryLayer) return std::nullopt;
    return Point2{cell.boundaryTangent[0], cell.boundaryTangent[1]};
}

inline ElementEdgeGssLauxAvalancheSourceRecord
elementEdgeGssLauxAvalancheSourceRecordForCell(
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
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    bool                               populationFlux = false)
{
    if (!usesElementEdgeGssLauxAvalancheSource(config)) {
        throw std::invalid_argument(
            "element-edge GSS/Laux record requires its canonical configuration");
    }
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3) {
        throw std::invalid_argument(
            "element-edge GSS/Laux avalanche source requires Tri3 cells");
    }

    ElementEdgeGssLauxAvalancheSourceRecord record;
    record.cellId = cellId;
    record.edgePartialVolumes = tri3ElementEdgeBoxPartialVolumes(mesh, cell);
    record.vertexMeasures = tri3ElementVertexBoxMeasures(mesh, cell);
    // Match the transport support used by the source Jacobian. A doping-based
    // surface model can return positive mobility in an insulator; silicon
    // densities on shared vertices must not generate avalanche inside it.
    const Material& material = cellMaterials.at(static_cast<std::size_t>(cellId));
    if (material.ni <= 0.0 || (material.mun <= 0.0 && material.mup <= 0.0))
        return record;

    bool electricGradientValid = false;
    Real electricDoubleArea = 0.0;
    const Point2 electricGradient =
        cellScalarGradient(mesh, cell, [&](Index node) {
            return psi(static_cast<int>(node));
        }, electricGradientValid, electricDoubleArea);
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
    if (!electricGradientValid || !electronGradientValid ||
        !holeGradientValid) {
        throw std::invalid_argument(
            "degenerate triangle cannot evaluate avalanche driving fields");
    }

    const bool useContactFallback =
        cellUsesContactElectricFieldFallback(config, mesh, cell);
    const auto boundaryTangent = ialAvalancheBoundaryTangent(config, mobilityConfig, cellId);
    const Real electronQfField = (boundaryTangent
        ? std::abs(electronGradient.dot(*boundaryTangent)) : electronGradient.norm()) * fieldFactor;
    const Real holeQfField = (boundaryTangent
        ? std::abs(holeGradient.dot(*boundaryTangent)) : holeGradient.norm()) * fieldFactor;
    if (config.drivingForce == "electric_field") {
        record.electronImpactField = electricGradient.norm() * fieldFactor;
        record.holeImpactField = record.electronImpactField;
    } else if (useContactFallback) {
        const auto potential = [&](Index node) {
            return psi(static_cast<int>(node));
        };
        record.electronImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, electronQfField,
            potential, fieldFactor);
        record.holeImpactField = contactElectricFallbackImpactField(
            config, mesh, cell, electricGradient, holeQfField,
            potential, fieldFactor);
    } else {
        record.electronImpactField = electronQfField;
        record.holeImpactField = holeQfField;
    }
    record.electronAlpha =
        impact.electronCoefficient(record.electronImpactField);
    record.holeAlpha =
        impact.holeCoefficient(record.holeImpactField);

    IalElementMobilityResult ialCell;
    if (mobilityConfig.model=="ialmob") {
        std::array<IalElementVertexState,3> state;
        for (std::size_t k=0;k<3;++k) {
            const auto i=cell.node_ids[k];const Real factor=mobilityConfig.internalConcentrationToM3;
            state[k]={psi[i],phin[i],phip[i],doping.donors(i)*factor,doping.acceptors(i)*factor,
                n[i]*factor,p[i]*factor};
        }
        ialCell=evaluateIalTransportCell(mobilityConfig,cellId,state,false);
    }

    for (int localEdge = 0; localEdge < 3; ++localEdge) {
        const std::size_t local = static_cast<std::size_t>(localEdge);
        const Index node0 = cell.node_ids[local];
        const Index node1 =
            cell.node_ids[static_cast<std::size_t>((localEdge + 1) % 3)];
        const Index edgeId =
            edgeIdForNodePair(mesh, cellEdgeIds, node0, node1);
        if (edgeId >= mesh.numEdges()) {
            throw std::runtime_error(
                "element-edge GSS/Laux source could not map a cell edge");
        }
        const Real edgeLength =
            (meshPoint(mesh, node1) - meshPoint(mesh, node0)).norm();
        if (edgeLength <= 1.0e-30) {
            throw std::invalid_argument(
                "degenerate triangle edge cannot evaluate an SG current");
        }
        const Real electricEdgeField =
            std::abs(
                psi(static_cast<int>(node1)) -
                psi(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const bool qfMobility =
            mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient";
        record.edgeIds[local] = edgeId;
        record.edgeLengths[local] = edgeLength;

        const Real electronEdgeField =
            std::abs(
                phin(static_cast<int>(node1)) -
                phin(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const Real holeEdgeField =
            std::abs(
                phip(static_cast<int>(node1)) -
                phip(static_cast<int>(node0))) /
            edgeLength * fieldFactor;
        const Real electronMobilityDrive =
            qfMobility
            ? (mobilityConfig.usesCellLocalHighField()
                ? electronGradient.norm() * fieldFactor
                : electronEdgeField)
            : electricEdgeField;
        const Real holeMobilityDrive =
            qfMobility
            ? (mobilityConfig.usesCellLocalHighField()
                ? holeGradient.norm() * fieldFactor
                : holeEdgeField)
            : electricEdgeField;
        const Real electronLowFieldMobility = mobilityConfig.model=="ialmob" ? ialCell.electronLowField.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Electron, 0.0,
                &psi, &cellEdgeIds, fieldFactor);
        const Real holeLowFieldMobility = mobilityConfig.model=="ialmob" ? ialCell.holeLowField.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Hole, 0.0,
                &psi, &cellEdgeIds, fieldFactor);
        const Real electronMobility = mobilityConfig.model=="ialmob" ? ialCell.electron.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Electron,
                electronMobilityDrive, &psi, &cellEdgeIds, fieldFactor);
        const Real holeMobility = mobilityConfig.model=="ialmob" ? ialCell.hole.value :
            triangleGssEndpointAveragedMobility(
                mobilityConfig, mobility, mesh, doping, cellMaterials, n, p, cellId,
                node0, node1, CarrierType::Hole,
                holeMobilityDrive, &psi, &cellEdgeIds, fieldFactor);
        record.electronLowFieldMobilities[local] = electronLowFieldMobility;
        record.holeLowFieldMobilities[local] = holeLowFieldMobility;
        record.electronMobilityDrivingFields[local] = electronMobilityDrive;
        record.holeMobilityDrivingFields[local] = holeMobilityDrive;
        record.electronMobilities[local] = electronMobility;
        record.holeMobilities[local] = holeMobility;
        record.electronSignedEdgeFlux[local] =
            electronMobility <= 0.0 ? 0.0
            : populationFlux
            ? sgBoltzmannPopulationContinuityFlux(
                n(static_cast<int>(node0)), n(static_cast<int>(node1)),
                ni.at(node0), ni.at(node1),
                (psi(static_cast<int>(node1)) - psi(static_cast<int>(node0))),
                Vt, electronMobility * Vt * fieldFactor / edgeLength, true)
            : sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni.at(node0), ni.at(node1),
                psi(static_cast<int>(node0)), psi(static_cast<int>(node1)),
                phin(static_cast<int>(node0)), phin(static_cast<int>(node1)),
                Vt, electronMobility * Vt * fieldFactor / edgeLength);
        record.holeSignedEdgeFlux[local] =
            holeMobility <= 0.0 ? 0.0
            : populationFlux
            ? sgBoltzmannPopulationContinuityFlux(
                p(static_cast<int>(node0)), p(static_cast<int>(node1)),
                ni.at(node0), ni.at(node1),
                -(psi(static_cast<int>(node1)) - psi(static_cast<int>(node0))),
                Vt, holeMobility * Vt * fieldFactor / edgeLength, true)
            : sgHoleContinuityFluxFromQuasiFermiVariableNi(
                ni.at(node0), ni.at(node1),
                psi(static_cast<int>(node0)), psi(static_cast<int>(node1)),
                phip(static_cast<int>(node0)), phip(static_cast<int>(node1)),
                Vt, holeMobility * Vt * fieldFactor / edgeLength);
    }

    record.electronCurrentVector = gssLauxTri3CurrentVector(
        mesh, cell, record.electronSignedEdgeFlux);
    record.holeCurrentVector = gssLauxTri3CurrentVector(
        mesh, cell, record.holeSignedEdgeFlux);
    std::array<Real, 3> localPsi{};
    std::array<Real, 3> localPhin{};
    std::array<Real, 3> localPhip{};
    std::array<Real, 3> localElectronDensity{};
    std::array<Real, 3> localHoleDensity{};
    std::array<Real, 3> localIntrinsicDensity{};
    for (std::size_t localNode = 0; localNode < 3; ++localNode) {
        const Index node = cell.node_ids[localNode];
        localPsi[localNode] = psi(static_cast<int>(node));
        localPhin[localNode] = phin(static_cast<int>(node));
        localPhip[localNode] = phip(static_cast<int>(node));
        localElectronDensity[localNode] = n(static_cast<int>(node));
        localHoleDensity[localNode] = p(static_cast<int>(node));
        localIntrinsicDensity[localNode] = ni.at(node);
    }
    if (isSurfaceMobilityModel(mobilityConfig) || mobilityConfig.model=="ialmob") {
        const Real electronGeneration = record.electronAlpha *
            record.electronCurrentVector.norm();
        const Real holeGeneration = record.holeAlpha *
            record.holeCurrentVector.norm();
        const auto vertexMeasures = tri3ElementVertexBoxMeasures(mesh, cell);
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            const Real measure = vertexMeasures[localNode] *
                config.sourceGeometryScale;
            record.electronSourceIntegrals[localNode] =
                electronGeneration * measure;
            record.holeSourceIntegrals[localNode] =
                holeGeneration * measure;
            record.combinedSourceIntegrals[localNode] =
                record.electronSourceIntegrals[localNode] +
                record.holeSourceIntegrals[localNode];
        }
    } else {
        const auto sharedSourceIntegrals =
            elementEdgeGssLauxAvalancheSourceIntegralsLocal<Real>(
                config, mobilityConfig, mobility, cellEdgeIds, mesh, doping,
                cellMaterials, cellId, localPsi, localPhin, localPhip,
                localElectronDensity, localHoleDensity, localIntrinsicDensity,
                Vt, fieldFactor, populationFlux);
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            record.electronSourceIntegrals[localNode] =
                sharedSourceIntegrals.electron[localNode];
            record.holeSourceIntegrals[localNode] =
                sharedSourceIntegrals.hole[localNode];
            record.combinedSourceIntegrals[localNode] =
                sharedSourceIntegrals.combined[localNode];
        }
    }
    return record;
}

inline std::vector<ElementEdgeGssLauxAvalancheSourceRecord>
elementEdgeGssLauxAvalancheSourceRecords(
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
    const std::vector<Real>&           ni,
    Real                               Vt,
    Real                               fieldFactor = 1.0,
    bool                               populationFlux = false)
{
    const auto cellEdges = buildCellEdgeMap(edgeCells, mesh);
    std::vector<ElementEdgeGssLauxAvalancheSourceRecord> records;
    records.reserve(static_cast<std::size_t>(mesh.numCells()));
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        records.push_back(
            elementEdgeGssLauxAvalancheSourceRecordForCell(
                config, impact, mobilityConfig, mobility,
                cellEdges.at(static_cast<std::size_t>(cellId)),
                mesh, doping, cellMaterials, cellId, psi, phin, phip, n, p,
                ni, Vt, fieldFactor, populationFlux));
    }
    return records;
}

} // namespace vela::detail
