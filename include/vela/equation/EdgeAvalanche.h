#pragma once

#include "vela/equation/ElementAvalanche.h"
#include "vela/core/PopulationDomainError.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/physics/CarrierStatistics.h"

namespace vela::detail {

struct SgEdgeCurrentAvalancheSourceRecord {
    Index edgeId = 0;
    Index node0 = 0;
    Index node1 = 0;
    Real edgeLength = 0.0;
    Real edgeCouple = 0.0;
    Real edgeAreaProxy = 0.0;
    Real electricField = 0.0;
    Point2 electricFieldVector = Point2::Zero();
    Point2 electronCurrentVector = Point2::Zero();
    Point2 holeCurrentVector = Point2::Zero();
    Real electronImpactField = 0.0;
    Real holeImpactField = 0.0;
    Real electronAlpha = 0.0;
    Real holeAlpha = 0.0;
    Real electronMobility = 0.0;
    Real holeMobility = 0.0;
    Real electronLowFieldMobility = 0.0;
    Real holeLowFieldMobility = 0.0;
    Real electronMobilityDrivingField = 0.0;
    Real holeMobilityDrivingField = 0.0;
    Real electronRawFluxProxy = 0.0;
    Real holeRawFluxProxy = 0.0;
    Real electronRawSignedFluxProxy = 0.0;
    Real holeRawSignedFluxProxy = 0.0;
    Real electronReconstructedFluxProxy = 0.0;
    Real holeReconstructedFluxProxy = 0.0;
    Real electronFluxProxy = 0.0;
    Real holeFluxProxy = 0.0;
    Real electronFinalOverRawFluxProxy = 0.0;
    Real holeFinalOverRawFluxProxy = 0.0;
    Real electronSourceIntegral = 0.0;
    Real holeSourceIntegral = 0.0;
    Real edgeSourceIntegral = 0.0;
    Real electronNode0SourceIntegral = 0.0;
    Real electronNode1SourceIntegral = 0.0;
    Real holeNode0SourceIntegral = 0.0;
    Real holeNode1SourceIntegral = 0.0;
    Point2 node0ElectricFieldVector = Point2::Zero();
    Point2 node1ElectricFieldVector = Point2::Zero();
    Point2 electronNode0CurrentVector = Point2::Zero();
    Point2 electronNode1CurrentVector = Point2::Zero();
    Point2 holeNode0CurrentVector = Point2::Zero();
    Point2 holeNode1CurrentVector = Point2::Zero();
    Real electronNode0ImpactField = 0.0;
    Real electronNode1ImpactField = 0.0;
    Real holeNode0ImpactField = 0.0;
    Real holeNode1ImpactField = 0.0;
    Real electronNode0Alpha = 0.0;
    Real electronNode1Alpha = 0.0;
    Real holeNode0Alpha = 0.0;
    Real holeNode1Alpha = 0.0;
    Real node0SourceIntegral = 0.0;
    Real node1SourceIntegral = 0.0;
    bool electronSgUsesFermiDirac = false;
    Real electronSgGeneralizedEinsteinFactor = 1.0;
    Real electronSgGeneralizedBernoulliArgument = 0.0;
    bool holeSgUsesFermiDirac = false;
    Real holeSgGeneralizedEinsteinFactor = 1.0;
    Real holeSgGeneralizedBernoulliArgument = 0.0;
    SgElectronVariableNiFluxDecomposition electronSgFluxDecomposition;
    Real electronSgProductionSignedFluxNative = 0.0;
    Real electronSgReconstructionRelativeError = 0.0;
    Real electronSgProductionVsReferenceRelativeError = 0.0;
    Real electronSgStableVsReferenceRelativeError = 0.0;
    bool electronSgDiagnosticsCollected = false;
};

struct SgAvalancheSourceComponentIntegrals {
    std::vector<Real> electron;
    std::vector<Real> hole;
    std::vector<Real> combined;
};

inline std::vector<SgEdgeCurrentAvalancheSourceRecord> sgEdgeCurrentAvalancheSourceRecords(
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
    bool                               collectElectronSgDiagnostics = false,
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    std::vector<SgEdgeCurrentAvalancheSourceRecord> records;
    records.reserve(mesh.numEdges());
    const bool qfImpact = usesQuasiFermiAvalancheDrivingForce(config);
    const bool currentAlignedImpact =
        !config.debugRawVanOverstraeten && usesCurrentAlignedAvalancheDrivingForce(config);
    const bool sentaurusEparallelImpact =
        !config.debugRawVanOverstraeten &&
        usesSentaurusEparallelAvalancheDrivingForce(config);
    const bool cellCurrentReconstructedCurrent = usesCellCurrentReconstructedAvalancheCurrent(config);
    const bool cellVectorCurrentReconstructedCurrent = usesCellVectorCurrentReconstructedAvalancheCurrent(config);
    const bool nodalVectorCurrentReconstructedCurrent =
        usesNodalVectorCurrentReconstructedAvalancheCurrent(config);
    const bool dualFaceVectorCurrentMagnitude = config.currentMagnitudeMode == "dual_face_vector_mag";
    const bool usesReconstructedSgCurrent =
        cellCurrentReconstructedCurrent ||
        cellVectorCurrentReconstructedCurrent ||
        nodalVectorCurrentReconstructedCurrent ||
        dualFaceVectorCurrentMagnitude;
    const bool needsFullEdgeFlux =
        usesReconstructedSgCurrent || sentaurusEparallelImpact;
    const bool directionalEdgePartition = usesDirectionalEdgeAvalancheSourcePartition(config);
    const bool qfMobility = mobilityConfig.highFieldDrivingForce == "quasi_fermi_gradient";
    const bool fermiDirac = usesFermiDirac(carrierStatistics);
    if (fermiDirac && (Nc.size() != mesh.numNodes() || Nv.size() != mesh.numNodes())) {
        throw std::invalid_argument(
            "sgEdgeCurrentAvalancheSourceRecords: Fermi-Dirac statistics require "
            "per-node Nc and Nv vectors.");
    }
    const std::vector<bool> contactNodes = contactNodeMask(mesh);
    const CellScalarGradientCache electronQfGradientCache = computeCellScalarGradientCache(
        mesh, [&](Index node) {
            const int idx = static_cast<int>(node);
            return electronQfForAvalancheGradient(
                psi(idx), phin(idx), n(idx), ni[node], Vt, config);
        });
    const CellScalarGradientCache holeQfGradientCache = computeCellScalarGradientCache(
        mesh, [&](Index node) {
            const int idx = static_cast<int>(node);
            return holeQfForAvalancheGradient(
                psi(idx), phip(idx), p(idx), ni[node], Vt, config);
        });
    const CellScalarGradientCache electricGradientCache =
        computeCellScalarGradientCache(mesh, [&](Index node) {
            return psi(static_cast<int>(node));
        });
    const bool nodalVertexStarEparallel = sentaurusEparallelImpact &&
        config.eparallelFieldRecovery == "nodal_vertex_star";
    const NodalScalarGradientCache nodalElectricGradientCache =
        nodalVertexStarEparallel
        ? computeTransportNodalScalarGradientCache(
              mesh, buildNodeCellMap(mesh), cellMaterials, electricGradientCache)
        : NodalScalarGradientCache{};
    const std::vector<std::vector<Index>> cellEdges =
        buildCellEdgeMap(edgeCells, mesh);
    const std::vector<std::vector<Index>> nodeEdges = buildNodeEdgeMap(mesh);

    struct EdgeSgFluxEvaluation {
        Real continuityFlux = 0.0;
        Real generalizedEinsteinFactor = 1.0;
        Real bernoulliArgument = 0.0;
    };
    const auto electronEdgeSgFlux = [&](const Edge& edge, Real mobilityValue) {
        EdgeSgFluxEvaluation evaluation;
        if (!(mobilityValue > 0.0) || !(edge.length > 1.0e-30))
            return evaluation;
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real coefficient = mobilityValue * Vt * fieldFactor / edge.length;
        if (!fermiDirac) {
            evaluation.bernoulliArgument = (psi(j) - psi(i)) / Vt
                + std::log(ni[edge.n0] / ni[edge.n1]);
            evaluation.continuityFlux = populationFlux
                ? sgBoltzmannPopulationContinuityFlux(
                    n(i), n(j), ni[edge.n0], ni[edge.n1],
                    psi(j) - psi(i), Vt, coefficient, true)
                : sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni[edge.n0], ni[edge.n1], psi(i), psi(j), phin(i), phin(j),
                Vt, coefficient);
            return evaluation;
        }
        if (!(ni[edge.n0] > 0.0) || !(ni[edge.n1] > 0.0) ||
            !(Nc[edge.n0] > 0.0) || !(Nc[edge.n1] > 0.0))
            return evaluation;
        const Real eta0 = (psi(i) - phin(i)) / Vt
            + std::log(ni[edge.n0] / Nc[edge.n0]);
        const Real eta1 = (psi(j) - phin(j)) / Vt
            + std::log(ni[edge.n1] / Nc[edge.n1]);
        const Real driftPotential = psi(j) - psi(i) + Vt * std::log(
            (ni[edge.n1] / Nc[edge.n1]) / (ni[edge.n0] / Nc[edge.n0]));
        evaluation.generalizedEinsteinFactor =
            sgGeneralizedEinsteinFactor(n(i), n(j), eta0, eta1);
        evaluation.bernoulliArgument = driftPotential /
            (Vt * evaluation.generalizedEinsteinFactor);
        evaluation.continuityFlux = sgElectronFermiDiracContinuityFlux(
            n(i), n(j), eta0, eta1, driftPotential, phin(i), phin(j),
            Vt, coefficient);
        return evaluation;
    };
    const auto holeEdgeSgFlux = [&](const Edge& edge, Real mobilityValue) {
        EdgeSgFluxEvaluation evaluation;
        if (!(mobilityValue > 0.0) || !(edge.length > 1.0e-30))
            return evaluation;
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real coefficient = mobilityValue * Vt * fieldFactor / edge.length;
        if (!fermiDirac) {
            evaluation.bernoulliArgument = (psi(j) - psi(i)) / Vt
                + std::log(ni[edge.n0] / ni[edge.n1]);
            evaluation.continuityFlux = populationFlux
                ? sgBoltzmannPopulationContinuityFlux(
                    p(i), p(j), ni[edge.n0], ni[edge.n1],
                    psi(i) - psi(j), Vt, coefficient, true)
                : sgHoleContinuityFluxFromQuasiFermiVariableNi(
                ni[edge.n0], ni[edge.n1], psi(i), psi(j), phip(i), phip(j),
                Vt, coefficient);
            return evaluation;
        }
        if (!(ni[edge.n0] > 0.0) || !(ni[edge.n1] > 0.0) ||
            !(Nv[edge.n0] > 0.0) || !(Nv[edge.n1] > 0.0))
            return evaluation;
        const Real eta0 = (phip(i) - psi(i)) / Vt
            + std::log(ni[edge.n0] / Nv[edge.n0]);
        const Real eta1 = (phip(j) - psi(j)) / Vt
            + std::log(ni[edge.n1] / Nv[edge.n1]);
        const Real driftPotential = psi(j) - psi(i) + Vt * std::log(
            (ni[edge.n0] / Nv[edge.n0]) / (ni[edge.n1] / Nv[edge.n1]));
        evaluation.generalizedEinsteinFactor =
            sgGeneralizedEinsteinFactor(p(i), p(j), eta0, eta1);
        evaluation.bernoulliArgument = driftPotential /
            (Vt * evaluation.generalizedEinsteinFactor);
        evaluation.continuityFlux = sgHoleFermiDiracContinuityFlux(
            p(i), p(j), eta0, eta1, driftPotential, phip(i), phip(j),
            Vt, coefficient);
        return evaluation;
    };

    std::vector<Real> rawElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawSignedElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> rawSignedHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> reconstructedElectronFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<Real> reconstructedHoleFlux(static_cast<std::size_t>(mesh.numEdges()), 0.0);
    std::vector<bool> activeElectronEdge(static_cast<std::size_t>(mesh.numEdges()), false);
    std::vector<bool> activeHoleEdge(static_cast<std::size_t>(mesh.numEdges()), false);
    std::vector<Point2> nodalElectronCurrent;
    std::vector<Point2> nodalHoleCurrent;
    if (needsFullEdgeFlux) {
        for (Index e = 0; e < mesh.numEdges(); ++e) {
            const Edge& edge = mesh.getEdge(e);
            const Real h = edge.length;
            if (h <= 1.0e-30 || edge.couple <= 0.0)
                continue;
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            const Real psi_i = psi(i);
            const Real psi_j = psi(j);
            const Real phin_i = phin(i);
            const Real phin_j = phin(j);
            const Real phip_i = phip(i);
            const Real phip_j = phip(j);
            const Real electronQf_i = electronQfForAvalancheGradient(
                psi_i, phin_i, n(i), ni[edge.n0], Vt, config);
            const Real electronQf_j = electronQfForAvalancheGradient(
                psi_j, phin_j, n(j), ni[edge.n1], Vt, config);
            const Real holeQf_i = holeQfForAvalancheGradient(
                psi_i, phip_i, p(i), ni[edge.n0], Vt, config);
            const Real holeQf_j = holeQfForAvalancheGradient(
                psi_j, phip_j, p(j), ni[edge.n1], Vt, config);
            const Real electricField = std::abs((psi_j - psi_i) / h) * fieldFactor;
            const Real electronQfField = std::abs((electronQf_j - electronQf_i) / h) * fieldFactor;
            const Real holeQfField = std::abs((holeQf_j - holeQf_i) / h) * fieldFactor;
            const Real electronMobilityField = (qfMobility ? electronQfField : electricField);
            const Real holeMobilityField = (qfMobility ? holeQfField : electricField);
            const Real mun = edgeMobilityFromCarrierFields(
                edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Electron,
                electronMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
            if (mun > 0.0) {
                const Real signedFlux = electronEdgeSgFlux(edge, mun).continuityFlux;
                rawSignedElectronFlux[static_cast<std::size_t>(e)] = signedFlux;
                rawElectronFlux[static_cast<std::size_t>(e)] = std::abs(signedFlux);
                activeElectronEdge[static_cast<std::size_t>(e)] = true;
            }
            const Real mup = edgeMobilityFromCarrierFields(
                edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Hole,
                holeMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
            if (mup > 0.0) {
                const Real signedFlux = holeEdgeSgFlux(edge, mup).continuityFlux;
                rawSignedHoleFlux[static_cast<std::size_t>(e)] = signedFlux;
                rawHoleFlux[static_cast<std::size_t>(e)] = std::abs(signedFlux);
                activeHoleEdge[static_cast<std::size_t>(e)] = true;
            }
        }

        if (nodalVectorCurrentReconstructedCurrent) {
            nodalElectronCurrent.resize(
                static_cast<std::size_t>(mesh.numNodes()), Point2::Zero());
            nodalHoleCurrent.resize(
                static_cast<std::size_t>(mesh.numNodes()), Point2::Zero());
            const auto electronFlux = [&](Index edgeId) {
                return rawSignedElectronFlux[static_cast<std::size_t>(edgeId)];
            };
            const auto holeFlux = [&](Index edgeId) {
                return rawSignedHoleFlux[static_cast<std::size_t>(edgeId)];
            };
            const auto electronActive = [&](Index edgeId) {
                return activeElectronEdge[static_cast<std::size_t>(edgeId)];
            };
            const auto holeActive = [&](Index edgeId) {
                return activeHoleEdge[static_cast<std::size_t>(edgeId)];
            };
            for (Index node = 0; node < mesh.numNodes(); ++node) {
                nodalElectronCurrent[static_cast<std::size_t>(node)] =
                    nodalLeastSquaresCurrentVector(
                        node, nodeEdges, mesh, electronFlux, electronActive);
                nodalHoleCurrent[static_cast<std::size_t>(node)] =
                    nodalLeastSquaresCurrentVector(
                        node, nodeEdges, mesh, holeFlux, holeActive);
            }
        }

        if (usesReconstructedSgCurrent) {
            for (Index e = 0; e < mesh.numEdges(); ++e) {
                reconstructedElectronFlux[static_cast<std::size_t>(e)] = dualFaceVectorCurrentMagnitude
                    ? medianDualFaceVectorReconstructedEdgeFluxMagnitude(
                        e, rawSignedElectronFlux, edgeCells, cellEdges, mesh)
                    : (nodalVectorCurrentReconstructedCurrent
                        ? 0.5 * (
                            nodalElectronCurrent[mesh.getEdge(e).n0].norm() +
                            nodalElectronCurrent[mesh.getEdge(e).n1].norm())
                        : (cellVectorCurrentReconstructedCurrent
                            ? cellVectorReconstructedEdgeFluxMagnitude(
                                e, rawSignedElectronFlux, edgeCells, cellEdges, mesh)
                            : cellSmoothedEdgeFluxMagnitude(
                                e, rawElectronFlux, edgeCells, cellEdges)));
                reconstructedHoleFlux[static_cast<std::size_t>(e)] = dualFaceVectorCurrentMagnitude
                    ? medianDualFaceVectorReconstructedEdgeFluxMagnitude(
                        e, rawSignedHoleFlux, edgeCells, cellEdges, mesh)
                    : (nodalVectorCurrentReconstructedCurrent
                        ? 0.5 * (
                            nodalHoleCurrent[mesh.getEdge(e).n0].norm() +
                            nodalHoleCurrent[mesh.getEdge(e).n1].norm())
                        : (cellVectorCurrentReconstructedCurrent
                            ? cellVectorReconstructedEdgeFluxMagnitude(
                                e, rawSignedHoleFlux, edgeCells, cellEdges, mesh)
                            : cellSmoothedEdgeFluxMagnitude(
                                e, rawHoleFlux, edgeCells, cellEdges)));
            }
        }
    }

    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        const Real h = edge.length;
        if (h <= 1.0e-30 || edge.couple <= 0.0)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real psi_i = psi(i);
        const Real psi_j = psi(j);
        const Real phin_i = phin(i);
        const Real phin_j = phin(j);
        const Real phip_i = phip(i);
        const Real phip_j = phip(j);

        const Real electronQf_i = electronQfForAvalancheGradient(
            psi_i, phin_i, n(i), ni[edge.n0], Vt, config);
        const Real electronQf_j = electronQfForAvalancheGradient(
            psi_j, phin_j, n(j), ni[edge.n1], Vt, config);
        const Real holeQf_i = holeQfForAvalancheGradient(
            psi_i, phip_i, p(i), ni[edge.n0], Vt, config);
        const Real holeQf_j = holeQfForAvalancheGradient(
            psi_j, phip_j, p(j), ni[edge.n1], Vt, config);
        const Real electricField = std::abs((psi_j - psi_i) / h) * fieldFactor;
        const Real electronQfField = std::abs((electronQf_j - electronQf_i) / h) * fieldFactor;
        const Real holeQfField = std::abs((holeQf_j - holeQf_i) / h) * fieldFactor;
        const Real electronCoefficientField = qfImpact
            ? edgeQuasiFermiCoefficientField(
                config, electronQfField, electricField, edgeCells, mesh, e,
                contactNodes, electronQfGradientCache, fieldFactor)
            : electricField;
        const Real holeCoefficientField = qfImpact
            ? edgeQuasiFermiCoefficientField(
                config, holeQfField, electricField, edgeCells, mesh, e,
                contactNodes, holeQfGradientCache, fieldFactor)
            : electricField;
        const Real electronMobilityField = (qfMobility ? electronQfField : electricField);
        const Real holeMobilityField = (qfMobility ? holeQfField : electricField);

        const Real nAvg = 0.5 * (n(i) + n(j));
        const Real pAvg = 0.5 * (p(i) + p(j));
        const Real nMid = cellReconstructedAvalancheMidpointDensity(
            config, n(i), n(j), psi_i, psi_j, Vt);
        const Real pMid = cellReconstructedAvalancheMidpointDensity(
            config, p(i), p(j), psi_j, psi_i, Vt);
        const Real signedElectricField01 = -(psi_j - psi_i) / h * fieldFactor;

        const Real edgeArea = avalancheSourceEdgeArea(
            config, edgeCells, mesh, e, &cellMaterials);
        SgEdgeCurrentAvalancheSourceRecord record;
        record.edgeId = e;
        record.node0 = edge.n0;
        record.node1 = edge.n1;
        record.edgeLength = h;
        record.edgeCouple = edge.couple;
        record.edgeAreaProxy = edgeArea;
        record.electricField = electricField;
        if (sentaurusEparallelImpact) {
            bool validElectricGradient = false;
            const Point2 electricGradient = eparallelElectricGradientForEdge(
                config,
                edgeCells,
                mesh,
                e,
                electricGradientCache,
                nodalElectricGradientCache,
                validElectricGradient);
            if (validElectricGradient) {
                record.electricFieldVector = -fieldFactor * electricGradient;
            } else {
                const Node& node0 = mesh.getNode(edge.n0);
                const Node& node1 = mesh.getNode(edge.n1);
                record.electricFieldVector = signedElectricField01 *
                    Point2{(node1.x - node0.x) / h, (node1.y - node0.y) / h};
            }
            // SG electron flux is a particle flux; conventional Jn points in
            // the opposite direction. Hole particle flux and Jp are aligned.
            if (nodalVectorCurrentReconstructedCurrent) {
                record.electronCurrentVector = -0.5 * (
                    nodalElectronCurrent[edge.n0] +
                    nodalElectronCurrent[edge.n1]);
                record.holeCurrentVector = 0.5 * (
                    nodalHoleCurrent[edge.n0] +
                    nodalHoleCurrent[edge.n1]);
            } else {
                record.electronCurrentVector = -edgeAveragedCellVectorCurrent(
                    e, rawSignedElectronFlux, edgeCells, cellEdges, mesh);
                record.holeCurrentVector = edgeAveragedCellVectorCurrent(
                    e, rawSignedHoleFlux, edgeCells, cellEdges, mesh);
            }
        }
        record.electronMobilityDrivingField = electronMobilityField;
        record.holeMobilityDrivingField = holeMobilityField;

        const Real mun = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Electron,
            electronMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
        record.electronMobility = mun;
        record.electronLowFieldMobility = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e,
            CarrierType::Electron, 0.0, &mobilityConfig, &psi, &n, &p);
        const Real mup = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e, CarrierType::Hole,
            holeMobilityField, &mobilityConfig, &psi, &n, &p, &phin, &phip);
        record.holeMobility = mup;
        record.holeLowFieldMobility = edgeMobilityFromCarrierFields(
            edgeCells, mesh, doping, mobility, cellMaterials, e,
            CarrierType::Hole, 0.0, &mobilityConfig, &psi, &n, &p);
        constexpr bool IncludeElectronNiGradientDrift = true;
        const Real electronContinuityCoefficient =
            mun > 0.0 ? mun * Vt * fieldFactor / h : 0.0;
        const EdgeSgFluxEvaluation electronSg = electronEdgeSgFlux(edge, mun);
        const EdgeSgFluxEvaluation holeSg = holeEdgeSgFlux(edge, mup);
        const Real electronContinuityFlux01 = electronSg.continuityFlux;
        const Real holeContinuityFlux01 = holeSg.continuityFlux;
        record.electronSgUsesFermiDirac = fermiDirac;
        record.electronSgGeneralizedEinsteinFactor =
            electronSg.generalizedEinsteinFactor;
        record.electronSgGeneralizedBernoulliArgument =
            electronSg.bernoulliArgument;
        record.holeSgUsesFermiDirac = fermiDirac;
        record.holeSgGeneralizedEinsteinFactor =
            holeSg.generalizedEinsteinFactor;
        record.holeSgGeneralizedBernoulliArgument = holeSg.bernoulliArgument;
        // SG continuity fluxes use the particle-flux convention, so the
        // physical charge-current magnitude is |F_p - F_n|.
        const Real conservedTotalFluxMagnitude =
            conservedTotalCurrentFluxMagnitude(
                electronContinuityFlux01, holeContinuityFlux01);
        if (collectElectronSgDiagnostics && !fermiDirac && !populationFlux) {
            record.electronSgDiagnosticsCollected = true;
            record.electronSgFluxDecomposition =
                sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
                    ni[edge.n0],
                    ni[edge.n1],
                    psi_i,
                    psi_j,
                    phin_i,
                    phin_j,
                    Vt,
                    electronContinuityCoefficient,
                    IncludeElectronNiGradientDrift);
            record.electronSgProductionSignedFluxNative = electronContinuityFlux01;
            const Real electronSgReconstructionScale = std::max({
                std::abs(record.electronSgProductionSignedFluxNative),
                std::abs(record.electronSgFluxDecomposition.reconstructedFlux),
                std::abs(record.electronSgFluxDecomposition.coef)
                    * (std::abs(record.electronSgFluxDecomposition.leftTerm)
                       + std::abs(record.electronSgFluxDecomposition.rightTerm)),
                Real{1.0e-300}});
            record.electronSgReconstructionRelativeError =
                std::abs(record.electronSgProductionSignedFluxNative
                         - record.electronSgFluxDecomposition.reconstructedFlux)
                / electronSgReconstructionScale;

            const Real referenceScale = std::max({
                std::abs(record.electronSgProductionSignedFluxNative),
                record.electronSgFluxDecomposition.highPrecisionReferenceTermScale,
                Real{1.0e-300}});
            const vela::ArithmeticReal referenceScaleLong =
                static_cast<vela::ArithmeticReal>(referenceScale);
            const vela::ArithmeticReal referenceFluxLong = static_cast<vela::ArithmeticReal>(
                record.electronSgFluxDecomposition.highPrecisionReferenceFlux);
            record.electronSgProductionVsReferenceRelativeError =
                static_cast<Real>(std::abs(
                    static_cast<vela::ArithmeticReal>(
                        record.electronSgProductionSignedFluxNative)
                    - referenceFluxLong) / referenceScaleLong);
            record.electronSgStableVsReferenceRelativeError =
                static_cast<Real>(std::abs(
                    static_cast<vela::ArithmeticReal>(
                        record.electronSgFluxDecomposition.stableFactorizedFlux)
                    - referenceFluxLong) / referenceScaleLong);
        } else if (collectElectronSgDiagnostics) {
            // The legacy left/right decomposition is specific to the
            // Boltzmann variable-ni formula.  Fermi-Dirac diagnostics expose
            // the generalized Einstein factor and Bernoulli argument.  Keep
            // the endpoint and algebraic fields populated so edge-audit CSVs
            // remain useful across both statistics modes.
            record.electronSgDiagnosticsCollected = true;
            record.electronSgProductionSignedFluxNative =
                electronContinuityFlux01;
            auto& decomposition = record.electronSgFluxDecomposition;
            decomposition.ni0 = ni[edge.n0];
            decomposition.ni1 = ni[edge.n1];
            decomposition.n0 = n(i);
            decomposition.n1 = n(j);
            decomposition.psi0 = psi_i;
            decomposition.psi1 = psi_j;
            decomposition.phin0 = phin_i;
            decomposition.phin1 = phin_j;
            decomposition.eta = electronSg.bernoulliArgument;
            const SGEdgeWeights generalizedWeights =
                sgEdgeWeights(electronSg.bernoulliArgument, 1.0);
            decomposition.bernoulliMinusEta = generalizedWeights.b_minus;
            decomposition.bernoulliEta = generalizedWeights.b_plus;
            decomposition.coef = electronContinuityCoefficient
                * electronSg.generalizedEinsteinFactor;
            decomposition.leftTerm = generalizedWeights.b_minus * n(i);
            decomposition.rightTerm = generalizedWeights.b_plus * n(j);
            decomposition.signedDifference =
                decomposition.leftTerm - decomposition.rightTerm;
            decomposition.reconstructedFlux =
                decomposition.coef * decomposition.signedDifference;
            decomposition.stableFactorizedFlux = electronContinuityFlux01;
            decomposition.highPrecisionReferenceFlux = electronContinuityFlux01;
            decomposition.includeNiGradientDrift = true;
            decomposition.flatQuasiFermiShortCircuit = phin_i == phin_j;
        }

        if (mun > 0.0) {
            record.electronImpactField = sentaurusEparallelImpact
                ? sentaurusEparallelAvalancheDrivingField(
                    record.electricFieldVector, record.electronCurrentVector)
                : (currentAlignedImpact
                    ? parallelCurrentAvalancheDrivingField(
                        signedElectricField01, electronContinuityFlux01)
                    : electronAvalancheDrivingField(
                        config, electronCoefficientField, electricField, nAvg));
            record.electronRawSignedFluxProxy = electronContinuityFlux01;
            record.electronRawFluxProxy = std::abs(electronContinuityFlux01);
            record.electronReconstructedFluxProxy = usesReconstructedSgCurrent
                ? reconstructedElectronFlux[static_cast<std::size_t>(e)]
                : record.electronRawFluxProxy;
            record.electronFluxProxy = selectAvalancheCurrentFluxProxy(
                config,
                record.electronRawFluxProxy,
                record.electronReconstructedFluxProxy,
                mun,
                nMid,
                record.electronImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            record.electronFinalOverRawFluxProxy = record.electronRawFluxProxy > 0.0
                ? record.electronFluxProxy / record.electronRawFluxProxy
                : 0.0;
            record.electronAlpha = edgeIonizationCoefficient(
                config, impact, edgeCells, mesh, e, record.electronImpactField, true);
            record.electronSourceIntegral =
                record.electronAlpha * record.electronFluxProxy * edgeArea;
            record.edgeSourceIntegral += record.electronSourceIntegral;
        }

        if (mup > 0.0) {
            record.holeImpactField = sentaurusEparallelImpact
                ? sentaurusEparallelAvalancheDrivingField(
                    record.electricFieldVector, record.holeCurrentVector)
                : (currentAlignedImpact
                    ? parallelCurrentAvalancheDrivingField(
                        signedElectricField01, holeContinuityFlux01)
                    : holeAvalancheDrivingField(
                        config, holeCoefficientField, electricField, pAvg));
            record.holeRawSignedFluxProxy = holeContinuityFlux01;
            record.holeRawFluxProxy = std::abs(holeContinuityFlux01);
            record.holeReconstructedFluxProxy = usesReconstructedSgCurrent
                ? reconstructedHoleFlux[static_cast<std::size_t>(e)]
                : record.holeRawFluxProxy;
            record.holeFluxProxy = selectAvalancheCurrentFluxProxy(
                config,
                record.holeRawFluxProxy,
                record.holeReconstructedFluxProxy,
                mup,
                pMid,
                record.holeImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            record.holeFinalOverRawFluxProxy = record.holeRawFluxProxy > 0.0
                ? record.holeFluxProxy / record.holeRawFluxProxy
                : 0.0;
            record.holeAlpha = edgeIonizationCoefficient(
                config, impact, edgeCells, mesh, e, record.holeImpactField, false);
            record.holeSourceIntegral =
                record.holeAlpha * record.holeFluxProxy * edgeArea;
            record.edgeSourceIntegral += record.holeSourceIntegral;
        }

        EdgeAvalancheDirectionalWeights weights;
        if (directionalEdgePartition) {
            weights = edgeAvalancheDirectionalWeights(
                edgeCells,
                mesh,
                e,
                electronQfGradientCache,
                holeQfGradientCache);
        }
        record.electronNode0SourceIntegral =
            weights.electronNode0 * record.electronSourceIntegral;
        record.electronNode1SourceIntegral =
            weights.electronNode1 * record.electronSourceIntegral;
        record.holeNode0SourceIntegral =
            weights.holeNode0 * record.holeSourceIntegral;
        record.holeNode1SourceIntegral =
            weights.holeNode1 * record.holeSourceIntegral;
        record.node0SourceIntegral =
            record.electronNode0SourceIntegral + record.holeNode0SourceIntegral;
        record.node1SourceIntegral =
            record.electronNode1SourceIntegral + record.holeNode1SourceIntegral;
        records.push_back(record);
    }
    if (config.sourceMappingMode == "nodal_eparallel_p1") {
        std::vector<Point2> electricGradient(mesh.numNodes(), Point2::Zero());
        for (Index node = 0; node < mesh.numNodes(); ++node) {
            if (node < nodalElectricGradientCache.valid.size() &&
                nodalElectricGradientCache.valid[node]) {
                electricGradient[node] =
                    fieldFactor * nodalElectricGradientCache.gradients[node];
            }
        }
        std::vector<Real> nodeMeasure(mesh.numNodes(), 0.0);
        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            if (cellId >= cellMaterials.size() ||
                !isTransportMaterial(cellMaterials[cellId])) {
                continue;
            }
            const Cell& cell = mesh.getCell(cellId);
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
                continue;
            const Real share = triangleArea(mesh, cell) / 3.0;
            for (const Index node : cell.node_ids)
                nodeMeasure[node] += share;
        }

        std::vector<Real> electronNodeSource(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeSource(mesh.numNodes(), 0.0);
        std::vector<Real> electronNodeDrive(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeDrive(mesh.numNodes(), 0.0);
        std::vector<Real> electronNodeAlpha(mesh.numNodes(), 0.0);
        std::vector<Real> holeNodeAlpha(mesh.numNodes(), 0.0);
        for (Index node = 0; node < mesh.numNodes(); ++node) {
            const Point2 electricField = -electricGradient[node];
            const Point2 electronCurrent = -nodalElectronCurrent[node];
            const Point2 holeCurrent = nodalHoleCurrent[node];
            electronNodeDrive[node] = sentaurusEparallelAvalancheDrivingField(
                electricField, electronCurrent);
            holeNodeDrive[node] = sentaurusEparallelAvalancheDrivingField(
                electricField, holeCurrent);
            electronNodeAlpha[node] =
                impact.electronCoefficient(electronNodeDrive[node]);
            holeNodeAlpha[node] =
                impact.holeCoefficient(holeNodeDrive[node]);
            electronNodeSource[node] = electronNodeAlpha[node] *
                electronCurrent.norm() * nodeMeasure[node];
            holeNodeSource[node] = holeNodeAlpha[node] *
                holeCurrent.norm() * nodeMeasure[node];
        }

        std::vector<Real> nodeEdgeMeasure(mesh.numNodes(), 0.0);
        for (const auto& record : records) {
            const Real halfMeasure = 0.5 * record.edgeAreaProxy;
            nodeEdgeMeasure[record.node0] += halfMeasure;
            nodeEdgeMeasure[record.node1] += halfMeasure;
        }
        for (auto& record : records) {
            const Real halfMeasure = 0.5 * record.edgeAreaProxy;
            const Real weight0 = nodeEdgeMeasure[record.node0] > 0.0
                ? halfMeasure / nodeEdgeMeasure[record.node0] : 0.0;
            const Real weight1 = nodeEdgeMeasure[record.node1] > 0.0
                ? halfMeasure / nodeEdgeMeasure[record.node1] : 0.0;
            record.electronNode0SourceIntegral =
                weight0 * electronNodeSource[record.node0];
            record.electronNode1SourceIntegral =
                weight1 * electronNodeSource[record.node1];
            record.holeNode0SourceIntegral = weight0 * holeNodeSource[record.node0];
            record.holeNode1SourceIntegral = weight1 * holeNodeSource[record.node1];
            record.node0ElectricFieldVector = -electricGradient[record.node0];
            record.node1ElectricFieldVector = -electricGradient[record.node1];
            record.electronNode0CurrentVector = -nodalElectronCurrent[record.node0];
            record.electronNode1CurrentVector = -nodalElectronCurrent[record.node1];
            record.holeNode0CurrentVector = nodalHoleCurrent[record.node0];
            record.holeNode1CurrentVector = nodalHoleCurrent[record.node1];
            record.electronNode0ImpactField = electronNodeDrive[record.node0];
            record.electronNode1ImpactField = electronNodeDrive[record.node1];
            record.holeNode0ImpactField = holeNodeDrive[record.node0];
            record.holeNode1ImpactField = holeNodeDrive[record.node1];
            record.electronNode0Alpha = electronNodeAlpha[record.node0];
            record.electronNode1Alpha = electronNodeAlpha[record.node1];
            record.holeNode0Alpha = holeNodeAlpha[record.node0];
            record.holeNode1Alpha = holeNodeAlpha[record.node1];
            record.electronSourceIntegral =
                record.electronNode0SourceIntegral + record.electronNode1SourceIntegral;
            record.holeSourceIntegral =
                record.holeNode0SourceIntegral + record.holeNode1SourceIntegral;
            record.node0SourceIntegral =
                record.electronNode0SourceIntegral + record.holeNode0SourceIntegral;
            record.node1SourceIntegral =
                record.electronNode1SourceIntegral + record.holeNode1SourceIntegral;
            record.edgeSourceIntegral =
                record.electronSourceIntegral + record.holeSourceIntegral;
        }
    }
    return records;
}

inline void addCellMappedEdgeSourceToNodes(
    std::vector<Real>&                       target,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    const SgEdgeCurrentAvalancheSourceRecord& record,
    Real                                     sourceIntegral)
{
    if (record.edgeId >= edgeCells.size() || sourceIntegral == 0.0)
        return;
    const auto& cells = edgeCells[record.edgeId];
    Real areaSum = 0.0;
    for (Index cellId : cells) {
        if (cellId < mesh.numCells())
            areaSum += triangleArea(mesh, mesh.getCell(cellId));
    }
    if (areaSum <= 0.0) {
        if (record.node0 < target.size()) target[record.node0] += 0.5 * sourceIntegral;
        if (record.node1 < target.size()) target[record.node1] += 0.5 * sourceIntegral;
        return;
    }
    for (Index cellId : cells) {
        if (cellId >= mesh.numCells())
            continue;
        const Cell& cell = mesh.getCell(cellId);
        if (cell.node_ids.empty())
            continue;
        const Real cellShare = sourceIntegral * triangleArea(mesh, cell) / areaSum;
        const Real nodeShare = cellShare / static_cast<Real>(cell.node_ids.size());
        for (Index nodeId : cell.node_ids) {
            if (nodeId < target.size())
                target[nodeId] += nodeShare;
        }
    }
}

inline void addMappedEdgeSourceToNodes(
    const ImpactIonizationModelConfig&       config,
    std::vector<Real>&                       target,
    const std::vector<std::vector<Index>>&   edgeCells,
    const DeviceMesh&                        mesh,
    const SgEdgeCurrentAvalancheSourceRecord& record,
    Real                                     node0DirectionalSource,
    Real                                     node1DirectionalSource,
    Real                                     sourceIntegral)
{
    if (config.sourceMappingMode == "cell_F_cell_alpha_cell_G_to_node") {
        addCellMappedEdgeSourceToNodes(target, edgeCells, mesh, record, sourceIntegral);
        return;
    }
    if (config.sourceMappingMode == "edge_F_edge_alpha_edge_G_to_node") {
        if (record.node0 < target.size()) target[record.node0] += 0.5 * sourceIntegral;
        if (record.node1 < target.size()) target[record.node1] += 0.5 * sourceIntegral;
        return;
    }
    if (record.node0 < target.size()) target[record.node0] += node0DirectionalSource;
    if (record.node1 < target.size()) target[record.node1] += node1DirectionalSource;
}
inline SgAvalancheSourceComponentIntegrals sgEdgeCurrentAvalancheSourceComponentIntegrals(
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
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    SgAvalancheSourceComponentIntegrals source;
    source.electron.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.hole.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.combined.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const auto records = sgEdgeCurrentAvalancheSourceRecords(
        config,
        impact,
        mobilityConfig,
        mobility,
        edgeCells,
        mesh,
        doping,
        cellMaterials,
        psi,
        phin,
        phip,
        n,
        p,
        ni,
        Vt,
        fieldFactor,
        false,
        carrierStatistics,
        Nc,
        Nv,
        populationFlux);
    for (const auto& record : records) {
        addMappedEdgeSourceToNodes(
            config, source.electron, edgeCells, mesh, record,
            record.electronNode0SourceIntegral,
            record.electronNode1SourceIntegral,
            record.electronSourceIntegral);
        addMappedEdgeSourceToNodes(
            config, source.hole, edgeCells, mesh, record,
            record.holeNode0SourceIntegral,
            record.holeNode1SourceIntegral,
            record.holeSourceIntegral);
        addMappedEdgeSourceToNodes(
            config, source.combined, edgeCells, mesh, record,
            record.node0SourceIntegral,
            record.node1SourceIntegral,
            record.edgeSourceIntegral);
    }
    return source;
}

inline SgAvalancheSourceComponentIntegrals
currentDensityAvalancheSourceComponentIntegrals(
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
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    if (usesIalElementAvalancheSource(config) || usesPhuMobElementAvalancheSource(config)) {
        SgAvalancheSourceComponentIntegrals source;
        source.electron.assign(mesh.numNodes(),0.);
        source.hole.assign(mesh.numNodes(),0.);
        source.combined.assign(mesh.numNodes(),0.);
        for (const auto& cell:mesh.cells()) {
            if (mesh.getRegion(cell.region_id).material!="Si") continue;
            std::array<Real,3> lp,lfn,lfp,ln,lh;
            for (std::size_t i=0;i<3;++i) {
                const auto id=cell.node_ids.at(i);
                lp[i]=psi[id];lfn[i]=phin[id];lfp[i]=phip[id];ln[i]=n[id];lh[i]=p[id];
            }
            const auto local=usesPhuMobElementAvalancheSource(config)
                ? phumobElementAvalancheSourceIntegralsLocal(config,mobilityConfig,mesh,doping,cellMaterials,cell.id,lp,lfn,lfp,ln,lh)
                : ialElementAvalancheSourceIntegralsLocal(config,mobilityConfig,mesh,doping,cell.id,lp,lfn,lfp,ln,lh);
            for (std::size_t i=0;i<3;++i) {
                const auto id=cell.node_ids[i];source.electron[id]+=local.electron[i];
                source.hole[id]+=local.hole[i];source.combined[id]+=local.combined[i];
            }
        }
        return source;
    }
    if (usesElementEdgeGssLauxAvalancheSource(config)) {
        SgAvalancheSourceComponentIntegrals source;
        source.electron.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        source.hole.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        source.combined.assign(
            static_cast<std::size_t>(mesh.numNodes()), 0.0);
        const auto records = elementEdgeGssLauxAvalancheSourceRecords(
            config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
            cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor, populationFlux);
        for (const auto& record : records) {
            const Cell& cell = mesh.getCell(record.cellId);
            for (std::size_t localNode = 0; localNode < 3; ++localNode) {
                const Index node = cell.node_ids[localNode];
                source.electron[node] +=
                    record.electronSourceIntegrals[localNode];
                source.hole[node] +=
                    record.holeSourceIntegrals[localNode];
                source.combined[node] +=
                    record.combinedSourceIntegrals[localNode];
            }
        }
        return source;
    }

    if (!usesTriangleGssAvalancheSource(config)) {
        return sgEdgeCurrentAvalancheSourceComponentIntegrals(
            config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
            cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor,
            carrierStatistics, Nc, Nv, populationFlux);
    }

    SgAvalancheSourceComponentIntegrals source;
    source.electron.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.hole.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    source.combined.assign(static_cast<std::size_t>(mesh.numNodes()), 0.0);
    const auto records = triangleGssAvalancheSourceRecords(
        config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
        cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor);
    for (const auto& record : records) {
        const Real electronNodeSource = 0.5 * record.electronSourceIntegral;
        const Real holeNodeSource = 0.5 * record.holeSourceIntegral;
        source.electron[record.node0] += electronNodeSource;
        source.electron[record.node1] += electronNodeSource;
        source.hole[record.node0] += holeNodeSource;
        source.hole[record.node1] += holeNodeSource;
        source.combined[record.node0] += record.node0SourceIntegral;
        source.combined[record.node1] += record.node1SourceIntegral;
    }
    return source;
}

inline std::vector<Real> currentDensityAvalancheSourceIntegrals(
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
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {},
    bool                               populationFlux = false)
{
    return currentDensityAvalancheSourceComponentIntegrals(
        config, impact, mobilityConfig, mobility, edgeCells, mesh, doping,
        cellMaterials, psi, phin, phip, n, p, ni, Vt, fieldFactor,
        carrierStatistics, Nc, Nv, populationFlux).combined;
}

inline std::vector<Real> sgEdgeCurrentAvalancheSourceIntegrals(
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
    const CarrierStatisticsConfig&     carrierStatistics = {},
    const std::vector<Real>&           Nc = {},
    const std::vector<Real>&           Nv = {})
{
    std::vector<Real> source(mesh.numNodes(), 0.0);
    const auto records = sgEdgeCurrentAvalancheSourceRecords(
        config,
        impact,
        mobilityConfig,
        mobility,
        edgeCells,
        mesh,
        doping,
        cellMaterials,
        psi,
        phin,
        phip,
        n,
        p,
        ni,
        Vt,
        fieldFactor,
        false,
        carrierStatistics,
        Nc,
        Nv);
    for (const auto& record : records) {
        addMappedEdgeSourceToNodes(
            config, source, edgeCells, mesh, record,
            record.node0SourceIntegral,
            record.node1SourceIntegral,
            record.edgeSourceIntegral);
    }
    return source;
}

inline Real impactIonizationGenerationRate(
    const ImpactIonizationModelConfig& config,
    const ImpactIonizationModel&       impact,
    const MobilityModelConfig&         mobilityConfig,
    const MobilityModel&               mobility,
    const std::vector<std::vector<Index>>& nodeCells,
    const DeviceMesh&                  mesh,
    const DopingModel&                 doping,
    const std::vector<Material>&       cellMaterials,
    Index                              nodeId,
    Real                               electricField,
    Real                               electronDrivingField,
    Real                               holeDrivingField,
    Real                               n,
    Real                               p)
{
    if (config.generation != "current_density")
        return impact.generationRate(electricField, n, p);

    const Real electronImpactField = electronAvalancheDrivingField(
        config, electronDrivingField, electricField, n);
    const Real holeImpactField = holeAvalancheDrivingField(
        config, holeDrivingField, electricField, p);
    const Real alphaN = impact.electronCoefficient(electronImpactField);
    const Real alphaP = impact.holeCoefficient(holeImpactField);
    const Real mun = nodeMobility(
        nodeCells, mesh, doping, mobility, cellMaterials, nodeId, CarrierType::Electron,
        electronImpactField, &mobilityConfig, n, p);
    const Real mup = nodeMobility(
        nodeCells, mesh, doping, mobility, cellMaterials, nodeId, CarrierType::Hole,
        holeImpactField, &mobilityConfig, n, p);
    return alphaN * mun * std::max(n, 0.0) * std::abs(electronImpactField) +
           alphaP * mup * std::max(p, 0.0) * std::abs(holeImpactField);
}

} // namespace vela::detail
