#include "vela/solver/NewtonSolver.h"
#include "vela/simulation/PrimaryVariableCoordinates.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/numerics/SplitContactVoltage.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/physics/CarrierStatistics.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vela {

namespace {

Real ohmicContactNetDoping(const DeviceMesh& mesh,
                           const DopingModel& doping,
                           const Contact& contact,
                           Index nodeId,
                           bool dominantSignedContactMean)
{
    const Real local = doping.netDoping(nodeId);
    if (!dominantSignedContactMean)
        return local;
    if (contact.node_ids.empty())
        return local;

    Real sum = 0.0;
    for (Index nid : contact.node_ids)
        sum += doping.netDoping(nid);
    const Real mean = sum / static_cast<Real>(contact.node_ids.size());

    // Contact nodes in imported meshes can include compensated/tie points whose
    // node-owned signed doping flips relative to the contact side. For Ohmic
    // BC reconstruction, align those outliers with the contact-local average
    // polarity to avoid injecting an opposite-type built-in potential on one
    // endpoint of the same terminal.
    if (mean == 0.0 || local == 0.0)
        return mean != 0.0 ? mean : local;
    if ((local > 0.0 && mean > 0.0) || (local < 0.0 && mean < 0.0))
        return local;
    return mean;
}

Real maxRelativePermittivityAcrossRegions(const DeviceMesh& mesh,
                                          const MaterialDatabase& matdb,
                                          Real temperature_K)
{
    Real maxEpsr = 0.0;
    for (const Region& region : mesh.regions()) {
        const Material& material = matdb.getMaterial(region.material, temperature_K);
        maxEpsr = std::max(maxEpsr, material.eps_r);
    }
    return std::max(maxEpsr, 1.0);
}

Real maxIntrinsicDensityAcrossRegions(const DeviceMesh& mesh,
                                      const MaterialDatabase& matdb,
                                      Real temperature_K)
{
    Real maxNi = 1.0;
    for (const Region& region : mesh.regions()) {
        const Material& material = matdb.getMaterial(region.material, temperature_K);
        maxNi = std::max(maxNi, material.ni);
    }
    return maxNi;
}

DDScalingSpec baseNewtonScaling(const DeviceMesh& mesh,
                                       const MaterialDatabase& matdb,
                                       const DopingModel& doping,
                                       const NewtonConfig& cfg)
{
    DDScalingSpec scaling;
    scaling.poissonChargeVolumePolicy = cfg.poissonChargeVolumePolicy;
    scaling.poissonPerCellPermittivity = cfg.poissonPerCellPermittivity;
    if (!cfg.inputScaling.isUnitScaling())
        return scaling;

    const Real epsRef = constants::eps0 *
        maxRelativePermittivityAcrossRegions(mesh, matdb, cfg.temperature_K);
    const Real niFloor =
        maxIntrinsicDensityAcrossRegions(mesh, matdb, cfg.temperature_K);
    const UnitScalingSystem::AutoInputs autoInputs =
        UnitScalingSystem::autoInputsFrom(mesh, doping, matdb, niFloor);
    const UnitScalingSystem sc = UnitScalingSystem::fromInputs(
        cfg.temperature_K, epsRef, autoInputs, cfg.unitScalingRefs, cfg.inputScaling.unitSystem());

    scaling.enabled = true;
    scaling.V0 = sc.V0();
    scaling.C0 = sc.C0();
    scaling.mu0 = sc.mu0();
    scaling.D0 = sc.D0();
    scaling.L0 = sc.L0();
    scaling.permittivityReference_F_per_m = epsRef;
    scaling.unitSystem = cfg.inputScaling.unitSystem();
    scaling.chargeAreaFactor = cfg.inputScaling.unitSystem().chargeAreaFactor();
    scaling.chargeLineFactor = cfg.inputScaling.unitSystem().chargeLineFactor();
    scaling.fieldFromCoordinateDeltaFactor = cfg.inputScaling.unitSystem().fieldFromCoordinateDeltaFactor();
    scaling.currentDensityLineIntegralFactor =
        cfg.inputScaling.unitSystem().currentDensityAM2PerInternal() *
        cfg.inputScaling.unitSystem().lengthMPerInternal();
    return scaling;
}

bool hasContactBiasForRecovery(const std::unordered_map<std::string, Real>& biases,
                               const std::string& name)
{
    if (biases.find(name) != biases.end())
        return true;
    auto lower = [](std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        return s;
    };
    const std::string target = lower(name);
    for (const auto& [key, value] : biases) {
        (void)value;
        if (lower(key) == target)
            return true;
    }
    return false;
}

} // namespace

NewtonCarrierRowRecoveryResult recoverCarrierRowsWithGummelDensity(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    const std::unordered_map<std::string, Real>& contactBiases,
    const NewtonConfig& cfg,
    const DDSolution& state,
    const std::vector<NewtonCarrierRowConvergenceViolation>& violations,
    const NewtonCarrierRowRecoveryConfig& recovery,
    const ContactSpecsMap& contactSpecs)
{
    NewtonCarrierRowRecoveryResult result;
    result.solution = state;
    result.mode = recovery.mode;
    if (recovery.mode != "gummel_density" || violations.empty())
        return result;
    result.attempted = true;
    result.cyclesAttempted = 1;

    const double Vt = thermalVoltageForInputs(cfg.temperature_K, cfg.unitScalingRefs);
    MobilityModelConfig mobilityConfig = cfg.mobility;
    RecombinationModelConfig recombinationConfig = cfg.sourceConfig();
    const DDScalingSpec scaling = baseNewtonScaling(mesh, matdb, doping, cfg);

    DDAssembler densityAssembler(
        mesh,
        matdb,
        doping,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg.bandgapNarrowing,
        cfg.impactIonization,
        {},
        {},
        scaling,
        cfg.carrierStatistics);
    CoupledDDAssembler qfAssembler(
        mesh,
        matdb,
        doping,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg.bandgapNarrowing,
        cfg.impactIonization,
        {},
        {},
        scaling,
        cfg.carrierDiagonalFloor,
        cfg.carrierStatistics);

    const int nNodes = static_cast<int>(mesh.numNodes());
    if (state.psi.size() != nNodes || state.phin.size() != nNodes ||
        state.phip.size() != nNodes || state.n.size() != nNodes ||
        state.p.size() != nNodes) {
        throw std::invalid_argument(
            "recoverCarrierRowsWithGummelDensity: state size does not match mesh.");
    }

    VectorXd psi = scaling.enabled ? (state.psi / scaling.V0) : state.psi;
    VectorXd nOld = scaling.enabled ? (state.n / scaling.C0) : state.n;
    VectorXd pOld = scaling.enabled ? (state.p / scaling.C0) : state.p;

    std::unordered_map<Index, Real> nBC;
    std::unordered_map<Index, Real> pBC;
    const auto& ni = qfAssembler.intrinsicDensity();
    const auto& Nc = qfAssembler.electronDensityOfStates();
    const auto& Nv = qfAssembler.holeDensityOfStates();
    const bool dominantSignedContactMean =
        cfg.contactBoundaryReconstruction == "dominant_signed_contact_mean";
    for (Index c = 0; c < mesh.numContacts(); ++c) {
        const Contact& contact = mesh.getContact(c);
        if (!hasContactBiasForRecovery(contactBiases, contact.name))
            continue;
        const auto specIt = contactSpecs.find(contact.name);
        if (specIt != contactSpecs.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }
        for (Index node : contact.node_ids) {
            const Real niNode = ni[static_cast<std::size_t>(node)];
            const Real ndop = ohmicContactNetDoping(
                mesh, doping, contact, node, dominantSignedContactMean);
            const EquilibriumCarrierState equilibrium = equilibriumCarrierState(
                ndop, niNode, Nc[static_cast<std::size_t>(node)],
                Nv[static_cast<std::size_t>(node)], Vt, cfg.carrierStatistics);
            nBC[node] = scaling.enabled ? (equilibrium.n / scaling.C0) : equilibrium.n;
            pBC[node] = scaling.enabled ? (equilibrium.p / scaling.C0) : equilibrium.p;
        }
    }

    LinearSolver linearSolver;
    VectorXd nNew = nOld;
    VectorXd pNew = pOld;
    const int densityPasses = std::max(1, recovery.maxAttempts);
    const Real densityChangeReltol = std::max<Real>(0.0, recovery.densityChangeReltol);
    for (int pass = 0; pass < densityPasses; ++pass) {
        const VectorXd nBefore = nNew;
        const VectorXd pBefore = pNew;
        densityAssembler.assembleElectronContinuity(psi, nNew, pNew);
        densityAssembler.applyDirichlet(nBC);
        VectorXd nCandidate = linearSolver.solve(densityAssembler.matrix(), densityAssembler.rhs());
        for (int i = 0; i < nNodes; ++i) {
            if (nBC.find(static_cast<Index>(i)) == nBC.end() && nCandidate(i) <= 0.0)
                nCandidate(i) = std::numeric_limits<Real>::min();
        }

        densityAssembler.assembleHoleContinuity(psi, nCandidate, pNew);
        densityAssembler.applyDirichlet(pBC);
        VectorXd pCandidate = linearSolver.solve(densityAssembler.matrix(), densityAssembler.rhs());
        for (int i = 0; i < nNodes; ++i) {
            if (pBC.find(static_cast<Index>(i)) == pBC.end() && pCandidate(i) <= 0.0)
                pCandidate(i) = std::numeric_limits<Real>::min();
        }

        Real maxRelChange = 0.0;
        for (int i = 0; i < nNodes; ++i) {
            const Real nDenom = std::max({std::abs(nBefore(i)), std::abs(nCandidate(i)), std::numeric_limits<Real>::min()});
            const Real pDenom = std::max({std::abs(pBefore(i)), std::abs(pCandidate(i)), std::numeric_limits<Real>::min()});
            maxRelChange = std::max(maxRelChange, std::abs(nCandidate(i) - nBefore(i)) / nDenom);
            maxRelChange = std::max(maxRelChange, std::abs(pCandidate(i) - pBefore(i)) / pDenom);
        }
        nNew = std::move(nCandidate);
        pNew = std::move(pCandidate);
        result.maxDensityRelativeChange = maxRelChange;
        result.densityPasses = pass + 1;
        if (maxRelChange <= densityChangeReltol) {
            result.densityConverged = true;
            break;
        }
    }

    bool recoverElectrons = false;
    bool recoverHoles = false;
    for (const auto& violation : violations) {
        if (violation.nodeId >= mesh.numNodes())
            continue;
        if (violation.carrier == "electron")
            recoverElectrons = true;
        else if (violation.carrier == "hole")
            recoverHoles = true;
    }

    for (int i = 0; i < nNodes; ++i) {
        const Index node = static_cast<Index>(i);
        const Real psiSi = state.psi(i);
        const Real niNode = ni[static_cast<std::size_t>(i)];
        if (recoverElectrons && nBC.find(node) == nBC.end() && niNode > 0.0) {
            const Real recoveredN = scaling.enabled ? (nNew(i) * scaling.C0) : nNew(i);
            if (recoveredN > 0.0 && std::isfinite(recoveredN)) {
                const Real before = std::max(std::abs(state.n(i)), std::numeric_limits<Real>::min());
                result.solution.n(i) = recoveredN;
                result.solution.phin(i) = electronQuasiFermiPotential(
                    qfAssembler.electronReferencePrefactor()[i], Nc[static_cast<std::size_t>(i)], psiSi,
                    recoveredN, Vt, cfg.carrierStatistics);
                if (result.solution.hasReferencedElectronQuasiFermi()) {
                    result.solution.phinIncrement(i) = result.solution.phin(i)
                        - result.solution.electronQuasiFermiReferenceAt(i);
                }
                result.maxCarrierDensityRatio = std::max(
                    result.maxCarrierDensityRatio, recoveredN / before);
                ++result.electronRowsUpdated;
            }
        }
        if (recoverHoles && pBC.find(node) == pBC.end() && niNode > 0.0) {
            const Real recoveredP = scaling.enabled ? (pNew(i) * scaling.C0) : pNew(i);
            if (recoveredP > 0.0 && std::isfinite(recoveredP)) {
                const Real before = std::max(std::abs(state.p(i)), std::numeric_limits<Real>::min());
                result.solution.p(i) = recoveredP;
                result.solution.phip(i) = holeQuasiFermiPotential(
                    qfAssembler.holeReferencePrefactor()[i], Nv[static_cast<std::size_t>(i)], psiSi,
                    recoveredP, Vt, cfg.carrierStatistics);
                if (result.solution.hasReferencedHoleQuasiFermi()) {
                    result.solution.phipIncrement(i) = result.solution.phip(i)
                        - result.solution.holeQuasiFermiReferenceAt(i);
                }
                result.maxCarrierDensityRatio = std::max(
                    result.maxCarrierDensityRatio, recoveredP / before);
                ++result.holeRowsUpdated;
            }
        }
    }
    result.maxPsiDelta_V = 0.0;
    return result;
}
DDScalingSpec NewtonSolver::buildScalingSpec() const
{
    // Recovery uses the same physical units and Poisson policies, while
    // operator and population options apply only to the coupled system.
    auto scaling = baseNewtonScaling(mesh_, matdb_, doping_, cfg_);
    scaling.coupledOperator = cfg_.coupledOperator;
    scaling.bvMethodsNumerics = cfg_.bvMethodsNumerics;
    scaling.stateVariables = cfg_.stateVariables;
    scaling.populationSgCurrent = cfg_.populationSgCurrent;
    scaling.populationSgBootstrapFloor_cm3 = cfg_.populationSgBootstrapLinearization=="floor_adjacent_edges"?cfg_.populationMinimumDensity_cm3:0.;
    scaling.regionResolvedInterfaceAssembly =
        cfg_.regionResolvedInterfaceAssembly;
    return scaling;
}

CoupledDDBoundaryConditions NewtonSolver::buildBoundaryConditions(
    const CoupledDDAssembler& assembler) const
{
    return buildBoundaryConditions(assembler, contactBiases_);
}

void NewtonSolver::configureAssemblerNumerics(
    CoupledDDAssembler& assembler, const DDSolution* state) const
{
    assembler.setBvMethodsEvaluationReuse(cfg_.diagnosticBvMethodsEvaluationReuse);
    assembler.enableSplitDDState(cfg_.splitDDState);
    assembler.setExtendedPoissonResidual(cfg_.poissonResidualPrecision == "binary128");
    assembler.setDiagnosticFreezeTransportQfMobility(cfg_.diagnosticFreezeTransportQfMobility);
    assembler.setLegacyEdgeJacobianSteps(
        cfg_.legacyTransportJacobianStep, cfg_.legacyAvalancheJacobianStep);
    if (cfg_.quasiFermiReference == "none")
        return;
    if (assembler.usesBvMethodsOperator())
        throw std::invalid_argument("BVMethods does not support contact-based QF references");

    Real electronReference = 0.0;
    Real holeReference = 0.0;
    Real strongestElectronDoping = 0.0;
    Real strongestHoleDoping = 0.0;
    for (const Contact& contact : mesh_.contacts()) {
        const auto biasIt = contactBiases_.find(contact.name);
        if (biasIt == contactBiases_.end() || contact.node_ids.empty())
            continue;
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }

        Real meanNetDoping = 0.0;
        for (const Index node : contact.node_ids)
            meanNetDoping += doping_.netDoping(node);
        meanNetDoping /= static_cast<Real>(contact.node_ids.size());
        if (meanNetDoping > strongestElectronDoping) {
            strongestElectronDoping = meanNetDoping;
            electronReference = biasIt->second;
        }
        if (meanNetDoping < strongestHoleDoping) {
            strongestHoleDoping = meanNetDoping;
            holeReference = biasIt->second;
        }
    }
    if (cfg_.quasiFermiReference == "contact_majority") {
        assembler.setQuasiFermiReferences(electronReference, holeReference);
        return;
    }

    // Geometry alone can assign a source reference to a drain-connected
    // accumulation layer. Its tiny current-carrying QF differences then live
    // on top of the entire terminal voltage and cannot be resolved in Real.
    // This opt-in coordinate choice selects the closest terminal voltage to
    // each supplied QF. References remain fixed for the ensuing Newton solve.
    // Without a supplied state, use the geometric basins below for cold start.
    if (cfg_.quasiFermiReference == "contact_nearest_state" && state) {
        const int nodeCount = static_cast<int>(mesh_.numNodes());
        if (state->phin.size() != nodeCount || state->phip.size() != nodeCount)
            throw std::invalid_argument("contact_nearest_state: state size does not match mesh");
        std::vector<Real> anchors;
        for (const Contact& contact : mesh_.contacts()) {
            const auto bias = contactBiases_.find(contact.name);
            const auto spec = contactSpecs_.find(contact.name);
            if (bias == contactBiases_.end() || contact.node_ids.empty() ||
                (spec != contactSpecs_.end() && spec->second.type == ContactType::MetalGate))
                continue;
            anchors.push_back(bias->second);
        }
        if (anchors.empty()) anchors.push_back(0.0);
        const auto referenceField = [&](bool electron) {
            VectorXd references(nodeCount);
            const bool referenced = electron
                ? state->hasReferencedElectronQuasiFermi()
                : state->hasReferencedHoleQuasiFermi();
            for (int i = 0; i < nodeCount; ++i) {
                const Real oldReference = !referenced ? 0.0 : (electron
                    ? state->electronQuasiFermiReferenceAt(i)
                    : state->holeQuasiFermiReferenceAt(i));
                const Real increment = referenced ? (electron
                    ? state->phinIncrement(i) : state->phipIncrement(i))
                    : (electron ? state->phin(i) : state->phip(i));
                if (!std::isfinite(oldReference) || !std::isfinite(increment))
                    throw std::invalid_argument("contact_nearest_state: non-finite quasi-Fermi state");
                Real selected = anchors.front();
                long double distance = std::numeric_limits<long double>::infinity();
                for (Real anchor : anchors) {
                    const long double candidate = std::abs(
                        (static_cast<long double>(oldReference) - anchor) + increment);
                    if (candidate < distance) {
                        distance = candidate;
                        selected = anchor;
                    }
                }
                references(i) = selected;
            }
            return references;
        };
        assembler.setQuasiFermiReferenceFields(referenceField(true), referenceField(false));
        return;
    }

    struct ReferenceSeed {
        Index node = 0;
        Real reference_V = 0.0;
        std::size_t rank = 0;
    };
    std::vector<ReferenceSeed> electronSeeds;
    std::vector<ReferenceSeed> holeSeeds;
    std::size_t seedRank = 0;
    for (const Contact& contact : mesh_.contacts()) {
        const auto biasIt = contactBiases_.find(contact.name);
        if (biasIt == contactBiases_.end() || contact.node_ids.empty())
            continue;
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }
        for (Index node : contact.node_ids) {
            // A shorted source/body contact may contain both n+ and p+
            // segments. Its mean doping must not erase either carrier's
            // reference seeds. Follow the actual Ohmic boundary doping rule.
            const Real nodeNetDoping = ohmicContactNetDoping(
                mesh_, doping_, contact, node,
                cfg_.contactBoundaryReconstruction == "dominant_signed_contact_mean");
            if (nodeNetDoping > 0.0)
                electronSeeds.push_back({node, biasIt->second, seedRank});
            if (nodeNetDoping < 0.0)
                holeSeeds.push_back({node, biasIt->second, seedRank});
        }
        ++seedRank;
    }

    const auto& edgeCells = detail::buildEdgeCellMap(mesh_);
    std::vector<std::vector<std::pair<Index, Real>>> adjacency(mesh_.numNodes());
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        bool activeTransport = false;
        for (Index cellId : edgeCells[edgeId]) {
            const Cell& cell = mesh_.getCell(cellId);
            const Region& region = mesh_.getRegion(cell.region_id);
            if (detail::isTransportMaterial(
                    matdb_.getMaterial(region.material, cfg_.temperature_K))) {
                activeTransport = true;
                break;
            }
        }
        if (!activeTransport)
            continue;
        const Edge& edge = mesh_.getEdge(edgeId);
        adjacency[edge.n0].push_back({edge.n1, edge.length});
        adjacency[edge.n1].push_back({edge.n0, edge.length});
    }

    const auto basinField = [&](const std::vector<ReferenceSeed>& seeds,
                                Real fallbackReference) {
        const int nodeCount = static_cast<int>(mesh_.numNodes());
        VectorXd references = VectorXd::Constant(nodeCount, fallbackReference);
        if (seeds.empty())
            return references;
        const Real infinity = std::numeric_limits<Real>::infinity();
        std::vector<Real> distance(static_cast<std::size_t>(nodeCount), infinity);
        std::vector<std::size_t> owner(
            static_cast<std::size_t>(nodeCount),
            std::numeric_limits<std::size_t>::max());
        using QueueEntry = std::tuple<Real, std::size_t, Index, Real>;
        std::priority_queue<QueueEntry, std::vector<QueueEntry>,
                            std::greater<QueueEntry>> queue;
        for (const ReferenceSeed& seed : seeds) {
            const std::size_t node = static_cast<std::size_t>(seed.node);
            if (0.0 < distance[node] ||
                (distance[node] == 0.0 && seed.rank < owner[node])) {
                distance[node] = 0.0;
                owner[node] = seed.rank;
                references(static_cast<int>(seed.node)) = seed.reference_V;
                queue.emplace(0.0, seed.rank, seed.node, seed.reference_V);
            }
        }
        while (!queue.empty()) {
            const auto [currentDistance, currentOwner, node, reference] =
                queue.top();
            queue.pop();
            const std::size_t nodeIndex = static_cast<std::size_t>(node);
            if (currentDistance != distance[nodeIndex] ||
                currentOwner != owner[nodeIndex]) {
                continue;
            }
            for (const auto& [neighbor, length] : adjacency[node]) {
                const Real candidate = currentDistance + length;
                const std::size_t neighborIndex =
                    static_cast<std::size_t>(neighbor);
                if (candidate < distance[neighborIndex] ||
                    (candidate == distance[neighborIndex] &&
                     currentOwner < owner[neighborIndex])) {
                    distance[neighborIndex] = candidate;
                    owner[neighborIndex] = currentOwner;
                    references(static_cast<int>(neighbor)) = reference;
                    queue.emplace(candidate, currentOwner, neighbor, reference);
                }
            }
        }
        for (int i = 0; i < nodeCount; ++i) {
            if (std::isfinite(distance[static_cast<std::size_t>(i)]))
                continue;
            const Node& node = mesh_.getNode(static_cast<Index>(i));
            const ReferenceSeed* nearest = &seeds.front();
            Real nearestSquared = std::numeric_limits<Real>::infinity();
            for (const ReferenceSeed& seed : seeds) {
                const Node& seedNode = mesh_.getNode(seed.node);
                const Real dx = node.x - seedNode.x;
                const Real dy = node.y - seedNode.y;
                const Real squared = dx * dx + dy * dy;
                if (squared < nearestSquared ||
                    (squared == nearestSquared && seed.rank < nearest->rank)) {
                    nearestSquared = squared;
                    nearest = &seed;
                }
            }
            references(i) = nearest->reference_V;
        }
        return references;
    };

    assembler.setQuasiFermiReferenceFields(
        basinField(electronSeeds, electronReference),
        basinField(holeSeeds, holeReference));
}

CoupledDDBoundaryConditions NewtonSolver::buildBoundaryConditions(
    const CoupledDDAssembler& assembler,
    const std::unordered_map<std::string, Real>& contactBiases,
    const std::unordered_map<std::string, Real>* contactLowOverride) const
{
    CoupledDDBoundaryConditions bcs;
    const auto& ni = assembler.intrinsicDensity();
    const auto& Nc = assembler.electronDensityOfStates();
    const auto& Nv = assembler.holeDensityOfStates();
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const bool dominantSignedContactMean =
        cfg_.contactBoundaryReconstruction == "dominant_signed_contact_mean";
    const bool enableMinorityElectronRelaxation =
        cfg_.contactBoundaryMinorityElectronRelaxation;
    const Real relaxationBiasThreshold =
        cfg_.contactBoundaryMinorityElectronRelaxationBiasThreshold_V;
    const bool twoTerminalOnly =
        cfg_.contactBoundaryMinorityElectronRelaxationTwoTerminalOnly;
    const std::string contactSidePolicy =
        cfg_.contactBoundaryMinorityElectronRelaxationContactSide;
    const bool allowsMinorityRelaxation =
        !twoTerminalOnly || mesh_.numContacts() == 2;

    const auto& contactLows=contactLowOverride?*contactLowOverride:cfg_.splitContactBiasLow_V;
    for(const auto& [name,low]:contactLows) {
        if(!cfg_.splitDDState || !contactBiases.contains(name) || !std::isfinite(low) ||
           contactBiases.at(name)+low!=contactBiases.at(name) || enableMinorityElectronRelaxation)
            throw std::invalid_argument("Contact low part needs a normalized split Dirichlet voltage");
        const auto spec=contactSpecs_.find(name);
        if(spec!=contactSpecs_.end() && spec->second.type==ContactType::Schottky)
            throw std::invalid_argument("Split contact voltage does not support Schottky boundaries");
    }

    for (Index c = 0; c < mesh_.numContacts(); ++c) {
        const Contact& contact = mesh_.getContact(c);
        auto it = contactBiases.find(contact.name);
        if (it == contactBiases.end()) continue;

        const double Vbias = it->second;
        const double VbiasLow=contactLows.contains(contact.name)?contactLows.at(contact.name):0.;
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            for (Index nid : contact.node_ids) {
                bcs.psi[nid] = Vbias / potentialScale;
                if(cfg_.splitDDState)setSplitBoundaryTarget(bcs,0,nid,0.,Vbias,potentialScale,VbiasLow);
            }
            continue;
        }
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::Schottky) {
            for (Index nid : contact.node_ids)
                if (assembler.intrinsicReferencePotential()[nid] != 0.0)
                    throw std::invalid_argument(
                        "Nonzero intrinsic reference with Schottky contacts is unsupported");
            ContactBoundarySpec spec = specIt->second;
            spec.bias = Vbias;
            if (spec.emissionModel != "thermionic_robin") {
                throw std::runtime_error(
                    "NewtonSolver: Schottky contact '" + contact.name +
                    "' requires emission_model='thermionic_robin'.");
            }

            const Real electronVelocity =
                spec.electronSurfaceRecombinationVelocity.value_or(
                    spec.surfaceRecombinationVelocity.value_or(0.0));
            const Real holeVelocity =
                spec.holeSurfaceRecombinationVelocity.value_or(
                    spec.surfaceRecombinationVelocity.value_or(0.0));
            if (!(electronVelocity > 0.0) || !(holeVelocity > 0.0)) {
                throw std::runtime_error(
                    "NewtonSolver: thermionic Schottky contact '" + contact.name +
                    "' requires positive electron and hole surface velocities.");
            }

            std::optional<Material> material;
            if (contact.region_id < mesh_.numRegions()) {
                const Region& region = mesh_.getRegion(contact.region_id);
                if (matdb_.hasMaterial(region.material))
                    material = matdb_.getMaterial(region.material, cfg_.temperature_K);
            }
            if (!material) {
                for (Index cellId = 0; cellId < mesh_.numCells() && !material; ++cellId) {
                    const Cell& cell = mesh_.getCell(cellId);
                    const bool touches = std::any_of(
                        cell.node_ids.begin(), cell.node_ids.end(), [&](Index node) {
                            return std::find(contact.node_ids.begin(), contact.node_ids.end(), node)
                                != contact.node_ids.end();
                        });
                    if (!touches)
                        continue;
                    const Region& region = mesh_.getRegion(cell.region_id);
                    if (matdb_.hasMaterial(region.material))
                        material = matdb_.getMaterial(region.material, cfg_.temperature_K);
                }
            }
            const Real bandgap_eV = material && material->bandgap_eV
                ? *material->bandgap_eV
                : std::numeric_limits<Real>::quiet_NaN();
            const auto partition = material ? material->schottky_bgn_to_affinity : std::nullopt;
            const bool intrinsicReference = material && material->schottky_affinity_eV.has_value();
            const Real affinity_eV = material
                ? material->schottky_affinity_eV.value_or(
                    material->electron_affinity_eV.value_or(std::numeric_limits<Real>::quiet_NaN()))
                : std::numeric_limits<Real>::quiet_NaN();
            std::optional<BennettWilsonBandgapNarrowing> schottkyNarrowing;
            if (partition) {
                if (cfg_.bandgapNarrowing.model != "bennett_wilson" ||
                    usesFermiDirac(cfg_.carrierStatistics))
                    throw std::invalid_argument("Schottky band-edge mapping requires Boltzmann Bennett-Wilson.");
                schottkyNarrowing.emplace(cfg_.bandgapNarrowing);
            }

            std::unordered_set<Index> contactNodes(
                contact.node_ids.begin(), contact.node_ids.end());
            std::unordered_map<Index, Real> nodalMeasure;
            for (Index node : contact.node_ids)
                nodalMeasure[node] = 0.0;
            for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
                const Edge& edge = mesh_.getEdge(edgeId);
                if (!contactNodes.contains(edge.n0) || !contactNodes.contains(edge.n1))
                    continue;
                nodalMeasure[edge.n0] += 0.5 * edge.length;
                nodalMeasure[edge.n1] += 0.5 * edge.length;
            }

            for (Index nid : contact.node_ids) {
                if (!(nodalMeasure[nid] > 0.0)) {
                    throw std::runtime_error(
                        "NewtonSolver: thermionic Schottky contact '" + contact.name +
                        "' has a node with zero boundary measure.");
                }
                const Real deltaEg = schottkyNarrowing
                    ? schottkyNarrowing->deltaEg(doping_.totalImpurity(nid), 0., 0.) : 0.;
                const ContactState state = computeSchottkyContactState(
                    spec, ni[nid], Nc[nid], Nv[nid], bandgap_eV, affinity_eV,
                    doping_.netDoping(nid), cfg_.temperature_K, partition, deltaEg, intrinsicReference);
                bcs.psi[nid] = state.psi / potentialScale;
                bcs.thermionic[nid] = CoupledDDThermionicBoundary{
                    electronVelocity,
                    holeVelocity,
                    state.n,
                    state.p,
                    nodalMeasure[nid],
                };
            }
            continue;
        }
        const bool relaxByBiasAndTopology =
            enableMinorityElectronRelaxation
            && allowsMinorityRelaxation
            && (std::abs(Vbias) >= relaxationBiasThreshold);
        const bool relaxMinorityOnPContact =
            relaxByBiasAndTopology
            && (contactSidePolicy == "p_contact_only"
                || contactSidePolicy == "both_contacts");
        const bool relaxMinorityOnNContact =
            relaxByBiasAndTopology
            && (contactSidePolicy == "n_contact_only"
                || contactSidePolicy == "both_contacts");
            const Real relaxedMinorityBias =
                (1.0 - cfg_.contactBoundaryMinorityElectronRelaxationStrength) * Vbias;
        for (Index nid : contact.node_ids) {
            const double niNode = ni[nid];
            const double Ndop = ohmicContactNetDoping(
                mesh_, doping_, contact, nid, dominantSignedContactMean);
            const EquilibriumCarrierState equilibrium = equilibriumCarrierState(
                Ndop, niNode, Nc[nid], Nv[nid], Vt, cfg_.carrierStatistics);
            const double psiBuiltIn = equilibrium.potential + assembler.intrinsicReferencePotential()[nid];

            bcs.psi[nid] = (Vbias + psiBuiltIn) / potentialScale;
            if(cfg_.splitDDState) {
                setSplitBoundaryTarget(bcs,0,nid,psiBuiltIn,Vbias,potentialScale,VbiasLow);
                const Real enBias=(Ndop<0 && relaxMinorityOnPContact)?relaxedMinorityBias:Vbias;
                const Real hpBias=(Ndop>=0 && relaxMinorityOnNContact)?relaxedMinorityBias:Vbias;
                setSplitBoundaryTarget(bcs,1,nid,0.,enBias,potentialScale,VbiasLow);
                setSplitBoundaryTarget(bcs,2,nid,0.,hpBias,potentialScale,VbiasLow);
                continue;
            }
            if (bvQfContinuation_)
                bcs.ohmicBias.emplace(nid, Vbias);
            if (cfg_.compensatedPopulationState ||
                cfg_.electronQuantumPotential.couplingMode == "monolithic_box") {
                bcs.ohmicPopulation.emplace(nid, std::array<Real,3>{psiBuiltIn, equilibrium.n, equilibrium.p});
                bcs.ohmicBias.emplace(nid, Vbias);
            }
            if (Ndop >= 0.0) {
                bcs.phin[nid] = Vbias / potentialScale;
                if (relaxMinorityOnNContact)
                    bcs.phip[nid] = relaxedMinorityBias / potentialScale;
                else
                    bcs.phip[nid] = Vbias / potentialScale;
            } else {
                bcs.phip[nid] = Vbias / potentialScale;
                if (relaxMinorityOnPContact)
                    bcs.phin[nid] = relaxedMinorityBias / potentialScale;
                else
                    bcs.phin[nid] = Vbias / potentialScale;
            }
        }
    }
    return bcs;
}

DDSolution NewtonSolver::buildInitialGuess(
    const CoupledDDAssembler& assembler, const CoupledDDBoundaryConditions& bcs) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    const Real Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    const auto& ni = assembler.intrinsicDensity();
    const auto& Nc = assembler.electronDensityOfStates();
    const auto& Nv = assembler.holeDensityOfStates();

    DDSolution sol;
    sol.psi = VectorXd::Zero(N);
    sol.phin = VectorXd::Zero(N);
    sol.phip = VectorXd::Zero(N);
    sol.n = VectorXd::Zero(N);
    sol.p = VectorXd::Zero(N);
    sol.iters = 0;
    sol.converged = false;

    for (int i = 0; i < N; ++i) {
        const Index nid = static_cast<Index>(i);
        const Real niNode = ni[nid];
        const EquilibriumCarrierState equilibrium = equilibriumCarrierState(
            doping_.netDoping(nid), niNode, Nc[nid], Nv[nid], Vt,
            cfg_.carrierStatistics);
        sol.psi(i) = equilibrium.potential + assembler.intrinsicReferencePotential()[nid];
    }

    for (const auto& [nid, value] : bcs.psi)
        sol.psi(static_cast<int>(nid)) = value * potentialScale;
    for (const auto& [nid, value] : bcs.phin)
        sol.phin(static_cast<int>(nid)) = value * potentialScale;
    for (const auto& [nid, value] : bcs.phip)
        sol.phip(static_cast<int>(nid)) = value * potentialScale;

    for (int i = 0; i < N; ++i) {
        const Index nid = static_cast<Index>(i);
        sol.n(i) = electronDensity(
            assembler.electronReferencePrefactor()[nid], Nc[nid], sol.psi(i), sol.phin(i), Vt,
            cfg_.carrierStatistics);
        sol.p(i) = holeDensity(
            assembler.holeReferencePrefactor()[nid], Nv[nid], sol.psi(i), sol.phip(i), Vt,
            cfg_.carrierStatistics);
    }
    return sol;
}

DDSolution NewtonSolver::makeSolution(const CoupledDDAssembler& assembler,
                                      const VectorXd& x,
                                      int iters) const
{
    CoupledDDState state = assembler.unpack(x);
    const Real potentialScale =
        assembler.usesScaledState() ? assembler.potentialScale() : 1.0;
    DDSolution sol;
    sol.psi = state.psi * potentialScale;
    sol.phin = state.phin * potentialScale;
    sol.phip = state.phip * potentialScale;
    sol.electronQuantumPotential = assembler.electronQuantumPotential();
    const int N = static_cast<int>(assembler.numNodes());
    sol.phinIncrement = x.segment(N, N) * potentialScale;
    sol.phipIncrement = x.segment(2 * N, N) * potentialScale;
    sol.electronQfReference_V = assembler.electronQuasiFermiReference();
    sol.holeQfReference_V = assembler.holeQuasiFermiReference();
    sol.electronQfReference = assembler.electronQuasiFermiReferenceField();
    sol.holeQfReference = assembler.holeQuasiFermiReferenceField();
    sol.n = assembler.usesPopulationState()?state.n:assembler.electronDensity(x);
    sol.p = assembler.usesPopulationState()?state.p:assembler.holeDensity(x);
    if(assembler.usesPopulationState()) {
        sol.stateVariables="potential_density";
        sol.populationPsi=x.head(N);sol.populationPotentialScale_V=potentialScale;
        const auto physical=assembler.populationPhysicalFields(x);
        sol.phin=physical.phin_V;sol.phip=physical.phip_V;
        sol.phinIncrement.resize(0);sol.phipIncrement.resize(0);
        sol.electronQfReference.resize(0);sol.holeQfReference.resize(0);
    }
    sol.iters = iters;
    if(assembler.usesExtendedPoissonResidual() || bvQfContinuation_) {
        sol.packedState=x;
        sol.packedPotentialScale_V=potentialScale;
    }
    if(auto runtime=assembler.splitRuntime())runtime->save(x,sol);
    return sol;
}

PrimaryVariableScales NewtonSolver::primaryVariableScales() const {
    const Real epsRef=constants::eps0*maxRelativePermittivityAcrossRegions(mesh_,matdb_,cfg_.temperature_K);
    const Real ni=maxIntrinsicDensityAcrossRegions(mesh_,matdb_,cfg_.temperature_K);
    const auto inputs=UnitScalingSystem::autoInputsFrom(mesh_,doping_,matdb_,ni);
    const auto& units=cfg_.inputScaling.unitSystem();
    const auto scale=UnitScalingSystem::fromInputs(cfg_.temperature_K,epsRef,inputs,cfg_.unitScalingRefs,units);
    const int n=mesh_.numNodes();PrimaryVariableScales out;
    out.device=VectorXd::Constant(3*n,scale.C0());
    out.device.head(n).setConstant(cfg_.inputScaling.isUnitScaling()?1.:scale.V0());
    out.voltage=scale.V0();
    // Match the qualified equation-normalization current reference. This is
    // a numerical port scale, not a separately inferred material current.
    out.current=units.currentDensityAM2PerInternal()*units.lengthMPerInternal()*1e-6*
        scale.C0()*scale.D0()*constants::q;
    out.validate(3*n);return out;
}

ApproximateNativeRhsScales NewtonSolver::approximateNativeRhsScales(Real resistance) const {
    if(cfg_.populationRhs.enabled) {
        // DC, 2-D, 300 K silicon. q * n_ref [cm^-3] * D_ref [cm^2/s] * 1e-4 cm/um.
        // The fixed-bias auxiliary voltage constraint is not a physical circuit row.
        if(!cfg_.inputScaling.isUnitScaling() || cfg_.temperature_K!=300. ||
           constants::profileName!="sentaurus_u2022_12" || cfg_.splitDDState ||
           cfg_.electronQuantumPotential.enabled || !std::isfinite(resistance) || resistance<0.)
            return {};
        const Real eps=maxRelativePermittivityAcrossRegions(mesh_,matdb_,cfg_.temperature_K);
        if(std::abs(eps-11.7)>1e-9)return {};
        constexpr Real referenceCurrent=1.602192e-19*1.4824351e10*1e-4;
        return {eps/11.9,primaryVariableScales().current/referenceCurrent,
                resistance>0.?1./(resistance*referenceCurrent):1.,resistance>0.};
    }
    // Frozen 300 K calibration, not a general model of native residual units.
    // Unsupported normalizations retain the valid physical E branch only.
    if(cfg_.coupledOperator!="bvmethods_tri3_qf" || cfg_.stateVariables!="potential_density" ||
       !cfg_.inputScaling.isUnitScaling() || cfg_.temperature_K!=300. ||
       constants::profileName!="sentaurus_u2022_12" || mesh_.numNodes()!=2600 || mesh_.numCells()!=5020)
        return {};
    const auto s=primaryVariableScales();
    const auto near=[](Real x,Real y){return std::abs(x/y-1.)<1e-10;};
    if(!near(s.device[mesh_.numNodes()],5.089999999999982e20) ||
       !near(s.current,2.98741982845799e-5) ||
       !near(maxRelativePermittivityAcrossRegions(mesh_,matdb_,cfg_.temperature_K),11.7))return {};
    return {11.7/11.9,1.2577838410557051e8,4.210268101838678e5};
}

} // namespace vela
