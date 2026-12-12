#include "vela/core/ArithmeticPrecision.h"
#include "vela/numerics/ExpansionProductSum.h"
#include "vela/numerics/SplitCoordinate.h"
#include "vela/equation/experimental/ResidualAudit.h"
#include "vela/equation/ExtendedPoissonResidual.h"
#include "vela/physics/detail/MobilityChainProduct.h"
#include "vela/equation/experimental/PopulationCapture.h"
#include "vela/equation/experimental/AssemblyAudit.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/detail/AssemblyThreadBudget.h"
#include "vela/solver/SlotPopulationNumerics.h"
#include "vela/physics/NonlocalPathSourceAssembly.h"
#include "vela/discretization/StableSGDerivative.h"
#include "vela/equation/BVProcessProbe.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/Bernoulli.h"
#include "vela/discretization/ElementQfGradient.h"
#include "vela/discretization/ScharfetterGummel.h"
#include <optional>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include "vela/equation/AssemblerUtils.h"
#include "vela/physics/CarrierStatistics.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <exception>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

#if defined(VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT) && !defined(VELA_ARITHMETIC_EXTENDED80)
#include "JacobianParallelDispatch.h"
#endif

namespace vela {
namespace {

enum class EdgeAssemblyMode { Serial, Buffered, Atomic };
enum class EdgeDispatcher { JThread, OpenMP, TBB };

EdgeDispatcher requestedEdgeDispatcher()
{
    const char* value = std::getenv("VELA_JACOBIAN_EDGE_DISPATCHER");
    const std::string_view name = value ? value : "jthread";
    if (name == "jthread")
        return EdgeDispatcher::JThread;
#if defined(VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT) && !defined(VELA_ARITHMETIC_EXTENDED80)
    if (name == "openmp")
        return EdgeDispatcher::OpenMP;
    if (name == "tbb")
        return EdgeDispatcher::TBB;
#endif
    throw std::invalid_argument("Unsupported VELA_JACOBIAN_EDGE_DISPATCHER: " + std::string(name));
}

struct EdgeAssemblyExperiment {
    EdgeAssemblyMode mode = EdgeAssemblyMode::Serial;
    Index workers = 1;
};

EdgeAssemblyExperiment edgeAssemblyExperiment()
{
    if constexpr (compiledArithmeticPrecision != ArithmeticPrecision::Double)
        return {};
    const char* requestedMode = std::getenv("VELA_JACOBIAN_EDGE_ASSEMBLY");
    if (!requestedMode || std::string_view(requestedMode) == "serial")
        return {};
    const std::string_view mode(requestedMode);
    if (mode != "buffered" && mode != "atomic")
        throw std::invalid_argument("VELA_JACOBIAN_EDGE_ASSEMBLY must be serial, buffered, or atomic");
    const char* requestedWorkers = std::getenv("VELA_JACOBIAN_ASSEMBLY_THREADS");
    const auto physicalCores = detail::availableAssemblyPhysicalCores();
    const auto count = detail::selectAssemblyThreads(requestedWorkers ? requestedWorkers : "auto",
                                                     physicalCores);
    observePerformanceValue("jacobian.physical_core_budget", static_cast<double>(physicalCores));
    observePerformanceValue("jacobian.requested_assembly_threads", static_cast<double>(count));
    if (count == 1)
        return {};
    return {mode == "buffered" ? EdgeAssemblyMode::Buffered : EdgeAssemblyMode::Atomic, count};
}

template <class ProcessRange>
void runJacobianRanges(Index length, Index workers, const ProcessRange& process,
                       EdgeDispatcher dispatcher = EdgeDispatcher::JThread, bool observeDispatch = false,
                       std::string_view observation = "jacobian.dispatch_threads_observed")
{
    if (workers <= 1 || length <= 1) {
        process(0, 0, length);
        return;
    }
    workers = std::bit_floor(std::min(workers, length));
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::thread::id> threadIds(observeDispatch ? workers : 0);
    const auto run = [&](Index worker) {
        if (observeDispatch)
            threadIds[worker] = std::this_thread::get_id();
        const Index quotient = length / workers;
        const Index remainder = length % workers;
        const Index first = worker * quotient + std::min(worker, remainder);
        const Index last = first + quotient + (worker < remainder);
        try {
            process(worker, first, last);
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    };
    switch (dispatcher) {
    case EdgeDispatcher::JThread: {
        std::vector<std::jthread> threads;
        threads.reserve(workers - 1);
        for (Index worker = 1; worker < workers; ++worker)
            threads.emplace_back(run, worker);
        run(0);
        for (auto& thread : threads)
            thread.join();
        break;
    }
#if defined(VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT) && !defined(VELA_ARITHMETIC_EXTENDED80)
    case EdgeDispatcher::OpenMP:
        experimental::dispatchJacobianOpenMP(static_cast<int>(workers), run);
        break;
    case EdgeDispatcher::TBB:
        experimental::dispatchJacobianTBB(static_cast<int>(workers), run);
        break;
#else
    default:
        throw std::logic_error("Jacobian dispatcher is unavailable in this build");
#endif
    }
    if (observeDispatch) {
        std::sort(threadIds.begin(), threadIds.end());
        const auto unique = std::unique(threadIds.begin(), threadIds.end());
        observePerformanceValue(observation,
                                static_cast<double>(unique - threadIds.begin()));
    }
    for (const auto& error : errors)
        if (error)
            std::rethrow_exception(error);
}

Index igbtAssemblyWorkers(const MobilityModelConfig& mobility)
{
    if constexpr (compiledArithmeticPrecision != ArithmeticPrecision::Double)
        return 1;
    const char* request = std::getenv("VELA_IGBT_BUFFERED_THREADS");
    if (!request || mobility.model != "phumob_field_lombardi" ||
        mobility.edgeAveraging != "element_box_phumob" ||
        mobility.highFieldDrivingForce != "electric_field_parallel_to_interface")
        return 1;
    return detail::selectAssemblyThreads(request, detail::availableAssemblyPhysicalCores());
}

void validateAssemblyAudit(const CoupledDDAssemblyAuditOptions& options, Index count)
{
    if (options.edgeOrder.empty()) return;
    if (options.edgeOrder.size() != static_cast<std::size_t>(count))
        throw std::invalid_argument("assembly audit requires a full edge permutation");
    std::vector<bool> seen(count, false);
    for (Index edge : options.edgeOrder) {
        if (edge < 0 || edge >= count || seen[edge])
            throw std::invalid_argument("assembly audit has an invalid or duplicate edge");
        seen[edge] = true;
    }
}

void addCompensated(Real& sum, Real& compensation, Real value)
{
    const Real next = sum + value;
    compensation += std::abs(sum) >= std::abs(value)
        ? (sum - next) + value : (value - next) + sum;
    sum = next;
}
// Callback form of detail::edgeAveragedCellVectorCurrent: recompute only the
// cell edges affected by a Jacobian column, preserving the residual's vector
// averaging, singular-cell guard and edge fallback.
template<class FluxAt>
Point2 perturbedEdgeCellCurrent(Index edgeId, FluxAt fluxAt,
    const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<std::vector<Index>>& cellEdges, const DeviceMesh& mesh)
{
    Point2 sum = Point2::Zero();
    int count = 0;
    for (Index cell : edgeCells[edgeId]) {
        Real a00=0, a01=0, a11=0, b0=0, b1=0;
        int used=0;
        for (Index id : cellEdges[cell]) {
            const Edge& edge = mesh.getEdge(id);
            if (edge.length <= 1e-30) continue;
            const auto& p0 = mesh.getNode(edge.n0);
            const auto& p1 = mesh.getNode(edge.n1);
            const Real tx=(p1.x-p0.x)/edge.length, ty=(p1.y-p0.y)/edge.length;
            const Real flux=fluxAt(id);
            a00+=tx*tx; a01+=tx*ty; a11+=ty*ty;
            b0+=tx*flux; b1+=ty*flux; ++used;
        }
        const Real det=a00*a11-a01*a01;
        const Real scale=std::max({std::abs(a00*a11),std::abs(a01*a01),Real{1}});
        if (used<2 || std::abs(det)<=1e-24*scale) continue;
        const Point2 current{(b0*a11-b1*a01)/det,(a00*b1-a01*b0)/det};
        if (current.squaredNorm()<=0) continue;
        sum+=current; ++count;
    }
    if (count>0) return (sum/static_cast<Real>(count)).eval();
    const Edge& edge=mesh.getEdge(edgeId);
    if (edge.length<=1e-30) return Point2::Zero();
    const auto& p0=mesh.getNode(edge.n0);
    const auto& p1=mesh.getNode(edge.n1);
    return fluxAt(edgeId)*Point2{(p1.x-p0.x)/edge.length,(p1.y-p0.y)/edge.length};
}

Real limitedExp(Real value)
{
    return std::exp(std::clamp(value, -500.0, 500.0));
}

Real highPrecisionMixedElectronSgFlux(
    Real ni0,
    Real ni1,
    Real psi0,
    Real psi1,
    Real density0,
    Real density1,
    Real Vt,
    Real coefficient,
    bool includeNiGradientDrift)
{
    using HighPrecision = boost::multiprecision::cpp_dec_float_100;
    if (!(coefficient > 0.0) || !(Vt > 0.0))
        return 0.0;
    const HighPrecision thermalVoltage(Vt);
    HighPrecision eta =
        (HighPrecision(psi1) - HighPrecision(psi0)) / thermalVoltage;
    if (includeNiGradientDrift && ni0 > 0.0 && ni1 > 0.0)
        eta += log(HighPrecision(ni1) / HighPrecision(ni0));
    const auto bernoulliHighPrecision = [](const HighPrecision& value)
        -> HighPrecision {
        if (value == 0)
            return HighPrecision(1);
        if (abs(value) < HighPrecision("1e-30")) {
            const HighPrecision square = value * value;
            return HighPrecision(1) - value / 2 + square / 12
                - square * square / 720;
        }
        return HighPrecision(value / (exp(value) - 1));
    };
    const HighPrecision flux = HighPrecision(coefficient) * (
        bernoulliHighPrecision(-eta) * HighPrecision(density0)
        - bernoulliHighPrecision(eta) * HighPrecision(density1));
    return static_cast<Real>(flux);
}

struct ElectronSgSecantFactors {
    Real conductance = 0.0;
    Real logImbalance = 0.0;
};

ElectronSgSecantFactors highPrecisionElectronSgSecantFactors(
    Real ni0,
    Real ni1,
    Real psi0,
    Real psi1,
    Real phin0,
    Real phin1,
    Real Vt,
    Real geometryFactor,
    bool includeNiGradientDrift)
{
    using HighPrecision = boost::multiprecision::cpp_dec_float_100;
    if (!(ni0 > 0.0) || !(ni1 > 0.0) || !(Vt > 0.0))
        return {};

    const HighPrecision thermalVoltage(Vt);
    const HighPrecision endpointExponent0 =
        (HighPrecision(psi0) - HighPrecision(phin0)) / thermalVoltage;
    const HighPrecision endpointExponent1 =
        (HighPrecision(psi1) - HighPrecision(phin1)) / thermalVoltage;
    const HighPrecision exponentLimit(500);
    const HighPrecision clampedExponent0 = endpointExponent0 < -exponentLimit
        ? HighPrecision(-exponentLimit)
        : endpointExponent0 > exponentLimit
          ? exponentLimit : endpointExponent0;
    const HighPrecision clampedExponent1 = endpointExponent1 < -exponentLimit
        ? HighPrecision(-exponentLimit)
        : endpointExponent1 > exponentLimit
          ? exponentLimit : endpointExponent1;

    HighPrecision eta =
        (HighPrecision(psi1) - HighPrecision(psi0)) / thermalVoltage;
    if (includeNiGradientDrift)
        eta += log(HighPrecision(ni1) / HighPrecision(ni0));
    HighPrecision logImbalance =
        (HighPrecision(phin1) - HighPrecision(phin0)) / thermalVoltage;
    if (!includeNiGradientDrift)
        logImbalance += log(HighPrecision(ni0) / HighPrecision(ni1));
    logImbalance +=
        (clampedExponent0 - endpointExponent0)
        - (clampedExponent1 - endpointExponent1);

    const auto bernoulliHighPrecision = [](const HighPrecision& value)
        -> HighPrecision {
        if (value == 0)
            return HighPrecision(1);
        if (abs(value) < HighPrecision("1e-30")) {
            const HighPrecision square = value * value;
            return HighPrecision(1) - value / 2 + square / 12
                - square * square / 720;
        }
        return HighPrecision(value / (exp(value) - 1));
    };
    const HighPrecision relativeDifferenceOverLog = logImbalance == 0
        ? HighPrecision(1)
        : (exp(logImbalance) - 1) / logImbalance;
    const HighPrecision rightState = bernoulliHighPrecision(eta)
        * HighPrecision(ni1) * exp(clampedExponent1);
    const HighPrecision conductance = HighPrecision(geometryFactor)
        * thermalVoltage * rightState * relativeDifferenceOverLog;
    return {
        static_cast<Real>(conductance),
        static_cast<Real>(logImbalance),
    };
}

Real referencedValueRelativeTo(
    Real reference_V,
    Real increment_V,
    Real anchorReference_V)
{
    return static_cast<Real>(
        (static_cast<vela::ArithmeticReal>(reference_V) -
         static_cast<vela::ArithmeticReal>(anchorReference_V)) +
        static_cast<vela::ArithmeticReal>(increment_V));
}

Real referencedDifference(
    Real reference0_V,
    Real increment0_V,
    Real reference1_V,
    Real increment1_V)
{
    return static_cast<Real>(
        (static_cast<vela::ArithmeticReal>(reference1_V) -
         static_cast<vela::ArithmeticReal>(reference0_V)) +
        (static_cast<vela::ArithmeticReal>(increment1_V) -
         static_cast<vela::ArithmeticReal>(increment0_V)));
}

bool transportMobilityDependsOnPotentials(const MobilityModelConfig& config)
{
    // PhuMob depends on both carrier populations even without a high-field
    // drive.  Those density derivatives are always part of the Newton
    // Jacobian; jacobianFieldDerivatives controls only the optional field term.
    if (isPhuMobModel(config))
        return true;
    if (!config.jacobianFieldDerivatives)
        return false;
    if (config.useElectricFieldAtGradQfContacts())
        return true;
    return config.model == "ialmob" || config.model == "constant_field" ||
           config.model == "constant_field_lombardi" ||
           config.model == "caughey_thomas_field" ||
           config.model == "masetti_field" ||
           config.model == "caughey_thomas_field_surface" ||
           isSurfaceMobilityModel(config);
}

Real applyFieldMobilityLimit(
    Real lowFieldMobility,
    Real electricField,
    const FieldMobilityParameters& params)
{
    if (lowFieldMobility <= 0.0)
        return 0.0;
    const Real field = std::abs(electricField);
    if (field <= 0.0)
        return lowFieldMobility;
    const Real ratio = lowFieldMobility * field / params.saturationVelocity;
    return lowFieldMobility /
        std::pow(1.0 + std::pow(ratio, params.beta), 1.0 / params.beta);
}

std::string fnv1a64(std::string_view text)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (const unsigned char value : text) {
        hash ^= value;
        hash *= 1099511628211ULL;
    }
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << hash;
    return output.str();
}

std::string directSgActiveBranchFingerprint(
    const std::string& configurationFingerprint,
    const ImpactIonizationModelConfig& impact,
    const std::vector<bool>& contactNodes,
    const std::vector<detail::SgEdgeCurrentAvalancheSourceRecord>& records)
{
    const bool reconstructedCurrent =
        impact.currentMagnitudeMode != "edge_scalar_abs" ||
        detail::usesCellCurrentReconstructedAvalancheCurrent(impact) ||
        detail::usesCellVectorCurrentReconstructedAvalancheCurrent(impact);
    const bool directionalPartition =
        detail::usesDirectionalEdgeAvalancheSourcePartition(impact);

    std::string canonical = configurationFingerprint;
    canonical.reserve(configurationFingerprint.size() + records.size() * 34);
    for (const auto& record : records) {
        const bool contactAdjacent =
            contactNodes.at(static_cast<std::size_t>(record.node0)) ||
            contactNodes.at(static_cast<std::size_t>(record.node1));
        for (int carrierIndex = 0; carrierIndex < 2; ++carrierIndex) {
            const bool electron = carrierIndex == 0;
            const Real mobility = electron
                ? record.electronMobility
                : record.holeMobility;
            const Real alpha = electron
                ? record.electronAlpha
                : record.holeAlpha;
            const Real directedFlux = electron
                ? record.electronRawSignedFluxProxy
                : record.holeRawSignedFluxProxy;

            std::ostringstream branches;
            branches << "support=sg_edge"
                     << ";carrier=" << (electron ? "electron" : "hole")
                     << ";coupling=" << impact.couplingMode
                     << ";contact=" << (contactAdjacent ? 1 : 0)
                     << ";zero_measure=" << (record.edgeAreaProxy <= 0.0 ? 1 : 0)
                     << ";zero_mobility=" << (mobility <= 0.0 ? 1 : 0)
                     << ";zero_alpha=" << (alpha <= 0.0 ? 1 : 0)
                     << ";reconstructed_current="
                     << (reconstructedCurrent ? 1 : 0)
                     << ";directional_partition="
                     << (directionalPartition ? 1 : 0)
                     << ";source_mapping=" << impact.sourceMappingMode
                     << ";source_volume=" << impact.sourceVolumePolicy
                     << ";qf_discretization="
                     << impact.quasiFermiGradientDiscretization
                     << ";contact_fallback_mode="
                     << impact.contactElectricFieldFallbackMode
                     << ";qf_carrier_floor="
                     << (impact.quasiFermiCarrierTruncation > 0.0 ? 1 : 0)
                     << ";minimum_field_cutoff="
                     << (impact.minimumField > 0.0 ? 1 : 0)
                     << ";refdens_interpolation="
                     << ((impact.electronDrivingForceRefDensity > 0.0 ||
                          impact.holeDrivingForceRefDensity > 0.0) ? 1 : 0)
                     << ";flux_sign="
                     << (directedFlux > 0.0
                            ? "positive"
                            : (directedFlux < 0.0 ? "negative" : "zero"));
            if (electron && record.electronSgDiagnosticsCollected) {
                const auto& sg = record.electronSgFluxDecomposition;
                branches
                    << ";sg_flat_qf_short_circuit="
                    << (sg.flatQuasiFermiShortCircuit ? 1 : 0)
                    << ";sg_node0_clamped_low="
                    << (sg.node0ExponentClampedLow ? 1 : 0)
                    << ";sg_node0_clamped_high="
                    << (sg.node0ExponentClampedHigh ? 1 : 0)
                    << ";sg_node1_clamped_low="
                    << (sg.node1ExponentClampedLow ? 1 : 0)
                    << ";sg_node1_clamped_high="
                    << (sg.node1ExponentClampedHigh ? 1 : 0)
                    << ";sg_ni_gradient_drift="
                    << (sg.includeNiGradientDrift ? 1 : 0);
            }
            canonical.push_back('|');
            canonical += fnv1a64(
                configurationFingerprint + ";" + branches.str());
        }
    }
    return fnv1a64(canonical);
}

std::uint64_t sparsePatternHash(const SparseMatrixd& matrix)
{
    std::uint64_t hash = 14695981039346656037ULL;
    auto mix = [&](std::uint64_t value) {
        hash ^= value;
        hash *= 1099511628211ULL;
    };
    mix(static_cast<std::uint64_t>(matrix.rows()));
    mix(static_cast<std::uint64_t>(matrix.cols()));
    mix(static_cast<std::uint64_t>(matrix.nonZeros()));
    for (Eigen::Index outer = 0; outer <= matrix.outerSize(); ++outer)
        mix(static_cast<std::uint64_t>(matrix.outerIndexPtr()[outer]));
    for (Eigen::Index inner = 0; inner < matrix.nonZeros(); ++inner)
        mix(static_cast<std::uint64_t>(matrix.innerIndexPtr()[inner]));
    return hash;
}

std::uint64_t sparseEntryKey(int row, int col)
{
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(row)) << 32)
        | static_cast<std::uint32_t>(col);
}

std::uint64_t booleanMaskHash(const std::vector<bool>& mask)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (bool value : mask) {
        hash ^= value ? 1ULL : 0ULL;
        hash *= 1099511628211ULL;
    }
    return hash;
}

} // namespace

CoupledDDAssembler::CoupledDDAssembler(const DeviceMesh& mesh,
                                       const MaterialDatabase& matdb,
                                       const DopingModel& doping,
                                       double Vt,
                                       double taun,
                                       double taup)
    : CoupledDDAssembler(mesh, matdb, doping, Vt, taun, taup, {}, {})
{}

CoupledDDAssembler::CoupledDDAssembler(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    double taun,
    double taup,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges)
    : CoupledDDAssembler(mesh,
                         matdb,
                         doping,
                         Vt,
                         MobilityModelConfig{},
                         recombinationModelConfig({"srh"}, taun, taup),
                         BandgapNarrowingConfig{},
                         ImpactIonizationModelConfig{},
                         std::move(fixedCharges),
                         std::move(sheetCharges))
{}

CoupledDDAssembler::CoupledDDAssembler(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    const MobilityModelConfig& mobilityConfig,
    const RecombinationModelConfig& recombinationConfig,
    const BandgapNarrowingConfig& bandgapNarrowingConfig,
    const ImpactIonizationModelConfig& impactIonizationConfig,
    std::vector<RegionFixedChargeSpec> fixedCharges,
    std::vector<InterfaceSheetChargeSpec> sheetCharges,
    DDScalingSpec scaling,
    CarrierDiagonalFloorRegularizationConfig carrierDiagonalFloor,
    CarrierStatisticsConfig carrierStatistics,
    DensityGradientQuantumPotentialConfig electronQuantumPotential)
    : mesh_(mesh)
    , matdb_(matdb)
    , doping_(doping)
    , Vt_(Vt)
    , mobilityConfig_(mobilityConfig)
    , mobility_(makeMobilityModel(mobilityConfig))
    , recombinationConfig_(recombinationConfig)
    , recombination_(recombinationConfig)
    , bandgapNarrowingConfig_(bandgapNarrowingConfig)
    , impactIonizationConfig_(impactIonizationConfig)
    , impactIonization_(makeImpactIonizationModel(impactIonizationConfig))
    , impactIonizationEnabled_(impactIonizationConfig.model != "none")
    , impactIonizationCoupled_(
          impactIonizationConfig.model != "none" &&
          impactIonizationConfig.couplingMode == "self_consistent")
    , bgnEnabled_(bandgapNarrowingConfig.model != "none")
    , compensatedEqualNiFlux_(
          bandgapNarrowingConfig.equalNiFluxEvaluation ==
              "compensated_log_expm1")
    , carrierStatistics_(carrierStatistics)
    , electronQuantumPotentialConfig_(electronQuantumPotential)
    , electronQuantumPotential_V_(VectorXd::Zero(static_cast<int>(mesh.numNodes())))
    , ni_(detail::buildValidatedEffectiveNodeNi(
          "CoupledDDAssembler",
          mesh,
          matdb,
          doping,
          bandgapNarrowingConfig,
          Vt, carrierStatisticsModel(carrierStatistics)))
    , intrinsicReference_(detail::buildNodeIntrinsicReference(mesh,matdb,Vt * constants::q / constants::kb))
    , niElectron_(detail::carrierReferencePrefactor(ni_,intrinsicReference_,Vt,true))
    , niHole_(detail::carrierReferencePrefactor(ni_,intrinsicReference_,Vt,false))
    , Nc_(detail::buildNodeDensityOfStates(
          mesh, matdb, Vt * constants::q / constants::kb, true))
    , Nv_(detail::buildNodeDensityOfStates(
          mesh, matdb, Vt * constants::q / constants::kb, false))
    , cellMaterials_(detail::buildCellMaterials(
          mesh,
          matdb,
          Vt * constants::q / constants::kb))
    , edgeCells_(detail::buildEdgeCellMap(mesh))
    , nodeCells_(detail::buildNodeCellMap(mesh))
    , cellEdges_(detail::buildCellEdgeMap(edgeCells_, mesh))
    , nodeEdges_(detail::buildNodeEdgeMap(mesh))
    , contactNodes_(detail::contactNodeMask(mesh))
    , vol_(scaling.regionResolvedInterfaceAssembly
                   .transportSignedAverageBoxNodeVolume
          ? detail::computeScopedTransportSignedAverageBoxNodeVolumes(
                mesh,
                cellMaterials_,
                scaling.regionResolvedInterfaceAssembly
                    .transportSignedAverageBoxNodeVolumeScope)
          : scaling.regionResolvedInterfaceAssembly.transportNodeVolume
                ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
                : detail::computeNodeVolumes(mesh))
    , srhVol_(detail::computeSrhNodeVolumes(mesh, cellMaterials_, vol_, scaling.regionResolvedInterfaceAssembly))
    , poissonElectronVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonElectronTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonHoleVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonHoleTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonDopantVol_(
          scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume == "signed_transport"
              ? detail::computeTransportSignedAverageBoxNodeVolumes(mesh, cellMaterials_)
              : scaling.regionResolvedInterfaceAssembly
                  .poissonDopantTransportNodeVolume
              ? detail::computeTransportNodeVolumes(mesh, cellMaterials_)
              : scaling.poissonChargeVolumePolicy == PoissonChargeVolumePolicy::Global
                  ? vol_ : detail::computePoissonChargeVolumes(mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , couple_(detail::computeEffectiveTransportEdgeCouplings(
          mesh, edgeCells_, cellMaterials_, scaling.regionResolvedInterfaceAssembly))
    , poissonChargeVol_(detail::computePoissonChargeVolumes(
          mesh, cellMaterials_, scaling.poissonChargeVolumePolicy))
    , poissonCouple_(detail::computeEdgeCouplings(mesh))
    , fixedInterfaceChargeRhs_(detail::computeFixedAndInterfaceChargeRhs(
          mesh,
          edgeCells_,
          fixedCharges,
          sheetCharges,
          "CoupledDDAssembler",
          scaling.enabled ? scaling.chargeAreaFactor : 1.0,
          scaling.enabled ? scaling.chargeLineFactor : 1.0))
    , scaling_(scaling)
    , carrierDiagonalFloor_(carrierDiagonalFloor)
{
    if (mobilityConfig_.usesCellLocalHighField())
        mobilityConfig_.surface.coordinateFieldFactor =
            scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    // LegacyPopulationRuntime assembles through a quasi-Fermi-coordinate view
    // bound to the authoritative electron and hole populations.
    if (bandgapNarrowingConfig_.sentaurusSgAffinity_eV) {
        if (scaling_.coupledOperator != "legacy" || usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
            mobilityConfig_.carrierCurrentDiscretization != "scharfetter_gummel_edge" ||
            mobilityConfig_.edgeAveraging != "element_box_phumob")
            throw std::invalid_argument("Separate SG bands require classical PhuMob population transport.");
        impactIonizationConfig_.sgBandOffsets =
            std::make_shared<const std::vector<detail::SgBandOffset>>(
                detail::buildSeparateSgBandOffsets(mesh_, doping_, cellMaterials_,
                                                   bandgapNarrowingConfig_, Vt_));
    }
    if (carrierStatistics_.sgFormulation == FermiSgFormulation::EffectivePotential &&
        (carrierStatistics_.model != "fermi_dirac" ||
         (scaling_.coupledOperator == "legacy" && impactIonizationEnabled_)))
        throw std::invalid_argument(
            "Effective-potential SG requires integral Fermi statistics and disables standard DD impact ionization.");
    recombinationNodes_=detail::recombinationNodeMask(mesh_,cellMaterials_,recombinationConfig.activeMaterials);
    recombinationVol_=detail::recombinationNodeVolumes(mesh_,cellMaterials_,recombinationConfig.volumePolicy);
    if (recombinationConfig.volumePolicy == "legacy_node")
        recombinationVol_ = srhVol_;
    else if (scaling_.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction != 0.0)
        throw std::invalid_argument("Material source volumes cannot be combined with signed SRH interpolation");
    for (const auto& cell:mesh_.cells()) {
        if (cellMaterials_[cell.id].intrinsic_reference_potential_V==0.) continue;
        if (electronQuantumPotentialConfig_.enabled)
            throw std::invalid_argument("Intrinsic reference quantum coupling is not supported");
        if (impactIonizationEnabled_ &&
            ((mobilityConfig_.model!="ialmob" && !detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_)) ||
             !detail::usesElementLocalAvalancheSource(impactIonizationConfig_) ||
             mesh_.getRegion(cell.region_id).material=="Si"))
            throw std::invalid_argument("Intrinsic reference avalanche requires Si-only element IALMob source");
    }
    detail::validateElementBoxMobilityContext(mesh_,mobilityConfig_,scaling_.regionResolvedInterfaceAssembly);
    if (detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_) &&
        (!usesElementHighField(mobilityConfig_) || !mobilityConfig_.jacobianFieldDerivatives ||
         electronQuantumPotentialConfig_.enabled ||
         std::find(mobilityConfig_.constantMaterials.begin(),mobilityConfig_.constantMaterials.end(),"Si")!=mobilityConfig_.constantMaterials.end()))
        throw std::invalid_argument("PhuMob element avalanche requires classical Si PhuMob/Lombardi/HFS with complete derivatives");
    if (scaling_.stateVariables != "potential_quasi_fermi" && scaling_.stateVariables != "potential_density")
        throw std::invalid_argument("unknown coupled state_variables");
    if((scaling_.populationSgCurrent!="quasi_fermi" && scaling_.populationSgCurrent!="band_population") ||
       (scaling_.populationSgCurrent!="quasi_fermi"&&!usesPopulationState()))
        throw std::invalid_argument("invalid population SG arithmetic mode");
    if (usesLegacyPopulationState() && scaling_.populationSgCurrent != "quasi_fermi")
        throw std::invalid_argument("Legacy population coordinates require quasi-Fermi SG physics");
    if (mobilityConfig_.edgeAveraging=="element_box_phumob" &&
        impactIonizationConfig_.model!="none" && !detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_))
        throw std::invalid_argument("element_box_phumob avalanche requires phumob_element_density_grad_qf.");
    if (bandgapNarrowingConfig_.equalNiFluxEvaluation !=
            "legacy_factor_difference" &&
        bandgapNarrowingConfig_.equalNiFluxEvaluation !=
            "compensated_log_expm1") {
        throw std::invalid_argument(
            "CoupledDDAssembler: equal_ni_flux_evaluation must be "
            "'legacy_factor_difference' or 'compensated_log_expm1'.");
    }
    if (scaling_.regionResolvedInterfaceAssembly.srhSignedTransportVolumeFraction != 0.0 &&
        (!recombination_.srhEnabled() || recombination_.augerEnabled()))
        throw std::invalid_argument("Independent SRH volume requires SRH enabled and Auger disabled.");
    carrierStatisticsModel_ = carrierStatisticsModel(carrierStatistics_);
    usesFermiDirac_ = usesFermiDirac(carrierStatisticsModel_);
    effectiveBandSg_ = carrierStatistics_.transport == "effective_band_sg";
    if (effectiveBandSg_ && (electronQuantumPotentialConfig_.enabled ||
            mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient"))
        throw std::invalid_argument("effective_band_sg requires classical edge SG transport (no quantum correction).");
    if (usesFermiDirac_) {
        for (Index node = 0; node < mesh_.numNodes(); ++node) {
            if (ni_[node] > 0.0 && (!(Nc_[node] > 0.0) || !(Nv_[node] > 0.0))) {
                throw std::invalid_argument(
                    "CoupledDDAssembler: Fermi-Dirac statistics require Nc_m3 and Nv_m3 "
                    "for every transport node.");
            }
        }
    }
    if (scaling_.enabled) {
        const auto isPositiveFinite = [](Real value) {
            return value > 0.0 && std::isfinite(value);
        };
        if (!isPositiveFinite(scaling_.V0) ||
            !isPositiveFinite(scaling_.C0) ||
            !isPositiveFinite(scaling_.mu0) ||
            !isPositiveFinite(scaling_.D0) ||
            !isPositiveFinite(scaling_.L0) ||
            !isPositiveFinite(scaling_.permittivityReference_F_per_m)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: scaling references must be positive and finite when scaling is enabled.");
        }
    }
    if (carrierDiagonalFloor_.enabled) {
        if (carrierDiagonalFloor_.scale < 0.0 ||
            !std::isfinite(carrierDiagonalFloor_.scale)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: carrier diagonal floor scale must be non-negative and finite.");
        }
        if (carrierDiagonalFloor_.minorityDensityRatio < 0.0 ||
            !std::isfinite(carrierDiagonalFloor_.minorityDensityRatio)) {
            throw std::invalid_argument(
                "CoupledDDAssembler: carrier diagonal floor minority density ratio must be non-negative and finite.");
        }
    }
    surfaceMobilityEnabled_ = isSurfaceMobilityModel(mobilityConfig_);
    if (mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient" && surfaceMobilityEnabled_) {
        throw std::invalid_argument(
            "CoupledDDAssembler: element_qf_gradient does not yet support "
            "surface mobility.");
    }
    if (mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient" && impactIonizationCoupled_) {
        throw std::invalid_argument(
            "CoupledDDAssembler: element_qf_gradient must be qualified "
            "without coupled impact ionization.");
    }
    highFieldMobilityEnabled_ = detail::usesHighFieldMobility(mobilityConfig_);
    if (usesMasettiElementHighField(mobilityConfig_)) {
        if (usesFermiDirac_ || impactIonizationEnabled_ || electronQuantumPotentialConfig_.enabled ||
            usesBvMethodsOperator())
            throw std::invalid_argument("Element Masetti high field requires classical Boltzmann SG without avalanche or quantum potential.");
        detail::updateElementHighFieldGeometry(mobilityConfig_, mesh_, edgeCells_, cellMaterials_);
    }
    qfMobilityEnabled_ =
        mobilityConfig_.highFieldDrivingForce == "quasi_fermi_gradient";
    vectorQfMobilityEnabled_ = mobilityConfig_.usesCellLocalHighField();
    transportMobilityDerivativeEnabled_ =
        transportMobilityDependsOnPotentials(mobilityConfig_);
    if (mobilityConfig_.dopingConcentrationBasis == "total_impurity") {
        mobilityDopingBasis_ = MobilityDopingBasis::TotalImpurity;
    } else if (mobilityConfig_.dopingConcentrationBasis ==
               "cell_reconstructed_total_impurity") {
        mobilityDopingBasis_ =
            MobilityDopingBasis::CellReconstructedTotalImpurity;
    }
    buildEdgeAssemblyKernels();
    buildNodalCurrentReconstructionKernels();
}

void CoupledDDAssembler::prepareBoxMasettiCells()
{
    if (!mobilityConfig_.prepareBoxMasettiLombardi ||
        mobilityConfig_.edgeAveraging != "element_box_masetti" ||
        mobilityConfig_.model != "masetti_field_lombardi" ||
        mesh_.poissonPermittivityPolicy() != BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        return;
    for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
        const auto& cell = mesh_.getCell(cellId);
        if (detail::isTransportMaterial(cellMaterials_[cellId]) &&
            (cell.type != CellType::Tri3 || cell.node_ids.size() != 3))
            return;
    }
    const auto& model = static_cast<const DopingDependentMobility&>(*mobility_);
    boxMasettiCells_.resize(mesh_.numCells());
    for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
        const auto& material = cellMaterials_[cellId];
        auto& prepared = boxMasettiCells_[cellId];
        prepared.active = {material.mun > 0.0, material.mup > 0.0};
        if (!prepared.active[0] && !prepared.active[1])
            continue;
        const auto& cell = mesh_.getCell(cellId);
        prepared.measures = detail::cellBoxNodeMeasures(mesh_, cellId);
        prepared.surfaceApplies = mobilityConfig_.surface.surfaceRegion.empty() ||
            mobilityConfig_.surface.surfaceRegion == mesh_.getRegion(cell.region_id).name;
        for (std::size_t vertex = 0; vertex < cell.node_ids.size(); ++vertex) {
            const Real impurity = detail::nodeMobilityDopingConcentration(
                mesh_, doping_, cell.node_ids[vertex], cellId, &mobilityConfig_);
            if (prepared.active[0])
                prepared.samples[0][vertex] = model.prepareMasettiLombardi(
                    material, impurity, CarrierType::Electron);
            if (prepared.active[1])
                prepared.samples[1][vertex] = model.prepareMasettiLombardi(
                    material, impurity, CarrierType::Hole);
        }
    }
}
Real CoupledDDAssembler::poissonConductance(Index edgeId) const
{
    const auto& edge = mesh_.getEdge(edgeId);
    if (!scaling_.poissonPerCellPermittivity)
        return detail::poissonEdgeCoefficient(
            mesh_, matdb_, edgeCells_, edgeId,
            scaling_.regionResolvedInterfaceAssembly.poissonEdgeCoupling);
    Real result = 0.0;
    const auto& a = mesh_.getNode(edge.n0);
    const auto& b = mesh_.getNode(edge.n1);
    for (Index cellId : edgeCells_[edgeId]) {
        const auto& cell = mesh_.getCell(cellId);
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
            throw std::invalid_argument("per_cell Poisson permittivity requires Tri3 cells");
        for (Index node : cell.node_ids) {
            if (node == edge.n0 || node == edge.n1) continue;
            const auto& o = mesh_.getNode(node);
            const Real ux = a.x-o.x, uy = a.y-o.y;
            const Real vx = b.x-o.x, vy = b.y-o.y;
            const Real area2 = std::abs(ux*vy-uy*vx);
            if (area2 <= 1.0e-30)
                throw std::invalid_argument("per_cell Poisson permittivity requires nondegenerate triangles");
            const Real eps = matdb_.getMaterial(mesh_.getRegion(cell.region_id).material).eps_r * constants::eps0;
            // Signed stiffness, including obtuse contributions; no edge fallback.
            result += eps * 0.5 * ((ux*vx+uy*vy)/area2);
        }
    }
    return result;
}

void CoupledDDAssembler::buildEdgeAssemblyKernels()
{
    edgeAssemblyKernels_.resize(mesh_.numEdges());
    prepareBoxMasettiCells();
    const bool cacheMobility = !surfaceMobilityEnabled_ &&
        !isPhuMobModel(mobilityConfig_) && mobilityConfig_.model != "ialmob";
    const bool cacheIntrinsicDrift = bgnEnabled_ && usesLegacyPopulationState();
    const bool vertexMasetti = usesVertexSampledMasetti(mobilityConfig_);
    using LowFieldMobilities = std::array<Real, 2>;
    struct CellVertexMobilities {
        std::array<LowFieldMobilities, 3> values{};
        bool evaluated = false;
    };
    std::vector<CellVertexMobilities> cellVertexMobilities(
        cacheMobility && vertexMasetti ? mesh_.numCells() : 0);
    // Cells in one region have the same material at this assembler's temperature.
    // A single entry per region captures uniform doping without a mesh-sized map.
    struct RegionMobilitySample {
        Real doping = std::numeric_limits<Real>::quiet_NaN();
        LowFieldMobilities values{};
    };
    std::vector<RegionMobilitySample> regionMobilitySamples(cacheMobility ? mesh_.numRegions() : 0);
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        EdgeAssemblyKernel& kernel = edgeAssemblyKernels_[edgeId];
        const Edge& edge = mesh_.getEdge(edgeId);
        kernel.n0 = edge.n0;
        kernel.n1 = edge.n1;
        kernel.length = edge.length;
        kernel.coupling = couple_[edgeId];
        if (edge.length > 1.0e-30) {
            const Node& node0 = mesh_.getNode(edge.n0);
            const Node& node1 = mesh_.getNode(edge.n1);
            kernel.tangent = Point2{
                (node1.x - node0.x) / edge.length,
                (node1.y - node0.y) / edge.length};
        }
        kernel.avalancheSourceArea = detail::avalancheSourceEdgeArea(
            impactIonizationConfig_, edgeCells_, mesh_, edgeId,
            &cellMaterials_);
        if (cacheIntrinsicDrift && ni_[edge.n0] > 0. && ni_[edge.n1] > 0.) {
            if constexpr (compiledArithmeticPrecision == ArithmeticPrecision::Double) {
                const auto ratio = sgPopulationLogRatioCompensated(ni_[edge.n1], ni_[edge.n0]);
                kernel.populationIntrinsicLogRatio = ratio.hi;
                kernel.populationIntrinsicLogRatioTail = ratio.lo;
            } else {
                kernel.populationIntrinsicLogRatio = sgPopulationLogRatio(ni_[edge.n1], ni_[edge.n0]);
            }
        }
        if (usesFermiDirac_) {
            kernel.electronLogNiNc0 =
                std::log(niElectron_[edge.n0] / Nc_[edge.n0]);
            kernel.electronLogNiNc1 =
                std::log(niElectron_[edge.n1] / Nc_[edge.n1]);
            kernel.electronDriftOffset = Vt_ * std::log(
                (niElectron_[edge.n1] / Nc_[edge.n1]) /
                (niElectron_[edge.n0] / Nc_[edge.n0]));
            kernel.holeLogNiNv0 =
                std::log(niHole_[edge.n0] / Nv_[edge.n0]);
            kernel.holeLogNiNv1 =
                std::log(niHole_[edge.n1] / Nv_[edge.n1]);
            kernel.holeDriftOffset = Vt_ * std::log(
                (niHole_[edge.n0] / Nv_[edge.n0]) /
                (niHole_[edge.n1] / Nv_[edge.n1]));
        }
        if (edge.length > 1.0e-30) {
            kernel.poissonCoupling = poissonConductance(edgeId);
        }

        const auto appendStencilNode = [&](Index node) {
            const auto begin = kernel.avalancheStencilNodes.begin();
            const auto end = begin + kernel.avalancheStencilNodeCount;
            if (std::find(begin, end, node) != end)
                return;
            if (kernel.avalancheStencilNodeCount >=
                maxEdgeAvalancheStencilNodes) {
                throw std::runtime_error(
                    "CoupledDDAssembler: edge avalanche stencil exceeds fixed capacity");
            }
            kernel.avalancheStencilNodes[kernel.avalancheStencilNodeCount++] = node;
        };
        appendStencilNode(edge.n0);
        appendStencilNode(edge.n1);
        for (Index cellId : edgeCells_[edgeId]) {
            const Cell& cell = mesh_.getCell(cellId);
            const Material& material =
                cellMaterials_.at(static_cast<std::size_t>(cellId));
            if (detail::isTransportMaterial(material)) {
                kernel.activeTransport = true;
                if (detail::cellTouchesContact(cell, contactNodes_))
                    kernel.touchesTransportContact = true;
                if (!boxMasettiCells_.empty()) {
                    const Real weight = detail::cellBoxEdgeCoefficient(mesh_, cellId, edgeId);
                    if (weight != 0.0)
                        kernel.boxMasettiCells.emplace_back(cellId, weight);
                }
            }
            for (Index node : cell.node_ids)
                appendStencilNode(node);

            if (!cacheMobility)
                continue;
            const auto evaluateLowField = [&](Real doping) -> LowFieldMobilities {
                auto& previous = regionMobilitySamples[cell.region_id];
                if (doping != previous.doping || std::signbit(doping) != std::signbit(previous.doping)) {
                    previous.values = {
                        material.mun > 0.0 ? mobility_->electronMobility(material, doping, 0.0, 0.0, 0.0) : 0.0,
                        material.mup > 0.0 ? mobility_->holeMobility(material, doping, 0.0, 0.0, 0.0) : 0.0,
                    };
                    previous.doping = doping;
                }
                return previous.values;
            };
            const auto appendLowField = [&](const LowFieldMobilities& values) {
                if (values[0] > 0.0)
                    kernel.electronLowFieldMobilities.push_back(values[0]);
                if (values[1] > 0.0)
                    kernel.holeLowFieldMobilities.push_back(values[1]);
            };
            if (vertexMasetti && cell.type == CellType::Tri3) {
                // All three edges of a cell use the same vertex samples.
                auto& cached = cellVertexMobilities[cellId];
                if (!cached.evaluated) {
                    for (std::size_t k = 0; k < cached.values.size(); ++k) {
                        cached.values[k] = evaluateLowField(detail::nodeMobilityDopingConcentration(
                            mesh_, doping_, cell.node_ids[k], cellId, &mobilityConfig_));
                    }
                    cached.evaluated = true;
                }
                for (const auto& values : cached.values)
                    appendLowField(values);
            } else {
                appendLowField(evaluateLowField(detail::edgeMobilityDopingConcentration(
                    mesh_, doping_, edge, cellId, &mobilityConfig_)));
            }
        }
    }
}

void CoupledDDAssembler::buildNodalCurrentReconstructionKernels()
{
    nodalCurrentReconstructionKernels_.resize(mesh_.numNodes());
    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        NodalCurrentReconstructionKernel& reconstruction =
            nodalCurrentReconstructionKernels_[node];
        reconstruction.terms.reserve(nodeEdges_[node].size());
        for (Index edgeId : nodeEdges_[node]) {
            const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[edgeId];
            if (edge.coupling <= 0.0 || !edge.activeTransport ||
                edge.length <= 1.0e-30) {
                continue;
            }
            reconstruction.terms.push_back(
                NodalCurrentReconstructionTerm{edgeId, edge.tangent, edge.length});
            reconstruction.a00 +=
                edge.length * edge.tangent.x() * edge.tangent.x();
            reconstruction.a01 +=
                edge.length * edge.tangent.x() * edge.tangent.y();
            reconstruction.a11 +=
                edge.length * edge.tangent.y() * edge.tangent.y();
            reconstruction.fallbackWeight += edge.length;
        }
        reconstruction.determinant =
            reconstruction.a00 * reconstruction.a11 -
            reconstruction.a01 * reconstruction.a01;
        const Real scale = std::max({
            std::abs(reconstruction.a00 * reconstruction.a11),
            std::abs(reconstruction.a01 * reconstruction.a01),
            Real{1.0e-300}});
        reconstruction.useLeastSquares =
            reconstruction.terms.size() >= 2 &&
            std::abs(reconstruction.determinant) > 1.0e-24 * scale;
    }
}

void CoupledDDAssembler::refreshIalMobility(const VectorXd& x) const
{
    if (detail::usesIalElementAvalancheSource(impactIonizationConfig_) && mobilityConfig_.model!="ialmob")
        throw std::invalid_argument("Observed element source requires IALMob transport");
    if (detail::usesIalElementAvalancheSource(impactIonizationConfig_) && !mobilityConfig_.jacobianFieldDerivatives)
        throw std::invalid_argument("Observed element source requires complete mobility derivatives");
    if (mobilityConfig_.model != "ialmob") return;
    if (std::abs(Vt_*constants::q/constants::kb-300.)>1e-10 ||
        electronQuantumPotentialConfig_.enabled)
        throw std::invalid_argument("IALMob coupled profile requires 300 K and quantum off");
    if (impactIonizationEnabled_ &&
        (!detail::usesElementLocalAvalancheSource(impactIonizationConfig_) || usesFermiDirac_ ||
         impactIonizationConfig_.sourceJacobianMode!="local_ad"))
        throw std::invalid_argument("IALMob avalanche requires a supported element source, Boltzmann statistics and local_ad");
    const int N=mesh_.numNodes();const Real scale=scaling_.enabled?scaling_.V0:1.;
    const VectorXd psi=x.segment(psiOffset(),N)*scale;
    VectorXd qn=x.segment(phinOffset(),N)*scale,qp=x.segment(phipOffset(),N)*scale;
    VectorXd dn=VectorXd::Zero(N),dp=VectorXd::Zero(N);
    for (int i=0;i<N;++i) {
        dn[i]=electronDensityDerivativeEtaAt(i,psi[i]-electronQuasiFermiReferenceAt(i),qn[i])/Vt_;
        dp[i]=holeDensityDerivativeEta(niHole_[i],Nv_[i],psi[i]-holeQuasiFermiReferenceAt(i),qp[i],Vt_,carrierStatisticsModel_)/Vt_;
        qn[i]=referencedValueRelativeTo(electronQuasiFermiReferenceAt(i),qn[i],0.);
        qp[i]=referencedValueRelativeTo(holeQuasiFermiReferenceAt(i),qp[i],0.);
    }
    updateIalTransportState(mobilityConfig_,mesh_,doping_,psi,electronDensity(x),holeDensity(x),qn,qp,dn,dp);
}

Real CoupledDDAssembler::preparedBoxMasettiMobility(
    Index edgeId, CarrierType carrier, Real drivingField, const VectorXd* psi,
    const detail::EdgeMobilityCarrierState& state) const
{
    const auto& model = static_cast<const DopingDependentMobility&>(*mobility_);
    const auto& surface = mobilityConfig_.surface;
    const std::size_t carrierIndex = carrier == CarrierType::Electron ? 0 : 1;
    const Real unavailable = std::numeric_limits<Real>::quiet_NaN();
    Real sum = 0.0;
    Real weightSum = 0.0;
    for (const auto& [cellId, weight] : edgeAssemblyKernels_[edgeId].boxMasettiCells) {
        const auto& prepared = boxMasettiCells_[cellId];
        if (!prepared.active[carrierIndex])
            continue;
        Real normalField = unavailable;
        if (prepared.surfaceApplies && psi) {
            normalField = detail::liveSurfaceNormalFieldForCell(mobilityConfig_, mesh_, *psi, cellId);
            if (!std::isfinite(normalField))
                normalField = detail::estimateSurfaceNormalField(edgeCells_[edgeId], mesh_, *psi,
                    edgeId, cellId) * surface.coordinateFieldFactor;
        }
        const Real distance = !prepared.surfaceApplies ? unavailable :
            cellId < surface.cellDistances.size() ? surface.cellDistances[cellId] :
            detail::estimateSurfaceDistance(mesh_, edgeId, cellId);
        const Real cellDrive = detail::cellHighFieldDrive(
            mobilityConfig_, mesh_, mesh_.getCell(cellId), carrier, drivingField, &state, psi);
        sum += weight * detail::tri3VertexAverage<Real>(prepared.measures, [&](std::size_t vertex) {
            return model.evaluatePreparedMasettiLombardi(prepared.samples[carrierIndex][vertex],
                carrier, cellDrive, normalField, distance);
        });
        weightSum += weight;
    }
    return weightSum > 0.0 ? sum / weightSum : 0.0;
}

Real CoupledDDAssembler::cachedEdgeMobility(
    Index edgeId,
    CarrierType carrier,
    Real drivingField,
    const VectorXd* psi,
    Real electron0,
    Real electron1,
    Real hole0,
    Real hole1,
    const VectorXd* electrons,
    const VectorXd* holes, const VectorXd* phin, const VectorXd* phip,
    const std::function<Real(Index)>* cellHighField) const
{
    const detail::EdgeMobilityCarrierState state{
        electron0, electron1, hole0, hole1, electrons, holes, phin, phip, cellHighField};
    if (!boxMasettiCells_.empty())
        return preparedBoxMasettiMobility(edgeId, carrier, drivingField, psi, state);
    if (mobilityConfig_.model == "ialmob")
        return ialEdgeMobility(mobilityConfig_,edgeId,carrier);
    if (mobilityConfig_.edgeAveraging=="element_box" || mobilityConfig_.edgeAveraging=="element_box_phumob") {
        return detail::elementBoxEdgeMobility(edgeCells_,mesh_,doping_,*mobility_,cellMaterials_,edgeId,carrier,mobilityConfig_,&state,psi);
    }
    if (surfaceMobilityEnabled_ || isPhuMobModel(mobilityConfig_) || vectorQfMobilityEnabled_) {
        return detail::edgeMobility(
            edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
            carrier, drivingField, &mobilityConfig_, psi, &state);
    }

    const EdgeAssemblyKernel& kernel = edgeAssemblyKernels_[edgeId];
    const std::vector<Real>& lowFieldMobilities =
        carrier == CarrierType::Electron
        ? kernel.electronLowFieldMobilities
        : kernel.holeLowFieldMobilities;
    if (lowFieldMobilities.empty())
        return 0.0;

    const FieldMobilityParameters& fieldParameters =
        carrier == CarrierType::Electron
        ? mobilityConfig_.electronField
        : mobilityConfig_.holeField;
    Real sum = 0.0;
    for (Real lowField : lowFieldMobilities) {
        sum += highFieldMobilityEnabled_
            ? applyFieldMobilityLimit(lowField, drivingField, fieldParameters)
            : lowField;
    }
    return sum / static_cast<Real>(lowFieldMobilities.size());
}

std::vector<std::uint64_t> CoupledDDAssembler::jacobianStructureKey(
    const std::vector<bool>& constrainedRows, bool includeCellStencil) const
{
    // Exact comparison, not a hash: equal node/edge counts alone do not prove
    // compatible numbering, active transport support or neighboring stencils.
    // Geometry/material preparation is immutable during this assembler's life.
    if (structureBaseKey_.empty()) {
        auto& key = structureBaseKey_;
        const auto real = [&](Real value) { key.push_back(std::bit_cast<std::uint64_t>(value)); };
        key = {mesh_.numNodes(), mesh_.numEdges(), mesh_.numCells(),
               transportMobilityDerivativeEnabled_, highFieldMobilityEnabled_,
               vectorQfMobilityEnabled_, impactIonizationCoupled_,
               mobilityConfig_.ialmobTransportFeedbackDerivatives};
        real(Vt_);
        for (Index i = 0; i < mesh_.numNodes(); ++i) {
            const auto& node = mesh_.getNode(i);
            key.push_back(node.id); real(node.x); real(node.y);
            real(ni_[i]); real(Nc_[i]); real(Nv_[i]);
        }
        for (const auto& edge : edgeAssemblyKernels_) {
            key.push_back(edge.n0); key.push_back(edge.n1);
            real(edge.length); real(edge.coupling); real(edge.poissonCoupling);
            key.push_back(edge.activeTransport);
            key.push_back(edge.avalancheStencilNodeCount);
            for (std::size_t i = 0; i < edge.avalancheStencilNodeCount; ++i)
                key.push_back(edge.avalancheStencilNodes[i]);
        }
        for (const auto& cell : mesh_.cells()) {
            key.push_back(cell.id); key.push_back(cell.region_id);
            key.push_back(cell.node_ids.size());
            key.insert(key.end(), cell.node_ids.begin(), cell.node_ids.end());
        }
    }
    auto key = structureBaseKey_;
    key.push_back(includeCellStencil);
    for (bool constrained : constrainedRows) key.push_back(constrained);
    return key;
}

void CoupledDDAssembler::rebuildFixedJacobianPattern(
    const std::vector<bool>& constrainedRows,
    bool includeCellStencil,
    std::uint64_t boundarySignature) const
{
    std::vector<std::uint64_t> key;
    if (structureCache_) {
        ScopedPerformanceTimer cacheTimer("jacobian.structure_cache_check");
        key = jacobianStructureKey(constrainedRows, includeCellStencil);
        if (structureCache_->data && structureCache_->key == key) {
            fixedJacobian_ = structureCache_->data;
            fixedJacobianBoundarySignature_ = boundarySignature;
            fixedJacobianIncludesCellStencil_ = includeCellStencil;
            hasFixedJacobianPattern_ = true;
            incrementPerformanceCounter("jacobian.structure_cache_hits");
            return;
        }
        incrementPerformanceCounter("jacobian.structure_cache_misses");
    }
    ScopedPerformanceTimer patternTimer("jacobian.pattern_build");
    auto data = std::make_shared<FixedJacobianData>();
    data->constrainedRows = constrainedRows;
    const int nodeCount = static_cast<int>(mesh_.numNodes());
    std::vector<Eigen::Triplet<double>> patternTriplets;
    patternTriplets.reserve(static_cast<std::size_t>(nodeCount) * 45);
    std::unordered_set<std::uint64_t> entries;
    entries.reserve(static_cast<std::size_t>(nodeCount) * 45);
    auto addPattern = [&](int row, int col) {
        if (constrainedRows[static_cast<std::size_t>(row)] && row != col)
            return;
        const std::uint64_t key = sparseEntryKey(row, col);
        if (entries.insert(key).second)
            patternTriplets.emplace_back(row, col, 1.0);
    };

    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        const int i = static_cast<int>(node);
        const int psi = psiOffset() + i;
        const int phin = phinOffset() + i;
        const int phip = phipOffset() + i;
        addPattern(psi, psi);
        addPattern(phin, phin);
        addPattern(phip, phip);
        if (ni_[node] > 0.0) {
            addPattern(psi, phin);
            addPattern(psi, phip);
            for (int col : {psi, phin, phip}) {
                addPattern(phin, col);
                addPattern(phip, col);
            }
        }
    }

    for (const Edge& edge : mesh_.edges()) {
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const int psiColumns[2] = {psiOffset() + i, psiOffset() + j};
        const int phinColumns[2] = {phinOffset() + i, phinOffset() + j};
        const int phipColumns[2] = {phipOffset() + i, phipOffset() + j};
        for (int rowNode : {i, j}) {
            const int psiRow = psiOffset() + rowNode;
            const int phinRow = phinOffset() + rowNode;
            const int phipRow = phipOffset() + rowNode;
            for (int col : psiColumns)
                addPattern(psiRow, col);
            if (ni_[edge.n0] > 0.0 || ni_[edge.n1] > 0.0) {
                for (int col : psiColumns) {
                    addPattern(phinRow, col);
                    addPattern(phipRow, col);
                }
                for (int col : phinColumns)
                    addPattern(phinRow, col);
                for (int col : phipColumns)
                    addPattern(phipRow, col);
                if (isPhuMobModel(mobilityConfig_)) {
                    // Carrier-carrier scattering couples each continuity flux
                    // to both endpoint carrier populations.
                    for (int col : phipColumns)
                        addPattern(phinRow, col);
                    for (int col : phinColumns)
                        addPattern(phipRow, col);
                }
            }
        }
    }

    if (transportMobilityDerivativeEnabled_ && highFieldMobilityEnabled_ &&
        vectorQfMobilityEnabled_) {
        // Vector HFS couples each flux row to the same carrier at adjacent
        // transport-cell vertices. Do not add cross-carrier structural zeros:
        // they needlessly change ordering, including in HFS-off controls.
        for (const EdgeAssemblyKernel& edge : edgeAssemblyKernels_) {
            if (!edge.activeTransport)
                continue;
            for (std::size_t k = 0; k < edge.avalancheStencilNodeCount; ++k) {
                const int node = static_cast<int>(edge.avalancheStencilNodes[k]);
                for (Index row : {edge.n0, edge.n1}) {
                    addPattern(phinOffset() + row, phinOffset() + node);
                    addPattern(phipOffset() + row, phipOffset() + node);
                }
            }
        }
    }

    if (includeCellStencil) {
        for (const Cell& cell : mesh_.cells()) {
            const bool hasTransportNode = std::any_of(
                cell.node_ids.begin(), cell.node_ids.end(),
                [&](Index node) { return ni_[node] > 0.0; });
            if (!hasTransportNode)
                continue;
            for (Index rowNode : cell.node_ids) {
                const int row = static_cast<int>(rowNode);
                const int carrierRows[2] = {
                    phinOffset() + row, phipOffset() + row};
                for (Index columnNode : cell.node_ids) {
                    const int column = static_cast<int>(columnNode);
                    const int columns[3] = {
                        psiOffset() + column,
                        phinOffset() + column,
                        phipOffset() + column};
                    for (int carrierRow : carrierRows)
                        for (int col : columns)
                            addPattern(carrierRow, col);
                }
            }
        }
    }

    data->pattern = SparseMatrixd(3 * nodeCount, 3 * nodeCount);
    data->pattern.setFromTriplets(
        patternTriplets.begin(), patternTriplets.end());
    std::fill(data->pattern.valuePtr(),
              data->pattern.valuePtr() +
                  data->pattern.nonZeros(),
              0.0);

    data->offsets.clear();
    data->offsets.reserve(
        static_cast<std::size_t>(data->pattern.nonZeros()));
    for (Eigen::Index col = 0; col < data->pattern.outerSize(); ++col) {
        const JacobianStorageIndex begin =
            data->pattern.outerIndexPtr()[col];
        const JacobianStorageIndex end =
            data->pattern.outerIndexPtr()[col + 1];
        for (JacobianStorageIndex offset = begin; offset < end; ++offset) {
            const int row = data->pattern.innerIndexPtr()[offset];
            data->offsets.emplace(
                sparseEntryKey(row, static_cast<int>(col)), offset);
        }
    }

    const auto offsetOrInvalid = [&](int row, int col) {
        const auto found = data->offsets.find(sparseEntryKey(row, col));
        return found == data->offsets.end()
            ? invalidJacobianOffset
            : found->second;
    };

    data->edgeScatter.assign(mesh_.numEdges(), {});
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        auto& scatter = data->edgeScatter[edgeId];
        scatter.fill(invalidJacobianOffset);
        const Edge& edge = mesh_.getEdge(edgeId);
        const int nodes[2] = {
            static_cast<int>(edge.n0), static_cast<int>(edge.n1)};
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock) {
            for (int colBlock = 0; colBlock < 3; ++colBlock) {
                for (int localRow = 0; localRow < 2; ++localRow) {
                    for (int localCol = 0; localCol < 2; ++localCol) {
                        const std::size_t index = static_cast<std::size_t>(
                            (((rowBlock * 3 + colBlock) * 2 + localRow) * 2) +
                            localCol);
                        scatter[index] = offsetOrInvalid(
                            rowBlock * nodeCount + nodes[localRow],
                            colBlock * nodeCount + nodes[localCol]);
                    }
                }
            }
        }
    }

    // Only source assembly consumes this table. Vector-QF mobility still needs
    // the separate edge stencil and gradient sensitivities with avalanche off.
    data->avalancheScatter.assign(
        impactIonizationCoupled_ ? mesh_.numEdges() : 0, {});
    for (Index edgeId = 0; edgeId < data->avalancheScatter.size(); ++edgeId) {
        auto& scatter = data->avalancheScatter[edgeId];
        scatter.fill(invalidJacobianOffset);
        const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[edgeId];
        const int node0 = static_cast<int>(edge.n0);
        const int node1 = static_cast<int>(edge.n1);
        std::array<int, maxEdgeAvalancheDerivativeColumns> columns{};
        std::size_t columnCount = 0;
        columns[columnCount++] = psiOffset() + node0;
        columns[columnCount++] = psiOffset() + node1;
        if (surfaceMobilityEnabled_) {
            for (std::size_t k = 0; k < edge.avalancheStencilNodeCount; ++k) {
                const Index node = edge.avalancheStencilNodes[k];
                if (node != edge.n0 && node != edge.n1)
                    columns[columnCount++] = psiOffset() + static_cast<int>(node);
            }
        }
        for (std::size_t stencilIndex = 0;
             stencilIndex < edge.avalancheStencilNodeCount; ++stencilIndex) {
            columns[columnCount++] = phinOffset() + static_cast<int>(
                edge.avalancheStencilNodes[stencilIndex]);
        }
        for (std::size_t stencilIndex = 0;
             stencilIndex < edge.avalancheStencilNodeCount; ++stencilIndex) {
            columns[columnCount++] = phipOffset() + static_cast<int>(
                edge.avalancheStencilNodes[stencilIndex]);
        }
        const int rows[4] = {
            phinOffset() + node0, phipOffset() + node0,
            phinOffset() + node1, phipOffset() + node1};
        for (std::size_t rowSlot = 0; rowSlot < 4; ++rowSlot) {
            for (std::size_t columnSlot = 0;
                 columnSlot < columnCount; ++columnSlot) {
                scatter[rowSlot * maxEdgeAvalancheDerivativeColumns +
                        columnSlot] =
                    offsetOrInvalid(rows[rowSlot], columns[columnSlot]);
            }
        }
    }

    data->nodeScatter.assign(mesh_.numNodes(), {});
    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        auto& scatter = data->nodeScatter[node];
        scatter.fill(invalidJacobianOffset);
        const int i = static_cast<int>(node);
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock)
            for (int colBlock = 0; colBlock < 3; ++colBlock)
                scatter[static_cast<std::size_t>(rowBlock * 3 + colBlock)] =
                    offsetOrInvalid(
                        rowBlock * nodeCount + i,
                        colBlock * nodeCount + i);
    }

    data->cellScatter.assign(
        includeCellStencil ? mesh_.numCells() : 0, {});
    for (Index cellId = 0; cellId < data->cellScatter.size(); ++cellId) {
        auto& scatter = data->cellScatter[cellId];
        scatter.fill(invalidJacobianOffset);
        const Cell& cell = mesh_.getCell(cellId);
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock) {
            for (int colBlock = 0; colBlock < 3; ++colBlock) {
                for (int localRow = 0; localRow < 3; ++localRow) {
                    for (int localCol = 0; localCol < 3; ++localCol) {
                        const std::size_t index = static_cast<std::size_t>(
                            (((rowBlock * 3 + colBlock) * 3 + localRow) * 3) +
                            localCol);
                        scatter[index] = offsetOrInvalid(
                            rowBlock * nodeCount + static_cast<int>(
                                cell.node_ids[static_cast<std::size_t>(localRow)]),
                            colBlock * nodeCount + static_cast<int>(
                                cell.node_ids[static_cast<std::size_t>(localCol)]));
                    }
                }
            }
        }
    }

    fixedJacobianBoundarySignature_ = boundarySignature;
    fixedJacobianIncludesCellStencil_ = includeCellStencil;
    hasFixedJacobianPattern_ = true;
    fixedJacobian_ = std::move(data);
    if (structureCache_) {
        structureCache_->key = std::move(key);
        structureCache_->data = fixedJacobian_;
    }
    incrementPerformanceCounter("jacobian.pattern_build_calls");
}

CoupledDDAssembler::JacobianStorageIndex
CoupledDDAssembler::fixedJacobianOffset(int row, int col) const
{
    const auto found = fixedJacobian_->offsets.find(sparseEntryKey(row, col));
    if (found == fixedJacobian_->offsets.end()) {
        throw std::logic_error(
            "CoupledDDAssembler: fixed Jacobian pattern misses assembled entry (" +
            std::to_string(row) + "," + std::to_string(col) + ").");
    }
    return found->second;
}

VectorXd CoupledDDAssembler::pack(const CoupledDDState& state) const
{
    if (usesPopulationState()) {
        const int n=mesh_.numNodes();
        if(state.psi.size()!=n || state.n.size()!=n || state.p.size()!=n)
            throw std::invalid_argument("invalid normalized population pack contract");
        VectorXd x(3*n);x.head(n)=state.psi;x.segment(n,n)=state.n;x.tail(n)=state.p;
        (void)populationPhysicalFields(x);
        return x;
    }
    const int N = static_cast<int>(mesh_.numNodes());
    if (state.psi.size() != N || state.phin.size() != N || state.phip.size() != N)
        throw std::invalid_argument("CoupledDDAssembler::pack: state vector size mismatch.");

    VectorXd x(3 * N);
    x.segment(psiOffset(), N) = state.psi;
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (int i = 0; i < N; ++i) {
        const Index node = static_cast<Index>(i);
        x(phinOffset() + i) = state.phin(i)
            - electronQuasiFermiReferenceAt(node) / potentialScale;
        x(phipOffset() + i) = state.phip(i)
            - holeQuasiFermiReferenceAt(node) / potentialScale;
    }
    return x;
}

CoupledDDState CoupledDDAssembler::unpack(const VectorXd& x) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N)
        throw std::invalid_argument("CoupledDDAssembler::unpack: vector size mismatch.");

    CoupledDDState state;
    state.psi = x.segment(psiOffset(), N);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    if (usesPopulationState()) {
        if (!x.allFinite()) throw std::domain_error("nonfinite population state");
        state.n=x.segment(N,N); state.p=x.tail(N);
        state.phin=VectorXd::Zero(N); state.phip=VectorXd::Zero(N);
        for (int i=0;i<N;++i) {
            if (ni_[i]<=0.) {
                if (state.n[i]!=0. || state.p[i]!=0.)
                    throw std::domain_error("inactive population slots must be zero");
                continue;
            }
            if (!(state.n[i]>0.) || !(state.p[i]>0.))
                throw std::domain_error("positive population state required");
            const Real psi=state.psi[i]*potentialScale;
            if(usesBvMethodsOperator()) {
                state.phin[i]=electronQuasiFermiPotential(ni_[i],Nc_[i],psi,state.n[i],Vt_,carrierStatistics_)/potentialScale;
                state.phip[i]=holeQuasiFermiPotential(ni_[i],Nv_[i],psi,state.p[i],Vt_,carrierStatistics_)/potentialScale;
            } else {
                const long double electronWork=usesFermiDirac_
                    ? static_cast<long double>(slot_population::populationEtaAccurate(state.n[i],Nc_[i],carrierStatisticsModel_))-std::log(static_cast<long double>(niElectron_[i])/Nc_[i])
                    : std::log(static_cast<long double>(state.n[i])/niElectron_[i]);
                const long double holeWork=usesFermiDirac_
                    ? static_cast<long double>(slot_population::populationEtaAccurate(state.p[i],Nv_[i],carrierStatisticsModel_))-std::log(static_cast<long double>(niHole_[i])/Nv_[i])
                    : std::log(static_cast<long double>(state.p[i])/niHole_[i]);
                state.phin[i]=static_cast<Real>((static_cast<long double>(psi)-Vt_*electronWork)/potentialScale);
                state.phip[i]=static_cast<Real>((static_cast<long double>(psi)+Vt_*holeWork)/potentialScale);
            }
        }
        return state;
    }
    state.phin.resize(N);
    state.phip.resize(N);
    for (int i = 0; i < N; ++i) {
        const Index node = static_cast<Index>(i);
        state.phin(i) = x(phinOffset() + i)
            + electronQuasiFermiReferenceAt(node) / potentialScale;
        state.phip(i) = x(phipOffset() + i)
            + holeQuasiFermiReferenceAt(node) / potentialScale;
    }
    return state;
}

PopulationPhysicalFields CoupledDDAssembler::populationPhysicalFields(const VectorXd& x) const {
    return populationPhysicalFieldsWithEta(x, nullptr);
}

PopulationPhysicalFields CoupledDDAssembler::populationPhysicalFieldsWithEta(
    const VectorXd& x, VectorXd* fermiEta) const
{
    const int n=mesh_.numNodes();
    if(!usesPopulationState() || x.size()!=3*n)
        throw std::invalid_argument("invalid population physical-field contract");
    if(!x.allFinite())throw std::domain_error("nonfinite population state");
    if (!usesBvMethodsOperator()) {
        const auto state=unpack(x);
        const Real potentialScale=scaling_.enabled?scaling_.V0:1.;
        return {state.psi*potentialScale,state.phin*potentialScale,
                state.phip*potentialScale,state.n,state.p};
    }
    PopulationPhysicalFields s;
    s.psi_V=x.head(n)*(scaling_.enabled?scaling_.V0:1.);
    s.n=x.segment(n,n);s.p=x.tail(n);
    s.phin_V=VectorXd::Zero(n);s.phip_V=VectorXd::Zero(n);
    if (fermiEta) fermiEta->resize(2*n);
    for(int i=0;i<n;++i) {
        if(ni_[i]<=0.) {
            if(s.n[i]!=0. || s.p[i]!=0.)throw std::domain_error("inactive population slots must be zero");
            continue;
        }
        if(!(s.n[i]>0.) || !(s.p[i]>0.))throw std::domain_error("positive population state required");
        if (usesLegacyPopulationState() && !usesFermiDirac_) {
            // Deep-off QF differences can be much smaller than either the
            // band potential or the statistical term. Round only after their
            // subtraction so a tiny edge drive survives the inverse map.
            const vela::ArithmeticReal psi = s.psi_V[i];
            const vela::ArithmeticReal quantum = electronQuantumPotentialConfig_.enabled
                ? electronQuantumPotential_V_[i] : 0.;
            const vela::ArithmeticReal thermal = Vt_;
            const vela::ArithmeticReal ni = ni_[i];
            s.phin_V[i] = static_cast<Real>((psi - quantum) - thermal * std::log(s.n[i] / ni));
            s.phip_V[i] = static_cast<Real>(psi + thermal * std::log(s.p[i] / ni));
            continue;
        }
        const Real electronPotential = electronQuantumPotentialConfig_.enabled
            ? electronTransportPotential(static_cast<Index>(i), s.psi_V[i]) : s.psi_V[i];
        s.phin_V[i]=electronQuasiFermiPotential(ni_[i],Nc_[i],electronPotential,s.n[i],Vt_,carrierStatistics_,
                                             fermiEta ? &(*fermiEta)[i] : nullptr);
        s.phip_V[i]=holeQuasiFermiPotential(ni_[i],Nv_[i],s.psi_V[i],s.p[i],Vt_,carrierStatistics_,
                                         fermiEta ? &(*fermiEta)[n+i] : nullptr);
    }
    return s;
}

VectorXd CoupledDDAssembler::packPopulation(const VectorXd& psi, const VectorXd& n,
                                           const VectorXd& p) const {
    const int count=mesh_.numNodes();
    if (!usesPopulationState() || psi.size()!=count || n.size()!=count || p.size()!=count)
        throw std::invalid_argument("invalid population pack contract");
    VectorXd y(3*count);
    y.head(count)=psi/(scaling_.enabled ? scaling_.V0 : 1.);
    y.segment(count,count)=n; y.tail(count)=p;
    (void)unpack(y);
    return y;
}

void CoupledDDAssembler::projectPopulationBoundarySeed(
    VectorXd& seed, const CoupledDDBoundaryConditions& bcs) const
{
    const auto count = mesh_.numNodes();
    if (!usesPopulationState() || seed.size() != 3 * count)
        throw std::invalid_argument("Boundary projection requires packed population coordinates");
    for (const auto& [node, target] : bcs.psi)
        seed[node] = target;
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    const auto populationTarget = [&](Index node, Real qf, bool electron) {
        if (usesLegacyPopulationState())
            return legacyPopulationContactTarget(node, qf, bcs, electron);
        const Real drop = (bcs.psi.at(node) - qf) * scale;
        if (electron)
            return vela::electronDensity(usesBvMethodsOperator() ? ni_[node] : niElectron_[node],
                Nc_[node], drop, 0.0, Vt_, carrierStatisticsModel_);
        return vela::holeDensity(usesBvMethodsOperator() ? ni_[node] : niHole_[node],
            Nv_[node], drop, 0.0, Vt_, carrierStatisticsModel_);
    };
    for (const auto& [node, qf] : bcs.phin)
        seed[count + node] = populationTarget(node, qf, true);
    for (const auto& [node, qf] : bcs.phip)
        seed[2 * count + node] = populationTarget(node, qf, false);
}

VectorXd CoupledDDAssembler::legacyPopulationQfCoordinates(
    const VectorXd& populations, VectorXd* fermiEta) const
{
    const auto fields = populationPhysicalFieldsWithEta(populations, fermiEta);
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    const int count = static_cast<int>(mesh_.numNodes());
    VectorXd coordinates = populations;
    for (int i = 0; i < count; ++i) {
        coordinates(count + i) = (fields.phin_V(i) - electronQuasiFermiReferenceAt(i)) / scale;
        coordinates(2 * count + i) = (fields.phip_V(i) - holeQuasiFermiReferenceAt(i)) / scale;
    }
    return coordinates;
}

Real CoupledDDAssembler::legacyPopulationContactTarget(
    Index node, Real qf, const CoupledDDBoundaryConditions& bcs, bool electron) const
{
    const auto psi = bcs.psi.find(node);
    if (psi == bcs.psi.end() || !(ni_[node] > 0.0))
        throw std::invalid_argument("Legacy population contacts require prescribed potential on a semiconductor");
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    if (usesFermiDirac_) {
        // Use the potential relative to the imposed quasi-Fermi voltage.
        const Real potential = (psi->second - qf) * scale;
        return electron
            ? vela::electronDensity(ni_[node], Nc_[node], potential, 0.0, Vt_, carrierStatisticsModel_)
            : vela::holeDensity(ni_[node], Nv_[node], potential, 0.0, Vt_, carrierStatisticsModel_);
    }
    const Real eta = (psi->second - qf) * scale / Vt_;
    return ni_[node] * std::exp(electron ? eta : -eta);
}

static Real populationDensityEtaSlope(Real density, Real densityOfStates,
                                      CarrierStatisticsModel statistics)
{
    if (!usesFermiDirac(statistics))
        return density;
    const Real eta = inverseFermiDiracHalf(density / densityOfStates, statistics);
    return densityOfStates * fermiDiracHalfDerivative(eta, statistics);
}

SparseMatrixd CoupledDDAssembler::legacyPopulationJacobian(
    const SparseMatrixd& qfJacobian, const VectorXd& populations,
    const VectorXd& fermiEta,
    const CoupledDDBoundaryConditions& bcs) const
{
    // Apply the chain rule in the original residual row units. Poisson and
    // transport are evaluated with the supplied populations, and QFs are
    // derived fields for the existing transport and contact formulas.
    const int count = static_cast<int>(mesh_.numNodes());
    const Real vtScaled = Vt_ / (scaling_.enabled ? scaling_.V0 : 1.0);
    VectorXd prescribed = VectorXd::Zero(3 * count);
    for (const auto& [node, value] : bcs.phin)
        prescribed(count + node) = -vtScaled /
            populationDensityEtaSlope(legacyPopulationContactTarget(node, value, bcs, true),
                                      Nc_[node], carrierStatisticsModel_);
    for (const auto& [node, value] : bcs.phip)
        prescribed(2 * count + node) = vtScaled /
            populationDensityEtaSlope(legacyPopulationContactTarget(node, value, bcs, false),
                                      Nv_[node], carrierStatisticsModel_);
    VectorXd fermiSlopes;
    if (usesFermiDirac_) {
        fermiSlopes.resize(2 * count);
        for (int i = 0; i < count; ++i) {
            if (ni_[i] <= 0.0)
                continue;
            fermiSlopes(i) = Nc_[i] * fermiDiracHalfDerivative(fermiEta(i), carrierStatisticsModel_);
            fermiSlopes(count + i) = Nv_[i] * fermiDiracHalfDerivative(fermiEta(count + i), carrierStatisticsModel_);
        }
    }
    std::vector<Eigen::Triplet<Real>> entries;
    entries.reserve(2 * static_cast<std::size_t>(qfJacobian.nonZeros()));
    for (int col = 0; col < qfJacobian.outerSize(); ++col) {
        for (SparseMatrixd::InnerIterator entry(qfJacobian, col); entry; ++entry) {
            if (prescribed(entry.row()) != 0.0) {
                if (entry.row() == col)
                    entries.emplace_back(entry.row(), col, prescribed(entry.row()));
                continue;
            }
            if (col < count || ni_[col % count] <= 0.0) {
                entries.emplace_back(entry.row(), col, entry.value());
                continue;
            }
            entries.emplace_back(entry.row(), col % count, entry.value());
            const Real sign = col < 2 * count ? -1.0 : 1.0;
            const Real densitySlope = usesFermiDirac_ ? fermiSlopes(col - count) : populations(col);
            entries.emplace_back(entry.row(), col, (entry.value() / densitySlope) * (sign * vtScaled));
        }
    }
    SparseMatrixd jacobian(qfJacobian.rows(), qfJacobian.cols());
    jacobian.setFromTriplets(entries.begin(), entries.end());
    return jacobian;
}

SparseMatrixd CoupledDDAssembler::populationBootstrapJacobian(const VectorXd& y,const CoupledDDBoundaryConditions& b) const {
    if(!usesPopulationState())throw std::invalid_argument("bootstrap population Jacobian requires population coordinates");
    const auto runtime = coupledStateRuntime();
    if (!runtime)
        throw std::invalid_argument("bootstrap population Jacobian requires the BVMethods operator");
    return runtime->jacobian(y,b,true);
}

void CoupledDDAssembler::setLegacyEdgeJacobianSteps(Real transport, Real avalanche)
{
    if (!std::isfinite(transport) || transport <= 0.0 ||
        !std::isfinite(avalanche) || avalanche <= 0.0)
        throw std::invalid_argument("Legacy edge Jacobian steps must be finite and positive");
    legacyTransportJacobianStep_ = transport;
    legacyAvalancheJacobianStep_ = avalanche;
}

void CoupledDDAssembler::setQuasiFermiReferences(
    Real electronReference_V,
    Real holeReference_V)
{
    if (!std::isfinite(electronReference_V) ||
        !std::isfinite(holeReference_V)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::setQuasiFermiReferences: references must be finite.");
    }
    if(splitRuntime_)throw std::invalid_argument("Cannot change references after split runtime initialization");
    electronQfReference_V_ = electronReference_V;
    holeQfReference_V_ = holeReference_V;
    electronQfReferenceField_V_.resize(0);
    holeQfReferenceField_V_.resize(0);
    hasCachedActiveBranchFingerprint_ = false;
}

void CoupledDDAssembler::setQuasiFermiReferenceFields(
    const VectorXd& electronReference_V,
    const VectorXd& holeReference_V)
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (electronReference_V.size() != N || holeReference_V.size() != N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::setQuasiFermiReferenceFields: size mismatch.");
    }
    for (int i = 0; i < N; ++i) {
        if (!std::isfinite(electronReference_V(i)) ||
            !std::isfinite(holeReference_V(i))) {
            throw std::invalid_argument(
                "CoupledDDAssembler::setQuasiFermiReferenceFields: references must be finite.");
        }
    }
    if(splitRuntime_)throw std::invalid_argument("Cannot change references after split runtime initialization");
    electronQfReferenceField_V_ = electronReference_V;
    holeQfReferenceField_V_ = holeReference_V;
    electronQfReference_V_ = N > 0 ? electronReference_V(0) : 0.0;
    holeQfReference_V_ = N > 0 ? holeReference_V(0) : 0.0;
    hasCachedActiveBranchFingerprint_ = false;
}

Real CoupledDDAssembler::electronQuasiFermiReferenceAt(Index node) const
{
    return electronQfReferenceField_V_.size() ==
            static_cast<int>(mesh_.numNodes())
        ? electronQfReferenceField_V_(static_cast<int>(node))
        : electronQfReference_V_;
}

void CoupledDDAssembler::recenterQuasiFermiState(VectorXd& state)
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (state.size() != 3 * N || !state.allFinite())
        throw std::invalid_argument("recenterQuasiFermiState: invalid state.");
    VectorXd electron = electronQuasiFermiReferenceField();
    VectorXd hole = holeQuasiFermiReferenceField();
    VectorXd next = state;
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (int block = 1; block <= 2; ++block) {
        VectorXd& reference = block == 1 ? electron : hole;
        for (int i = 0; i < N; ++i) {
            const Real a = reference(i);
            const Real b = state(block * N + i) * scale;
            // General TwoSum, including when |increment| exceeds |reference|.
            const Real sum = a + b;
            const Real z = sum - a;
            const Real low = (a - (sum - z)) + (b - z);
            reference(i) = sum;
            next(block * N + i) = low / scale;
        }
    }
    if (!next.allFinite() || !electron.allFinite() || !hole.allFinite())
        throw std::invalid_argument("recenterQuasiFermiState: nonfinite repartition.");
    setQuasiFermiReferenceFields(electron, hole);
    state = std::move(next);
}

Real CoupledDDAssembler::holeQuasiFermiReferenceAt(Index node) const
{
    return holeQfReferenceField_V_.size() ==
            static_cast<int>(mesh_.numNodes())
        ? holeQfReferenceField_V_(static_cast<int>(node))
        : holeQfReference_V_;
}

VectorXd CoupledDDAssembler::electronQuasiFermiReferenceField() const
{
    return electronQfReferenceField_V_.size() ==
            static_cast<int>(mesh_.numNodes())
        ? electronQfReferenceField_V_
        : VectorXd::Constant(
            static_cast<int>(mesh_.numNodes()), electronQfReference_V_);
}

VectorXd CoupledDDAssembler::holeQuasiFermiReferenceField() const
{
    return holeQfReferenceField_V_.size() ==
            static_cast<int>(mesh_.numNodes())
        ? holeQfReferenceField_V_
        : VectorXd::Constant(
            static_cast<int>(mesh_.numNodes()), holeQfReference_V_);
}

void CoupledDDAssembler::setElectronQuantumPotential(const VectorXd& potential_V)
{
    const int nodeCount = static_cast<int>(mesh_.numNodes());
    if (potential_V.size() != nodeCount)
        throw std::invalid_argument(
            "CoupledDDAssembler::setElectronQuantumPotential: size mismatch.");
    for (int i = 0; i < nodeCount; ++i) {
        if (!std::isfinite(potential_V(i)))
            throw std::invalid_argument(
                "CoupledDDAssembler::setElectronQuantumPotential: values must be finite.");
    }
    electronQuantumPotential_V_ = potential_V;
}

bool CoupledDDAssembler::usesSentaurusExponentialQuantumCoupling() const
{
    return electronQuantumPotentialConfig_.enabled && usesFermiDirac_ &&
        electronQuantumPotentialConfig_.transportCoupling ==
            "sentaurus_exponential";
}

Real CoupledDDAssembler::electronTransportPotential(
    Index node,
    Real psiRelative_V) const
{
    const Real exponentialWeight = usesSentaurusExponentialQuantumCoupling()
        ? electronQuantumPotentialConfig_.transportCouplingWeight : 0.0;
    return psiRelative_V - (1.0 - exponentialWeight) *
        electronQuantumPotential_V_(static_cast<int>(node));
}

Real CoupledDDAssembler::electronDensityAt(
    Index node,
    Real psiRelative_V,
    Real phinIncrement_V) const
{
    const int ii = static_cast<int>(node);
    if (usesSentaurusExponentialQuantumCoupling()) {
        const Real exponentialWeight =
            electronQuantumPotentialConfig_.transportCouplingWeight;
        const Real classicalDensity = vela::electronDensity(
            niElectron_[node], Nc_[node],
            psiRelative_V - (1.0 - exponentialWeight) *
                electronQuantumPotential_V_(ii),
            phinIncrement_V, Vt_,
            carrierStatisticsModel_);
        return classicalDensity * limitedExp(
            -exponentialWeight * electronQuantumPotential_V_(ii) / Vt_);
    }
    return vela::electronDensity(
        niElectron_[node], Nc_[node],
        psiRelative_V - electronQuantumPotential_V_(ii),
        phinIncrement_V, Vt_, carrierStatisticsModel_);
}

Real CoupledDDAssembler::electronDensityDerivativeEtaAt(
    Index node,
    Real psiRelative_V,
    Real phinIncrement_V) const
{
    const int ii = static_cast<int>(node);
    if (usesSentaurusExponentialQuantumCoupling()) {
        const Real exponentialWeight =
            electronQuantumPotentialConfig_.transportCouplingWeight;
        return electronDensityDerivativeEta(
            niElectron_[node], Nc_[node],
            psiRelative_V - (1.0 - exponentialWeight) *
                electronQuantumPotential_V_(ii),
            phinIncrement_V, Vt_,
            carrierStatisticsModel_) * limitedExp(
                -exponentialWeight * electronQuantumPotential_V_(ii) / Vt_);
    }
    return electronDensityDerivativeEta(
        niElectron_[node], Nc_[node],
        psiRelative_V - electronQuantumPotential_V_(ii),
        phinIncrement_V, Vt_, carrierStatisticsModel_);
}

bool CoupledDDAssembler::usesSentaurusDefaultSrhDensityCoupling() const
{
    return recombinationConfig_.srhDopingDependence.densityCoupling ==
        "sentaurus_default";
}

Real CoupledDDAssembler::srhElectronBandEdgeShiftAt(Index node) const
{
    return recombinationConfig_.srhDopingDependence.usesQuantumBandEdge()
        ? electronQuantumPotential_V_(static_cast<int>(node)) : 0.0;
}

Real CoupledDDAssembler::electronSrhDensityAt(
    Index node,
    Real psiRelative_V,
    Real phinIncrement_V) const
{
    if (!usesSentaurusDefaultSrhDensityCoupling())
        return electronDensityAt(node, psiRelative_V, phinIncrement_V);
    return vela::electronDensity(
        niElectron_[node], Nc_[node], psiRelative_V, phinIncrement_V, Vt_,
        carrierStatisticsModel_);
}

Real CoupledDDAssembler::electronSrhDensityDerivativeEtaAt(
    Index node,
    Real psiRelative_V,
    Real phinIncrement_V) const
{
    if (!usesSentaurusDefaultSrhDensityCoupling())
        return electronDensityDerivativeEtaAt(
            node, psiRelative_V, phinIncrement_V);
    return vela::electronDensityDerivativeEta(
        niElectron_[node], Nc_[node], psiRelative_V, phinIncrement_V, Vt_,
        carrierStatisticsModel_);
}

Real CoupledDDAssembler::nodeRecombinationRate(
    Index node,
    Real electronTransportDensity,
    Real electronSrhDensity,
    Real holeDensity,
    Real quasiFermiSplitting_V,
    const GeneralizedSrhCarrierState* srhState,
    const GeneralizedSrhCarrierState* augerState) const
{
    if (!recombinationNodes_[node]) return 0.;
    const Real ni = ni_[node];
    const Real dopingConcentration = recombination_.srhDopingConcentration(
        doping_.donors(node), doping_.acceptors(node));
    GeneralizedSrhCarrierState computedSrh;
    GeneralizedSrhCarrierState computedAuger;
    Real rate = 0.0;
    if (recombination_.srhEnabled()) {
        if (srhState == nullptr) {
            computedSrh = generalizedSrhCarrierState(
                electronSrhDensity, holeDensity, ni, Nc_[node], Nv_[node],
                quasiFermiSplitting_V, Vt_, carrierStatisticsModel_,
                srhElectronBandEdgeShiftAt(node));
            srhState = &computedSrh;
        }
        const GeneralizedSrhCarrierState& state = *srhState;
        rate += recombination_.srhRateGeneralizedFromExcessProduct(
            state.excessProduct, electronSrhDensity, holeDensity, ni, ni,
            state.electronDegeneracy, state.holeDegeneracy,
            dopingConcentration);
    }
    if (recombination_.augerEnabled()) {
        if (recombination_.usesClassicalAugerExcessProduct()) {
            rate += recombination_.augerRate(
                electronTransportDensity, holeDensity, ni);
        } else {
            if (augerState == nullptr) {
                // The other inputs are identical within this node evaluation.
                // Keep distinct SRH/transport densities for quantum coupling.
                if (srhState != nullptr && srhElectronBandEdgeShiftAt(node) == 0.0 &&
                    std::bit_cast<std::uint64_t>(electronTransportDensity) ==
                        std::bit_cast<std::uint64_t>(electronSrhDensity)) {
                    augerState = srhState;
                } else {
                    computedAuger = generalizedSrhCarrierState(
                        electronTransportDensity, holeDensity, ni, Nc_[node], Nv_[node],
                        quasiFermiSplitting_V, Vt_, carrierStatisticsModel_);
                    augerState = &computedAuger;
                }
            }
            const GeneralizedSrhCarrierState& state = *augerState;
            rate += recombination_.augerRateFromExcessProduct(
                state.excessProduct, electronTransportDensity, holeDensity);
        }
    }
    return rate;
}

VectorXd CoupledDDAssembler::electronDensity(const VectorXd& x) const
{
    if(authoritativeElectronDensity_.size())return authoritativeElectronDensity_;
    if (usesPopulationState()) {
        const int n=mesh_.numNodes();
        if(x.size()!=3*n || !x.allFinite())throw std::domain_error("invalid population state");
        VectorXd density=x.segment(n,n);
        for(int i=0;i<n;++i)if(ni_[i]>0. ? !(density[i]>0.) : density[i]!=0.)
            throw std::domain_error("invalid electron population");
        return density;
    }
    if(auto split=splitRuntime())return split->density(x,true);
    const int N = static_cast<int>(mesh_.numNodes());
    VectorXd n(N);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (int i = 0; i < N; ++i) {
        const Real psiRelative =
            x(psiOffset() + i) * potentialScale
            - electronQuasiFermiReferenceAt(static_cast<Index>(i));
        const Real phinIncrement = x(phinOffset() + i) * potentialScale;
        const Index node = static_cast<Index>(i);
        n(i) = electronDensityAt(node, psiRelative, phinIncrement);
    }
    return n;
}

VectorXd CoupledDDAssembler::holeDensity(const VectorXd& x) const
{
    if(authoritativeHoleDensity_.size())return authoritativeHoleDensity_;
    if (usesPopulationState()) {
        const int n=mesh_.numNodes();
        if(x.size()!=3*n || !x.allFinite())throw std::domain_error("invalid population state");
        VectorXd density=x.tail(n);
        for(int i=0;i<n;++i)if(ni_[i]>0. ? !(density[i]>0.) : density[i]!=0.)
            throw std::domain_error("invalid hole population");
        return density;
    }
    if(auto split=splitRuntime())return split->density(x,false);
    const int N = static_cast<int>(mesh_.numNodes());
    VectorXd p(N);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (int i = 0; i < N; ++i) {
        const Real psiRelative =
            x(psiOffset() + i) * potentialScale
            - holeQuasiFermiReferenceAt(static_cast<Index>(i));
        const Real phipIncrement = x(phipOffset() + i) * potentialScale;
        const Index node = static_cast<Index>(i);
        p(i) = vela::holeDensity(
            niHole_[node], Nv_[node], psiRelative, phipIncrement, Vt_,
            carrierStatisticsModel_);
    }
    return p;
}

std::pair<VectorXd, VectorXd> CoupledDDAssembler::carrierDensityTangent(
    const VectorXd& x, const VectorXd& direction) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (usesPopulationState()) {
        (void)unpack(x);
        if(direction.size()!=x.size() || !direction.allFinite())
            throw std::invalid_argument("invalid population tangent");
        return {direction.segment(N,N), direction.tail(N)};
    }
    if (splitDDEnabled_ || x.size() != 3*N || direction.size() != x.size())
        throw std::invalid_argument("carrierDensityTangent requires classical 3*N QF coordinates");
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    VectorXd dn(N), dp(N);
    for (int i = 0; i < N; ++i) {
        const Real psi = x(psiOffset()+i)*scale;
        const Real qn = x(phinOffset()+i)*scale;
        const Real qp = x(phipOffset()+i)*scale;
        dn(i) = electronDensityDerivativeEtaAt(i,
            psi-electronQuasiFermiReferenceAt(i), qn) *
            (direction(psiOffset()+i)-direction(phinOffset()+i))*scale/Vt_;
        dp(i) = holeDensityDerivativeEta(ni_[i], Nv_[i],
            psi-holeQuasiFermiReferenceAt(i), qp, Vt_, carrierStatisticsModel_) *
            (direction(phipOffset()+i)-direction(psiOffset()+i))*scale/Vt_;
    }
    return {std::move(dn), std::move(dp)};
}

bool CoupledDDAssembler::hasPositiveFiniteCarriers(const VectorXd& x) const
{
    const VectorXd n = electronDensity(x);
    const VectorXd p = holeDensity(x);
    refreshIalMobility(x);
    for (int i = 0; i < n.size(); ++i) {
        if (!std::isfinite(n(i)) || !std::isfinite(p(i)))
            return false;
        // Pure insulator nodes have ni = 0 and therefore exactly zero carrier
        // density.  Their quasi-Fermi rows are pinned by residualImpl(), so
        // zero is a valid state there.  Semiconductor and shared interface
        // nodes retain ni > 0 and must keep strictly positive carriers.
        const bool transportCarrierNode = ni_[static_cast<Index>(i)] > 0.0;
        if (transportCarrierNode && (n(i) <= 0.0 || p(i) <= 0.0))
            return false;
    }
    return true;
}

void CoupledDDAssembler::setExtendedPoissonResidual(bool enabled)
{
    if (enabled && (usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
                    (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0))))
        throw std::invalid_argument("Extended Poisson residual requires classical Boltzmann carriers without a quantum potential.");
    extendedPoissonResidual_ = enabled;
}

VectorXd CoupledDDAssembler::compensatedPopulationPoissonResidual(
    const VectorXd& state, const VectorXd& potentialLow,
    const CoupledDDBoundaryConditions& bcs) const
{
    const int count = static_cast<int>(mesh_.numNodes());
    if (!usesPopulationState() || usesBvMethodsOperator() || !scaling_.enabled ||
        state.size() != 3 * count || potentialLow.size() != count ||
        !state.allFinite() || !potentialLow.allFinite())
        throw std::invalid_argument("Invalid compensated Poisson population state");
    std::vector<experimental::ExpansionProductSum> poisson(count);
    for (Index id = 0; id < mesh_.numEdges(); ++id) {
        const auto& edge = edgeAssemblyKernels_[id];
        if (edge.length < 1e-30)
            continue;
        const Index i = edge.n0, j = edge.n1;
        const auto drop = numerics::SplitCoordinate::sum(state[i], -state[j])
            .added(numerics::SplitCoordinate::sum(potentialLow[i], -potentialLow[j]))
            .scaled(scaling_.V0);
        experimental::ExpansionProductSum flux;
        flux.addProduct(edge.poissonCoupling, drop.hi);
        flux.addProduct(edge.poissonCoupling, drop.lo);
        const auto parts = flux.parts();
        poisson[i].add(parts.high);
        poisson[i].add(parts.low);
        poisson[j].add(-parts.high);
        poisson[j].add(-parts.low);
    }
    const Real charge = constants::q * scaling_.chargeAreaFactor;
    const Real scale = scaling_.permittivityReference_F_per_m * scaling_.V0;
    VectorXd result(count);
    for (int i = 0; i < count; ++i) {
        poisson[i].addProduct(charge * poissonElectronVol_[i], state[count + i]);
        poisson[i].addProduct(-charge * poissonHoleVol_[i], state[2 * count + i]);
        poisson[i].addProduct(-charge * poissonDopantVol_[i], doping_.netDoping(i));
        poisson[i].add(-fixedInterfaceChargeRhs_(i));
        result[i] = poisson[i].value() / scale;
    }
    for (const auto& [node, target] : bcs.psi)
        result[node] = numerics::SplitCoordinate::sum(state[node], -target)
            .shifted(potentialLow[node]).hi;
    return result;
}

CoupledDDPhysicalDiagnostics CoupledDDAssembler::compensatedPopulationDiagnostics(
    const VectorXd& psi, const VectorXd& n, const VectorXd& p,
    const VectorXd& low, const CoupledDDBoundaryConditions& bcs,
    bool includeImpactIonization, SparseMatrixd* transportJacobian) const
{
    ScopedPerformanceTimer whole(transportJacobian ? "compensated_population.jacobian_and_residual"
                                                    : "compensated_population.residual_only");
    std::optional<ScopedPerformanceTimer> phase(std::in_place, "compensated_population.prepare");
    Index workers = 1;
    if constexpr (compiledArithmeticPrecision == ArithmeticPrecision::Double) {
        if (const char* setting = std::getenv("VELA_PN2D_COMPENSATED_THREADS");
            setting && !usesFermiDirac_ && mobilityConfig_.model == "masetti_field" &&
            !surfaceMobilityEnabled_ && detail::usesElementEdgeGssLauxAvalancheSource(impactIonizationConfig_)) {
            workers = detail::selectAssemblyThreads(setting, detail::availableAssemblyPhysicalCores());
        }
    }
    const int count = static_cast<int>(mesh_.numNodes());
    const bool integralFermi = carrierStatisticsModel_ == CarrierStatisticsModel::FermiDirac &&
        carrierStatistics_.sgFormulation == FermiSgFormulation::EffectivePotential &&
        !electronQuantumPotentialConfig_.enabled && !impactIonizationEnabled_ &&
        bcs.thermionic.empty();
    const bool supportedMobility = (integralFermi && mobilityConfig_.model == "masetti_field_lombardi") ||
        mobilityConfig_.model == "masetti" ||
        mobilityConfig_.model == "masetti_field" ||
        (mobilityConfig_.model == "constant" && !impactIonizationEnabled_);
    if (!usesPopulationState() || usesBvMethodsOperator() ||
        (usesFermiDirac_ && !integralFermi) || !scaling_.enabled ||
        psi.size() != count || n.size() != count || p.size() != count ||
        low.size() != 3 * count || !low.allFinite() ||
        bcs.ohmicBias.size() != bcs.ohmicPopulation.size() ||
        std::any_of(bcs.psi.begin(), bcs.psi.end(), [&](const auto& entry) {
            const bool ohmic = bcs.ohmicPopulation.contains(entry.first);
            const bool thermionic = bcs.thermionic.contains(entry.first);
            return (ohmic && thermionic) || (!ohmic && !thermionic && !integralFermi);
        }) ||
        (!bcs.thermionic.empty() && (impactIonizationEnabled_ || mobilityConfig_.model != "constant")) ||
        (mobilityConfig_.edgeAveraging != "legacy" && mobilityConfig_.edgeAveraging != "auto" &&
         !(integralFermi && mobilityConfig_.edgeAveraging == "element_box_masetti")) ||
        mobilityConfig_.carrierCurrentDiscretization != "scharfetter_gummel_edge" ||
        !supportedMobility ||
        mobilityConfig_.contactElectricFieldFallback ||
        recombination_.augerEnabled() || recombination_.bandToBandEnabled() ||
        (!integralFermi && std::any_of(ni_.begin(), ni_.end(), [](Real v) { return v <= 0.; })) ||
        (impactIonizationEnabled_ &&
         (!detail::usesElementEdgeGssLauxAvalancheSource(impactIonizationConfig_) ||
          impactIonizationConfig_.contactElectricFieldFallbackMode != "cell_gradient_magnitude")))
        throw std::invalid_argument("Unsupported compensated population operator configuration");

    VectorXd en = VectorXd::Zero(count);
    VectorXd hp = VectorXd::Zero(count);
    const VectorXd electrons = n + low.segment(count,count);
    const VectorXd holes = p + low.tail(count);
    if (!electrons.allFinite() || !holes.allFinite())
        throw std::domain_error("Compensated populations must be finite");
    for (int node = 0; node < count; ++node) {
        if (ni_[node] <= 0.)
            continue;
        if (!(electrons[node] > 0. && holes[node] > 0.))
            throw std::domain_error("Compensated semiconductor populations must be positive");
        en[node] = low[count + node] / n[node];
        hp[node] = low[2 * count + node] / p[node];
    }

    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, psi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }

    using numerics::SplitCoordinate;
    struct FermiNode {
        SplitCoordinate statisticalPotential;
        Real logDensityCorrection = 0.;
        Real relativeEtaSlope = 0.;
    };
    std::vector<FermiNode> electronFermi, holeFermi;
    if (integralFermi) {
        const auto prepare = [&](const VectorXd& density, const VectorXd& correction,
                                 const std::vector<Real>& dos, int offset) {
            std::vector<FermiNode> statistics(count);
            for (int node = 0; node < count; ++node) {
                if (ni_[node] <= 0.)
                    continue;
                const Real logCorrection = std::log1p(correction[node]);
                const auto logRatio = sgPopulationLogRatioCompensated(density[node], dos[node])
                    .shifted(logCorrection);
                const auto eta = compensatedIntegralFermiEta(
                    density[node], low[offset + node], dos[node], logRatio);
                const auto logIntrinsic = sgPopulationLogRatioCompensated(ni_[node], dos[node]);
                auto& stats = statistics[node];
                stats.statisticalPotential = eta.added(logIntrinsic.scaled(-1.)).scaled(Vt_);
                stats.logDensityCorrection = logCorrection;
                if (transportJacobian)
                    stats.relativeEtaSlope = density[node] /
                        (dos[node] * fermiDiracHalfDerivative(eta.hi));
            }
            return statistics;
        };
        electronFermi = prepare(n, en, Nc_, count);
        holeFermi = prepare(p, hp, Nv_, 2 * count);
    }

    constexpr bool binary64 = compiledArithmeticPrecision == ArithmeticPrecision::Double;
    std::vector<ArithmeticReal> electronLogCorrection, holeLogCorrection;
    if (!integralFermi && (vectorQfMobilityEnabled_ || qfMobilityEnabled_ ||
        (includeImpactIonization && impactIonizationEnabled_))) {
        electronLogCorrection.resize(count);
        holeLogCorrection.resize(count);
        for (int node = 0; node < count; ++node) {
            electronLogCorrection[node] = std::log1p(static_cast<ArithmeticReal>(en[node]));
            holeLogCorrection[node] = std::log1p(static_cast<ArithmeticReal>(hp[node]));
        }
    }
    const auto highDrop = [&](Index i, Index j) { return static_cast<vela::ArithmeticReal>(psi[j]) - psi[i]; };
    const auto lowDrop = [&](Index i, Index j) { return static_cast<vela::ArithmeticReal>(low[j]) - low[i]; };
    const auto drop = [&](Index i, Index j) { return highDrop(i,j) + lowDrop(i,j); };
    const auto fermiQfDrop = [&](bool electron, Index i, Index j) {
        const auto& statistics = electron ? electronFermi : holeFermi;
        const Real sign = electron ? -1. : 1.;
        return SplitCoordinate::sum(psi[j], -psi[i])
            .added(SplitCoordinate::sum(low[j], -low[i]))
            .added(statistics[j].statisticalPotential.scaled(sign))
            .added(statistics[i].statisticalPotential.scaled(-sign));
    };
    const auto qfDrop = [&](bool electron, Index i, Index j) {
        if (integralFermi)
            return static_cast<ArithmeticReal>(fermiQfDrop(electron, i, j).hi);
        const auto& density = electron ? n : p;
        const auto& logCorrection = electron ? electronLogCorrection : holeLogCorrection;
        if constexpr (binary64) {
            const double sign = electron ? -1. : 1.;
            auto logDensity = sgPopulationLogRatioCompensated(density[j], density[i]);
            const auto logNi = sgPopulationLogRatioCompensated(ni_[i], ni_[j]);
            logDensity = logDensity.added(logNi).added(
                numerics::SplitCoordinate::sum(logCorrection[j], -logCorrection[i]));
            return static_cast<ArithmeticReal>(numerics::SplitCoordinate::sum(psi[j], -psi[i])
                .added(numerics::SplitCoordinate::sum(low[j], -low[i]))
                .added(logDensity.scaled(sign * Vt_)).hi);
        }
        const vela::ArithmeticReal logDensity = sgPopulationLogRatio(density[j],density[i]);
        const vela::ArithmeticReal sign = electron ? -VELA_ARITHMETIC_LITERAL(1.) : VELA_ARITHMETIC_LITERAL(1.);
        return (highDrop(i,j)/Vt_ + sign * (logDensity - sgPopulationLogRatio(ni_[j],ni_[i]))) * Vt_
            + (lowDrop(i,j) + sign * Vt_ * (logCorrection[j] - logCorrection[i]));
    };

    const Real fieldFactor = scaling_.fieldFromCoordinateDeltaFactor;
    const bool evaluateAvalanche = includeImpactIonization && impactIonizationEnabled_;
    using CellDrops = std::vector<std::array<Real, 3>>;
    CellDrops electronCellDrops, holeCellDrops;
    const bool compensatedSurfaceMobility = integralFermi && surfaceMobilityEnabled_ &&
        mobilityConfig_.edgeAveraging == "element_box_masetti";
    const auto vectorFields = [&](bool electron, CellDrops& cellDrops) {
        // Both high-field mobility and the avalanche source use these same
        // directed, compensated drops from the first vertex of each cell.
        if (evaluateAvalanche)
            cellDrops.resize(mesh_.numCells());
        detail::CellScalarGradientCache gradients;
        gradients.gradients.resize(mesh_.numCells());
        gradients.areas.resize(mesh_.numCells());
        gradients.valid.resize(mesh_.numCells());
        for (Index id = 0; id < mesh_.numCells(); ++id) {
            const Cell& cell = mesh_.getCell(id);
            if (integralFermi && !detail::isTransportMaterial(cellMaterials_[id]))
                continue;
            bool valid = false;
            const Index anchor = cell.node_ids.front();
            if (evaluateAvalanche && cell.node_ids.size() >= 3)
                for (std::size_t k = 0; k < 3; ++k)
                    cellDrops[id][k] = static_cast<Real>(qfDrop(electron, anchor, cell.node_ids[k]));
            gradients.gradients[id] = detail::cellScalarGradient(mesh_,cell,[&](Index node) {
                if (evaluateAvalanche) {
                    const std::size_t vertex = node == anchor ? 0 : node == cell.node_ids[1] ? 1 : 2;
                    return cellDrops[id][vertex];
                }
                return static_cast<Real>(qfDrop(electron,anchor,node));
            },valid,gradients.areas[id]);
            gradients.valid[id] = valid;
        }
        return detail::cellHighFieldMagnitudes(gradients,fieldFactor);
    };
    const auto enFields = vectorQfMobilityEnabled_ ? vectorFields(true, electronCellDrops) : std::vector<Real>{};
    const auto hpFields = vectorQfMobilityEnabled_ ? vectorFields(false, holeCellDrops) : std::vector<Real>{};

    CoupledDDPhysicalDiagnostics result;
    auto& terms = result.unconstrainedTerms;
    terms.resize(count);
    std::vector<ArithmeticReal> poisson(binary64 ? 0 : count), electronFlux(count), holeFlux(count);
    std::vector<experimental::ExpansionProductSum> poissonPair(binary64 ? count : 0);
    const Real sourceFactor = scaling_.unitSystem.continuitySourceIntegralFactor();
    const Real continuityScale = continuityResidualScale();
    const Real poissonScale = scaling_.permittivityReference_F_per_m * scaling_.V0;
    std::vector<Eigen::Triplet<Real>> jacobian;
    if (transportJacobian)
        jacobian.reserve(20 * mesh_.numEdges() + 5 * count);
    const auto add = [&](int row, int column, Real value) {
        if (row < count ? !bcs.psi.contains(row) : !bcs.ohmicPopulation.contains(row % count))
            jacobian.emplace_back(row,column,value);
    };
    const auto scatter = [&](int i, int j, int column, Real value) {
        add(i,column,value);
        add(j,column,-value);
    };
    struct EdgeTerms {
        struct Derivative { int first, second, column; Real value; };
        std::array<Derivative, 10> derivatives;
        std::size_t derivativeCount = 0;
        ArithmeticReal dielectric = 0;
        Real high = 0, tail = 0, electron = 0, hole = 0;
        bool transport = false;
    };
    const auto evaluateEdge = [&](Index id, EdgeTerms& out) {
        const auto scatter = [&](int i, int j, int column, Real value) {
            out.derivatives.at(out.derivativeCount++) = {i, j, column, value};
        };
        const auto& edge = edgeAssemblyKernels_[id];
        const Index i = edge.n0, j = edge.n1;
        const auto dpsi = drop(i,j);
        if constexpr (binary64) {
            // A rounded edge drop or product makes the absolute Poisson floor
            // unreachable even when the state retains the Newton correction.
            const auto high = numerics::SplitCoordinate::sum(psi[j], -psi[i]);
            const auto tail = numerics::SplitCoordinate::sum(low[j], -low[i]);
            experimental::ExpansionProductSum flux;
            flux.addProduct(edge.poissonCoupling, high.hi);
            flux.addProduct(edge.poissonCoupling, high.lo);
            flux.addProduct(edge.poissonCoupling, tail.hi);
            flux.addProduct(edge.poissonCoupling, tail.lo);
            const auto parts = flux.parts();
            out.high = parts.high;
            out.tail = parts.low;
        } else {
            out.dielectric = edge.poissonCoupling * dpsi;
        }
        if (transportJacobian) {
            const Real g = edge.poissonCoupling * scaling_.V0 / poissonScale;
            scatter(i,j,i,g);
            scatter(i,j,j,-g);
        }
        if (edge.length <= 1e-30 || edge.coupling == 0. ||
            (integralFermi && (!edge.activeTransport || ni_[i] <= 0. || ni_[j] <= 0.)))
            return;
        const Real factor = fieldFactor / edge.length;
        const auto sg = [&](CarrierType carrier, const VectorXd& density,
                            const VectorXd& correction, const std::vector<Real>& fields) {
            const bool electron = carrier == CarrierType::Electron;
            const Real field = static_cast<Real>(std::abs(qfMobilityEnabled_ ? qfDrop(electron,i,j) : dpsi)) * factor;
            const std::function<Real(Index)> cellDrive = [&](Index cell) { return fields[cell]; };
            const auto* fieldSource = vectorQfMobilityEnabled_ ? &cellDrive : nullptr;
            const detail::EdgeMobilityCarrierState mobilityState{
                n(i), n(j), p(i), p(j), &n, &p, nullptr, nullptr, fieldSource};
            const Real mu = compensatedSurfaceMobility
                ? detail::edgeMobility(edgeCells_, mesh_, doping_, *mobility_, cellMaterials_,
                    id, carrier, field, &mobilityConfig_, &psi, &mobilityState, &low)
                : cachedEdgeMobility(id, carrier, field, &psi,
                    n(i), n(j), p(i), p(j), &n, &p, nullptr, nullptr, fieldSource);
            const Real sign = electron ? 1. : -1.;
            const Real coef = mu * Vt_ * factor * edge.coupling / continuityScale;
            if (integralFermi) {
                const auto& statistics = electron ? electronFermi : holeFermi;
                const Real reducedDrop = fermiQfDrop(electron, i, j).divided(Vt_).scaled(sign).hi;
                const auto logRatio = sgPopulationLogRatioCompensated(density[j], density[i])
                    .shifted(statistics[j].logDensityCorrection)
                    .shifted(-statistics[i].logDensityCorrection);
                const Real argument = logRatio.shifted(reducedDrop).hi;
                // Choose the side with a nonpositive expm1 argument so the
                // stable flux and its tangent also work at large edge drops.
                const int offset = electron ? count : 2 * count;
                const bool reverse = reducedDrop > 0.;
                const Real orientation = reverse ? -1. : 1.;
                const Index node = reverse ? i : j;
                const Real amplitude = coef * (density[node] + low[offset + node]);
                const Real b = bernoulli(orientation * argument);
                const Real excess = orientation * std::expm1(orientation * reducedDrop);
                const Real flux = amplitude * b * excess;
                if (transportJacobian) {
                    const Real dArgument = orientation * amplitude * bernoulliDerivative(orientation * argument) * excess;
                    const Real dDrop = amplitude * b * std::exp(orientation * reducedDrop);
                    const Real dPsi = (dArgument + dDrop) * sign * scaling_.V0 / Vt_;
                    const Real dLeftLog = density[i] / (density[i] + low[offset + i]);
                    const Real dRightLog = density[j] / (density[j] + low[offset + j]);
                    const Real dLeft = statistics[i].relativeEtaSlope;
                    const Real dRight = -statistics[j].relativeEtaSlope;
                    scatter(offset+i, offset+j, i, -dPsi);
                    scatter(offset+i, offset+j, j, dPsi);
                    scatter(offset+i, offset+j, offset+i,
                        dDrop * dLeft + dArgument * (dLeft - dLeftLog) + (reverse ? flux * dLeftLog : 0.));
                    scatter(offset+i, offset+j, offset+j,
                        dDrop * dRight + dArgument * (dRight + dRightLog) + (reverse ? 0. : flux * dRightLog));
                }
                return flux;
            }
            if (transportJacobian) {
                const int offset = electron ? count : 2*count;
                const Real eta = static_cast<Real>(sign*dpsi/Vt_ +
                    edge.populationIntrinsicLogRatio);
                const Real derivative = -sign * coef * scaling_.V0 / Vt_ *
                    (bernoulliDerivative(-eta)*density[i] + bernoulliDerivative(eta)*density[j]);
                scatter(offset+i,offset+j,i,-derivative);
                scatter(offset+i,offset+j,j,derivative);
                scatter(offset+i,offset+j,offset+i,coef*bernoulli(-eta)*density[i]);
                scatter(offset+i,offset+j,offset+j,-coef*bernoulli(eta)*density[j]);
            }
            if constexpr (binary64) {
                auto eta = numerics::SplitCoordinate::sum(sign * psi[j], -sign * psi[i]).divided(Vt_);
                if (bgnEnabled_)
                    eta = eta.added({static_cast<Real>(edge.populationIntrinsicLogRatio),
                                     edge.populationIntrinsicLogRatioTail});
                return sgBoltzmannPopulationContinuityFluxFromDrift(
                    density[i], density[j], eta, Vt_, coef,
                    correction[i], correction[j], static_cast<Real>(sign * lowDrop(i,j)));
            }
            ArithmeticReal eta = sign * highDrop(i,j) / Vt_;
            if (bgnEnabled_)
                eta += edge.populationIntrinsicLogRatio;
            return sgBoltzmannPopulationContinuityFluxFromDrift(
                density[i], density[j], eta, Vt_, coef,
                correction[i], correction[j], sign * lowDrop(i,j));
        };
        out.electron = sg(CarrierType::Electron,n,en,enFields);
        out.hole = sg(CarrierType::Hole,p,hp,hpFields);
        out.transport = true;
    };
    const auto accumulateEdge = [&](Index id, const EdgeTerms& edge) {
        const auto& kernel = edgeAssemblyKernels_[id];
        const Index i = kernel.n0, j = kernel.n1;
        if constexpr (binary64) {
            poissonPair[i].add(-edge.high);
            poissonPair[i].add(-edge.tail);
            poissonPair[j].add(edge.high);
            poissonPair[j].add(edge.tail);
        } else {
            poisson[i] -= edge.dielectric;
            poisson[j] += edge.dielectric;
        }
        for (std::size_t index = 0; index < edge.derivativeCount; ++index) {
            const auto& [first, second, column, value] = edge.derivatives[index];
            scatter(first, second, column, value);
        }
        if (!edge.transport)
            return;
        const auto fe = edge.electron;
        const auto fh = edge.hole;
        electronFlux[i] += fe;
        electronFlux[j] -= fe;
        holeFlux[i] += fh;
        holeFlux[j] -= fh;
        terms[i].electronFluxAbsSum += std::abs(fe);
        terms[j].electronFluxAbsSum += std::abs(fe);
        terms[i].holeFluxAbsSum += std::abs(fh);
        terms[j].holeFluxAbsSum += std::abs(fh);
    };
    phase.emplace("compensated_population.edge");
    if (workers > 1) {
        std::vector<EdgeTerms> buffered(mesh_.numEdges());
        runJacobianRanges(buffered.size(), workers, [&](Index, Index begin, Index end) {
            for (Index id = begin; id < end; ++id)
                evaluateEdge(id, buffered[id]);
        }, EdgeDispatcher::JThread, activePerformanceProfiler() != nullptr);
        for (Index id = 0; id < buffered.size(); ++id)
            accumulateEdge(id, buffered[id]);
        incrementPerformanceCounter("compensated_population.parallel_edge_calls");
    } else {
        for (Index id = 0; id < mesh_.numEdges(); ++id) {
            EdgeTerms result;
            evaluateEdge(id, result);
            accumulateEdge(id, result);
        }
    }

    phase.emplace("compensated_population.avalanche");
    if (evaluateAvalanche) {
        const Real scale = sourceFactor / continuityScale;
        const auto evaluateCell = [&](Index id) {
            const Cell& cell = mesh_.getCell(id);
            const Index anchor = cell.node_ids.front();
            std::array<Real,3> localPsi{}, localPhin{}, localPhip{}, localN{}, localP{}, localNi{};
            std::array<Real,3> localEn{}, localHp{};
            std::array<vela::ArithmeticReal,3> drops{}, dropCorrections{};
            if (vectorQfMobilityEnabled_) {
                localPhin = electronCellDrops[id];
                localPhip = holeCellDrops[id];
            }
            for (std::size_t k = 0; k < 3; ++k) {
                const Index i = cell.node_ids[k], j = cell.node_ids[(k+1)%3];
                localPsi[k] = static_cast<Real>(drop(anchor,i));
                if (!vectorQfMobilityEnabled_) {
                    localPhin[k] = static_cast<Real>(qfDrop(true,anchor,i));
                    localPhip[k] = static_cast<Real>(qfDrop(false,anchor,i));
                }
                localN[k] = n[i];
                localP[k] = p[i];
                localNi[k] = ni_[i];
                localEn[k] = en[i];
                localHp[k] = hp[i];
                drops[k] = highDrop(i,j);
                dropCorrections[k] = lowDrop(i,j);
                if constexpr (binary64)
                    dropCorrections[k] += numerics::SplitCoordinate::sum(psi[j], -psi[i]).lo;
            }
            return detail::elementEdgeGssLauxAvalancheSourceIntegralsLocal<Real>(
                impactIonizationConfig_,mobilityConfig_,*mobility_,cellEdges_[id],mesh_,
                doping_,cellMaterials_,id,localPsi,localPhin,localPhip,localN,localP,localNi,
                Vt_,fieldFactor,true,&drops,&localEn,&localHp,&dropCorrections);
        };
        const auto accumulateCell = [&](Index id, const auto& source) {
            const auto& cell = mesh_.getCell(id);
            for (std::size_t k = 0; k < 3; ++k) {
                auto& term = terms[cell.node_ids[k]];
                term.impactElectronSource += source.electron[k] * scale;
                term.impactHoleSource += source.hole[k] * scale;
                term.impactCombinedSource += source.combined[k] * scale;
            }
        };
        if (workers > 1) {
            std::vector<decltype(evaluateCell(Index{}))> buffered(mesh_.numCells());
            runJacobianRanges(buffered.size(), workers, [&](Index, Index begin, Index end) {
                for (Index id = begin; id < end; ++id)
                    buffered[id] = evaluateCell(id);
            }, EdgeDispatcher::JThread, activePerformanceProfiler() != nullptr);
            for (Index id = 0; id < buffered.size(); ++id)
                accumulateCell(id, buffered[id]);
            incrementPerformanceCounter("compensated_population.parallel_avalanche_calls");
        } else {
            for (Index id = 0; id < mesh_.numCells(); ++id)
                accumulateCell(id, evaluateCell(id));
        }
    }

    phase.emplace("compensated_population.node_and_boundary");
    result.residual.resize(3*count);
    for (int i = 0; i < count; ++i) {
        auto& term = terms[i];
        term.nodeId = i;
        term.electronDensity_m3 = scaling_.unitSystem.internalConcentrationToM3(electrons[i]);
        term.holeDensity_m3 = scaling_.unitSystem.internalConcentrationToM3(holes[i]);
        term.electronFlux = static_cast<Real>(electronFlux[i]);
        term.holeFlux = static_cast<Real>(holeFlux[i]);
        term.electronImpact = term.holeImpact = -term.impactCombinedSource;
        if (integralFermi && ni_[i] > 0. && recombination_.srhEnabled()) {
            const Real splitting = holeFermi[i].statisticalPotential
                .added(electronFermi[i].statisticalPotential).hi;
            const auto srh = generalizedSrhCarrierState(electrons[i], holes[i], ni_[i], Nc_[i], Nv_[i],
                splitting, Vt_, carrierStatisticsModel_);
            const Real doping = recombination_.srhDopingConcentration(doping_.donors(i), doping_.acceptors(i));
            const Real scale = srhVol_[i] * sourceFactor / continuityScale;
            term.electronRecombination = term.holeRecombination = scale *
                recombination_.srhRateGeneralizedFromExcessProduct(srh.excessProduct,
                    electrons[i], holes[i], ni_[i], ni_[i], srh.electronDegeneracy,
                    srh.holeDegeneracy, doping);
            if (transportJacobian) {
                const auto partial = recombination_.srhRateGeneralizedDerivativesFromExcessProduct(
                    srh.excessProduct, electrons[i], holes[i], ni_[i], ni_[i],
                    srh.electronDegeneracy, srh.holeDegeneracy, doping);
                const Real dnEta = electronFermi[i].relativeEtaSlope;
                const Real dpEta = holeFermi[i].relativeEtaSlope;
                const Real dLogGammaN = n[i] / electrons[i] - dnEta;
                const Real dLogGammaP = p[i] / holes[i] - dpEta;
                const Real dn = scale * (partial.dRateDn * n[i] +
                    partial.dRateDElectronDegeneracy * srh.electronDegeneracy * dLogGammaN +
                    partial.dRateDExcess * generalizedSrhExcessDirectionalDerivative(
                        srh, dLogGammaN, 0., dnEta));
                const Real dp = scale * (partial.dRateDp * p[i] +
                    partial.dRateDHoleDegeneracy * srh.holeDegeneracy * dLogGammaP +
                    partial.dRateDExcess * generalizedSrhExcessDirectionalDerivative(
                        srh, 0., dLogGammaP, dpEta));
                add(count+i, count+i, dn);
                add(count+i, 2*count+i, dp);
                add(2*count+i, count+i, dn);
                add(2*count+i, 2*count+i, dp);
            }
        } else if (!integralFermi && recombination_.srhEnabled()) {
            Real excess;
            if constexpr (binary64) {
                experimental::ExpansionProductSum product;
                product.addProduct({n[i], low[count+i]}, {p[i], low[2*count+i]});
                product.addProduct(-ni_[i], ni_[i]);
                excess = product.value();
            } else {
                const ArithmeticReal logExcess = sgPopulationLogRatio(n[i],ni_[i]) +
                    sgPopulationLogRatio(p[i],ni_[i]) +
                    (std::log1p(static_cast<ArithmeticReal>(en[i])) +
                     std::log1p(static_cast<ArithmeticReal>(hp[i])));
                excess = static_cast<Real>(static_cast<ArithmeticReal>(ni_[i])*ni_[i] * std::expm1(logExcess));
            }
            term.electronRecombination = term.holeRecombination =
                recombination_.srhRateFromExcessProduct(excess,electrons[i],holes[i],ni_[i],
                    recombination_.srhDopingConcentration(doping_.donors(i),doping_.acceptors(i))) *
                srhVol_[i]*sourceFactor/continuityScale;
        }
        const auto thermionic = bcs.thermionic.find(i);
        if (thermionic != bcs.thermionic.end()) {
            const auto& boundary = thermionic->second;
            const Real measure = boundary.boundaryMeasure / continuityScale *
                scaling_.unitSystem.velocityMPerSPerInternal() *
                scaling_.unitSystem.concentrationM3PerInternal() /
                scaling_.unitSystem.currentDensityAM2PerInternal();
            const Real electronScale = boundary.electronVelocity * measure;
            const Real holeScale = boundary.holeVelocity * measure;
            const auto excess = [](Real high, Real target, Real tail) {
                return numerics::SplitCoordinate::sum(high, -target).shifted(tail);
            };
            const auto electronExcess = excess(n[i], boundary.electronEquilibriumDensity, low[count+i]);
            const auto holeExcess = excess(p[i], boundary.holeEquilibriumDensity, low[2*count+i]);
            const auto electronBoundary = electronExcess.scaled(electronScale);
            const auto holeBoundary = holeExcess.scaled(holeScale);
            term.electronBoundary = electronBoundary.hi + electronBoundary.lo;
            term.holeBoundary = holeBoundary.hi + holeBoundary.lo;
            term.electronFluxAbsSum += std::abs(term.electronBoundary);
            term.holeFluxAbsSum += std::abs(term.holeBoundary);
            if (transportJacobian) {
                add(count+i, count+i, electronScale * n[i]);
                add(2*count+i, 2*count+i, holeScale * p[i]);
            }
        }
        term.electronResidual = static_cast<Real>(electronFlux[i] +
            term.electronRecombination + term.electronImpact + term.electronBoundary);
        term.holeResidual = static_cast<Real>(holeFlux[i] +
            term.holeRecombination + term.holeImpact + term.holeBoundary);
        if constexpr (binary64) {
            experimental::ExpansionProductSum charge;
            charge.addProduct(poissonElectronVol_[i], n[i]);
            charge.addProduct(-poissonHoleVol_[i], p[i]);
            charge.addProduct(-poissonDopantVol_[i], doping_.netDoping(i));
            charge.addProduct(poissonElectronVol_[i], low[count+i]);
            charge.addProduct(-poissonHoleVol_[i], low[2*count+i]);
            poissonPair[i].addProduct(charge.parts(), constants::q * scaling_.chargeAreaFactor);
            poissonPair[i].add(-fixedInterfaceChargeRhs_[i]);
            result.residual[i] = poissonPair[i].value() / poissonScale;
        } else {
            const ArithmeticReal netDoping = doping_.netDopingForAssembly(i);
            const ArithmeticReal charge =
                (netDoping >= 0.
                    ? (static_cast<ArithmeticReal>(n[i])-netDoping)-p[i]
                    : n[i]-(static_cast<ArithmeticReal>(p[i])+netDoping)) * poissonDopantVol_[i] +
                static_cast<ArithmeticReal>(n[i]) * (poissonElectronVol_[i]-poissonDopantVol_[i]) -
                static_cast<ArithmeticReal>(p[i]) * (poissonHoleVol_[i]-poissonDopantVol_[i]) +
                static_cast<ArithmeticReal>(low[count+i])*poissonElectronVol_[i] -
                static_cast<ArithmeticReal>(low[2*count+i])*poissonHoleVol_[i];
            result.residual[i] = static_cast<Real>((poisson[i] +
                constants::q*scaling_.chargeAreaFactor*charge-fixedInterfaceChargeRhs_[i])/poissonScale);
        }
        if (transportJacobian) {
            const Real scale = constants::q * scaling_.chargeAreaFactor / poissonScale;
            add(i,count+i,scale*poissonElectronVol_[i]*n[i]);
            add(i,2*count+i,-scale*poissonHoleVol_[i]*p[i]);
        }
        if (ni_[i] <= 0.) {
            term.electronContinuityActive = term.holeContinuityActive = false;
            if (transportJacobian) {
                add(count+i, count+i, 1.);
                add(2*count+i, 2*count+i, 1.);
            }
        }
        result.residual[count+i] = term.electronResidual;
        result.residual[2*count+i] = term.holeResidual;
    }
    result.constrainedTerms = terms;
    const Real vtScaled = Vt_/scaling_.V0;
    for (const auto& [i, target] : bcs.psi) {
        if (bcs.ohmicPopulation.contains(i))
            continue;
        result.residual[i] = ((psi[i] - target * scaling_.V0) + low[i]) / scaling_.V0;
        if (transportJacobian)
            jacobian.emplace_back(i, i, 1.);
    }
    for (const auto& [i,target] : bcs.ohmicPopulation) {
        const Real bias = bcs.ohmicBias.at(i);
        const Real high = bias + target[0];
        const Real back = high - bias;
        const Real tail = (bias - (high - back)) + (target[0] - back);
        result.residual[i] = ((psi[i]-high) + (low[i]-tail))/scaling_.V0;
        auto& term = result.constrainedTerms[i];
        term = {};
        term.nodeId = i;
        term.electronContinuityActive = term.holeContinuityActive = false;
        term.electronBoundary = term.electronResidual =
            -vtScaled*((n[i]-target[1])+low[count+i])/target[1];
        term.holeBoundary = term.holeResidual =
            vtScaled*((p[i]-target[2])+low[2*count+i])/target[2];
        result.residual[count+i] = term.electronResidual;
        result.residual[2*count+i] = term.holeResidual;
    }
    phase.emplace("compensated_population.finalize");
    if (transportJacobian) {
        for (const auto& [i,target] : bcs.ohmicPopulation)
            for (int block = 0; block < 3; ++block)
                jacobian.emplace_back(block*count+i,block*count+i,1.);
        transportJacobian->resize(3*count,3*count);
        transportJacobian->setFromTriplets(jacobian.begin(),jacobian.end());
    }
    return result;
}

VectorXd CoupledDDAssembler::residual(const VectorXd& x,
                                      const CoupledDDBoundaryConditions& bcs) const
{
    return residualImpl(x, bcs, nullptr);
}

VectorXd CoupledDDAssembler::auditAssemblyResidual(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDAssemblyAuditOptions& options) const
{
    validateAssemblyAudit(options, mesh_.numEdges());
    return residualImpl(x, bcs, nullptr, &options);
}

std::vector<CoupledDDCarrierTermDiagnostic> CoupledDDAssembler::auditAssemblyCarrierTerms(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDAssemblyAuditOptions& options) const
{
    validateAssemblyAudit(options, mesh_.numEdges());
    return carrierContinuityTermDiagnosticsImpl(x, bcs, nullptr, impactIonizationCoupled_, &options);
}

VectorXd CoupledDDAssembler::poissonDirichletReactionChargePerMeter(
    const VectorXd& x) const
{
    // An empty BC map leaves the assembled Poisson rows untouched.  Carrier
    // boundary terms are irrelevant to the first N entries, so this calls the
    // exact production Poisson assembly rather than reconstructing gradients.
    const VectorXd unconstrained = residualImpl(
        x, CoupledDDBoundaryConditions{}, nullptr);
    const int N = static_cast<int>(mesh_.numNodes());
    VectorXd reaction = unconstrained.head(N);
    if (scaling_.enabled) {
        reaction *= scaling_.permittivityReference_F_per_m * scaling_.V0;
    }
    return reaction;
}

VectorXd CoupledDDAssembler::feedbackSubstitutionResidual(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    return residualImpl(x, bcs, &substitution);
}

void CoupledDDAssembler::validateExperimentalNonlocalState(const VectorXd& x,
    const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state,
    const CoupledDDFeedbackStateSubstitution* frozen) const
{
    assembly.requireResolved(state);
    if (state.nodes.size()!=mesh_.numNodes() || x.size()!=3*static_cast<int>(mesh_.numNodes()) ||
        recombination_.bandToBandEnabled() || splitRuntime())
        throw std::invalid_argument("N4 diagnostic size, double-counted E2 or unsupported split residual");
    if(frozen && (!frozen->replaceElectronDensity || !frozen->replaceHoleDensity ||
        frozen->replaceElectronQuasiFermi || frozen->replaceHoleQuasiFermi || frozen->replaceTransportMobility ||
        frozen->electronDensity.size()!=static_cast<int>(mesh_.numNodes()) || frozen->holeDensity.size()!=static_cast<int>(mesh_.numNodes())))
        throw std::invalid_argument("N4 frozen audit requires both populations and unchanged QF/mobility");
    const VectorXd n=frozen?frozen->electronDensity:electronDensity(x),p=frozen?frozen->holeDensity:holeDensity(x);
    const Real q=experimental::tunnelingElementaryCharge(assembly.constants);
    const Real scale=scaling_.enabled ? scaling_.V0 : 1;
    const Real densityScale=scaling_.enabled ? scaling_.unitSystem.concentrationM3PerInternal() : 1;
    auto same=[](Real a,Real b) {
        return std::isfinite(a) && std::isfinite(b) &&
            std::abs(a-b)<=128*std::numeric_limits<Real>::epsilon()*(std::abs(a)+std::abs(b));
    };
    const auto& sourceMesh=assembly.sourceMesh;
    const Real lengthScale=scaling_.enabled ? scaling_.unitSystem.lengthMPerInternal() : 1;
    if (sourceMesh.cells.size()!=mesh_.numCells())
        throw std::invalid_argument("N4 source/actual residual mesh cell count differs");
    for (Index i=0;i<sourceMesh.positions_m.size();++i) {
        const auto& node=mesh_.getNode(i);
        if (!same(sourceMesh.positions_m[i].x(),node.x*lengthScale) ||
            !same(sourceMesh.positions_m[i].y(),node.y*lengthScale))
            throw std::invalid_argument("N4 source/actual residual mesh coordinates differ");
    }
    for (Index i=0;i<sourceMesh.cells.size();++i) {
        const auto& source=sourceMesh.cells[i];const auto& cell=mesh_.getCell(i);
        if (cell.node_ids.size()!=3 || source.region!=cell.region_id ||
            !std::equal(source.nodes.begin(),source.nodes.end(),cell.node_ids.begin()) ||
            (source.semiconductor && (source.material!=sourceMesh.siliconMaterial ||
                (cellMaterials_[i].name!="Si" && cellMaterials_[i].name!="Silicon"))))
            throw std::invalid_argument("N4 source/actual residual mesh topology or material differs");
    }
    for (Index i=0;i<state.nodes.size();++i) {
        const auto& node=state.nodes[i];if (!node.semiconductor) continue;
        const Real temperature=Vt_*constants::q/constants::kb;
        const Real temperatureAllowance=4*(std::nextafter(temperature,std::numeric_limits<Real>::infinity())-temperature);
        if (!std::isfinite(node.temperature_K) || std::abs(node.temperature_K-temperature)>temperatureAllowance)
            throw std::invalid_argument("N4 source temperature differs from actual residual state");
        if (!same(node.electrons_per_m3,n(i)*densityScale) || !same(node.holes_per_m3,p(i)*densityScale) ||
            !same(node.electronFermi_J,-q*(electronQuasiFermiReferenceAt(i)+scale*x(phinOffset()+i))) ||
            !same(node.holeFermi_J,-q*(holeQuasiFermiReferenceAt(i)+scale*x(phipOffset()+i))))
            throw std::invalid_argument("N4 source population/QF differs from actual residual state");
    }
}

VectorXd CoupledDDAssembler::experimentalNonlocalResidual(const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state) const {
    validateExperimentalNonlocalState(x,assembly,state,nullptr);
    return residualImpl(x,bcs,nullptr,nullptr,&assembly.sources);
}

VectorXd CoupledDDAssembler::experimentalNonlocalFrozenResidual(const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,const experimental::TunnelingSourceAssembly& assembly,
    const experimental::TunnelingBandState& state,const CoupledDDFeedbackStateSubstitution& frozen) const {
    validateExperimentalNonlocalState(x,assembly,state,&frozen);
    return residualImpl(x,bcs,&frozen,nullptr,&assembly.sources);
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    return poissonTermDiagnostics(x, bcs, VectorXd{}, VectorXd{});
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const VectorXd& suppliedElectronDensity,
    const VectorXd& suppliedHoleDensity) const
{
    return poissonTermDiagnosticsImpl(x, bcs, suppliedElectronDensity,
                                      suppliedHoleDensity, nullptr);
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::feedbackSubstitutionPoissonTermDiagnostics(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    if (!substitution.replaceElectronDensity || !substitution.replaceHoleDensity ||
        substitution.replaceElectronQuasiFermi || substitution.replaceHoleQuasiFermi ||
        substitution.replaceTransportMobility)
        throw std::invalid_argument("Frozen Poisson ledger requires both densities only.");
    return poissonTermDiagnosticsImpl(x, bcs, substitution.electronDensity,
                                      substitution.holeDensity, &substitution);
}

std::vector<CoupledDDPoissonTermDiagnostic>
CoupledDDAssembler::poissonTermDiagnosticsImpl(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs,
    const VectorXd& suppliedElectronDensity, const VectorXd& suppliedHoleDensity,
    const CoupledDDFeedbackStateSubstitution* substitution) const
{
    if (auto runtime = coupledStateRuntime(); usesPopulationState() && runtime) {
        if(substitution)throw std::invalid_argument("population Poisson diagnostic substitution is unsupported");
        return runtime->populationPoissonTerms(x,bcs);
    }
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::poissonTermDiagnostics: vector size mismatch.");
    }
    const bool hasSuppliedCarrierState =
        suppliedElectronDensity.size() != 0 || suppliedHoleDensity.size() != 0;
    if (hasSuppliedCarrierState &&
        (suppliedElectronDensity.size() != N ||
         suppliedHoleDensity.size() != N)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::poissonTermDiagnostics: supplied density size mismatch.");
    }

    // Validate substitutions through the actual entry before evaluating the
    // observer. The ordinary four-argument observer still only diagnoses the
    // supplied map and retains its original reconstructed-charge semantics.
    const VectorXd production = substitution
        ? feedbackSubstitutionResidual(x, bcs, *substitution) : residual(x, bcs);

    std::vector<CoupledDDPoissonTermDiagnostic> terms(Nidx);
    for (Index node = 0; node < Nidx; ++node)
        terms[node].nodeId = node;

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        const Edge& edge = mesh_.getEdge(edgeId);
        if (edge.length < 1.0e-30)
            continue;
        // Match the actual edge loop's coefficient and operation order. In a
        // biased, nearly flat region, scaling a previously subtracted packed
        // difference gives a different rounded flux than scaling endpoints.
        const Real conductance = edge.length > 1.0e-30
            ? edgeAssemblyKernels_[edgeId].poissonCoupling
            : detail::edgeEpsilon(edgeCells_, mesh_, matdb_, edgeId) *
                poissonCouple_[edgeId] / edge.length;
        const Real psi0 = x(psiOffset() + static_cast<int>(edge.n0)) * potentialScale;
        const Real psi1 = x(psiOffset() + static_cast<int>(edge.n1)) * potentialScale;
        const Real flux = conductance * (psi0 - psi1);
        terms[edge.n0].dielectricFlux += flux;
        terms[edge.n1].dielectricFlux -= flux;
        terms[edge.n0].dielectricFluxAbsSum += std::abs(flux);
        terms[edge.n1].dielectricFluxAbsSum += std::abs(flux);
        const Real operand=std::abs(conductance*potentialScale)*(std::abs(x(psiOffset()+edge.n0))+std::abs(x(psiOffset()+edge.n1)));
        terms[edge.n0].dielectricOperandSum+=operand;
        terms[edge.n1].dielectricOperandSum+=operand;
    }

    const VectorXd n = electronDensity(x);
    const VectorXd p = holeDensity(x);
    refreshIalMobility(x);
    const Real chargeAreaFactor =
        scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    for (Index node = 0; node < Nidx; ++node) {
        const int i = static_cast<int>(node);
        const Real chargeMeasure =
            constants::q * poissonChargeVol_[node] * chargeAreaFactor;
        terms[node].intrinsicDensity = ni_[node];
        terms[node].electronDensityOfStates = Nc_[node];
        terms[node].holeDensityOfStates = Nv_[node];
        terms[node].reconstructedElectronDensity = n(i);
        terms[node].reconstructedHoleDensity = p(i);
        if (hasSuppliedCarrierState &&
            suppliedElectronDensity(i) > 0.0 &&
            suppliedHoleDensity(i) > 0.0 && ni_[node] > 0.0) {
            const Real psiPhysical =
                x(psiOffset() + i) * potentialScale;
            const Real electronReference =
                electronQuasiFermiReferenceAt(node);
            const Real holeReference = holeQuasiFermiReferenceAt(node);
            const Real electronCurrentQf = electronReference +
                x(phinOffset() + i) * potentialScale;
            const Real holeCurrentQf = holeReference +
                x(phipOffset() + i) * potentialScale;
            const Real electronRequiredIncrement = electronQuasiFermiPotential(
                niElectron_[node], Nc_[node], psiPhysical - electronReference,
                suppliedElectronDensity(i), Vt_, carrierStatistics_);
            const Real holeRequiredIncrement = holeQuasiFermiPotential(
                niHole_[node], Nv_[node], psiPhysical - holeReference,
                suppliedHoleDensity(i), Vt_, carrierStatistics_);
            terms[node].suppliedElectronDensity = suppliedElectronDensity(i);
            terms[node].suppliedHoleDensity = suppliedHoleDensity(i);
            terms[node].electronRequiredQuasiFermiPotential =
                electronReference + electronRequiredIncrement;
            terms[node].holeRequiredQuasiFermiPotential =
                holeReference + holeRequiredIncrement;
            terms[node].electronQuasiFermiMappingError = electronCurrentQf -
                terms[node].electronRequiredQuasiFermiPotential;
            terms[node].holeQuasiFermiMappingError = holeCurrentQf -
                terms[node].holeRequiredQuasiFermiPotential;
            terms[node].hasSuppliedCarrierState = true;
        }
        terms[node].electronCharge = constants::q * poissonElectronVol_[node] * chargeAreaFactor *
            (substitution ? suppliedElectronDensity(i) : n(i));
        terms[node].holeCharge = -constants::q * poissonHoleVol_[node] * chargeAreaFactor *
            (substitution ? suppliedHoleDensity(i) : p(i));
        terms[node].dopingCharge =
            -constants::q * poissonDopantVol_[node] * chargeAreaFactor * doping_.netDoping(node);
        terms[node].fixedInterfaceCharge = -fixedInterfaceChargeRhs_(i);
    }

    if (scaling_.enabled) {
        const Real poissonScale =
            scaling_.permittivityReference_F_per_m * scaling_.V0;
        for (auto& term : terms) {
            term.dielectricFlux /= poissonScale;
            term.dielectricOperandSum /= poissonScale;
            term.dielectricFluxAbsSum /= std::abs(poissonScale);
            term.electronCharge /= poissonScale;
            term.holeCharge /= poissonScale;
            term.dopingCharge /= poissonScale;
            term.fixedInterfaceCharge /= poissonScale;
        }
    }

    for (Index node = 0; node < Nidx; ++node) {
        auto& term = terms[node];
        term.unconstrainedResidual =
            term.dielectricFlux + term.electronCharge + term.holeCharge +
            term.dopingCharge + term.fixedInterfaceCharge;
        term.productionResidual =
            production(psiOffset() + static_cast<int>(node));
        term.constrained = bcs.psi.find(node) != bcs.psi.end();
        term.boundaryReplacement = term.constrained
            ? term.productionResidual - term.unconstrainedResidual
            : 0.0;
        term.closureError = term.productionResidual -
            (term.unconstrainedResidual + term.boundaryReplacement);
    }
    return terms;
}

std::array<Real, 3> CoupledDDAssembler::dopingWellContinuity(
    const VectorXd& x, const std::vector<bool>& well) const
{
    if (well.size() != mesh_.numNodes() ||
        usesBvMethodsOperator() || splitRuntime() ||
        mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient")
        throw std::invalid_argument("Doping-well current requires the legacy edge SG operator");
    if (const auto population = std::dynamic_pointer_cast<LegacyPopulationRuntime>(coupledStateRuntime()))
        return population->dopingWellContinuity(x, well);
    std::array<Real, 3> continuity{};
    residualImpl(x, {}, nullptr, nullptr, nullptr, &well, &continuity);
    return continuity;
}

VectorXd CoupledDDAssembler::residualImpl(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution* substitution,
    const CoupledDDAssemblyAuditOptions* audit,
    const experimental::NonlocalPairSources* nonlocal,
    const std::vector<bool>* terminalWell,
    std::array<Real, 3>* wellContinuity) const
{
    if (mobilityConfig_.model == "ialmob" && substitution != nullptr)
        throw std::invalid_argument("IALMob feedback-substitution diagnostics are not qualified");

    if(auto runtime=coupledStateRuntime()) {
        if(substitution || nonlocal)throw std::invalid_argument("BVMethods feedback/nonlocal substitution unqualified");
        return runtime->residual(state,bcs);
    }
    if(auto split=splitRuntime()) {
        if(substitution || nonlocal)throw std::invalid_argument("Split DD feedback/nonlocal substitution is unqualified");
        return split->residual(state,bcs);
    }
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    ScopedPerformanceTimer timer("dd.residual");
    incrementPerformanceCounter("dd.residual_calls");
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    experimental::ResidualAuditScope::begin(3*N);
    if (x.size() != 3 * N)
        throw std::invalid_argument("CoupledDDAssembler::residualImpl: vector size mismatch.");

    const bool frozenTransportMobility =
        substitution != nullptr && substitution->replaceTransportMobility;
    if (frozenTransportMobility) {
        if (mobilityConfig_.carrierCurrentDiscretization == "element_qf_gradient" ||
            impactIonizationCoupled_) {
            throw std::invalid_argument(
                "Frozen transport mobility diagnostic requires edge SG and uncoupled avalanche.");
        }
        const auto validMobility = [&](const VectorXd& values) {
            return values.size() == static_cast<int>(mesh_.numEdges()) &&
                values.allFinite() && (values.array() >= 0.0).all();
        };
        if (!validMobility(substitution->electronEdgeMobility) ||
            !validMobility(substitution->holeEdgeMobility)) {
            throw std::invalid_argument(
                "Frozen transport mobility diagnostic requires finite nonnegative edge mobilities.");
        }
    }

    // n and p are needed for Poisson source and configured recombination.
    VectorXd n = electronDensity(state);
    VectorXd p = holeDensity(state);
    refreshIalMobility(x);
    const auto validateSubstitutionVector = [N](
        const VectorXd& values,
        const char* name,
        bool requirePositive) {
        if (values.size() != N) {
            throw std::invalid_argument(
                std::string("CoupledDDAssembler feedback substitution ") + name +
                " size mismatch.");
        }
        for (int i = 0; i < N; ++i) {
            if (!std::isfinite(values(i)) ||
                (requirePositive && values(i) <= 0.0)) {
                throw std::invalid_argument(
                    std::string("CoupledDDAssembler feedback substitution ") + name +
                    " must be finite" + (requirePositive ? " and positive." : "."));
            }
        }
    };
    if (substitution != nullptr && substitution->replaceElectronDensity) {
        validateSubstitutionVector(
            substitution->electronDensity, "electron density", true);
        n = substitution->electronDensity;
    }
    if (substitution != nullptr && substitution->replaceHoleDensity) {
        validateSubstitutionVector(
            substitution->holeDensity, "hole density", true);
        p = substitution->holeDensity;
    }
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, psi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }

    const std::vector<Real> nodeElectricFields =
        impactIonizationCoupled_
        ? detail::computeNodeElectricFields(psi, mesh_, fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real> bandToBandSourceIntegrals =
        recombination_.bandToBandEnabled()
        ? detail::bandToBandGenerationNodeSourceIntegrals(
              recombination_.bandToBand(), scaling_.unitSystem, mesh_,
              cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const bool qfImpact =
        detail::usesQuasiFermiAvalancheDrivingForce(impactIonizationConfig_);
    VectorXd phinIncrement = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phipIncrement = x.segment(phipOffset(), N) * potentialScale;
    VectorXd phinPhysical(N);
    VectorXd phipPhysical(N);
    for (int i = 0; i < N; ++i) {
        const Index node = static_cast<Index>(i);
        phinPhysical(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(node), phinIncrement(i), 0.0);
        phipPhysical(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(node), phipIncrement(i), 0.0);
    }
    if (substitution != nullptr && substitution->replaceElectronQuasiFermi) {
        validateSubstitutionVector(
            substitution->electronQuasiFermi_V,
            "electron quasi-Fermi potential",
            false);
        phinPhysical = substitution->electronQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phinIncrement(i) = phinPhysical(i)
                - electronQuasiFermiReferenceAt(static_cast<Index>(i));
    }
    if (substitution != nullptr && substitution->replaceHoleQuasiFermi) {
        validateSubstitutionVector(
            substitution->holeQuasiFermi_V,
            "hole quasi-Fermi potential",
            false);
        phipPhysical = substitution->holeQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phipIncrement(i) = phipPhysical(i)
                - holeQuasiFermiReferenceAt(static_cast<Index>(i));
    }
    const std::vector<Real> nodeElectronDrivingFields = (impactIonizationCoupled_ && qfImpact)
        ? detail::computeElectronAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phinPhysical, n, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const std::vector<Real> nodeHoleDrivingFields = (impactIonizationCoupled_ && qfImpact)
        ? detail::computeHoleAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phipPhysical, p, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const bool qfMobility = qfMobilityEnabled_;
    const bool vectorQfMobility = vectorQfMobilityEnabled_;
    const bool elementQfCurrent =
        mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient";
    const std::vector<Real> electronVectorMobilityFields = vectorQfMobility
        ? (substitution != nullptr && substitution->replaceElectronQuasiFermi
           ? detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
                 mesh_, [&](Index node) { return phinPhysical(node); }), fieldFactor)
           : detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return electronQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phinOffset() + node)) * potentialScale; },
              fieldFactor))
        : std::vector<Real>{};
    const std::vector<Real> holeVectorMobilityFields = vectorQfMobility
        ? (substitution != nullptr && substitution->replaceHoleQuasiFermi
           ? detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
                 mesh_, [&](Index node) { return phipPhysical(node); }), fieldFactor)
           : detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return holeQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phipOffset() + node)) * potentialScale; },
              fieldFactor))
        : std::vector<Real>{};
    const std::function<Real(Index)> electronCellDrive =
        [&](Index cell) { return electronVectorMobilityFields[cell]; };
    const std::function<Real(Index)> holeCellDrive =
        [&](Index cell) { return holeVectorMobilityFields[cell]; };
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig_.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig_, mesh_, edgeCells_, cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const Real chargeAreaFactor = scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor()
        : 1.0;
    const bool sgCurrentAvalanche = impactIonizationCoupled_ &&
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig_);
    std::vector<Real> sgAvalancheSourceIntegrals;
    if (sgCurrentAvalanche) {
        const bool directSgSource =
            !detail::usesElementLocalAvalancheSource(
                impactIonizationConfig_) &&
            !detail::usesTriangleGssAvalancheSource(
                impactIonizationConfig_);
        if (directSgSource) {
            const auto records = detail::sgEdgeCurrentAvalancheSourceRecords(
                impactIonizationConfig_,
                *impactIonization_,
                mobilityConfig_,
                *mobility_,
                edgeCells_,
                mesh_,
                doping_,
                cellMaterials_,
                psi,
                phinPhysical,
                phipPhysical,
                n,
                p,
                ni_,
                Vt_,
                fieldFactor,
                true,
                carrierStatistics_,
                Nc_,
                Nv_,
                usesLegacyPopulationState());
            sgAvalancheSourceIntegrals.assign(
                static_cast<std::size_t>(mesh_.numNodes()), 0.0);
            for (const auto& record : records) {
                detail::addMappedEdgeSourceToNodes(
                    impactIonizationConfig_,
                    sgAvalancheSourceIntegrals,
                    edgeCells_,
                    mesh_,
                    record,
                    record.node0SourceIntegral,
                    record.node1SourceIntegral,
                    record.edgeSourceIntegral);
            }
            if (substitution == nullptr) {
                cachedActiveBranchFingerprintState_ = x;
                cachedActiveBranchFingerprint_ =
                    directSgActiveBranchFingerprint(
                        impactIonizationConfigurationFingerprint(),
                        impactIonizationConfig_,
                        contactNodes_,
                        records);
                hasCachedActiveBranchFingerprint_ = true;
            }
        } else {
            sgAvalancheSourceIntegrals =
                detail::currentDensityAvalancheSourceIntegrals(
                    impactIonizationConfig_,
                    *impactIonization_,
                    mobilityConfig_,
                    *mobility_,
                    edgeCells_,
                    mesh_,
                    doping_,
                    cellMaterials_,
                    psi,
                    phinPhysical,
                    phipPhysical,
                    n,
                    p,
                    ni_,
                    Vt_,
                    fieldFactor,
                    carrierStatistics_,
                    Nc_,
                    Nv_,
                    usesLegacyPopulationState());
        }
    }

    VectorXd r = VectorXd::Zero(3 * N);
    const bool compensated = audit && audit->compensated;
    VectorXd compensation = compensated ? VectorXd::Zero(3 * N) : VectorXd{};
    auto add = [&](int row, Real value) {
        if (compensated) addCompensated(r(row), compensation(row), value);
        else r(row) += value;
        experimental::ResidualAuditScope::operation(row, '+', [&]() -> Real { return value; });
    };
    std::vector<bool> hasElectronContribution(static_cast<std::size_t>(N), false);
    std::vector<bool> hasHoleContribution(static_cast<std::size_t>(N), false);
    std::array<Real, 2> wellFlux{}, wellFluxCompensation{};
    Real wellSource = 0.0;
    Real wellSourceCompensation = 0.0;
    const auto addWellSource = [&](Index node, Real value) {
        if (terminalWell && (*terminalWell)[node])
            addCompensated(wellSource, wellSourceCompensation, value);
    };

    const auto& edgeCells = edgeCells_;
    const auto& poissonChargeVol = poissonChargeVol_;
    const auto& couple = couple_;
    const auto& poissonCouple = poissonCouple_;

    const auto evaluateResidualEdge = [&](Index ordinal, const auto& addEdge,
                                          const auto& markElectron, const auto& markHole) {
        const Index e = audit && !audit->edgeOrder.empty() ? audit->edgeOrder[ordinal] : ordinal;
        const Edge& edge = mesh_.getEdge(e);
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real h = edge.length;
        if (h < 1.0e-30) return;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const int wellOrientation = terminalWell
            ? int((*terminalWell)[i]) - int((*terminalWell)[j]) : 0;
        const Real psi_i = x(psiOffset() + i) * potentialScale;
        const Real psi_j = x(psiOffset() + j) * potentialScale;
        const Real electronPsi_i = electronTransportPotential(edge.n0, psi_i);
        const Real electronPsi_j = electronTransportPotential(edge.n1, psi_j);
        const Real phin_i = phinIncrement(i);
        const Real electronReference_i =
            electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference_j =
            electronQuasiFermiReferenceAt(edge.n1);
        const Real phin_j = referencedValueRelativeTo(
            electronReference_j, phinIncrement(j), electronReference_i);
        const Real phip_i = phipIncrement(i);
        const Real holeReference_i = holeQuasiFermiReferenceAt(edge.n0);
        const Real holeReference_j = holeQuasiFermiReferenceAt(edge.n1);
        const Real phip_j = referencedValueRelativeTo(
            holeReference_j, phipIncrement(j), holeReference_i);
        const Real electronPsiRelative_i =
            electronPsi_i - electronReference_i;
        const Real electronPsiRelative_j =
            electronPsi_j - electronReference_i;
        const Real holePsiRelative_i = psi_i - holeReference_i;
        const Real holePsiRelative_j = psi_j - holeReference_i;
        const Real dpsi = psi_j - psi_i;
        const Real electronDpsi = electronPsi_j - electronPsi_i;
        const Real electricField = std::abs(dpsi / h) * fieldFactor;
        const Real electronMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phin_j - phin_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);
        const Real holeMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phip_j - phip_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);

        // The existing kernel uses a strict length guard. Preserve the generic
        // residual's inclusive endpoint at exactly 1e-30 coordinate units.
        const Real G = h > 1.0e-30
            ? edgeKernel.poissonCoupling
            : poissonConductance(e);
        const Real psiFlux = G * (psi_i - psi_j);
        addEdge(psiOffset() + i, psiFlux);
        addEdge(psiOffset() + j, -(psiFlux));

        if (elementQfCurrent)
            return;
        const Real mun = frozenTransportMobility
            ? substitution->electronEdgeMobility(static_cast<int>(e))
            : cachedEdgeMobility(e, CarrierType::Electron, electronMobilityField,
                                 &psi, n(i), n(j), p(i), p(j), &n, &p, &phinPhysical, &phipPhysical,
                vectorQfMobility ? &electronCellDrive : nullptr);
        if (mun > 0.0) {
            markElectron(i, j);

            const Real coef = mun * Vt_ * fieldFactor * couple[e] / h;
            const Index idxI = static_cast<Index>(i);
            const Index idxJ = static_cast<Index>(j);
            // With bandgap narrowing the per-node intrinsic density varies, so
            // the ni-gradient drift term must be retained (VariableNi form).
            // Without BGN, reproduce the baseline discretization: the balanced
            // quasi-Fermi form on equal-ni edges (overflow-safe, it never
            // materializes the clamped carrier densities) and the density-based
            // SG flux on material-interface edges where ni differs.
            Real nFlux;
            if (usesFermiDirac_) {
                const Real etaI = (electronPsiRelative_i - phin_i) / Vt_
                    + edgeKernel.electronLogNiNc0;
                const Real etaJ = (electronPsiRelative_j - phin_j) / Vt_
                    + edgeKernel.electronLogNiNc1;
                const Real driftPotential = electronDpsi + edgeKernel.electronDriftOffset;
                nFlux = sgElectronFermiDiracQuantumContinuityFlux(
                    n(i), n(j),
                    scaledFermiDiracHalf(Nc_[idxI], etaI, carrierStatisticsModel_),
                    scaledFermiDiracHalf(Nc_[idxJ], etaJ, carrierStatisticsModel_),
                    etaI, etaJ, driftPotential,
                    phin_i, phin_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                nFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    n(i), n(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        potentialScale, Vt_, niElectron_[idxI], niElectron_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets ||
                       (usesLegacyPopulationState() && !electronQuantumPotentialConfig_.enabled)) {
                nFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    n(i), n(j), coef, true);
            } else {
                nFlux = sgElectronBoltzmannContinuityFlux(
                    niElectron_[idxI], niElectron_[idxJ],
                    electronPsiRelative_i,
                    electronPsiRelative_j,
                    phin_i, phin_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            addEdge(phinOffset() + i, nFlux);
            addEdge(phinOffset() + j, -(nFlux));
            if (wellOrientation)
                addCompensated(wellFlux[0], wellFluxCompensation[0], wellOrientation * nFlux);
        }

        const Real mup = frozenTransportMobility
            ? substitution->holeEdgeMobility(static_cast<int>(e))
            : cachedEdgeMobility(e, CarrierType::Hole, holeMobilityField,
                                 &psi, n(i), n(j), p(i), p(j), &n, &p, &phinPhysical, &phipPhysical,
                vectorQfMobility ? &holeCellDrive : nullptr);
        if (mup > 0.0) {
            markHole(i, j);

            const Real coef = mup * Vt_ * fieldFactor * couple[e] / h;
            const Index idxI = static_cast<Index>(i);
            const Index idxJ = static_cast<Index>(j);
            // See the electron flux above for the BGN gating rationale.
            Real pFlux;
            if (usesFermiDirac_) {
                const Real etaI = (phip_i - holePsiRelative_i) / Vt_
                    + edgeKernel.holeLogNiNv0;
                const Real etaJ = (phip_j - holePsiRelative_j) / Vt_
                    + edgeKernel.holeLogNiNv1;
                const Real driftPotential = dpsi + edgeKernel.holeDriftOffset;
                pFlux = sgHoleFermiDiracContinuityFlux(
                    p(i), p(j), etaI, etaJ, driftPotential,
                    phip_i, phip_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                pFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    p(i), p(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        -potentialScale, Vt_, niHole_[idxI], niHole_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets || usesLegacyPopulationState()) {
                pFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    p(i), p(j), coef, false);
            } else {
                pFlux = sgHoleBoltzmannContinuityFlux(
                    niHole_[idxI], niHole_[idxJ],
                    holePsiRelative_i,
                    holePsiRelative_j,
                    phip_i, phip_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            addEdge(phipOffset() + i, pFlux);
            addEdge(phipOffset() + j, -(pFlux));
            if (wellOrientation)
                addCompensated(wellFlux[1], wellFluxCompensation[1], wellOrientation * pFlux);
        }
    };
    const auto markElectron = [&](int i, int j) {
        hasElectronContribution[static_cast<std::size_t>(i)] = true;
        hasElectronContribution[static_cast<std::size_t>(j)] = true;
    };
    const auto markHole = [&](int i, int j) {
        hasHoleContribution[static_cast<std::size_t>(i)] = true;
        hasHoleContribution[static_cast<std::size_t>(j)] = true;
    };
    const Index edgeWorkers = (!audit && !terminalWell && !substitution && !nonlocal &&
        !vectorQfMobility && !elementQfCurrent && !impactIonizationEnabled_)
        ? igbtAssemblyWorkers(mobilityConfig_) : 1;
    {
        ScopedPerformanceTimer edgeTimer("dd.residual_edges");
        if (edgeWorkers > 1) {
            struct EdgeValues {
                std::array<std::pair<int, Real>, 6> values;
                std::size_t count = 0;
                std::optional<std::pair<int, int>> electron, hole;
            };
            std::vector<EdgeValues> buffered(mesh_.numEdges());
            runJacobianRanges(buffered.size(), edgeWorkers, [&](Index, Index begin, Index end) {
                for (Index id = begin; id < end; ++id) {
                    auto& out = buffered[id];
                    evaluateResidualEdge(id,
                        [&](int row, Real value) { out.values.at(out.count++) = {row, value}; },
                        [&](int i, int j) { out.electron = std::pair{i, j}; },
                        [&](int i, int j) { out.hole = std::pair{i, j}; });
                }
            }, EdgeDispatcher::JThread, activePerformanceProfiler() != nullptr,
               "igbt.residual_threads_observed");
            for (const auto& out : buffered) {
                if (out.electron) markElectron(out.electron->first, out.electron->second);
                if (out.hole) markHole(out.hole->first, out.hole->second);
                for (std::size_t index = 0; index < out.count; ++index) {
                    const auto& [row, value] = out.values[index];
                    add(row, value);
                }
            }
            incrementPerformanceCounter("igbt.parallel_residual_calls");
        } else {
            for (Index ordinal = 0; ordinal < mesh_.numEdges(); ++ordinal)
                evaluateResidualEdge(ordinal, add, markElectron, markHole);
        }
    }

    if (elementQfCurrent) {
        for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
            const Cell& cell = mesh_.getCell(cellId);
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3 ||
                !detail::isTransportMaterial(cellMaterials_[cellId])) {
                continue;
            }

            bool electronGradientValid = false;
            bool holeGradientValid = false;
            Real electronArea = 0.0;
            Real holeArea = 0.0;
            const Point2 electronGradient = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return phinPhysical(static_cast<int>(node)); },
                electronGradientValid, electronArea);
            const Point2 holeGradient = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return phipPhysical(static_cast<int>(node)); },
                holeGradientValid, holeArea);
            if (!electronGradientValid || !holeGradientValid)
                continue;

            Real averageElectronDensity = 0.0;
            Real averageHoleDensity = 0.0;
            Real mobilityDoping = 0.0;
            for (const Index node : cell.node_ids) {
                averageElectronDensity += n(static_cast<int>(node));
                averageHoleDensity += p(static_cast<int>(node));
                mobilityDoping += mobilityDopingBasis_ == MobilityDopingBasis::TotalImpurity
                    ? doping_.totalImpurity(node) : doping_.netDoping(node);
            }
            averageElectronDensity /= 3.0;
            averageHoleDensity /= 3.0;
            mobilityDoping /= 3.0;
            if (mobilityDopingBasis_ ==
                MobilityDopingBasis::CellReconstructedTotalImpurity) {
                mobilityDoping = detail::cellAverageTotalImpurity(
                    mesh_, doping_, cellId);
            }
            const Real electricField = detail::cellScalarGradient(
                mesh_, cell,
                [&](Index node) { return psi(static_cast<int>(node)); },
                electronGradientValid, electronArea).norm() * fieldFactor;
            const Real electronDrive = qfMobility
                ? electronGradient.norm() * fieldFactor : electricField;
            const Real holeDrive = qfMobility
                ? holeGradient.norm() * fieldFactor : electricField;
            const Material& material = cellMaterials_[cellId];
            const Real mun = mobility_->electronMobility(
                material, mobilityDoping, averageElectronDensity,
                averageHoleDensity, electronDrive);
            const Real mup = mobility_->holeMobility(
                material, mobilityDoping, averageElectronDensity,
                averageHoleDensity, holeDrive);
            const auto current = elementQfGradientCellCurrent(
                mesh_, cell,
                [&](Index node) { return phinPhysical(static_cast<int>(node)); },
                [&](Index node) { return phipPhysical(static_cast<int>(node)); },
                [&](Index node) { return n(static_cast<int>(node)); },
                [&](Index node) { return p(static_cast<int>(node)); },
                mun, mup, fieldFactor);
            if (!current.valid)
                continue;
            for (int local = 0; local < 3; ++local) {
                const int node = static_cast<int>(
                    cell.node_ids[static_cast<std::size_t>(local)]);
                if (mun > 0.0) {
                    { r(phinOffset() + node) +=
                        current.electronResidual[static_cast<std::size_t>(local)]; experimental::ResidualAuditScope::operation(phinOffset() + node, '+', [&]() -> Real { return current.electronResidual[static_cast<std::size_t>(local)]; }); }
                    hasElectronContribution[static_cast<std::size_t>(node)] = true;
                }
                if (mup > 0.0) {
                    { r(phipOffset() + node) +=
                        current.holeResidual[static_cast<std::size_t>(local)]; experimental::ResidualAuditScope::operation(phipOffset() + node, '+', [&]() -> Real { return current.holeResidual[static_cast<std::size_t>(local)]; }); }
                    hasHoleContribution[static_cast<std::size_t>(node)] = true;
                }
            }
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        // Diagnostic charge-term volume splits are deliberately confined to
        // Poisson. All continuity/source and transport assembly retains the
        // production node volume.
        add(psiOffset() + ii, -constants::q * p(ii) * poissonHoleVol_[i] * chargeAreaFactor);
        const Real dopingCharge = doping_.hasDecimalNodeDoping()
            ? static_cast<Real>(-constants::arithmeticConstants<ArithmeticReal>().q *
                                doping_.netDopingForAssembly(i) * poissonDopantVol_[i] * chargeAreaFactor)
            : -constants::q * doping_.netDoping(i) * poissonDopantVol_[i] * chargeAreaFactor;
        add(psiOffset() + ii, dopingCharge);
        add(psiOffset() + ii, constants::q * n(ii) * poissonElectronVol_[i] * chargeAreaFactor);

        const Real ni = ni_[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            // Compute n*p - ni^2 via the identity n*p = ni^2 * exp((phip-phin)/Vt),
            // i.e. n*p - ni^2 = ni^2 * expm1((phip-phin)/Vt). This avoids
            // catastrophic cancellation when phip ~= phin (near equilibrium), where
            // the naive form n*p - ni^2 is dominated by floating-point rounding
            // in exp(+u) * exp(-u) != 1.
            const bool substitutedQuasiFermi =
                substitution != nullptr &&
                (substitution->replaceElectronQuasiFermi ||
                 substitution->replaceHoleQuasiFermi);
            const Real dPhi = substitutedQuasiFermi
                ? phipPhysical(ii) - phinPhysical(ii)
                : referencedDifference(
                    electronQuasiFermiReferenceAt(i), phinIncrement(ii),
                    holeQuasiFermiReferenceAt(i), phipIncrement(ii));
            // Preserve the independent quantum SRH population only for the
            // explicit coupling policy. Otherwise use the same transported
            // (possibly frozen) population as the term ledger and Auger path.
            const Real nSrh = usesSentaurusDefaultSrhDensityCoupling()
                ? electronSrhDensityAt(
                    i, psi(ii) - electronQuasiFermiReferenceAt(i), phinIncrement(ii))
                : n(ii);
            const Real R = nodeRecombinationRate(
                i, n(ii), nSrh, p(ii), dPhi);
            if (R != 0.0) {
                add(phinOffset() + ii, R * recombinationVol_[i] * sourceIntegralFactor);
                add(phipOffset() + ii, R * recombinationVol_[i] * sourceIntegralFactor);
                addWellSource(i, R * recombinationVol_[i] * sourceIntegralFactor);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (recombination_.bandToBandEnabled()) {
            const Real source = bandToBandSourceIntegrals[i] * sourceIntegralFactor;
            if (source != 0.0) {
                add(phinOffset() + ii, -(source));
                add(phipOffset() + ii, -(source));
                addWellSource(i, -source);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (nonlocal) {
            // N4 events are already physical SI integrals, unlike the local
            // source integrals above which use internal density and area.
            const Real factor=scaling_.enabled ? sourceIntegralFactor /
                (scaling_.unitSystem.concentrationM3PerInternal()*scaling_.unitSystem.areaM2PerInternal()) : 1;
            const Real electron=nonlocal->electronIntegrals_per_m_s[i]*factor;
            const Real hole=nonlocal->holeIntegrals_per_m_s[i]*factor;
            { r(phinOffset()+ii)-=electron; experimental::ResidualAuditScope::operation(phinOffset()+ii, '-', [&]() -> Real { return electron; }); }
            { r(phipOffset()+ii)-=hole; experimental::ResidualAuditScope::operation(phipOffset()+ii, '-', [&]() -> Real { return hole; }); }
            hasElectronContribution[i]=hasElectronContribution[i] || electron!=0;
            hasHoleContribution[i]=hasHoleContribution[i] || hole!=0;
        }

        if (impactIonizationCoupled_ && sgCurrentAvalanche) {
            const Real source = sgAvalancheSourceIntegrals[i] * sourceIntegralFactor;
            if (source != 0.0) {
                add(phinOffset() + ii, -(source));
                add(phipOffset() + ii, -(source));
                addWellSource(i, -source);
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        } else if (impactIonizationCoupled_) {
            const Real G = detail::impactIonizationGenerationRate(
                impactIonizationConfig_,
                *impactIonization_,
                mobilityConfig_,
                *mobility_,
                nodeCells_,
                mesh_,
                doping_,
                cellMaterials_,
                i,
                nodeElectricFields[i],
                nodeElectronDrivingFields[i],
                nodeHoleDrivingFields[i],
                n(ii),
                p(ii));
            if (G != 0.0) {
                add(phinOffset() + ii, -(G * vol_[i] * sourceIntegralFactor));
                add(phipOffset() + ii, -(G * vol_[i] * sourceIntegralFactor));
                addWellSource(i, -(G * vol_[i] * sourceIntegralFactor));
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }
    }

    if (wellContinuity) {
        const Real source = wellSource + wellSourceCompensation;
        for (std::size_t carrier = 0; carrier < wellFlux.size(); ++carrier)
            (*wellContinuity)[carrier] = wellFlux[carrier] + wellFluxCompensation[carrier] + source;
        (*wellContinuity)[2] = static_cast<Real>(
            (static_cast<ArithmeticReal>(wellFlux[1]) - wellFlux[0]) +
            (static_cast<ArithmeticReal>(wellFluxCompensation[1]) - wellFluxCompensation[0]));
        return {};
    }

    // Both continuity rows use outward particle flux. A positive excess
    // density therefore adds an outward thermionic flux for either carrier.
    // boundaryMeasure is the nodal half-edge length on the contact.  The
    // generic factor maps input velocity/concentration units onto the same
    // native line-flux units as the SG edge terms (it is one in both public
    // unit systems, but keeping the expression documents the dimensional
    // contract).
    const Real thermionicSurfaceFactor = scaling_.enabled
        ? scaling_.unitSystem.velocityMPerSPerInternal()
            * scaling_.unitSystem.concentrationM3PerInternal()
            / scaling_.unitSystem.currentDensityAM2PerInternal()
        : 1.0;
    for (const auto& [node, boundary] : bcs.thermionic) {
        const int ii = static_cast<int>(node);
        const Real measureFactor = boundary.boundaryMeasure * thermionicSurfaceFactor;
        add(phinOffset() + ii, boundary.electronVelocity
            * (n(ii) - boundary.electronEquilibriumDensity) * measureFactor);
        add(phipOffset() + ii, boundary.holeVelocity
            * (p(ii) - boundary.holeEquilibriumDensity) * measureFactor);
        hasElectronContribution[static_cast<std::size_t>(ii)] = true;
        hasHoleContribution[static_cast<std::size_t>(ii)] = true;
    }

    if (compensated) r += compensation;

    // Insulating nodes such as SiO2 (mun = mup = ni = 0) can have no
    // transport or recombination contribution in the continuity equations.
    // Pin those otherwise unconstrained quasi-Fermi unknowns to avoid zero
    // residual/Jacobian rows. Explicit boundary conditions below take
    // precedence over this internal gauge constraint.
    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        if (!hasElectronContribution[static_cast<std::size_t>(ii)])
            { r(phinOffset() + ii) =
                x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phinOffset() + ii, '=', [&]() -> Real { return x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale; }); }
        if (!hasHoleContribution[static_cast<std::size_t>(ii)])
            { r(phipOffset() + ii) =
                x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phipOffset() + ii, '=', [&]() -> Real { return x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale; }); }
    }

    for (int i = 0; i < N; ++i)
        { r(psiOffset() + i) -= fixedInterfaceChargeRhs_(i); experimental::ResidualAuditScope::operation(psiOffset() + i, '-', [&]() -> Real { return fixedInterfaceChargeRhs_(i); }); }

    if (scaling_.enabled) {
        const Real poissonScale =
            scaling_.permittivityReference_F_per_m * scaling_.V0;
        const Real continuityScale = scaling_.C0 * scaling_.D0;
        for (int i = 0; i < N; ++i) {
            { r(psiOffset() + i) /= poissonScale; experimental::ResidualAuditScope::operation(psiOffset() + i, '/', [&]() -> Real { return poissonScale; }); }
            { r(phinOffset() + i) /= continuityScale; experimental::ResidualAuditScope::operation(phinOffset() + i, '/', [&]() -> Real { return continuityScale; }); }
            { r(phipOffset() + i) /= continuityScale; experimental::ResidualAuditScope::operation(phipOffset() + i, '/', [&]() -> Real { return continuityScale; }); }
        }
    }

    if (scaling_.enabled) {
        for (Index i = 0; i < Nidx; ++i) {
            const int ii = static_cast<int>(i);
            if (!hasElectronContribution[static_cast<std::size_t>(ii)])
                { r(phinOffset() + ii) =
                    x(phinOffset() + ii)
                    + electronQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phinOffset() + ii, '=', [&]() -> Real { return x(phinOffset() + ii)
                    + electronQuasiFermiReferenceAt(i) / potentialScale; }); }
            if (!hasHoleContribution[static_cast<std::size_t>(ii)])
                { r(phipOffset() + ii) =
                    x(phipOffset() + ii)
                    + holeQuasiFermiReferenceAt(i) / potentialScale; experimental::ResidualAuditScope::operation(phipOffset() + ii, '=', [&]() -> Real { return x(phipOffset() + ii)
                    + holeQuasiFermiReferenceAt(i) / potentialScale; }); }
        }
    }

    // Boundary-condition maps are independent so multi-terminal MOS callers can
    // pin electrostatic potential, electron quasi-Fermi potential, and hole
    // quasi-Fermi potential on the source/drain/body nodes selected by contact
    // name without relying on contact order.

    if (extendedPoissonResidual_) {
        if (usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
            (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0)) ||
            substitution != nullptr || !bcs.thermionic.empty())
            throw std::runtime_error("Extended Poisson residual requires classical Boltzmann carriers without quantum potential, feedback substitutions, or thermionic contacts");
        const auto pr=poisson_precision::evaluate(poissonArithmeticModel(x,bcs));
        for(int i=0;i<N;++i)r(i)=static_cast<Real>(pr[i]);
    }

    for (const auto& [node, value] : bcs.psi)
        { r(psiOffset() + static_cast<int>(node)) = x(psiOffset() + static_cast<int>(node)) - value; experimental::ResidualAuditScope::operation(psiOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(psiOffset() + static_cast<int>(node)) - value; }); }
    for (const auto& [node, value] : bcs.phin)
        { r(phinOffset() + static_cast<int>(node)) =
            x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale); experimental::ResidualAuditScope::operation(phinOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale); }); }
    for (const auto& [node, value] : bcs.phip)
        { r(phipOffset() + static_cast<int>(node)) =
            x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale); experimental::ResidualAuditScope::operation(phipOffset() + static_cast<int>(node), '=', [&]() -> Real { return x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale); }); }

    if (usesLegacyPopulationState()) {
        // Fix the ohmic densities at the same prescribed potential and QFs.
        // Keep the original voltage-scaled row units without subtracting
        // nearly equal reconstructed quasi-Fermi values at the contacts.
        const Real vtScaled = Vt_ / potentialScale;
        for (const auto& [node, value] : bcs.phin) {
            const Real target = legacyPopulationContactTarget(node, value, bcs, true);
            r(phinOffset() + node) = -vtScaled *
                ((n(node) - target) / populationDensityEtaSlope(target, Nc_[node], carrierStatisticsModel_));
        }
        for (const auto& [node, value] : bcs.phip) {
            const Real target = legacyPopulationContactTarget(node, value, bcs, false);
            r(phipOffset() + node) = vtScaled *
                ((p(node) - target) / populationDensityEtaSlope(target, Nv_[node], carrierStatisticsModel_));
        }
    }

    experimental::ResidualAuditScope::end(r);
    return r;
}

poisson_precision::Model CoupledDDAssembler::poissonArithmeticModel(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs) const
{
    const int N=static_cast<int>(mesh_.numNodes());
    if(x.size()!=3*N || !x.allFinite())
        throw std::invalid_argument("Poisson arithmetic export requires finite three-block coordinates");
    if(usesFermiDirac_ || electronQuantumPotentialConfig_.enabled ||
       (electronQuantumPotential_V_.size() && !electronQuantumPotential_V_.isZero(0.0)) ||
       !bcs.thermionic.empty() || splitDDEnabled_)
        throw std::invalid_argument("Poisson arithmetic export requires classical Boltzmann coordinates without split transport, quantum or thermionic contacts");
    const Real potentialScale=scaling_.enabled?scaling_.V0:1.;
    const Real chargeAreaFactor=scaling_.enabled?scaling_.chargeAreaFactor:1.;
    const auto n=electronDensity(x),p=holeDensity(x);
    poisson_precision::Model model;model.nodes.reserve(N);
    for(int i=0;i<N;++i)model.nodes.push_back({x(i)*potentialScale,n(i),p(i),x(i),x(N+i),x(2*N+i),potentialScale,
        electronQuasiFermiReferenceAt(i),holeQuasiFermiReferenceAt(i),niElectron_[i],niHole_[i],Vt_,
        doping_.netDoping(i),poissonElectronVol_[i],poissonHoleVol_[i],poissonDopantVol_[i],constants::q,
        chargeAreaFactor,scaling_.enabled?scaling_.permittivityReference_F_per_m*scaling_.V0:1.,fixedInterfaceChargeRhs_(i)});
    model.edges.reserve(mesh_.numEdges());
    for(Index e=0;e<mesh_.numEdges();++e) {
        const auto& edge=mesh_.getEdge(e);if(edge.length<1e-30)continue;
        model.edges.push_back({static_cast<int>(edge.n0),static_cast<int>(edge.n1),edgeAssemblyKernels_[e].poissonCoupling});
    }
    for(const auto& [node,value]:bcs.psi)model.dirichlet.emplace_back(static_cast<int>(node),value);
    return model;
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, nullptr, impactIonizationEnabled_);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityEquationTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, nullptr, impactIonizationCoupled_, nullptr, naturalTerms);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::feedbackSubstitutionCarrierContinuityTermDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution& substitution) const
{
    return carrierContinuityTermDiagnosticsImpl(
        x, bcs, &substitution, impactIonizationEnabled_);
}

std::vector<CoupledDDCarrierTermDiagnostic>
CoupledDDAssembler::carrierContinuityTermDiagnosticsImpl(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const CoupledDDFeedbackStateSubstitution* substitution,
    bool includeImpactIonization,
    const CoupledDDAssemblyAuditOptions* audit,
    std::vector<CoupledDDCarrierTermDiagnostic>* naturalTerms) const
{
    if (mobilityConfig_.model == "ialmob" && substitution != nullptr)
        throw std::invalid_argument("IALMob feedback-substitution diagnostics are not qualified");

    if(auto runtime=coupledStateRuntime()) {
        if(substitution)throw std::invalid_argument("BVMethods feedback substitution unqualified");
        if (naturalTerms)
            throw std::invalid_argument("Paired continuity diagnostics require the standard assembler");
        return runtime->terms(state,bcs,includeImpactIonization);
    }
    if(auto split=splitRuntime()) {
        if(substitution)throw std::invalid_argument("Split DD feedback diagnostics are unqualified");
        if (naturalTerms)
            throw std::invalid_argument("Paired continuity diagnostics require the standard assembler");
        return split->terms(state,bcs);
    }
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    ScopedPerformanceTimer timer("dd.continuity_diagnostics");
    incrementPerformanceCounter("dd.continuity_diagnostics_calls");
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::carrierContinuityTermDiagnostics: vector size mismatch.");

    std::vector<CoupledDDCarrierTermDiagnostic> terms(Nidx);
    for (Index i = 0; i < Nidx; ++i)
        terms[i].nodeId = i;

    VectorXd n = electronDensity(state);
    VectorXd p = holeDensity(state);
    refreshIalMobility(x);
    const auto validateSubstitutionVector = [N](
        const VectorXd& values,
        const char* name,
        bool requirePositive) {
        if (values.size() != N) {
            throw std::invalid_argument(
                std::string("CoupledDDAssembler feedback substitution ") + name +
                " size mismatch.");
        }
        for (int i = 0; i < N; ++i) {
            if (!std::isfinite(values(i)) ||
                (requirePositive && values(i) <= 0.0)) {
                throw std::invalid_argument(
                    std::string("CoupledDDAssembler feedback substitution ") + name +
                    " must be finite" + (requirePositive ? " and positive." : "."));
            }
        }
    };
    if (substitution != nullptr && substitution->replaceElectronDensity) {
        validateSubstitutionVector(
            substitution->electronDensity, "electron density", true);
        n = substitution->electronDensity;
    }
    if (substitution != nullptr && substitution->replaceHoleDensity) {
        validateSubstitutionVector(
            substitution->holeDensity, "hole density", true);
        p = substitution->holeDensity;
    }
    for (int i = 0; i < N; ++i) {
        terms[static_cast<std::size_t>(i)].electronDensity_m3 = n(i);
        terms[static_cast<std::size_t>(i)].holeDensity_m3 = p(i);
    }
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, psi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }

    const std::vector<Real> nodeElectricFields =
        includeImpactIonization
        ? detail::computeNodeElectricFields(psi, mesh_, fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real> bandToBandSourceIntegrals =
        recombination_.bandToBandEnabled()
        ? detail::bandToBandGenerationNodeSourceIntegrals(
              recombination_.bandToBand(), scaling_.unitSystem, mesh_,
              cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const bool qfImpact =
        detail::usesQuasiFermiAvalancheDrivingForce(impactIonizationConfig_);
    VectorXd phinIncrement = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phipIncrement = x.segment(phipOffset(), N) * potentialScale;
    VectorXd phinPhysical(N);
    VectorXd phipPhysical(N);
    for (int i = 0; i < N; ++i) {
        const Index node = static_cast<Index>(i);
        phinPhysical(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(node), phinIncrement(i), 0.0);
        phipPhysical(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(node), phipIncrement(i), 0.0);
    }
    if (substitution != nullptr && substitution->replaceElectronQuasiFermi) {
        validateSubstitutionVector(
            substitution->electronQuasiFermi_V,
            "electron quasi-Fermi potential",
            false);
        phinPhysical = substitution->electronQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phinIncrement(i) = phinPhysical(i)
                - electronQuasiFermiReferenceAt(static_cast<Index>(i));
    }
    if (substitution != nullptr && substitution->replaceHoleQuasiFermi) {
        validateSubstitutionVector(
            substitution->holeQuasiFermi_V,
            "hole quasi-Fermi potential",
            false);
        phipPhysical = substitution->holeQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phipIncrement(i) = phipPhysical(i)
                - holeQuasiFermiReferenceAt(static_cast<Index>(i));
    }
    const std::vector<Real> nodeElectronDrivingFields = (includeImpactIonization && qfImpact)
        ? detail::computeElectronAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phinPhysical, n, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const std::vector<Real> nodeHoleDrivingFields = (includeImpactIonization && qfImpact)
        ? detail::computeHoleAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phipPhysical, p, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const bool qfMobility = qfMobilityEnabled_;
    const bool vectorQfMobility = vectorQfMobilityEnabled_;
    const std::vector<Real> electronVectorMobilityFields = vectorQfMobility
        ? (substitution != nullptr && substitution->replaceElectronQuasiFermi
           ? detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
                 mesh_, [&](Index node) { return phinPhysical(node); }), fieldFactor)
           : detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return electronQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phinOffset() + node)) * potentialScale; },
              fieldFactor))
        : std::vector<Real>{};
    const std::vector<Real> holeVectorMobilityFields = vectorQfMobility
        ? (substitution != nullptr && substitution->replaceHoleQuasiFermi
           ? detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
                 mesh_, [&](Index node) { return phipPhysical(node); }), fieldFactor)
           : detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return holeQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phipOffset() + node)) * potentialScale; },
              fieldFactor))
        : std::vector<Real>{};
    const std::function<Real(Index)> electronCellDrive =
        [&](Index cell) { return electronVectorMobilityFields[cell]; };
    const std::function<Real(Index)> holeCellDrive =
        [&](Index cell) { return holeVectorMobilityFields[cell]; };
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig_.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig_, mesh_, edgeCells_, cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor()
        : 1.0;
    const bool sgCurrentAvalanche = includeImpactIonization &&
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig_);
    const detail::SgAvalancheSourceComponentIntegrals sgAvalancheSourceComponents =
        sgCurrentAvalanche
        ? detail::currentDensityAvalancheSourceComponentIntegrals(
            impactIonizationConfig_,
            *impactIonization_,
            mobilityConfig_,
            *mobility_,
            edgeCells_,
            mesh_,
            doping_,
            cellMaterials_,
            psi,
            phinPhysical,
            phipPhysical,
            n,
            p,
            ni_,
            Vt_,
            fieldFactor,
            carrierStatistics_,
            Nc_,
            Nv_,
            usesLegacyPopulationState())
        : detail::SgAvalancheSourceComponentIntegrals{};

    std::vector<bool> hasElectronContribution(static_cast<std::size_t>(N), false);
    std::vector<bool> hasHoleContribution(static_cast<std::size_t>(N), false);

    const bool compensated = audit && audit->compensated;
    std::vector<Real> eComp(compensated ? N : 0, 0), hComp(compensated ? N : 0, 0);
    auto addFlux = [&](int node, bool electron, Real value) {
        Real& sum = electron ? terms[node].electronFlux : terms[node].holeFlux;
        if (compensated) addCompensated(sum, electron ? eComp[node] : hComp[node], value);
        else sum += value;
    };
    for (Index ordinal = 0; ordinal < mesh_.numEdges(); ++ordinal) {
        const Index e = audit && !audit->edgeOrder.empty() ? audit->edgeOrder[ordinal] : ordinal;
        const Edge& edge = mesh_.getEdge(e);
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real h = edge.length;
        if (h < 1.0e-30)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real psi_i = x(psiOffset() + i) * potentialScale;
        const Real psi_j = x(psiOffset() + j) * potentialScale;
        const Real electronPsi_i = electronTransportPotential(edge.n0, psi_i);
        const Real electronPsi_j = electronTransportPotential(edge.n1, psi_j);
        const Real phin_i = phinIncrement(i);
        const Real electronReference_i =
            electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference_j =
            electronQuasiFermiReferenceAt(edge.n1);
        const Real phin_j = referencedValueRelativeTo(
            electronReference_j, phinIncrement(j), electronReference_i);
        const Real phip_i = phipIncrement(i);
        const Real holeReference_i = holeQuasiFermiReferenceAt(edge.n0);
        const Real holeReference_j = holeQuasiFermiReferenceAt(edge.n1);
        const Real phip_j = referencedValueRelativeTo(
            holeReference_j, phipIncrement(j), holeReference_i);
        const Real electronPsiRelative_i =
            electronPsi_i - electronReference_i;
        const Real electronPsiRelative_j =
            electronPsi_j - electronReference_i;
        const Real holePsiRelative_i = psi_i - holeReference_i;
        const Real holePsiRelative_j = psi_j - holeReference_i;
        const Real dpsi = psi_j - psi_i;
        const Real electricField = std::abs(dpsi / h) * fieldFactor;
        const Real electronMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phin_j - phin_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);
        const Real holeMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phip_j - phip_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);

        const Real mun = cachedEdgeMobility(e, CarrierType::Electron,
            electronMobilityField, &psi, n(i), n(j), p(i), p(j), &n, &p, &phinPhysical, &phipPhysical,
                vectorQfMobility ? &electronCellDrive : nullptr);
        if (mun > 0.0) {
            hasElectronContribution[static_cast<std::size_t>(i)] = true;
            hasElectronContribution[static_cast<std::size_t>(j)] = true;
            const Real coef = mun * Vt_ * fieldFactor * couple_[e] / h;
            Real nFlux = 0.0;
            const Index idxI = static_cast<Index>(i);
            const Index idxJ = static_cast<Index>(j);
            if (usesFermiDirac_) {
                const Real etaI = (electronPsiRelative_i - phin_i) / Vt_
                    + edgeKernel.electronLogNiNc0;
                const Real etaJ = (electronPsiRelative_j - phin_j) / Vt_
                    + edgeKernel.electronLogNiNc1;
                const Real drift = (electronPsi_j - electronPsi_i) + edgeKernel.electronDriftOffset;
                nFlux = sgElectronFermiDiracQuantumContinuityFlux(
                    n(i), n(j),
                    scaledFermiDiracHalf(Nc_[idxI], etaI, carrierStatisticsModel_),
                    scaledFermiDiracHalf(Nc_[idxJ], etaJ, carrierStatisticsModel_),
                    etaI, etaJ, drift, phin_i, phin_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                nFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    n(i), n(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        potentialScale, Vt_, niElectron_[idxI], niElectron_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets ||
                       (usesLegacyPopulationState() && !electronQuantumPotentialConfig_.enabled)) {
                nFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    n(i), n(j), coef, true);
            } else {
                nFlux = sgElectronBoltzmannContinuityFlux(
                    niElectron_[idxI], niElectron_[idxJ],
                    electronPsiRelative_i,
                    electronPsiRelative_j,
                    phin_i, phin_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            addFlux(i, true, nFlux);
            addFlux(j, true, -nFlux);
            terms[static_cast<Index>(i)].electronFluxAbsSum += std::abs(nFlux);
            terms[static_cast<Index>(j)].electronFluxAbsSum += std::abs(nFlux);
        }

        const Real mup = cachedEdgeMobility(e, CarrierType::Hole,
            holeMobilityField, &psi, n(i), n(j), p(i), p(j), &n, &p, &phinPhysical, &phipPhysical,
                vectorQfMobility ? &holeCellDrive : nullptr);
        if (mup > 0.0) {
            hasHoleContribution[static_cast<std::size_t>(i)] = true;
            hasHoleContribution[static_cast<std::size_t>(j)] = true;
            const Real coef = mup * Vt_ * fieldFactor * couple_[e] / h;
            Real pFlux = 0.0;
            const Index idxI = static_cast<Index>(i);
            const Index idxJ = static_cast<Index>(j);
            if (usesFermiDirac_) {
                const Real etaI = (phip_i - holePsiRelative_i) / Vt_
                    + edgeKernel.holeLogNiNv0;
                const Real etaJ = (phip_j - holePsiRelative_j) / Vt_
                    + edgeKernel.holeLogNiNv1;
                const Real drift = dpsi + edgeKernel.holeDriftOffset;
                pFlux = sgHoleFermiDiracContinuityFlux(
                    p(i), p(j), etaI, etaJ, drift, phip_i, phip_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                pFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    p(i), p(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        -potentialScale, Vt_, niHole_[idxI], niHole_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets || usesLegacyPopulationState()) {
                pFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    p(i), p(j), coef, false);
            } else {
                pFlux = sgHoleBoltzmannContinuityFlux(
                    niHole_[idxI], niHole_[idxJ],
                    holePsiRelative_i,
                    holePsiRelative_j,
                    phip_i, phip_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            addFlux(i, false, pFlux);
            addFlux(j, false, -pFlux);
            terms[static_cast<Index>(i)].holeFluxAbsSum += std::abs(pFlux);
            terms[static_cast<Index>(j)].holeFluxAbsSum += std::abs(pFlux);
        }
    }

    if (compensated) {
        for (int i = 0; i < N; ++i) {
            terms[i].electronFlux += eComp[i];
            terms[i].holeFlux += hComp[i];
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        const Real ni = ni_[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            const bool substitutedQuasiFermi =
                substitution != nullptr &&
                (substitution->replaceElectronQuasiFermi ||
                 substitution->replaceHoleQuasiFermi);
            const Real dPhi = substitutedQuasiFermi
                ? phipPhysical(ii) - phinPhysical(ii)
                : referencedDifference(
                    electronQuasiFermiReferenceAt(i), phinIncrement(ii),
                    holeQuasiFermiReferenceAt(i), phipIncrement(ii));
            const Real nSrh = usesSentaurusDefaultSrhDensityCoupling()
                ? electronSrhDensityAt(
                    i,
                    psi(ii) - electronQuasiFermiReferenceAt(i),
                    phinIncrement(ii))
                : n(ii);
            const Real R = nodeRecombinationRate(
                i, n(ii), nSrh, p(ii), dPhi);
            if (R != 0.0) {
                const Real contribution = R * recombinationVol_[i] * sourceIntegralFactor;
                terms[i].electronRecombination += contribution;
                terms[i].holeRecombination += contribution;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (recombination_.bandToBandEnabled()) {
            const Real contribution =
                -bandToBandSourceIntegrals[i] * sourceIntegralFactor;
            if (contribution != 0.0) {
                terms[i].electronRecombination += contribution;
                terms[i].holeRecombination += contribution;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }

        if (includeImpactIonization && sgCurrentAvalanche) {
            const Real source =
                sgAvalancheSourceComponents.combined[i] * sourceIntegralFactor;
            const Real contribution = -source;
            if (contribution != 0.0) {
                terms[i].electronImpact += contribution;
                terms[i].holeImpact += contribution;
                terms[i].impactElectronSource +=
                    sgAvalancheSourceComponents.electron[i] * sourceIntegralFactor;
                terms[i].impactHoleSource +=
                    sgAvalancheSourceComponents.hole[i] * sourceIntegralFactor;
                terms[i].impactCombinedSource += source;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        } else if (includeImpactIonization) {
            const Real G = detail::impactIonizationGenerationRate(
                impactIonizationConfig_,
                *impactIonization_,
                mobilityConfig_,
                *mobility_,
                nodeCells_,
                mesh_,
                doping_,
                cellMaterials_,
                i,
                nodeElectricFields[i],
                nodeElectronDrivingFields[i],
                nodeHoleDrivingFields[i],
                n(ii),
                p(ii));
            if (G != 0.0) {
                const Real contribution = -G * vol_[i] * sourceIntegralFactor;
                terms[i].electronImpact += contribution;
                terms[i].holeImpact += contribution;
                terms[i].impactCombinedSource += G * vol_[i] * sourceIntegralFactor;
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }
    }

    if (scaling_.enabled) {
        const Real continuityScale = scaling_.C0 * scaling_.D0;
        for (auto& term : terms) {
            term.electronFlux /= continuityScale;
            term.holeFlux /= continuityScale;
            term.electronFluxAbsSum /= continuityScale;
            term.holeFluxAbsSum /= continuityScale;
            term.electronRecombination /= continuityScale;
            term.holeRecombination /= continuityScale;
            term.electronImpact /= continuityScale;
            term.holeImpact /= continuityScale;
            term.impactElectronSource /= continuityScale;
            term.impactHoleSource /= continuityScale;
            term.impactCombinedSource /= continuityScale;
        }
    }

    if (!bcs.thermionic.empty()) {
        const Real surfaceScale = scaling_.enabled
            ? scaling_.unitSystem.velocityMPerSPerInternal()
                * scaling_.unitSystem.concentrationM3PerInternal()
                / scaling_.unitSystem.currentDensityAM2PerInternal()
                / (scaling_.C0 * scaling_.D0)
            : 1.0;
        for (const auto& [node, boundary] : bcs.thermionic) {
            const Real measure = boundary.boundaryMeasure * surfaceScale;
            terms[node].electronBoundary = boundary.electronVelocity
                * (n(node) - boundary.electronEquilibriumDensity) * measure;
            terms[node].holeBoundary = boundary.holeVelocity
                * (p(node) - boundary.holeEquilibriumDensity) * measure;
            terms[node].electronFluxAbsSum += std::abs(terms[node].electronBoundary);
            terms[node].holeFluxAbsSum += std::abs(terms[node].holeBoundary);
            hasElectronContribution[node] = true;
            hasHoleContribution[node] = true;
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        terms[i].electronContinuityActive =
            hasElectronContribution[static_cast<std::size_t>(ii)];
        terms[i].holeContinuityActive =
            hasHoleContribution[static_cast<std::size_t>(ii)];
        if (!hasElectronContribution[static_cast<std::size_t>(ii)])
            terms[i].electronGauge = x(phinOffset() + ii)
                + electronQuasiFermiReferenceAt(i) / potentialScale;
        if (!hasHoleContribution[static_cast<std::size_t>(ii)])
            terms[i].holeGauge = x(phipOffset() + ii)
                + holeQuasiFermiReferenceAt(i) / potentialScale;
    }

    for (auto& term : terms) {
        term.electronResidual = term.electronFlux
            + term.electronRecombination
            + term.electronImpact
            + term.electronBoundary
            + term.electronGauge;
        term.holeResidual = term.holeFlux
            + term.holeRecombination
            + term.holeImpact
            + term.holeBoundary
            + term.holeGauge;
    }

    // The natural and prescribed-row views share transport, sources and
    // thermionic boundary fluxes. Only the final Dirichlet replacement differs.
    if (naturalTerms)
        *naturalTerms = terms;

    auto applyElectronBoundary = [&](Index node, Real value) {
        CoupledDDCarrierTermDiagnostic& term = terms[node];
        term.electronContinuityActive = false;
        term.electronFlux = 0.0;
        term.electronFluxAbsSum = 0.0;
        term.electronRecombination = 0.0;
        term.electronImpact = 0.0;
        term.impactElectronSource = 0.0;
        term.impactHoleSource = 0.0;
        term.impactCombinedSource = 0.0;
        term.electronGauge = 0.0;
        term.electronBoundary =
            x(phinOffset() + static_cast<int>(node))
            - (value - electronQuasiFermiReferenceAt(node) / potentialScale);
        term.electronResidual = term.electronBoundary;
    };
    auto applyHoleBoundary = [&](Index node, Real value) {
        CoupledDDCarrierTermDiagnostic& term = terms[node];
        term.holeContinuityActive = false;
        term.holeFlux = 0.0;
        term.holeFluxAbsSum = 0.0;
        term.holeRecombination = 0.0;
        term.holeImpact = 0.0;
        term.impactElectronSource = 0.0;
        term.impactHoleSource = 0.0;
        term.impactCombinedSource = 0.0;
        term.holeGauge = 0.0;
        term.holeBoundary =
            x(phipOffset() + static_cast<int>(node))
            - (value - holeQuasiFermiReferenceAt(node) / potentialScale);
        term.holeResidual = term.holeBoundary;
    };
    for (const auto& [node, value] : bcs.phin)
        applyElectronBoundary(node, value);
    for (const auto& [node, value] : bcs.phip)
        applyHoleBoundary(node, value);

    return terms;
}

std::vector<CoupledDDEdgeFluxDiagnostic>
CoupledDDAssembler::sgEdgeFluxDiagnostics(
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs) const
{
    if(coupledStateRuntime())throw std::invalid_argument("BVMethods element transport requires carrier-term diagnostics; legacy SG-edge diagnostics are unqualified");
    if(auto runtime=splitRuntime()) {
        auto edges=runtime->edges(state);
        for(auto& d:edges) {
            const auto& a=mesh_.getNode(d.node0);const auto& b=mesh_.getNode(d.node1);
            d.x0=a.x;d.y0=a.y;d.x1=b.x;d.y1=b.y;
            d.netDopingAvg_m3=.5*(doping_.netDoping(d.node0)+doping_.netDoping(d.node1));
        }return edges;
    }
    (void)bcs;
    const VectorXd qf = usesLegacyPopulationState() ? legacyPopulationQfCoordinates(state) : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::sgEdgeFluxDiagnostics: vector size mismatch.");

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        // Probes are callable without a preceding residual evaluation.  Set
        // up the same lazily cached interface geometry here so Enormal edge
        // mobility is independent of diagnostic call order.
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, psi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    const VectorXd n = electronDensity(state);
    const VectorXd p = holeDensity(state);
    refreshIalMobility(x);

    const bool qfMobility = qfMobilityEnabled_;
    const bool vectorQfMobility = vectorQfMobilityEnabled_;
    VectorXd phinField = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phipField = x.segment(phipOffset(), N) * potentialScale;
    for (int i = 0; i < N; ++i) {
        phinField(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(static_cast<Index>(i)),
            phinField(i), 0.0);
        phipField(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(static_cast<Index>(i)),
            phipField(i), 0.0);
    }
    const std::vector<Real> electronVectorMobilityFields = vectorQfMobility
        ? detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return electronQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phinOffset() + node)) * potentialScale; },
              fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real> holeVectorMobilityFields = vectorQfMobility
        ? detail::cellReferencedHighFieldMagnitudes(
              mesh_,
              [&](Index node) { return holeQuasiFermiReferenceAt(node); },
              [&](Index node) { return static_cast<vela::ArithmeticReal>(x(phipOffset() + node)) * potentialScale; },
              fieldFactor)
        : std::vector<Real>{};
    const std::function<Real(Index)> electronCellDrive =
        [&](Index cell) { return electronVectorMobilityFields[cell]; };
    const std::function<Real(Index)> holeCellDrive =
        [&](Index cell) { return holeVectorMobilityFields[cell]; };
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig_.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig_, mesh_, edgeCells_, cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const Real continuityScale =
        scaling_.enabled ? (scaling_.C0 * scaling_.D0) : 1.0;

    std::vector<CoupledDDEdgeFluxDiagnostic> edges;
    edges.reserve(static_cast<std::size_t>(mesh_.numEdges()));

    for (Index e = 0; e < mesh_.numEdges(); ++e) {
        const Edge& edge = mesh_.getEdge(e);
        const Real h = edge.length;
        if (h < 1.0e-30)
            continue;

        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Index idxI = static_cast<Index>(i);
        const Index idxJ = static_cast<Index>(j);
        const Real psi_i = x(psiOffset() + i) * potentialScale;
        const Real psi_j = x(psiOffset() + j) * potentialScale;
        const Real electronPsi_i = electronTransportPotential(edge.n0, psi_i);
        const Real electronPsi_j = electronTransportPotential(edge.n1, psi_j);
        const Real electronReference_i =
            electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference_j =
            electronQuasiFermiReferenceAt(edge.n1);
        const Real holeReference_i = holeQuasiFermiReferenceAt(edge.n0);
        const Real holeReference_j = holeQuasiFermiReferenceAt(edge.n1);
        const Real phin_i = x(phinOffset() + i) * potentialScale;
        const Real phin_j = referencedValueRelativeTo(
            electronReference_j,
            x(phinOffset() + j) * potentialScale,
            electronReference_i);
        const Real phip_i = x(phipOffset() + i) * potentialScale;
        const Real phip_j = referencedValueRelativeTo(
            holeReference_j,
            x(phipOffset() + j) * potentialScale,
            holeReference_i);
        const Real electronPsiRelative_i =
            electronPsi_i - electronReference_i;
        const Real electronPsiRelative_j =
            electronPsi_j - electronReference_i;
        const Real holePsiRelative_i = psi_i - holeReference_i;
        const Real holePsiRelative_j = psi_j - holeReference_i;
        const Real dpsi = psi_j - psi_i;
        const Real electricField = std::abs(dpsi / h) * fieldFactor;
        const Real electronMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phin_j - phin_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);
        const Real holeMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phip_j - phip_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);

        const detail::EdgeMobilityCarrierState mobilityState{
            n(i), n(j), p(i), p(j), &n, &p, &phinField, &phipField,
            vectorQfMobility ? &electronCellDrive : nullptr};
        auto holeMobilityState = mobilityState;
        holeMobilityState.cellHighField = vectorQfMobility ? &holeCellDrive : nullptr;
        const Real mun = detail::edgeMobility(
            edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, e,
            CarrierType::Electron, electronMobilityField, &mobilityConfig_, &psi,
            &mobilityState);
        const Real mup = detail::edgeMobility(
            edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, e,
            CarrierType::Hole, holeMobilityField, &mobilityConfig_, &psi,
            &holeMobilityState);

        Real electronEtaI = 0.0;
        Real electronEtaJ = 0.0;
        Real electronDriftPotential =
            electronPsiRelative_j - electronPsiRelative_i;
        Real electronGeneralizedEinsteinFactor = 1.0;
        Real electronFermiDensityI = n(i);
        Real electronFermiDensityJ = n(j);
        if (usesFermiDirac_) {
            electronEtaI = (electronPsiRelative_i - phin_i) / Vt_
                + std::log(niElectron_[idxI] / Nc_[idxI]);
            electronEtaJ = (electronPsiRelative_j - phin_j) / Vt_
                + std::log(niElectron_[idxJ] / Nc_[idxJ]);
            electronDriftPotential += Vt_ * std::log(
                (niElectron_[idxJ] / Nc_[idxJ]) / (niElectron_[idxI] / Nc_[idxI]));
            electronFermiDensityI = scaledFermiDiracHalf(Nc_[idxI], electronEtaI, carrierStatisticsModel_);
            electronFermiDensityJ = scaledFermiDiracHalf(Nc_[idxJ], electronEtaJ, carrierStatisticsModel_);
            electronGeneralizedEinsteinFactor = sgGeneralizedEinsteinFactor(
                electronFermiDensityI, electronFermiDensityJ,
                electronEtaI, electronEtaJ);
        } else if (bgnEnabled_) {
            electronDriftPotential += Vt_ * std::log(niElectron_[idxI] / niElectron_[idxJ]);
        }
        if (usesFermiDirac_ &&
            carrierStatistics_.effectiveSgFormulation() == FermiSgFormulation::EffectivePotential) {
            electronGeneralizedEinsteinFactor = 1.0;
            if (n(i) > 0.0 && n(j) > 0.0)
                electronDriftPotential =
                    Vt_ * (std::log(n(j)) - std::log(n(i))) + phin_j - phin_i;
        }
        const Real electronBernoulliArgument = electronDriftPotential /
            (Vt_ * electronGeneralizedEinsteinFactor);
        const Real electronQuasiFermiArgument = (phin_j - phin_i) /
            (Vt_ * electronGeneralizedEinsteinFactor);

        Real nFlux = 0.0;
        SgElectronVariableNiFluxDecomposition electronSgDecomposition;
        bool electronSgDecompositionAvailable = false;
        Real nFluxPerInternalCouple = 0.0;
        if (mun > 0.0) {
            const Real coef = mun * Vt_ * fieldFactor * couple_[e] / h;
            if (usesFermiDirac_) {
                nFlux = sgElectronFermiDiracQuantumContinuityFlux(
                    n(i), n(j),
                    electronFermiDensityI, electronFermiDensityJ,
                    electronEtaI, electronEtaJ, electronDriftPotential,
                    phin_i, phin_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                nFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    n(i), n(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        potentialScale, Vt_, niElectron_[idxI], niElectron_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets ||
                       (usesLegacyPopulationState() && !electronQuantumPotentialConfig_.enabled)) {
                nFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    n(i), n(j), coef, true);
            } else {
                nFlux = sgElectronBoltzmannContinuityFlux(
                    niElectron_[idxI], niElectron_[idxJ],
                    electronPsiRelative_i,
                    electronPsiRelative_j,
                    phin_i, phin_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            if (!usesFermiDirac_ && !usesLegacyPopulationState()) {
                electronSgDecomposition =
                    sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
                        ni_[idxI], ni_[idxJ],
                        electronPsiRelative_i, electronPsiRelative_j,
                        phin_i, phin_j, Vt_, coef, bgnEnabled_);
                electronSgDecompositionAvailable = true;
            }
            if (couple_[e] > 0.0) {
                nFluxPerInternalCouple = nFlux / couple_[e];
            } else {
                const Real unitCoef = mun * Vt_ * fieldFactor / h;
                if (usesFermiDirac_) {
                    nFluxPerInternalCouple =
                        sgElectronFermiDiracQuantumContinuityFlux(
                            n(i), n(j),
                            electronFermiDensityI, electronFermiDensityJ,
                            electronEtaI, electronEtaJ,
                            electronDriftPotential,
                            phin_i, phin_j, Vt_, unitCoef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                    nFluxPerInternalCouple = sgBoltzmannPopulationContinuityFluxFromDrift(
                        n(i), n(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                            potentialScale, Vt_, niElectron_[idxI], niElectron_[idxJ], bgnEnabled_),
                        Vt_, unitCoef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets ||
                       (usesLegacyPopulationState() && !electronQuantumPotentialConfig_.enabled)) {
                    nFluxPerInternalCouple = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    n(i), n(j), unitCoef, true);
                } else {
                    nFluxPerInternalCouple =
                        sgElectronContinuityFluxFromQuasiFermiVariableNi(
                            niElectron_[idxI], niElectron_[idxJ],
                            electronPsiRelative_i,
                            electronPsiRelative_j,
                            phin_i, phin_j, Vt_, unitCoef, bgnEnabled_);
                }
            }
        }
        Real pFlux = 0.0;
        Real pFluxPerInternalCouple = 0.0;
        if (mup > 0.0) {
            const Real coef = mup * Vt_ * fieldFactor * couple_[e] / h;
            if (usesFermiDirac_) {
                const Real etaI = (phip_i - holePsiRelative_i) / Vt_
                    + std::log(niHole_[idxI] / Nv_[idxI]);
                const Real etaJ = (phip_j - holePsiRelative_j) / Vt_
                    + std::log(niHole_[idxJ] / Nv_[idxJ]);
                const Real drift = dpsi + Vt_ * std::log(
                    (niHole_[idxI] / Nv_[idxI]) / (niHole_[idxJ] / Nv_[idxJ]));
                pFlux = sgHoleFermiDiracContinuityFlux(
                    p(i), p(j), etaI, etaJ, drift,
                    phip_i, phip_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                pFlux = sgBoltzmannPopulationContinuityFluxFromDrift(
                    p(i), p(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                        -potentialScale, Vt_, niHole_[idxI], niHole_[idxJ], bgnEnabled_),
                    Vt_, coef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets || usesLegacyPopulationState()) {
                pFlux = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    p(i), p(j), coef, false);
            } else {
                pFlux = sgHoleBoltzmannContinuityFlux(
                    niHole_[idxI], niHole_[idxJ],
                    holePsiRelative_i,
                    holePsiRelative_j,
                    phip_i, phip_j, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            }
            if (couple_[e] > 0.0) {
                pFluxPerInternalCouple = pFlux / couple_[e];
            } else {
                const Real unitCoef = mup * Vt_ * fieldFactor / h;
                if (usesFermiDirac_) {
                    const Real etaI = (phip_i - holePsiRelative_i) / Vt_
                        + std::log(niHole_[idxI] / Nv_[idxI]);
                    const Real etaJ = (phip_j - holePsiRelative_j) / Vt_
                        + std::log(niHole_[idxJ] / Nv_[idxJ]);
                    const Real drift = dpsi + Vt_ * std::log(
                        (niHole_[idxI] / Nv_[idxI]) /
                        (niHole_[idxJ] / Nv_[idxJ]));
                    pFluxPerInternalCouple =
                        sgHoleFermiDiracContinuityFlux(
                            p(i), p(j), etaI, etaJ, drift,
                            phip_i, phip_j, Vt_, unitCoef, carrierStatistics_.effectiveSgFormulation());
            } else if (usesIalPopulationEdgeSg()) {
                    pFluxPerInternalCouple = sgBoltzmannPopulationContinuityFluxFromDrift(
                        p(i), p(j), sgPopulationEdgeDrift(x(psiOffset() + i), x(psiOffset() + j),
                            -potentialScale, Vt_, niHole_[idxI], niHole_[idxJ], bgnEnabled_),
                        Vt_, unitCoef, 0., 0., 0.);
            } else if (impactIonizationConfig_.sgBandOffsets ||
                       (usesLegacyPopulationState() && !electronQuantumPotentialConfig_.enabled)) {
                    pFluxPerInternalCouple = legacyPopulationContinuityFlux(idxI, idxJ, psi_i, psi_j,
                    p(i), p(j), unitCoef, false);
                } else {
                    pFluxPerInternalCouple =
                        sgHoleContinuityFluxFromQuasiFermiVariableNi(
                            niHole_[idxI], niHole_[idxJ],
                            holePsiRelative_i, holePsiRelative_j,
                            phip_i, phip_j, Vt_, unitCoef, bgnEnabled_);
                }
            }
        }

        const Node& node0 = mesh_.getNode(edge.n0);
        const Node& node1 = mesh_.getNode(edge.n1);
        CoupledDDEdgeFluxDiagnostic record;
        record.edgeId = e;
        record.node0 = idxI;
        record.node1 = idxJ;
        record.x0 = node0.x;
        record.y0 = node0.y;
        record.x1 = node1.x;
        record.y1 = node1.y;
        record.length_m = h;
        record.couple_m = couple_[e];
        record.netDopingAvg_m3 =
            0.5 * (doping_.netDoping(idxI) + doping_.netDoping(idxJ));
        record.ni0_m3 = ni_[idxI];
        record.ni1_m3 = ni_[idxJ];
        record.electronDensity0_m3 = n(i);
        record.electronDensity1_m3 = n(j);
        record.holeDensity0_m3 = p(i);
        record.holeDensity1_m3 = p(j);
        record.psi0_V = psi_i;
        record.psi1_V = psi_j;
        record.phin0_V = phin_i + electronReference_i;
        record.phin1_V = phin_j + electronReference_i;
        record.phip0_V = phip_i + holeReference_i;
        record.phip1_V = phip_j + holeReference_i;
        record.electricField_V_m = electricField;
        record.electronMobilityDriveInternal = electronMobilityField;
        record.electronMobilityField_V_m = electronMobilityField;
        record.electronMobility_m2_V_s = mun;
        record.holeMobility_m2_V_s = mup;
        record.electronEta0 = electronEtaI;
        record.electronEta1 = electronEtaJ;
        record.electronDriftPotential_V = electronDriftPotential;
        record.electronGeneralizedEinsteinFactor =
            electronGeneralizedEinsteinFactor;
        record.electronBernoulliArgument = electronBernoulliArgument;
        record.electronQuasiFermiArgument = electronQuasiFermiArgument;
        record.electronBernoulliPlus = bernoulli(electronBernoulliArgument);
        record.electronBernoulliMinus = bernoulli(-electronBernoulliArgument);
        record.electronFlux = nFlux / continuityScale;
        record.holeFlux = pFlux / continuityScale;
        record.electronFluxPerInternalCouple =
            nFluxPerInternalCouple / continuityScale;
        record.holeFluxPerInternalCouple =
            pFluxPerInternalCouple / continuityScale;
        const Real physicalLineFluxFactor = scaling_.enabled
            ? scaling_.currentDensityLineIntegralFactor
            : 1.0;
        record.electronParticleLineFlux_per_m_s =
            nFlux * physicalLineFluxFactor;
        record.holeParticleLineFlux_per_m_s =
            pFlux * physicalLineFluxFactor;
        record.electronSgBoltzmannDecompositionAvailable =
            electronSgDecompositionAvailable;
        if (electronSgDecompositionAvailable) {
            record.electronSgEta = electronSgDecomposition.eta;
            record.electronSgBernoulliMinusEta =
                electronSgDecomposition.bernoulliMinusEta;
            record.electronSgBernoulliEta =
                electronSgDecomposition.bernoulliEta;
            record.electronSgLeftTermInternal =
                electronSgDecomposition.leftTerm;
            record.electronSgRightTermInternal =
                electronSgDecomposition.rightTerm;
            record.electronSgSignedDifferenceInternal =
                electronSgDecomposition.signedDifference;
            record.electronSgReconstructedFluxScaled =
                electronSgDecomposition.reconstructedFlux / continuityScale;
            record.electronSgStableFluxScaled =
                electronSgDecomposition.stableFactorizedFlux / continuityScale;
            record.electronSgHighPrecisionReferenceFluxScaled =
                electronSgDecomposition.highPrecisionReferenceFlux /
                continuityScale;
            record.electronSgHighPrecisionReferenceTermScaleScaled =
                electronSgDecomposition.highPrecisionReferenceTermScale /
                continuityScale;
            record.electronSgLogLeftOverRight =
                electronSgDecomposition.logLeftOverRight;
            record.electronSgRightFactorFluxScaled =
                electronSgDecomposition.coef *
                electronSgDecomposition.rightTerm / continuityScale;
            record.electronSgPhin0Relative_V = phin_i;
            record.electronSgPhin1Relative_V = phin_j;
            record.electronQfReference0_V = electronReference_i;
            record.electronQfReference1_V = electronReference_j;
            record.electronSgCancellationCondition =
                electronSgDecomposition.cancellationCondition;
        }
        record.electronParticleLineFluxPerInternalCouple_per_m_s =
            nFluxPerInternalCouple * physicalLineFluxFactor;
        record.holeParticleLineFluxPerInternalCouple_per_m_s =
            pFluxPerInternalCouple * physicalLineFluxFactor;
        edges.push_back(record);
    }

    return edges;
}

std::vector<CoupledDDElectronTransportFactorDiagnostic>
CoupledDDAssembler::electronTransportFactorDiagnostics(
    const VectorXd& baseline,
    const VectorXd& replacement,
    const CoupledDDBoundaryConditions& bcs) const
{
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (baseline.size() != 3 * N || replacement.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportFactorDiagnostics: vector size mismatch.");
    }
    if (usesFermiDirac_) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportFactorDiagnostics: "
            "M16 factorization currently requires Boltzmann statistics.");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const VectorXd baselinePsi = baseline.segment(psiOffset(), N) * potentialScale;
    const VectorXd replacementPsi =
        replacement.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, baselinePsi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    const VectorXd baselineN = electronDensity(baseline);
    const VectorXd baselineP = holeDensity(baseline);
    const VectorXd replacementN = electronDensity(replacement);
    const VectorXd replacementP = holeDensity(replacement);

    auto physicalElectronQuasiFermi = [&](const VectorXd& packed) {
        VectorXd result = packed.segment(phinOffset(), N) * potentialScale;
        for (int i = 0; i < N; ++i) {
            result(i) = referencedValueRelativeTo(
                electronQuasiFermiReferenceAt(static_cast<Index>(i)),
                result(i), 0.0);
        }
        return result;
    };
    const VectorXd baselinePhin = physicalElectronQuasiFermi(baseline);
    const VectorXd replacementPhin = physicalElectronQuasiFermi(replacement);

    const auto baselineTerms =
        carrierContinuityEquationTermDiagnostics(baseline, bcs);
    const auto replacementTerms =
        carrierContinuityEquationTermDiagnostics(replacement, bcs);
    std::vector<CoupledDDElectronTransportFactorDiagnostic> rows;
    rows.reserve(static_cast<std::size_t>(16 * N));
    for (int mask = 0; mask < 16; ++mask) {
        if (mask == 0 || mask == 15) {
            const auto& endpoint = mask == 0 ? baselineTerms : replacementTerms;
            for (Index node = 0; node < Nidx; ++node)
                rows.push_back({mask, node, endpoint[node].electronFlux});
            continue;
        }

        const bool mobilityStateReplacement = (mask & 1) != 0;
        const bool mobilityDriveReplacement = (mask & 2) != 0;
        const bool bernoulliReplacement = (mask & 4) != 0;
        const bool populationReplacement = (mask & 8) != 0;
        const VectorXd& mobilityPsi = mobilityStateReplacement
            ? replacementPsi : baselinePsi;
        const VectorXd& mobilityN = mobilityStateReplacement
            ? replacementN : baselineN;
        const VectorXd& mobilityP = mobilityStateReplacement
            ? replacementP : baselineP;
        const VectorXd& bernoulliPsi = bernoulliReplacement
            ? replacementPsi : baselinePsi;
        const VectorXd& population = populationReplacement
            ? replacementN : baselineN;
        const VectorXd& mobilityPhin = mobilityDriveReplacement
            ? replacementPhin : baselinePhin;
        VectorXd nodeFlux = VectorXd::Zero(N);
        for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
            const Edge& edge = mesh_.getEdge(edgeId);
            const Real length = edge.length;
            if (length <= 1.0e-30)
                continue;
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            const Real electricField =
                std::abs((mobilityPsi(j) - mobilityPsi(i)) / length) * fieldFactor;
            const Real mobilityField = qfMobilityEnabled_
                  ? std::abs((mobilityPhin(j) - mobilityPhin(i)) / length)
                        * fieldFactor
                  : electricField;
            const detail::EdgeMobilityCarrierState mobilityState{
                mobilityN(i), mobilityN(j), mobilityP(i), mobilityP(j), &mobilityN, &mobilityP, &mobilityPhin, nullptr};
            const Real mobility = detail::edgeMobility(
                edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
                CarrierType::Electron, mobilityField, &mobilityConfig_,
                &mobilityPsi, &mobilityState);
            if (!(mobility > 0.0))
                continue;
            const Real coefficient =
                mobility * Vt_ * fieldFactor * couple_[edgeId] / length;
            const Real transportPsi0 =
                electronTransportPotential(edge.n0, bernoulliPsi(i));
            const Real transportPsi1 =
                electronTransportPotential(edge.n1, bernoulliPsi(j));
            const Real flux = highPrecisionMixedElectronSgFlux(
                ni_[edge.n0], ni_[edge.n1], transportPsi0, transportPsi1,
                population(i), population(j), Vt_, coefficient, bgnEnabled_);
            nodeFlux(i) += flux;
            nodeFlux(j) -= flux;
        }
        nodeFlux /= continuityScale;
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            nodeFlux(static_cast<int>(node)) = 0.0;
        }
        for (Index node = 0; node < Nidx; ++node)
            rows.push_back({mask, node, nodeFlux(static_cast<int>(node))});
    }
    return rows;
}

CoupledDDElectronTransportSecantFactorEvaluation
CoupledDDAssembler::electronTransportSecantFactorDiagnostics(
    const VectorXd& baseline,
    const VectorXd& replacement,
    const CoupledDDBoundaryConditions& bcs) const
{
    const Index nodeCount = mesh_.numNodes();
    const int N = static_cast<int>(nodeCount);
    if (baseline.size() != 3 * N || replacement.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportSecantFactorDiagnostics: "
            "vector size mismatch.");
    }
    if (usesFermiDirac_) {
        throw std::invalid_argument(
            "CoupledDDAssembler::electronTransportSecantFactorDiagnostics: "
            "M17 factorization currently requires Boltzmann statistics.");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const VectorXd baselinePsi = baseline.segment(psiOffset(), N) * potentialScale;
    const VectorXd replacementPsi =
        replacement.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, baselinePsi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    const VectorXd baselineN = electronDensity(baseline);
    const VectorXd baselineP = holeDensity(baseline);
    const VectorXd replacementN = electronDensity(replacement);
    const VectorXd replacementP = holeDensity(replacement);

    auto physicalElectronQuasiFermi = [&](const VectorXd& packed) {
        VectorXd result = packed.segment(phinOffset(), N) * potentialScale;
        for (int node = 0; node < N; ++node) {
            result(node) = referencedValueRelativeTo(
                electronQuasiFermiReferenceAt(static_cast<Index>(node)),
                result(node), 0.0);
        }
        return result;
    };
    const VectorXd baselinePhinIncrement =
        baseline.segment(phinOffset(), N) * potentialScale;
    const VectorXd replacementPhinIncrement =
        replacement.segment(phinOffset(), N) * potentialScale;
    const VectorXd baselinePhin = physicalElectronQuasiFermi(baseline);
    const VectorXd replacementPhin = physicalElectronQuasiFermi(replacement);

    struct EdgeFactors {
        Real mobility = 0.0;
        Real conductance = 0.0;
        Real logImbalance = 0.0;
        Real productionFlux = 0.0;
    };
    auto buildEdgeFactors = [&](Index edgeId,
                                const VectorXd& psi,
                                const VectorXd& phinIncrement,
                                const VectorXd& n,
                                const VectorXd& p) {
        const Edge& edge = mesh_.getEdge(edgeId);
        if (!(edge.length > 1.0e-30))
            return EdgeFactors{};
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real electricField =
            std::abs((psi(j) - psi(i)) / edge.length) * fieldFactor;
        const Real phin0 = phinIncrement(i);
        const Real electronReference0 =
            electronQuasiFermiReferenceAt(edge.n0);
        const Real electronReference1 =
            electronQuasiFermiReferenceAt(edge.n1);
        const Real phin1 = referencedValueRelativeTo(
            electronReference1, phinIncrement(j), electronReference0);
        const Real mobilityField = qfMobilityEnabled_
              ? std::abs((phin1 - phin0) / edge.length) * fieldFactor
              : electricField;
        VectorXd physicalPhin=phinIncrement;for(int k=0;k<N;++k)physicalPhin(k)+=electronQuasiFermiReferenceAt(k);
        const detail::EdgeMobilityCarrierState mobilityState{
            n(i), n(j), p(i), p(j), &n, &p, &physicalPhin, nullptr};
        const Real mobility = detail::edgeMobility(
            edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
            CarrierType::Electron, mobilityField, &mobilityConfig_, &psi,
            &mobilityState);
        const Real electronPsi0 =
            electronTransportPotential(edge.n0, psi(i)) - electronReference0;
        const Real electronPsi1 =
            electronTransportPotential(edge.n1, psi(j)) - electronReference0;
        const Real geometryFactor =
            fieldFactor * couple_[edgeId] / edge.length;
        const ElectronSgSecantFactors secant =
            highPrecisionElectronSgSecantFactors(
                ni_[edge.n0], ni_[edge.n1],
                electronPsi0, electronPsi1, phin0, phin1, Vt_,
                geometryFactor, bgnEnabled_);
        return EdgeFactors{
            mobility, secant.conductance, secant.logImbalance, 0.0};
    };

    std::vector<EdgeFactors> baselineEdges(mesh_.numEdges());
    std::vector<EdgeFactors> replacementEdges(mesh_.numEdges());
    for (Index edge = 0; edge < mesh_.numEdges(); ++edge) {
        baselineEdges[edge] = buildEdgeFactors(
            edge, baselinePsi, baselinePhinIncrement, baselineN, baselineP);
        replacementEdges[edge] = buildEdgeFactors(
            edge, replacementPsi, replacementPhinIncrement,
            replacementN, replacementP);
    }
    // Endpoint edge fluxes come from the production SG diagnostic itself.
    // Reusing that path preserves its local quasi-Fermi reference arithmetic
    // and makes edge-to-node endpoint closure authoritative.
    const auto baselineProductionEdges = sgEdgeFluxDiagnostics(baseline, bcs);
    const auto replacementProductionEdges =
        sgEdgeFluxDiagnostics(replacement, bcs);
    for (const auto& edge : baselineProductionEdges) {
        baselineEdges[edge.edgeId].productionFlux =
            edge.electronFlux * continuityScale;
    }
    for (const auto& edge : replacementProductionEdges) {
        replacementEdges[edge.edgeId].productionFlux =
            edge.electronFlux * continuityScale;
    }

    const auto baselineTerms =
        carrierContinuityEquationTermDiagnostics(baseline, bcs);
    const auto replacementTerms =
        carrierContinuityEquationTermDiagnostics(replacement, bcs);
    CoupledDDElectronTransportSecantFactorEvaluation evaluation;
    evaluation.nodes.reserve(static_cast<std::size_t>(8 * N));
    evaluation.edges.reserve(
        static_cast<std::size_t>(8 * mesh_.numEdges()));
    for (int mask = 0; mask < 8; ++mask) {
        VectorXd nodeFlux = VectorXd::Zero(N);
        for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
            const Edge& edge = mesh_.getEdge(edgeId);
            const EdgeFactors& mobilitySource = (mask & 1) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const EdgeFactors& conductanceSource = (mask & 2) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const EdgeFactors& imbalanceSource = (mask & 4) != 0
                ? replacementEdges[edgeId] : baselineEdges[edgeId];
            const Real flux = mask == 0
                ? baselineEdges[edgeId].productionFlux
                : mask == 7
                  ? replacementEdges[edgeId].productionFlux
                  : mobilitySource.mobility * conductanceSource.conductance
                        * imbalanceSource.logImbalance;
            nodeFlux(static_cast<int>(edge.n0)) += flux;
            nodeFlux(static_cast<int>(edge.n1)) -= flux;
            evaluation.edges.push_back({
                mask, edgeId, edge.n0, edge.n1, flux / continuityScale,
                bcs.phin.find(edge.n0) != bcs.phin.end(),
                bcs.phin.find(edge.n1) != bcs.phin.end(),
            });
        }
        nodeFlux /= continuityScale;
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            nodeFlux(static_cast<int>(node)) = 0.0;
        }
        if (mask == 0 || mask == 7) {
            const auto& endpoint = mask == 0 ? baselineTerms : replacementTerms;
            for (Index node = 0; node < nodeCount; ++node) {
                evaluation.nodes.push_back(
                    {mask, node, endpoint[node].electronFlux});
            }
        } else {
            for (Index node = 0; node < nodeCount; ++node) {
                evaluation.nodes.push_back(
                    {mask, node, nodeFlux(static_cast<int>(node))});
            }
        }
    }
    return evaluation;
}

std::vector<CoupledDDTransportEdgeJacobianDiagnostic>
CoupledDDAssembler::transportEdgeJacobianDiagnostics(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real physicalFiniteDifferenceStep_V) const
{
    if (mobilityConfig_.edgeAveraging == "element_box_phumob" ||
        usesMasettiElementHighField(mobilityConfig_))
        throw std::invalid_argument("Use the full Newton Jv probe for box mobility Jacobians with adjacent vertex columns.");
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N)
        throw std::invalid_argument(
            "CoupledDDAssembler::transportEdgeJacobianDiagnostics: vector size mismatch.");
    if (!(physicalFiniteDifferenceStep_V > 0.0))
        throw std::invalid_argument(
            "CoupledDDAssembler::transportEdgeJacobianDiagnostics: finite-difference step must be positive.");

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real continuityScale = scaling_.enabled
        ? scaling_.C0 * scaling_.D0 : 1.0;
    const Real derivativeScale = scaling_.enabled
        ? scaling_.V0 / continuityScale : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    const VectorXd n = electronDensity(x);
    const VectorXd p = holeDensity(x);
    const bool qfMobility = qfMobilityEnabled_;

    auto isConstrained = [&](CarrierType carrier, Index node) {
        return carrier == CarrierType::Electron
            ? bcs.phin.find(node) != bcs.phin.end()
            : bcs.phip.find(node) != bcs.phip.end();
    };

    std::vector<CoupledDDTransportEdgeJacobianDiagnostic> records;
    records.reserve(static_cast<std::size_t>(mesh_.numEdges()) * 8);
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        const Edge& edge = mesh_.getEdge(edgeId);
        const Real h = edge.length;
        if (h <= 1.0e-30 || couple_[edgeId] <= 0.0)
            continue;
        const Index nodes[2] = {edge.n0, edge.n1};
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const Real psi0 = psi(i);
        const Real psi1 = psi(j);
        const Real electricField = std::abs((psi1 - psi0) / h) * fieldFactor;

        for (const CarrierType carrier : {CarrierType::Electron, CarrierType::Hole}) {
            const bool electron = carrier == CarrierType::Electron;
            const int qfpOffset = electron ? phinOffset() : phipOffset();
            const Real qfpReference = electron
                ? electronQuasiFermiReferenceAt(edge.n0)
                : holeQuasiFermiReferenceAt(edge.n0);
            const Real qfpReference1 = electron
                ? electronQuasiFermiReferenceAt(edge.n1)
                : holeQuasiFermiReferenceAt(edge.n1);
            const Real qfp0 = x(qfpOffset + i) * potentialScale;
            const Real qfp1 = referencedValueRelativeTo(
                qfpReference1, x(qfpOffset + j) * potentialScale,
                qfpReference);
            const Real qfpField = std::abs((qfp1 - qfp0) / h) * fieldFactor;
            const Real drive = qfMobility ? qfpField : electricField;
            auto mobilityAt = [&](Real endpoint0, Real endpoint1) {
                const Real localQfpField =
                    std::abs((endpoint1 - endpoint0) / h) * fieldFactor;
                const Real localDrive = qfMobility ? localQfpField : electricField;
                VectorXd localN = n, localP = p;
                if (mobilityDependsOnCarrierDensity(mobilityConfig_)) {
                    for (int endpoint = 0; endpoint < 2; ++endpoint) {
                        const Index node = nodes[endpoint];
                        const Real qfp = qfpReference + (endpoint == 0 ? endpoint0 : endpoint1);
                        if (electron)
                            localN(node) = vela::electronDensity(niElectron_[node], Nc_[node],
                                psi(node), qfp, Vt_, carrierStatisticsModel_);
                        else
                            localP(node) = vela::holeDensity(niHole_[node], Nv_[node],
                                psi(node), qfp, Vt_, carrierStatisticsModel_);
                    }
                }
                const std::function<Real(Index)> cellDrive = [&](Index cellId) {
                    return detail::localHighFieldMagnitude(mesh_, mesh_.getCell(cellId),
                        [&](Index node) {
                            if (node == edge.n0)
                                return endpoint0;
                            if (node == edge.n1)
                                return endpoint1;
                            const Real reference = electron
                                ? electronQuasiFermiReferenceAt(node)
                                : holeQuasiFermiReferenceAt(node);
                            return referencedValueRelativeTo(reference,
                                x(qfpOffset + node) * potentialScale, qfpReference);
                        }, fieldFactor);
                };
                const detail::EdgeMobilityCarrierState populations{
                    localN(i), localN(j), localP(i), localP(j),
                    &localN, &localP, nullptr, nullptr, &cellDrive};
                return detail::edgeMobility(
                    edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, edgeId,
                    carrier, localDrive, &mobilityConfig_, &psi, &populations);
            };
            const Real mobility = mobilityAt(qfp0, qfp1);
            if (mobility <= 0.0)
                continue;
            auto fluxAt = [&](Real endpoint0, Real endpoint1, Real localMobility) {
                const Real coef =
                    localMobility * Vt_ * fieldFactor * couple_[edgeId] / h;
                if (electron) {
                    return sgElectronBoltzmannContinuityFlux(
                        niElectron_[edge.n0], niElectron_[edge.n1],
                        psi0 - qfpReference, psi1 - qfpReference,
                        endpoint0, endpoint1, Vt_, coef,
                        SGBoltzmannFluxPolicy{
                            bgnEnabled_, compensatedEqualNiFlux_});
                }
                return sgHoleBoltzmannContinuityFlux(
                    niHole_[edge.n0], niHole_[edge.n1],
                    psi0 - qfpReference, psi1 - qfpReference,
                    endpoint0, endpoint1, Vt_, coef,
                    SGBoltzmannFluxPolicy{
                        bgnEnabled_, compensatedEqualNiFlux_});
            };

            const Real coefficient =
                mobility * Vt_ * fieldFactor * couple_[edgeId] / h;
            const Real eta = electron
                ? (psi1 - psi0) / Vt_ + std::log((electron ? niElectron_ : niHole_)[edge.n1] / (electron ? niElectron_ : niHole_)[edge.n0])
                : (psi1 - psi0) / Vt_ + std::log((electron ? niElectron_ : niHole_)[edge.n0] / (electron ? niElectron_ : niHole_)[edge.n1]);
            const Real bPlus = bernoulli(eta);
            const Real bMinus = bernoulli(-eta);
            const Real density0 = electron
                ? (electron ? niElectron_ : niHole_)[edge.n0] * limitedExp((psi0 - qfpReference - qfp0) / Vt_)
                : (electron ? niElectron_ : niHole_)[edge.n0] * limitedExp((qfp0 - (psi0 - qfpReference)) / Vt_);
            const Real density1 = electron
                ? (electron ? niElectron_ : niHole_)[edge.n1] * limitedExp((psi1 - qfpReference - qfp1) / Vt_)
                : (electron ? niElectron_ : niHole_)[edge.n1] * limitedExp((qfp1 - (psi1 - qfpReference)) / Vt_);
            const Real flux = fluxAt(qfp0, qfp1, mobility);

            for (int columnEndpoint = 0; columnEndpoint < 2; ++columnEndpoint) {
                Real plus0 = qfp0;
                Real plus1 = qfp1;
                Real minus0 = qfp0;
                Real minus1 = qfp1;
                if (columnEndpoint == 0) {
                    plus0 += physicalFiniteDifferenceStep_V;
                    minus0 -= physicalFiniteDifferenceStep_V;
                } else {
                    plus1 += physicalFiniteDifferenceStep_V;
                    minus1 -= physicalFiniteDifferenceStep_V;
                }
                const Real mobilityPlus = mobilityAt(plus0, plus1);
                const Real mobilityMinus = mobilityAt(minus0, minus1);
                const Real liveDerivative =
                    (fluxAt(plus0, plus1, mobilityPlus)
                     - fluxAt(minus0, minus1, mobilityMinus))
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real frozenDerivative =
                    (fluxAt(plus0, plus1, mobility)
                     - fluxAt(minus0, minus1, mobility))
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real mobilityDerivative =
                    (mobilityPlus - mobilityMinus)
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real drivePlus = qfMobility
                    ? std::abs((plus1 - plus0) / h) * fieldFactor : electricField;
                const Real driveMinus = qfMobility
                    ? std::abs((minus1 - minus0) / h) * fieldFactor : electricField;
                const Real driveDerivative =
                    (drivePlus - driveMinus)
                    / (2.0 * physicalFiniteDifferenceStep_V);
                const Real productionDerivative = electron
                    ? (columnEndpoint == 0
                        ? coefficient * bMinus * (-density0 / Vt_)
                        : coefficient * bPlus * (density1 / Vt_))
                    : (columnEndpoint == 0
                        ? coefficient * bPlus * (density0 / Vt_)
                        : coefficient * bMinus * (-density1 / Vt_));

                for (int rowEndpoint = 0; rowEndpoint < 2; ++rowEndpoint) {
                    const Real rowSign = rowEndpoint == 0 ? 1.0 : -1.0;
                    const bool rowConstrained = isConstrained(carrier, nodes[rowEndpoint]);
                    const bool columnConstrained =
                        isConstrained(carrier, nodes[columnEndpoint]);
                    CoupledDDTransportEdgeJacobianDiagnostic record;
                    record.edgeId = edgeId;
                    record.carrier = electron ? "electron" : "hole";
                    record.node0 = edge.n0;
                    record.node1 = edge.n1;
                    record.rowNode = nodes[rowEndpoint];
                    record.columnNode = nodes[columnEndpoint];
                    record.rowEndpoint = rowEndpoint;
                    record.columnEndpoint = columnEndpoint;
                    record.lengthInternal = h;
                    record.coupleInternal = couple_[edgeId];
                    record.qfpDriveInternal = drive;
                    record.dQfpDriveDColumnInternal = driveDerivative;
                    record.mobilityInternal = mobility;
                    record.dMobilityDColumnInternal = mobilityDerivative;
                    record.bernoulliNode0 = electron ? bMinus : bPlus;
                    record.bernoulliNode1 = electron ? bPlus : bMinus;
                    record.carrierDensityNode0Internal = density0;
                    record.carrierDensityNode1Internal = density1;
                    record.fluxPhysical = flux;
                    record.fluxScaled = flux / continuityScale;
                    record.rowSign = rowSign;
                    record.productionFrozenMobilityDerivativePhysical =
                        productionDerivative;
                    record.frozenMobilityFiniteDifferenceDerivativePhysical =
                        frozenDerivative;
                    record.liveMobilityFiniteDifferenceDerivativePhysical =
                        liveDerivative;
                    record.mobilityResponseDerivativePhysical =
                        flux / mobility * mobilityDerivative;
                    record.liveMinusFrozenFiniteDifferenceDerivativePhysical =
                        liveDerivative - frozenDerivative;
                    // The Bernoulli argument contains psi and effective-ni but
                    // no same-carrier QFP.  Its QFP-column derivative is exactly zero.
                    record.bernoulliQfpDerivativePhysical = 0.0;
                    record.carrierPopulationDerivativePhysical =
                        productionDerivative;
                    record.productionRowDerivativeScaled =
                        rowSign * productionDerivative * derivativeScale;
                    record.liveMobilityRowDerivativeScaled =
                        rowSign * liveDerivative * derivativeScale;
                    record.rowConstrained = rowConstrained;
                    record.columnConstrained = columnConstrained;
                    record.contactEliminatedProductionEdgeDerivative =
                        rowConstrained ? 0.0 : record.productionRowDerivativeScaled;
                    record.contactIdentityEntry =
                        rowConstrained && record.rowNode == record.columnNode ? 1.0 : 0.0;
                    records.push_back(std::move(record));
                }
            }
        }
    }
    return records;
}

VectorXd CoupledDDAssembler::impactIonizationSourceResidual(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    if(auto runtime=coupledStateRuntime())return runtime->avalancheResidual(x,bcs);
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceResidual: vector size mismatch.");
    }

    VectorXd source = VectorXd::Zero(3 * N);
    const auto terms = carrierContinuityTermDiagnostics(x, bcs);
    for (int node = 0; node < N; ++node) {
        source(phinOffset() + node) =
            terms[static_cast<std::size_t>(node)].electronImpact;
        source(phipOffset() + node) =
            terms[static_cast<std::size_t>(node)].holeImpact;
    }
    return source;
}

CoupledDDAssembler::NodeRecombinationDifferential
CoupledDDAssembler::nodeRecombinationDifferential(Index i,const VectorXd& x,Real nValue,Real pValue,
                                                  bool populationColumns) const
{
    NodeRecombinationDifferential result;
    if (!recombinationNodes_[i]) return result;
    const Real ni=ni_[i];
    if (ni<=0. || (!recombination_.srhEnabled() && !recombination_.augerEnabled())) return result;
    const Real potentialScale=scaling_.enabled?scaling_.V0:1.;
    const Real electronReference=electronQuasiFermiReferenceAt(i),holeReference=holeQuasiFermiReferenceAt(i);
    const Real electronIncrement=x(phinOffset()+i)*potentialScale,holeIncrement=x(phipOffset()+i)*potentialScale;
    const Real psiRelativeN=x(psiOffset()+i)*potentialScale-electronReference;
    const Real psiRelativeP=x(psiOffset()+i)*potentialScale-holeReference;
    const Real dnDeta=electronDensityDerivativeEtaAt(i,psiRelativeN,electronIncrement);
    const Real dpDeta=holeDensityDerivativeEta(niHole_[i],Nv_[i],psiRelativeP,holeIncrement,Vt_,carrierStatisticsModel_);
    const Real dni_dpsi=dnDeta/Vt_,dni_dphin=-dnDeta/Vt_,dpi_dpsi=-dpDeta/Vt_,dpi_dphip=dpDeta/Vt_;
    const Real dPhi = referencedDifference(
        electronReference, electronIncrement,
        holeReference, holeIncrement);
    const Real nSrh = electronSrhDensityAt(
        i, psiRelativeN, electronIncrement);
    const Real dnSrhDeta = electronSrhDensityDerivativeEtaAt(
        i, psiRelativeN, electronIncrement);
    const Real dopingConcentration =
        recombination_.srhDopingConcentration(
            doping_.donors(i), doping_.acceptors(i));

    const GeneralizedSrhCarrierState srhState =
        generalizedSrhCarrierState(
            nSrh, pValue, ni, Nc_[i], Nv_[i], dPhi, Vt_,
            carrierStatisticsModel_);
    const GeneralizedSrhCarrierState augerState =
        std::bit_cast<std::uint64_t>(nSrh) ==
            std::bit_cast<std::uint64_t>(nValue)
        ? srhState : generalizedSrhCarrierState(
            nValue, pValue, ni, Nc_[i], Nv_[i], dPhi, Vt_,
            carrierStatisticsModel_);

    const auto degeneracyDerivativeEta = [&](Real density,
                                              Real densityDerivativeEta,
                                              Real degeneracy) {
        if (!usesFermiDirac_ || !(density > 0.0))
            return Real{0.0};
        return degeneracy * (densityDerivativeEta / density - 1.0);
    };
    const Real dSrhGammaNDeta = degeneracyDerivativeEta(
        nSrh, dnSrhDeta, srhState.electronDegeneracy);
    const Real dAugerGammaNDeta = degeneracyDerivativeEta(
        nValue, dnDeta, augerState.electronDegeneracy);
    const Real dGammaPDeta = degeneracyDerivativeEta(
        pValue, dpDeta, srhState.holeDegeneracy);

    const Real dnTransport[3] = {
        dni_dpsi, dni_dphin, Real{0.0}};
    const Real dnSrh[3] = {
        dnSrhDeta / Vt_, -dnSrhDeta / Vt_, Real{0.0}};
    const Real dp[3] = {
        dpi_dpsi, Real{0.0}, dpi_dphip};
    const Real dGammaNSrh[3] = {
        dSrhGammaNDeta / Vt_, -dSrhGammaNDeta / Vt_, Real{0.0}};
    const Real dGammaNAuger[3] = {
        dAugerGammaNDeta / Vt_, -dAugerGammaNDeta / Vt_, Real{0.0}};
    const Real dGammaP[3] = {
        -dGammaPDeta / Vt_, Real{0.0}, dGammaPDeta / Vt_};
    const Real dNormalizedSplitting[3] = {
        Real{0.0}, -1.0 / Vt_, 1.0 / Vt_};

    const auto logDegeneracyDerivativeEta=[&](Real density,Real slope) {
        return usesFermiDirac_ && density>0.?slope/density-1.:0.;
    };
    const Real lnN=logDegeneracyDerivativeEta(nSrh,dnSrhDeta)/Vt_;
    const Real lnA=logDegeneracyDerivativeEta(nValue,dnDeta)/Vt_;
    const Real lnP=logDegeneracyDerivativeEta(pValue,dpDeta)/Vt_;
    const Real dLogGammaNSrh[3]={lnN,-lnN,0.};
    const Real dLogGammaNAuger[3]={lnA,-lnA,0.};
    const Real dLogGammaP[3]={-lnP,0.,lnP};
    const auto excessDerivative = [&](const GeneralizedSrhCarrierState& state,
        Real dLogN,Real dLogP,Real dSplitting) {
        return generalizedSrhExcessDirectionalDerivative(state,dLogN,dLogP,dSplitting);
    };

    const auto srhDerivatives =
        recombination_.srhRateGeneralizedDerivativesFromExcessProduct(
            srhState.excessProduct, nSrh, pValue, ni, ni,
            srhState.electronDegeneracy,
            srhState.holeDegeneracy,
            dopingConcentration);
    const auto classicalAuger=classicalAugerProduct(nValue,pValue,ni);
    const Real augerExcessProduct =
        recombination_.usesClassicalAugerExcessProduct()
        ? classicalAuger.value
        : augerState.excessProduct;
    const auto augerDerivatives =
        recombination_.augerRateDerivativesFromExcessProduct(
            augerExcessProduct, nValue, pValue);
    const Real recombinationRate = nodeRecombinationRate(i,nValue,nSrh,pValue,dPhi,&srhState,&augerState);
    if (populationColumns) {
        // Fixed Boltzmann band parameters and no quantum correction:
        // d(np-ni^2)/dn=p and d(np-ni^2)/dp=n.
        const Real srhProductN=pValue*(nSrh/nValue);
        const Real augerProductN=recombination_.usesClassicalAugerExcessProduct()
            ? classicalAuger.dN : pValue;
        const Real augerProductP=recombination_.usesClassicalAugerExcessProduct()
            ? classicalAuger.dP : nValue;
        if (recombination_.srhEnabled()) {
            result.derivative[1]=srhDerivatives.dRateDn*(nSrh/nValue)+
                srhDerivatives.dRateDExcess*srhProductN;
            result.derivative[2]=srhDerivatives.dRateDp+srhDerivatives.dRateDExcess*nSrh;
        }
        if (recombination_.augerEnabled()) {
            result.derivative[1]+=augerDerivatives.dRateDn+augerDerivatives.dRateDExcess*augerProductN;
            result.derivative[2]+=augerDerivatives.dRateDp+augerDerivatives.dRateDExcess*augerProductP;
        }
        result.rate=recombinationRate;
        return result;
    }
    for (int k = 0; k < 3; ++k) {
        Real derivative = 0.0;
        if (recombination_.srhEnabled()) {
            const Real dExcess = excessDerivative(
                srhState, dLogGammaNSrh[k], dLogGammaP[k],
                dNormalizedSplitting[k]);
            derivative += srhDerivatives.dRateDn * dnSrh[k]
                + srhDerivatives.dRateDp * dp[k]
                + (srhDerivatives.dRateDExcess == 0. ? 0. : srhDerivatives.dRateDExcess * dExcess)
                + srhDerivatives.dRateDElectronDegeneracy *
                    dGammaNSrh[k]
                + srhDerivatives.dRateDHoleDegeneracy * dGammaP[k];
        }
        if (recombination_.augerEnabled()) {
            const Real dExcess =
                recombination_.usesClassicalAugerExcessProduct()
                ? classicalAuger.dN * dnTransport[k] + classicalAuger.dP * dp[k]
                : excessDerivative(
                    augerState, dLogGammaNAuger[k], dLogGammaP[k],
                    dNormalizedSplitting[k]);
            derivative += augerDerivatives.dRateDn * dnTransport[k]
                + augerDerivatives.dRateDp * dp[k]
                + (augerDerivatives.dRateDExcess == 0. ? 0. : augerDerivatives.dRateDExcess * dExcess);
        }
        result.derivative[k]=derivative;
    }
    result.rate=recombinationRate;
    return result;

}

SparseMatrixd CoupledDDAssembler::recombinationSourceJacobian(
    const VectorXd& x,const CoupledDDBoundaryConditions& bcs) const
{
    const int N=mesh_.numNodes();
    if(x.size()!=3*N) throw std::invalid_argument("Recombination source Jacobian state size mismatch");
    const auto n=electronDensity(x),p=holeDensity(x);
    const Real factor=(scaling_.enabled?scaling_.unitSystem.continuitySourceIntegralFactor():1.)*
        (scaling_.enabled?scaling_.V0/(scaling_.C0*scaling_.D0):1.);
    std::vector<Eigen::Triplet<double>> entries;
    for(int i=0;i<N;++i) {
        const auto source=nodeRecombinationDifferential(i,x,n[i],p[i]);
        for(int k=0;k<3;++k) {
            const Real value=source.derivative[k]*recombinationVol_[i]*factor;
            if(value==0.) continue;
            if(!bcs.phin.contains(i)) entries.emplace_back(phinOffset()+i,k*N+i,value);
            if(!bcs.phip.contains(i)) entries.emplace_back(phipOffset()+i,k*N+i,value);
        }
    }
    SparseMatrixd result(3*N,3*N);result.setFromTriplets(entries.begin(),entries.end());return result;
}

SparseMatrixd CoupledDDAssembler::impactIonizationSourceJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs) const
{
    if(auto runtime=coupledStateRuntime())return runtime->avalancheJacobian(x,bcs);
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceJacobian: vector size mismatch.");
    }
    refreshIalMobility(x);
    if (!impactIonizationEnabled_ ||
        !detail::usesElementLocalAvalancheSource(impactIonizationConfig_)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceJacobian requires the "
            "element_edge_sg_gss_laux avalanche source.");
    }
    if (surfaceMobilityEnabled_) {
        throw std::invalid_argument(
            "element-edge source-only Jacobian does not support surface mobility");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor() : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    VectorXd phin = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phip = x.segment(phipOffset(), N) * potentialScale;
    for (int i = 0; i < N; ++i) {
        phin(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(static_cast<Index>(i)), phin(i), 0.0);
        phip(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(static_cast<Index>(i)), phip(i), 0.0);
    }
    const auto& cellEdges = cellEdges_;

    std::vector<bool> constrainedRows(static_cast<std::size_t>(3 * N), false);
    for (const auto& [node, value] : bcs.phin) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(
            phinOffset() + static_cast<int>(node))] = true;
    }
    for (const auto& [node, value] : bcs.phip) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(
            phipOffset() + static_cast<int>(node))] = true;
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<std::size_t>(mesh_.numCells()) * 54);
    const Real derivativeScale = scaling_.enabled
        ? scaling_.V0 / (scaling_.C0 * scaling_.D0) : 1.0;

    for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
        const Cell& cell = mesh_.getCell(cellId);
        std::array<detail::Tri3LocalForwardDual, 3> localPsi{};
        std::array<detail::Tri3LocalForwardDual, 3> localPhin{};
        std::array<detail::Tri3LocalForwardDual, 3> localPhip{};
        std::array<detail::Tri3LocalForwardDual, 3> localElectronDensity{};
        std::array<detail::Tri3LocalForwardDual, 3> localHoleDensity{};
        std::array<Real, 3> localIntrinsicDensity{};
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            const Index node = cell.node_ids[localNode];
            const int nodeIndex = static_cast<int>(node);
            localPsi[localNode] = detail::Tri3LocalForwardDual::variable(
                psi(nodeIndex), localNode);
            localPhin[localNode] = detail::Tri3LocalForwardDual::variable(
                phin(nodeIndex), 3 + localNode);
            localPhip[localNode] = detail::Tri3LocalForwardDual::variable(
                phip(nodeIndex), 6 + localNode);
            localIntrinsicDensity[localNode] = ni_[node];
            localElectronDensity[localNode] =
                detail::Tri3LocalForwardDual(niElectron_[node]) * detail::localAdLimitedExp(
                    (localPsi[localNode] - localPhin[localNode]) /
                    detail::Tri3LocalForwardDual(Vt_));
            localHoleDensity[localNode] =
                detail::Tri3LocalForwardDual(niHole_[node]) * detail::localAdLimitedExp(
                    (localPhip[localNode] - localPsi[localNode]) /
                    detail::Tri3LocalForwardDual(Vt_));
        }
        const auto sources =
            detail::elementLocalAvalancheSourceIntegrals<
                detail::Tri3LocalForwardDual>(
                impactIonizationConfig_, mobilityConfig_, *mobility_,
                cellEdges.at(static_cast<std::size_t>(cellId)), mesh_, doping_,
                cellMaterials_, cellId, localPsi, localPhin, localPhip,
                localElectronDensity, localHoleDensity, localIntrinsicDensity,
                Vt_, fieldFactor);

        for (int localRow = 0; localRow < 3; ++localRow) {
            const int rowNode = static_cast<int>(
                cell.node_ids[static_cast<std::size_t>(localRow)]);
            for (std::size_t localDof = 0;
                 localDof < detail::Tri3LocalPotentialDofCount; ++localDof) {
                const int variableBlock = static_cast<int>(localDof / 3);
                const int localColumn = static_cast<int>(localDof % 3);
                const int columnNode = static_cast<int>(
                    cell.node_ids[static_cast<std::size_t>(localColumn)]);
                const int columnOffset = variableBlock == 0
                    ? psiOffset()
                    : (variableBlock == 1 ? phinOffset() : phipOffset());
                const Real derivative =
                    -sources.combined[static_cast<std::size_t>(localRow)]
                         .derivative[localDof] * sourceIntegralFactor * derivativeScale;
                const int electronRow = phinOffset() + rowNode;
                const int holeRow = phipOffset() + rowNode;
                if (derivative != 0.0 &&
                    !constrainedRows[static_cast<std::size_t>(electronRow)]) {
                    triplets.emplace_back(
                        electronRow, columnOffset + columnNode, derivative);
                }
                if (derivative != 0.0 &&
                    !constrainedRows[static_cast<std::size_t>(holeRow)]) {
                    triplets.emplace_back(
                        holeRow, columnOffset + columnNode, derivative);
                }
            }
        }
    }

    SparseMatrixd jacobian(3 * N, 3 * N);
    jacobian.setFromTriplets(triplets.begin(), triplets.end());
    return jacobian;
}

SparseMatrixd CoupledDDAssembler::impactIonizationSourceFiniteDifferenceJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real relativeStep) const
{
    return impactIonizationSourceFiniteDifferenceJacobianImpl<Real>(
        x, bcs, relativeStep);
}

SparseMatrixd
CoupledDDAssembler::impactIonizationSourceBranchResolvedFiniteDifferenceJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real relativeStep) const
{
    using BranchResolvedScalar =
        boost::multiprecision::number<
            boost::multiprecision::cpp_dec_float<50>,
            boost::multiprecision::et_off>;
    return impactIonizationSourceFiniteDifferenceJacobianImpl<
        BranchResolvedScalar>(x, bcs, relativeStep);
}

template <typename Scalar>
SparseMatrixd
CoupledDDAssembler::impactIonizationSourceFiniteDifferenceJacobianImpl(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real relativeStep) const
{
    const int N = static_cast<int>(mesh_.numNodes());
    if (x.size() != 3 * N) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceFiniteDifferenceJacobianImpl: "
            "vector size mismatch.");
    }
    if (relativeStep <= 0.0 || !std::isfinite(relativeStep)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceFiniteDifferenceJacobianImpl: "
            "step must be positive and finite.");
    }
    if constexpr (!std::is_same_v<Scalar,Real>) {
        if (mobilityConfig_.model=="ialmob")
            throw std::invalid_argument("IALMob avalanche does not support multiprecision source audits");
    }
    refreshIalMobility(x);
    if (!impactIonizationEnabled_ ||
        !detail::usesElementLocalAvalancheSource(impactIonizationConfig_)) {
        throw std::invalid_argument(
            "CoupledDDAssembler::impactIonizationSourceFiniteDifferenceJacobian "
            "requires the element_edge_sg_gss_laux avalanche source.");
    }
    if (surfaceMobilityEnabled_) {
        throw std::invalid_argument(
            "element-edge source-only FD Jacobian does not support surface mobility");
    }

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled
        ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor() : 1.0;
    const Real derivativeScale = scaling_.enabled
        ? scaling_.V0 / (scaling_.C0 * scaling_.D0) : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    VectorXd phin = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phip = x.segment(phipOffset(), N) * potentialScale;
    for (int i = 0; i < N; ++i) {
        phin(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(static_cast<Index>(i)), phin(i), 0.0);
        phip(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(static_cast<Index>(i)), phip(i), 0.0);
    }
    const auto& cellEdges = cellEdges_;

    std::vector<bool> constrainedRows(static_cast<std::size_t>(3 * N), false);
    for (const auto& [node, value] : bcs.phin) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(
            phinOffset() + static_cast<int>(node))] = true;
    }
    for (const auto& [node, value] : bcs.phip) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(
            phipOffset() + static_cast<int>(node))] = true;
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<std::size_t>(mesh_.numCells()) * 54);
    for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
        const Cell& cell = mesh_.getCell(cellId);
        std::array<Scalar, 3> localPsi{};
        std::array<Scalar, 3> localPhin{};
        std::array<Scalar, 3> localPhip{};
        std::array<Real, 3> localIntrinsicDensity{};
        for (std::size_t localNode = 0; localNode < 3; ++localNode) {
            const Index node = cell.node_ids[localNode];
            const int nodeIndex = static_cast<int>(node);
            localPsi[localNode] = psi(nodeIndex);
            localPhin[localNode] = phin(nodeIndex);
            localPhip[localNode] = phip(nodeIndex);
            localIntrinsicDensity[localNode] = ni_[node];
        }
        auto evaluate = [&](const std::array<Scalar, 3>& psiValues,
                            const std::array<Scalar, 3>& phinValues,
                            const std::array<Scalar, 3>& phipValues) {
            std::array<Scalar, 3> electronDensity{};
            std::array<Scalar, 3> holeDensity{};
            for (std::size_t localNode = 0; localNode < 3; ++localNode) {
                electronDensity[localNode] =
                    Scalar(localIntrinsicDensity[localNode]) *
                    detail::localAdLimitedExp(
                        (psiValues[localNode] - phinValues[localNode]) /
                        Scalar(Vt_));
                holeDensity[localNode] =
                    Scalar(localIntrinsicDensity[localNode]) *
                    detail::localAdLimitedExp(
                        (phipValues[localNode] - psiValues[localNode]) /
                        Scalar(Vt_));
            }
            return detail::elementLocalAvalancheSourceIntegrals<Scalar>(
                impactIonizationConfig_, mobilityConfig_, *mobility_,
                cellEdges.at(static_cast<std::size_t>(cellId)), mesh_, doping_,
                cellMaterials_, cellId, psiValues, phinValues, phipValues,
                electronDensity, holeDensity, localIntrinsicDensity, Vt_,
                fieldFactor).combined;
        };

        for (int variableBlock = 0; variableBlock < 3; ++variableBlock) {
            for (int localColumn = 0; localColumn < 3; ++localColumn) {
                auto psiPlus = localPsi;
                auto psiMinus = localPsi;
                auto phinPlus = localPhin;
                auto phinMinus = localPhin;
                auto phipPlus = localPhip;
                auto phipMinus = localPhip;
                const Scalar value = variableBlock == 0
                    ? localPsi[static_cast<std::size_t>(localColumn)]
                    : (variableBlock == 1
                        ? localPhin[static_cast<std::size_t>(localColumn)]
                        : localPhip[static_cast<std::size_t>(localColumn)]);
                const Real physicalValue = static_cast<Real>(value);
                const Scalar step = Scalar(
                    detail::physicalPotentialCentralDifferenceStep(
                        physicalValue, potentialScale, relativeStep));
                if (variableBlock == 0) {
                    psiPlus[static_cast<std::size_t>(localColumn)] += step;
                    psiMinus[static_cast<std::size_t>(localColumn)] -= step;
                } else if (variableBlock == 1) {
                    phinPlus[static_cast<std::size_t>(localColumn)] += step;
                    phinMinus[static_cast<std::size_t>(localColumn)] -= step;
                } else {
                    phipPlus[static_cast<std::size_t>(localColumn)] += step;
                    phipMinus[static_cast<std::size_t>(localColumn)] -= step;
                }
                const auto plus = evaluate(psiPlus, phinPlus, phipPlus);
                const auto minus = evaluate(psiMinus, phinMinus, phipMinus);
                const int columnNode = static_cast<int>(
                    cell.node_ids[static_cast<std::size_t>(localColumn)]);
                const int columnOffset = variableBlock == 0
                    ? psiOffset()
                    : (variableBlock == 1 ? phinOffset() : phipOffset());
                for (int localRow = 0; localRow < 3; ++localRow) {
                    const Real derivative =
                        static_cast<Real>(
                            -(plus[static_cast<std::size_t>(localRow)] -
                              minus[static_cast<std::size_t>(localRow)]) /
                            (Scalar(2.0) * step) *
                            Scalar(sourceIntegralFactor * derivativeScale));
                    const int rowNode = static_cast<int>(
                        cell.node_ids[static_cast<std::size_t>(localRow)]);
                    const int electronRow = phinOffset() + rowNode;
                    const int holeRow = phipOffset() + rowNode;
                    if (derivative != 0.0 &&
                        !constrainedRows[static_cast<std::size_t>(electronRow)]) {
                        triplets.emplace_back(
                            electronRow, columnOffset + columnNode, derivative);
                    }
                    if (derivative != 0.0 &&
                        !constrainedRows[static_cast<std::size_t>(holeRow)]) {
                        triplets.emplace_back(
                            holeRow, columnOffset + columnNode, derivative);
                    }
                }
            }
        }
    }

    SparseMatrixd jacobian(3 * N, 3 * N);
    jacobian.setFromTriplets(triplets.begin(), triplets.end());
    return jacobian;
}

Real CoupledDDAssembler::poissonChargePotentialDerivative(
    Index node, Real dnDpsi, Real dpDpsi) const
{
    const Real chargeAreaFactor = scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    return (-constants::q * dpDpsi * poissonHoleVol_[node]
            + constants::q * dnDpsi * poissonElectronVol_[node]) * chargeAreaFactor;
}

SparseMatrixd CoupledDDAssembler::assemblePoissonJacobian(
    const VectorXd& x, const CoupledDDBoundaryConditions& bcs) const
{
    const int nodes = static_cast<int>(mesh_.numNodes());
    if (usesPopulationState() || splitDDEnabled_ || x.size() != 3 * nodes)
        throw std::invalid_argument("Poisson Jacobian block requires ordinary 3*N QF coordinates");
    if (auto runtime = std::dynamic_pointer_cast<BvMethodsCoupledRuntime>(coupledStateRuntime()))
        return runtime->poissonJacobian(x, bcs);

    ScopedPerformanceTimer timer("dd.poisson_jacobian");
    // Retain the explicit zeros in the potential block of the coupled pattern.
    std::vector<Eigen::Triplet<Real>> pattern;
    pattern.reserve(mesh_.numNodes() + 2 * mesh_.numEdges());
    for (int row = 0; row < nodes; ++row)
        pattern.emplace_back(row, row, 0.0);
    for (const Edge& edge : mesh_.edges()) {
        if (!bcs.psi.contains(edge.n0))
            pattern.emplace_back(edge.n0, edge.n1, 0.0);
        if (!bcs.psi.contains(edge.n1))
            pattern.emplace_back(edge.n1, edge.n0, 0.0);
    }
    SparseMatrixd block(nodes, nodes);
    block.setFromTriplets(pattern.begin(), pattern.end());

    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real rowScale = scaling_.permittivityReference_F_per_m * potentialScale;
    const auto add = [&](int row, int col, Real value) {
        if (value != 0.0 && !bcs.psi.contains(row))
            block.coeffRef(row, col) += scaling_.enabled ? value * potentialScale / rowScale : value;
    };
    // Diagonals use the original edge order, followed by the charge derivative.
    for (const auto& edge : edgeAssemblyKernels_) {
        if (edge.length < 1.0e-30)
            continue;
        const Real coupling = edge.poissonCoupling;
        add(edge.n0, edge.n0, coupling);
        add(edge.n0, edge.n1, -coupling);
        add(edge.n1, edge.n0, -coupling);
        add(edge.n1, edge.n1, coupling);
    }
    const VectorXd psi = x.head(nodes) * potentialScale;
    for (int row = 0; row < nodes; ++row) {
        if (bcs.psi.contains(row)) {
            block.coeffRef(row, row) = 1.0;
            continue;
        }
        const Real dnDeta = electronDensityDerivativeEtaAt(row,
            psi(row) - electronQuasiFermiReferenceAt(row), x(phinOffset() + row) * potentialScale);
        const Real dpDeta = holeDensityDerivativeEta(ni_[row], Nv_[row],
            psi(row) - holeQuasiFermiReferenceAt(row), x(phipOffset() + row) * potentialScale,
            Vt_, carrierStatisticsModel_);
        add(row, row, poissonChargePotentialDerivative(row, dnDeta / Vt_, -(dpDeta / Vt_)));
    }
    return block;
}

SparseMatrixd CoupledDDAssembler::assembleJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    bool includeCarrierDiagonalFloor) const
{
    if(auto runtime=coupledStateRuntime())return runtime->jacobian(x,bcs);
    const bool freezePhuMobSgSource =
        impactIonizationConfig_.currentApproximation=="phumob_element_sg_best_vertex" &&
        impactIonizationConfig_.sourceJacobianMode=="frozen";
    return assembleJacobianImpl(x, bcs, nullptr, freezePhuMobSgSource ? 2 : 0,
                                includeCarrierDiagonalFloor);
}

bool CoupledDDAssembler::supportsLocalDgTransportTangent() const
{
    const auto& model = mobilityConfig_.model;
    const bool densityIndependentSurface = !surfaceMobilityEnabled_ ||
        (mobilityConfig_.electronLombardi.alpha == 0. && mobilityConfig_.holeLombardi.alpha == 0.);
    return !usesPopulationState() && scaling_.coupledOperator == "legacy" &&
        electronQuantumPotentialConfig_.enabled &&
        electronQuantumPotentialConfig_.transportCoupling == "direct_band_edge" &&
        (model == "constant" || model == "masetti" || model == "masetti_field" ||
         model == "masetti_lombardi" || model == "masetti_field_lombardi") &&
        densityIndependentSurface &&
        !mobilityConfig_.jacobianFieldDerivatives &&
        mobilityConfig_.carrierCurrentDiscretization == "scharfetter_gummel_edge" &&
        !impactIonizationEnabled_ && !recombination_.bandToBandEnabled();
}

SparseMatrixd CoupledDDAssembler::assembleJacobianWithDgTransportTangent(
    const VectorXd& state, const CoupledDDBoundaryConditions& bcs,
    SparseMatrixd& quantumTransport) const
{
    if (!supportsLocalDgTransportTangent() || !bcs.thermionic.empty())
        throw std::invalid_argument("Local DG tangent requires density-independent SG mobility");
    return assembleJacobianImpl(state, bcs, &quantumTransport);
}

SparseMatrixd CoupledDDAssembler::assembleSourceDiagnosticJacobian(
    const VectorXd& state,const CoupledDDBoundaryConditions& bcs,
    int sourceMode,bool includeCarrierDiagonalFloor) const
{
    return assembleJacobianImpl(state, bcs, nullptr, sourceMode, includeCarrierDiagonalFloor);
}

SparseMatrixd CoupledDDAssembler::assembleJacobianImpl(
    const VectorXd& state, const CoupledDDBoundaryConditions& bcs,
    SparseMatrixd* quantumTransport, int sourceMode, bool includeCarrierDiagonalFloor) const
{
    if(sourceMode<0 || sourceMode>2 ||
       (sourceMode && !detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_)))
        throw std::invalid_argument("source diagnostic requires PhuMob local AD and mode 0..2");
    VectorXd fermiEta;
    const VectorXd qf = usesLegacyPopulationState()
        ? legacyPopulationQfCoordinates(state, usesFermiDirac_ ? &fermiEta : nullptr)
        : VectorXd{};
    const VectorXd& x = usesLegacyPopulationState() ? qf : state;
    ScopedPerformanceTimer timer("dd.jacobian");
    incrementPerformanceCounter("dd.jacobian_calls");
    const Index Nidx = mesh_.numNodes();
    const int N = static_cast<int>(Nidx);
    if (x.size() != 3 * N)
        throw std::invalid_argument("CoupledDDAssembler::assembleJacobian: vector size mismatch.");

    const VectorXd n = electronDensity(state);
    const VectorXd p = holeDensity(state);
    const bool elementBoxMasettiField = usesMasettiElementHighField(mobilityConfig_);
    const bool separateSgBands = static_cast<bool>(impactIonizationConfig_.sgBandOffsets);
    const bool directPopulationTransport = usesLegacyPopulationState() && !usesFermiDirac_ &&
        !electronQuantumPotentialConfig_.enabled &&
        mobilityConfig_.carrierCurrentDiscretization == "scharfetter_gummel_edge" &&
        (elementBoxMasettiField ||
         ((mobilityConfig_.model == "masetti" || mobilityConfig_.model == "masetti_field") &&
          (mobilityConfig_.edgeAveraging == "legacy" || mobilityConfig_.edgeAveraging == "auto") &&
          !mobilityConfig_.useElectricFieldAtGradQfContacts() && !carrierDiagonalFloor_.enabled));
    experimental::AssemblyPopulationCaptureScope::record(x, n, p);
    refreshIalMobility(x);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;
    const Real fieldFactor = scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0;
    const VectorXd psi = x.segment(psiOffset(), N) * potentialScale;
    if (surfaceMobilityEnabled_) {
        detail::updateSurfaceMobilityCellGeometry(
            mobilityConfig_, mesh_, edgeCells_, psi,
            mobilityConfig_.surface.coordinateFieldFactor, &cellMaterials_);
    }
    VectorXd phinState = x.segment(phinOffset(), N) * potentialScale;
    VectorXd phipState = x.segment(phipOffset(), N) * potentialScale;
    for (int i = 0; i < N; ++i) {
        phinState(i) = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(static_cast<Index>(i)),
            phinState(i), 0.0);
        phipState(i) = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(static_cast<Index>(i)),
            phipState(i), 0.0);
    }
    const std::vector<Real> nodeElectricFields =
        (impactIonizationCoupled_ || recombination_.bandToBandEnabled())
        ? detail::computeNodeElectricFields(psi, mesh_, fieldFactor)
        : std::vector<Real>{};
    const bool qfImpact =
        detail::usesQuasiFermiAvalancheDrivingForce(impactIonizationConfig_);
    const bool currentAlignedImpact =
        !impactIonizationConfig_.debugRawVanOverstraeten &&
        detail::usesCurrentAlignedAvalancheDrivingForce(impactIonizationConfig_);
    const bool sentaurusEparallelImpact =
        !impactIonizationConfig_.debugRawVanOverstraeten &&
        detail::usesSentaurusEparallelAvalancheDrivingForce(
            impactIonizationConfig_);
    const bool cellCurrentReconstructedCurrent =
        detail::usesCellCurrentReconstructedAvalancheCurrent(impactIonizationConfig_);
    const bool cellVectorCurrentReconstructedCurrent =
        detail::usesCellVectorCurrentReconstructedAvalancheCurrent(impactIonizationConfig_);
    const bool nodalVectorCurrentReconstructedCurrent =
        detail::usesNodalVectorCurrentReconstructedAvalancheCurrent(
            impactIonizationConfig_);
    const bool dualFaceVectorCurrentMagnitude =
        impactIonizationConfig_.currentMagnitudeMode == "dual_face_vector_mag";
    const bool reconstructedAvalancheCurrent =
        dualFaceVectorCurrentMagnitude || cellCurrentReconstructedCurrent ||
        cellVectorCurrentReconstructedCurrent ||
        nodalVectorCurrentReconstructedCurrent;
    const bool psiGradientProxyCurrent =
        detail::usesPsiGradientProxyAvalancheCurrent(impactIonizationConfig_);
    const bool cellReconstructedProxyCurrent =
        detail::usesCellReconstructedAvalancheCurrent(impactIonizationConfig_);
    const bool conservedTotalCurrent =
        detail::usesConservedTotalCurrentAvalancheCurrent(
            impactIonizationConfig_);
    const bool rawAvalancheCurrent =
        !reconstructedAvalancheCurrent && !psiGradientProxyCurrent &&
        !cellReconstructedProxyCurrent && !conservedTotalCurrent;
    const bool scalarCurrentAlignedImpact =
        currentAlignedImpact &&
        !(sentaurusEparallelImpact &&
          nodalVectorCurrentReconstructedCurrent);
    const bool directEdgeFluxRequired =
        scalarCurrentAlignedImpact || conservedTotalCurrent ||
        rawAvalancheCurrent;
    const bool rawVanOverstraetenDebug =
        impactIonizationConfig_.debugRawVanOverstraeten;
    const bool qfCarrierTruncation =
        !rawVanOverstraetenDebug &&
        impactIonizationConfig_.quasiFermiCarrierTruncation > 0.0;
    const bool cellGradientQfAvalancheDrive =
        qfImpact &&
        impactIonizationConfig_.quasiFermiGradientDiscretization ==
            "cell_gradient";
    const bool interpolateAvalancheDrivingField =
        !rawVanOverstraetenDebug &&
        impactIonizationConfig_.drivingForceInterpolation ==
            "quasi_fermi_to_electric_field";
    const bool arithmeticAvalancheMidpoint =
        impactIonizationConfig_.cellReconstructedMidpointDensity ==
            "arithmetic";
    enum class AvalancheFluxProxyMode : std::uint8_t {
        Reconstructed,
        PsiGradient,
        CellReconstructed,
        ConservedTotal,
        Raw,
    };
    const AvalancheFluxProxyMode avalancheFluxProxyMode =
        reconstructedAvalancheCurrent
            ? AvalancheFluxProxyMode::Reconstructed
            : (psiGradientProxyCurrent
                ? AvalancheFluxProxyMode::PsiGradient
                : (cellReconstructedProxyCurrent
                    ? AvalancheFluxProxyMode::CellReconstructed
                    : (conservedTotalCurrent
                        ? AvalancheFluxProxyMode::ConservedTotal
                        : AvalancheFluxProxyMode::Raw)));
    const bool avalancheFluxProxyUsesMidpoint =
        avalancheFluxProxyMode == AvalancheFluxProxyMode::PsiGradient ||
        avalancheFluxProxyMode == AvalancheFluxProxyMode::CellReconstructed;
    const std::vector<Real> nodeElectronDrivingFields = (impactIonizationCoupled_ && qfImpact)
        ? detail::computeElectronAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phinState, n, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const std::vector<Real> nodeHoleDrivingFields = (impactIonizationCoupled_ && qfImpact)
        ? detail::computeHoleAvalancheNodeQuasiFermiDrivingFields(
            impactIonizationConfig_, mesh_, nodeCells_, psi, phipState, p, ni_, Vt_, fieldFactor)
        : nodeElectricFields;
    const bool qfMobility = qfMobilityEnabled_;
    const bool vectorQfMobility = vectorQfMobilityEnabled_;
    const bool elementQfCurrent =
        mobilityConfig_.carrierCurrentDiscretization ==
            "element_qf_gradient";
    auto edgeExperiment = edgeAssemblyExperiment();
    // Other transport models can contribute through callbacks with shared scratch.
    // Select only the frozen-field transport path covered by this experiment.
    bool auditActive = false;
    if (edgeExperiment.mode == EdgeAssemblyMode::Atomic)
        experimental::AssemblyAuditScope::record([&](auto&) { auditActive = true; });
    if (edgeExperiment.mode != EdgeAssemblyMode::Serial &&
        (!usesFermiDirac_ || usesLegacyPopulationState() || !vectorQfMobility ||
         mobilityConfig_.model != "masetti_field_lombardi" ||
         mobilityConfig_.edgeAveraging != "element_box_masetti" ||
         transportMobilityDerivativeEnabled_ || impactIonizationCoupled_ ||
         quantumTransport || directPopulationTransport || separateSgBands ||
         elementQfCurrent || auditActive || mesh_.numEdges() < 2)) {
        incrementPerformanceCounter("jacobian.parallel_ineligible");
        edgeExperiment = {};
    }
    // The local Boltzmann PhuMob edge kernel reads immutable SG band offsets
    // and sends every contribution through the worker buffer.
    bool igbtBuffered = false;
    if (!usesFermiDirac_ && !vectorQfMobility && !impactIonizationEnabled_ &&
        !quantumTransport && !directPopulationTransport && !elementQfCurrent) {
        const auto workers = igbtAssemblyWorkers(mobilityConfig_);
        if (workers > 1) {
            bool auditing = false;
            experimental::AssemblyAuditScope::record([&](auto&) { auditing = true; });
            if (!auditing) {
                edgeExperiment = {EdgeAssemblyMode::Buffered, workers};
                igbtBuffered = true;
            }
        }
    }
    const char* serialGradients = edgeExperiment.mode == EdgeAssemblyMode::Serial
        ? nullptr : std::getenv("VELA_JACOBIAN_SERIAL_QF_GRADIENTS");
    const bool parallelGradients = edgeExperiment.mode != EdgeAssemblyMode::Serial &&
        (!serialGradients || std::string_view(serialGradients) != "1");
    // Build each referenced cell gradient once per state. Mobility magnitudes
    // and their analytic feedback use exactly the same cached vectors.
    const auto qfCellGradients = [&](bool electron) {
        detail::CellScalarGradientCache cache;
        if (!vectorQfMobility)
            return cache;
        cache.gradients.resize(mesh_.numCells());
        cache.areas.resize(mesh_.numCells());
        cache.valid.resize(mesh_.numCells());
        const int offset = electron ? phinOffset() : phipOffset();
        const auto evaluateCell = [&](Index cell) {
            bool valid = false;
            Real area = 0.0;
            cache.gradients[cell] = detail::cellReferencedScalarGradient(
                mesh_, mesh_.getCell(cell),
                [&](Index node) { return electron ? electronQuasiFermiReferenceAt(node)
                                                  : holeQuasiFermiReferenceAt(node); },
                [&](Index node) { return static_cast<vela::ArithmeticReal>(x(offset + node)) * potentialScale; },
                valid, area);
            cache.areas[cell] = area;
            return valid;
        };
        if (!parallelGradients) {
            if (edgeExperiment.mode != EdgeAssemblyMode::Serial)
                incrementPerformanceCounter("jacobian.qf_gradient_serial_batches");
            for (Index cell = 0; cell < mesh_.numCells(); ++cell)
                cache.valid[cell] = evaluateCell(cell);
        } else {
            incrementPerformanceCounter("jacobian.qf_gradient_parallel_batches");
            // A vector<bool> packs adjacent cells into the same storage word.
            std::vector<unsigned char> validCells(mesh_.numCells());
            runJacobianRanges(mesh_.numCells(), edgeExperiment.workers,
                [&](Index, Index first, Index last) {
                    for (Index cell = first; cell < last; ++cell)
                        validCells[cell] = evaluateCell(cell);
                });
            for (Index cell = 0; cell < mesh_.numCells(); ++cell)
                cache.valid[cell] = validCells[cell] != 0;
        }
        return cache;
    };
    const auto timedCellGradients = [&](bool electron) {
        ScopedPerformanceTimer timer("jacobian.qf_cell_gradients");
        return qfCellGradients(electron);
    };
    const auto electronCellGradients = timedCellGradients(true);
    const auto holeCellGradients = timedCellGradients(false);
    const std::vector<Real> electronVectorMobilityFields = vectorQfMobility
        ? detail::cellHighFieldMagnitudes(electronCellGradients, fieldFactor)
        : std::vector<Real>{};
    const std::vector<Real> holeVectorMobilityFields = vectorQfMobility
        ? detail::cellHighFieldMagnitudes(holeCellGradients, fieldFactor)
        : std::vector<Real>{};
    const std::function<Real(Index)> electronCellDrive =
        [&](Index cell) { return electronVectorMobilityFields[cell]; };
    const std::function<Real(Index)> holeCellDrive =
        [&](Index cell) { return holeVectorMobilityFields[cell]; };
    const std::vector<Real> contactElectricMobilityFields =
        mobilityConfig_.useElectricFieldAtGradQfContacts()
        ? detail::contactCellElectricFieldEdgeMagnitudesForMobility(
              mobilityConfig_, mesh_, edgeCells_, cellMaterials_, psi, fieldFactor)
        : std::vector<Real>{};
    const Real chargeAreaFactor = scaling_.enabled ? scaling_.chargeAreaFactor : 1.0;
    const Real sourceIntegralFactor = scaling_.enabled
        ? scaling_.unitSystem.continuitySourceIntegralFactor()
        : 1.0;
    const std::vector<bool>* contactNodesPtr = nullptr;
    const std::vector<std::vector<Index>>* cellEdgesPtr = nullptr;
    const std::vector<std::vector<Index>>* nodeEdgesPtr = nullptr;
    {
        ScopedPerformanceTimer topologyTimer("jacobian.topology");
        contactNodesPtr = &contactNodes_;
        cellEdgesPtr = &cellEdges_;
        nodeEdgesPtr = &nodeEdges_;
    }
    const auto& contactNodes = *contactNodesPtr;
    const auto& cellEdges = *cellEdgesPtr;
    const auto& nodeEdges = *nodeEdgesPtr;
    const bool transportMobilityDerivative =
        transportMobilityDerivativeEnabled_;
    const bool cellContactMobility = vectorQfMobilityEnabled_ &&
        mobilityConfig_.useElectricFieldAtGradQfContacts();
    const bool elementBoxPhuMob = mobilityConfig_.edgeAveraging == "element_box_phumob";
    const bool stablePhuMobDerivative = (mobilityConfig_.model == "phumob" || usesElementDistanceLombardi(mobilityConfig_)) &&
        (mobilityConfig_.edgeAveraging == "legacy" || mobilityConfig_.edgeAveraging == "auto" || elementBoxPhuMob) && !usesFermiDirac_;
    // The plain PhuMob branch adds stable carrier chain terms separately.
    // Restrict the remaining BGN precision repair to state-independent mobility.
    // Field/surface models with deliberately disabled chain derivatives keep
    // their existing approximate-Jacobian protocol until separately qualified.
    const bool stableBgnPsiDerivative = bgnEnabled_ &&
        !highFieldMobilityEnabled_ && !surfaceMobilityEnabled_ &&
        !isPhuMobModel(mobilityConfig_);
    const bool sgCurrentAvalanche = impactIonizationCoupled_ &&
        detail::usesEdgeCurrentAvalancheSource(impactIonizationConfig_);
    const bool triangleGssAvalanche = sgCurrentAvalanche &&
        detail::usesTriangleGssAvalancheSource(impactIonizationConfig_);
    const bool elementEdgeGssLauxAvalanche = sgCurrentAvalanche &&
        detail::usesElementLocalAvalancheSource(
            impactIonizationConfig_);
    const bool cellLocalAvalanche =
        triangleGssAvalanche || elementEdgeGssLauxAvalanche;
    const bool directionalEdgePartition =
        detail::usesDirectionalEdgeAvalancheSourcePartition(impactIonizationConfig_);

    std::vector<bool> constrainedRows(static_cast<std::size_t>(3 * N), false);
    for (const auto& [node, value] : bcs.psi) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(psiOffset() + static_cast<int>(node))] = true;
    }
    for (const auto& [node, value] : bcs.phin) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(phinOffset() + static_cast<int>(node))] = true;
    }
    for (const auto& [node, value] : bcs.phip) {
        (void)value;
        constrainedRows[static_cast<std::size_t>(phipOffset() + static_cast<int>(node))] = true;
    }

    const std::uint64_t boundarySignature = booleanMaskHash(constrainedRows);
    const bool includeCellStencil = mobilityConfig_.model == "ialmob" ||
        elementQfCurrent || sgCurrentAvalanche || surfaceMobilityEnabled_ ||
        recombination_.bandToBandEnabled() || elementBoxPhuMob || elementBoxMasettiField ||
        (vectorQfMobility && transportMobilityDerivative);
    if (!hasFixedJacobianPattern_ ||
        boundarySignature != fixedJacobianBoundarySignature_ ||
        constrainedRows != fixedJacobian_->constrainedRows ||
        includeCellStencil != fixedJacobianIncludesCellStencil_) {
        rebuildFixedJacobianPattern(
            constrainedRows, includeCellStencil, boundarySignature);
    }

    SparseMatrixd J;
    {
        ScopedPerformanceTimer initializeTimer("jacobian.initialize_values");
        J = fixedJacobian_->pattern;
    }
    experimental::AssemblyAuditScope::begin(x,n,p,J,constrainedRows);
    double* jacobianValues = J.valuePtr();
    std::size_t assembledContributionCount = 0;
    std::uint64_t avalanchePrecomputedScatterAdds = 0;
    Index activeEdge = mesh_.numEdges();
    Index activeCell = mesh_.numCells();
    Index activeNode = mesh_.numNodes();

    auto scatterOffset = [&](int row, int col, Index edgeId) {
        const int rowBlock = row / N;
        const int colBlock = col / N;
        const int rowNode = row % N;
        const int colNode = col % N;

        if (edgeId < mesh_.numEdges()) {
            const Edge& edge = mesh_.getEdge(edgeId);
            const int nodes[2] = {
                static_cast<int>(edge.n0), static_cast<int>(edge.n1)};
            const int localRow = rowNode == nodes[0] ? 0 :
                (rowNode == nodes[1] ? 1 : -1);
            const int localCol = colNode == nodes[0] ? 0 :
                (colNode == nodes[1] ? 1 : -1);
            if (localRow >= 0 && localCol >= 0) {
                const std::size_t index = static_cast<std::size_t>(
                    (((rowBlock * 3 + colBlock) * 2 + localRow) * 2) +
                    localCol);
                const JacobianStorageIndex offset =
                    fixedJacobian_->edgeScatter[edgeId][index];
                if (offset != invalidJacobianOffset)
                    return offset;
            }
        }

        if (activeCell < mesh_.numCells()) {
            const Cell& cell = mesh_.getCell(activeCell);
            int localRow = -1;
            int localCol = -1;
            for (int local = 0; local < 3; ++local) {
                const int node = static_cast<int>(
                    cell.node_ids[static_cast<std::size_t>(local)]);
                if (rowNode == node)
                    localRow = local;
                if (colNode == node)
                    localCol = local;
            }
            if (localRow >= 0 && localCol >= 0) {
                const std::size_t index = static_cast<std::size_t>(
                    (((rowBlock * 3 + colBlock) * 3 + localRow) * 3) +
                    localCol);
                const JacobianStorageIndex offset =
                    fixedJacobian_->cellScatter[activeCell][index];
                if (offset != invalidJacobianOffset)
                    return offset;
            }
        }

        if (activeNode < mesh_.numNodes() &&
            rowNode == static_cast<int>(activeNode) &&
            colNode == static_cast<int>(activeNode)) {
            const JacobianStorageIndex offset =
                fixedJacobian_->nodeScatter[activeNode][static_cast<std::size_t>(
                    rowBlock * 3 + colBlock)];
            if (offset != invalidJacobianOffset)
                return offset;
        }
        return fixedJacobianOffset(row, col);
    };

    std::vector<Real> assembledDiagonal(static_cast<std::size_t>(3 * N), 0.0);
    auto scaleDerivative = [&](int row, int, Real value) {
        if (!scaling_.enabled)
            return value;
        const Real rowScale = (row < N)
            ? (scaling_.permittivityReference_F_per_m * scaling_.V0)
            : (scaling_.C0 * scaling_.D0);
        return value * scaling_.V0 / rowScale;
    };
    std::vector<Eigen::Triplet<Real>> quantumEntries;
    if (quantumTransport)
        quantumEntries.reserve(4 * mesh_.numEdges() + 2 * N);
    const auto addQuantum = [&](int row, int node, Real derivative) {
        // Keep the coupling's structural slot when its derivative vanishes.
        // DG Newton reuses the symbolic factorization of this stencil.
        if (!constrainedRows[static_cast<std::size_t>(row)])
            quantumEntries.emplace_back(row, node, scaleDerivative(row, node, derivative));
    };

    auto add = [&](int row, int col, Real value) {
        if (value != 0.0 && !constrainedRows[static_cast<std::size_t>(row)]) {
            const Real scaled = scaleDerivative(row, col, value);
            jacobianValues[scatterOffset(row, col, activeEdge)] += scaled;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,col,scaled);
            ++assembledContributionCount;
            if (row == col)
                assembledDiagonal[static_cast<std::size_t>(row)] += scaled;
        }
    };

    // These contributions already use population columns. Merge them after the
    // legacy coordinate transform used by the remaining physics terms.
    std::vector<Eigen::Triplet<Real>> populationEntries;
    auto addPopulation = [&](int row, int col, Real value) {
        if (value == 0.0 || constrainedRows[static_cast<std::size_t>(row)])
            return;
        const Real derivative = col < N ? value : value / potentialScale;
        populationEntries.emplace_back(row, col, scaleDerivative(row, col, derivative));
    };

    auto addAtOffset = [&](int row, int col, Real value,
                           JacobianStorageIndex offset) {
        if (value == 0.0 ||
            constrainedRows[static_cast<std::size_t>(row)]) {
            return;
        }
        if (offset == invalidJacobianOffset) {
            throw std::logic_error(
                "CoupledDDAssembler: precomputed avalanche scatter misses assembled entry (" +
                std::to_string(row) + "," + std::to_string(col) + ").");
        }
        const Real scaled = scaleDerivative(row, col, value);
        jacobianValues[offset] += scaled;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,col,scaled);
        ++assembledContributionCount;
        ++avalanchePrecomputedScatterAdds;
        if (row == col)
            assembledDiagonal[static_cast<std::size_t>(row)] += scaled;
    };

    auto addGauge = [&](int row, int col, Real value) {
        if (value != 0.0 && !constrainedRows[static_cast<std::size_t>(row)]) {
            jacobianValues[scatterOffset(row, col, activeEdge)] += value;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,col,value);
            ++assembledContributionCount;
            if (row == col)
                assembledDiagonal[static_cast<std::size_t>(row)] += value;
        }
    };

    std::vector<bool> hasElectronContribution(static_cast<std::size_t>(N), false);
    std::vector<bool> hasHoleContribution(static_cast<std::size_t>(N), false);

    struct EdgeAvalancheNodeSources {
        Real node0 = 0.0;
        Real node1 = 0.0;
        Real electronNode0 = 0.0;
        Real electronNode1 = 0.0;
        Real holeNode0 = 0.0;
        Real holeNode1 = 0.0;
    };
    const Index noPerturbedNode = mesh_.numNodes();
    struct EdgeAvalanchePerturbation {
        Index psiNode;
        Index electronQfNode;
        Index holeQfNode;
        Real psiValue = std::numeric_limits<Real>::quiet_NaN();
    };
    std::vector<Real> avalancheElectronFluxCache(mesh_.numEdges(), 0.0);
    std::vector<Real> avalancheHoleFluxCache(mesh_.numEdges(), 0.0);
    std::vector<Real> avalancheBaseElectronFlux(mesh_.numEdges(), 0.0);
    std::vector<Real> avalancheBaseHoleFlux(mesh_.numEdges(), 0.0);
    std::vector<Point2> avalancheBaseElectricVector(
        mesh_.numEdges(), Point2::Zero());
    std::vector<std::uint32_t> avalancheElectronFluxStamp(mesh_.numEdges(), 0);
    std::vector<std::uint32_t> avalancheHoleFluxStamp(mesh_.numEdges(), 0);
    std::uint32_t avalancheFluxGeneration = 0;
    std::uint64_t avalancheFluxCacheHits = 0;
    std::uint64_t avalancheFluxCacheMisses = 0;
    std::uint64_t avalancheSourceEvaluations = 0;
    std::uint64_t avalancheBaseEvaluations = 0;
    std::uint64_t avalanchePerturbedEvaluations = 0;
    std::uint64_t avalancheNodalReconstructionCalls = 0;
    std::uint64_t avalancheNeighborFluxRequests = 0;
    std::uint64_t avalancheDirectFluxEvaluations = 0;
    std::uint64_t avalancheDirectFluxSkips = 0;
    std::uint64_t avalancheBaseFluxReuses = 0;
    std::uint64_t avalanchePerturbedFluxRecomputations = 0;
    std::uint64_t avalancheCarrierSideEvaluations = 0;
    std::uint64_t avalancheCarrierSideReuses = 0;
    std::uint64_t avalancheElectricVectorReuses = 0;
    std::uint64_t avalancheElectricVectorRecomputations = 0;

    const auto electronAvalancheQf =
        [&](Real psiValue, Real phinValue, Real density,
            Real intrinsicDensity) {
        if (!qfCarrierTruncation || intrinsicDensity <= 0.0)
            return phinValue;
        const Real carrier = std::max(
            std::max(density, 0.0),
            impactIonizationConfig_.quasiFermiCarrierTruncation *
                intrinsicDensity);
        return psiValue - Vt_ * std::log(carrier / intrinsicDensity);
    };
    const auto holeAvalancheQf =
        [&](Real psiValue, Real phipValue, Real density,
            Real intrinsicDensity) {
        if (!qfCarrierTruncation || intrinsicDensity <= 0.0)
            return phipValue;
        const Real carrier = std::max(
            std::max(density, 0.0),
            impactIonizationConfig_.quasiFermiCarrierTruncation *
                intrinsicDensity);
        return psiValue + Vt_ * std::log(carrier / intrinsicDensity);
    };
    const auto avalancheMidpointDensity =
        [&](Real density0, Real density1, Real potential0,
            Real potential1) {
        return arithmeticAvalancheMidpoint
            ? 0.5 * (density0 + density1)
            : detail::bernoulliWeightedMidpointDensity(
                density0, density1, potential0, potential1, Vt_);
    };
    const auto interpolatedAvalancheField =
        [&](Real drivingField, Real electricField, Real density,
            Real referenceDensity) {
        if (!interpolateAvalancheDrivingField || referenceDensity <= 0.0)
            return drivingField;
        const Real carrier = std::max(density, 0.0);
        const Real weight = carrier / (carrier + referenceDensity);
        return weight * drivingField + (1.0 - weight) * electricField;
    };
    const auto avalancheFluxProxy =
        [&](Real rawFlux, Real reconstructedFlux, Real mobility,
            Real midpointDensity, Real impactField, Real electricField,
            Real conservedFlux) {
        switch (avalancheFluxProxyMode) {
        case AvalancheFluxProxyMode::Reconstructed:
            return reconstructedFlux;
        case AvalancheFluxProxyMode::PsiGradient:
            return detail::reconstructedAvalancheCurrentDensityMagnitude(
                mobility, midpointDensity, electricField);
        case AvalancheFluxProxyMode::CellReconstructed:
            return detail::reconstructedAvalancheCurrentDensityMagnitude(
                mobility, midpointDensity, impactField);
        case AvalancheFluxProxyMode::ConservedTotal:
            return conservedFlux;
        case AvalancheFluxProxyMode::Raw:
            return rawFlux;
        }
        return rawFlux;
    };

    const auto edgeStencilContainsNode = [&](Index edgeId, Index node) {
        if (node >= mesh_.numNodes())
            return false;
        const EdgeAssemblyKernel& kernel = edgeAssemblyKernels_[edgeId];
        return std::find(
            kernel.avalancheStencilNodes.begin(),
            kernel.avalancheStencilNodes.begin() +
                kernel.avalancheStencilNodeCount,
            node) != kernel.avalancheStencilNodes.begin() +
                kernel.avalancheStencilNodeCount;
    };

    const bool densityMobility = mobilityDependsOnCarrierDensity(mobilityConfig_);
    const auto evaluateElectronAvalancheFlux =
        [&](Index edgeId, auto&& psiAt, auto&& phinAt,
            bool useBaseVectorMobilityField,
            const VectorXd* psiForMobility,
            const VectorXd* nForMobility, const VectorXd* pForMobility) {
        const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[edgeId];
        if (edge.length <= 1.0e-30 || edge.coupling <= 0.0)
            return 0.0;
        const Index a = edge.n0;
        const Index b = edge.n1;
        const Real psiA = psiAt(a);
        const Real psiB = psiAt(b);
        const Real phinA = phinAt(a);
        const Real phinB = phinAt(b);
        const Real nA = vela::electronDensity(
            niElectron_[a], Nc_[a], psiA, phinA, Vt_, carrierStatisticsModel_);
        const Real nB = vela::electronDensity(
            niElectron_[b], Nc_[b], psiB, phinB, Vt_, carrierStatisticsModel_);
        const Real qfA = electronAvalancheQf(
            psiA, phinA, nA, ni_[a]);
        const Real qfB = electronAvalancheQf(
            psiB, phinB, nB, ni_[b]);
        const Real electricField =
            std::abs((psiB - psiA) / edge.length) * fieldFactor;
        const Real mobilityField = qfMobility
            ? std::abs((qfB - qfA) / edge.length) * fieldFactor : electricField;
        const std::function<Real(Index)> cellDrive = [&](Index id) {
            return useBaseVectorMobilityField ? electronVectorMobilityFields[id] :
                detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phinAt, fieldFactor);
        };
        const Real mobility = cachedEdgeMobility(
            edgeId, CarrierType::Electron, mobilityField, psiForMobility,
            nA, nB, (*pForMobility)(a), (*pForMobility)(b),
            nForMobility, pForMobility, &phinState, &phipState,
            vectorQfMobility ? &cellDrive : nullptr);
        if (mobility <= 0.0)
            return 0.0;
        const Real coefficient =
            mobility * Vt_ * fieldFactor / edge.length;
        if (usesFermiDirac_) {
            const Real etaA = (psiA - phinA) / Vt_ +
                edge.electronLogNiNc0;
            const Real etaB = (psiB - phinB) / Vt_ +
                edge.electronLogNiNc1;
            const Real driftPotential =
                psiB - psiA + edge.electronDriftOffset;
            return sgElectronFermiDiracContinuityFlux(
                nA, nB, etaA, etaB, driftPotential,
                phinA, phinB, Vt_, coefficient, carrierStatistics_.effectiveSgFormulation());
        }
        return sgElectronBoltzmannContinuityFlux(
            niElectron_[a], niElectron_[b], psiA, psiB, phinA, phinB, Vt_, coefficient,
            SGBoltzmannFluxPolicy{
                bgnEnabled_, compensatedEqualNiFlux_});
    };

    const auto evaluateHoleAvalancheFlux =
        [&](Index edgeId, auto&& psiAt, auto&& phipAt,
            bool useBaseVectorMobilityField,
            const VectorXd* psiForMobility,
            const VectorXd* nForMobility, const VectorXd* pForMobility) {
        const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[edgeId];
        if (edge.length <= 1.0e-30 || edge.coupling <= 0.0)
            return 0.0;
        const Index a = edge.n0;
        const Index b = edge.n1;
        const Real psiA = psiAt(a);
        const Real psiB = psiAt(b);
        const Real phipA = phipAt(a);
        const Real phipB = phipAt(b);
        const Real pA = vela::holeDensity(
            niHole_[a], Nv_[a], psiA, phipA, Vt_, carrierStatisticsModel_);
        const Real pB = vela::holeDensity(
            niHole_[b], Nv_[b], psiB, phipB, Vt_, carrierStatisticsModel_);
        const Real qfA = holeAvalancheQf(
            psiA, phipA, pA, ni_[a]);
        const Real qfB = holeAvalancheQf(
            psiB, phipB, pB, ni_[b]);
        const Real electricField =
            std::abs((psiB - psiA) / edge.length) * fieldFactor;
        const Real mobilityField = qfMobility
            ? std::abs((qfB - qfA) / edge.length) * fieldFactor : electricField;
        const std::function<Real(Index)> cellDrive = [&](Index id) {
            return useBaseVectorMobilityField ? holeVectorMobilityFields[id] :
                detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phipAt, fieldFactor);
        };
        const Real mobility = cachedEdgeMobility(
            edgeId, CarrierType::Hole, mobilityField, psiForMobility,
            (*nForMobility)(a), (*nForMobility)(b), pA, pB,
            nForMobility, pForMobility, &phinState, &phipState,
            vectorQfMobility ? &cellDrive : nullptr);
        if (mobility <= 0.0)
            return 0.0;
        const Real coefficient =
            mobility * Vt_ * fieldFactor / edge.length;
        if (usesFermiDirac_) {
            const Real etaA = (phipA - psiA) / Vt_ +
                edge.holeLogNiNv0;
            const Real etaB = (phipB - psiB) / Vt_ +
                edge.holeLogNiNv1;
            const Real driftPotential =
                psiB - psiA + edge.holeDriftOffset;
            return sgHoleFermiDiracContinuityFlux(
                pA, pB, etaA, etaB, driftPotential,
                phipA, phipB, Vt_, coefficient, carrierStatistics_.effectiveSgFormulation());
        }
        return sgHoleBoltzmannContinuityFlux(
            niHole_[a], niHole_[b], psiA, psiB, phipA, phipB, Vt_, coefficient,
            SGBoltzmannFluxPolicy{
                bgnEnabled_, compensatedEqualNiFlux_});
    };

    if (sgCurrentAvalanche && !cellLocalAvalanche) {
        const auto basePsiAt = [&](Index node) {
            return psi(static_cast<int>(node));
        };
        const auto basePhinAt = [&](Index node) {
            return phinState(static_cast<int>(node));
        };
        const auto basePhipAt = [&](Index node) {
            return phipState(static_cast<int>(node));
        };
        for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
            avalancheBaseElectronFlux[edgeId] =
                evaluateElectronAvalancheFlux(
                    edgeId, basePsiAt, basePhinAt, true, &psi, &n, &p);
            avalancheBaseHoleFlux[edgeId] = evaluateHoleAvalancheFlux(
                edgeId, basePsiAt, basePhipAt, true, &psi, &n, &p);
            if (sentaurusEparallelImpact) {
                bool validElectricGradient = false;
                const Point2 electricGradient =
                    detail::edgeAveragedCellScalarGradient(
                        edgeCells_, mesh_, edgeId, basePsiAt,
                        validElectricGradient);
                if (validElectricGradient) {
                    avalancheBaseElectricVector[edgeId] =
                        -fieldFactor * electricGradient;
                } else {
                    const EdgeAssemblyKernel& edge =
                        edgeAssemblyKernels_[edgeId];
                    if (edge.length > 1.0e-30) {
                        const Node& node0 = mesh_.getNode(edge.n0);
                        const Node& node1 = mesh_.getNode(edge.n1);
                        const Real signedField =
                            -(psi(static_cast<int>(edge.n1)) -
                              psi(static_cast<int>(edge.n0))) /
                            edge.length * fieldFactor;
                        avalancheBaseElectricVector[edgeId] =
                            signedField * Point2{
                                (node1.x - node0.x) / edge.length,
                                (node1.y - node0.y) / edge.length};
                    }
                }
            }
        }
    }

    // Scharfetter-Gummel edge-current avalanche source for one edge, evaluated
    // directly from the endpoint potentials. This mirrors
    // detail::sgEdgeCurrentAvalancheSourceRecords and returns the configured
    // nodal source partition used by the continuity residuals.
    auto edgeAvalancheNodeSources =
        [&](Index e, int i, int j, Real h,
            Real psi_i, Real psi_j,
            auto&& phinAt,
            auto&& phipAt,
            EdgeAvalanchePerturbation perturbation,
            const EdgeAvalancheNodeSources* baseSources)
            -> EdgeAvalancheNodeSources {
        EdgeAvalancheNodeSources sources;
        ++avalancheSourceEvaluations;
        const bool carrierSideDecoupling =
            baseSources != nullptr && !conservedTotalCurrent && !densityMobility &&
            perturbation.psiNode >= mesh_.numNodes();
        const bool evaluateElectronCarrier =
            !carrierSideDecoupling ||
            perturbation.electronQfNode < mesh_.numNodes();
        const bool evaluateHoleCarrier =
            !carrierSideDecoupling ||
            perturbation.holeQfNode < mesh_.numNodes();
        avalancheCarrierSideEvaluations +=
            static_cast<std::uint64_t>(evaluateElectronCarrier) +
            static_cast<std::uint64_t>(evaluateHoleCarrier);
        avalancheCarrierSideReuses +=
            static_cast<std::uint64_t>(!evaluateElectronCarrier) +
            static_cast<std::uint64_t>(!evaluateHoleCarrier);
        if (!evaluateElectronCarrier) {
            sources.electronNode0 = baseSources->electronNode0;
            sources.electronNode1 = baseSources->electronNode1;
        }
        if (!evaluateHoleCarrier) {
            sources.holeNode0 = baseSources->holeNode0;
            sources.holeNode1 = baseSources->holeNode1;
        }
        ++avalancheFluxGeneration;
        if (avalancheFluxGeneration == 0) {
            std::fill(avalancheElectronFluxStamp.begin(),
                      avalancheElectronFluxStamp.end(), 0);
            std::fill(avalancheHoleFluxStamp.begin(),
                      avalancheHoleFluxStamp.end(), 0);
            avalancheFluxGeneration = 1;
        }
        const std::uint32_t fluxGeneration = avalancheFluxGeneration;
        const Real couple_e = couple_[e];
        if (h <= 1.0e-30 || couple_e <= 0.0)
            return sources;
        const Index idxI = static_cast<Index>(i);
        const Index idxJ = static_cast<Index>(j);
        const Real niI = ni_[idxI];
        const Real niJ = ni_[idxJ];
        const Real phin_i = evaluateElectronCarrier ? phinAt(idxI) : 0.0;
        const Real phin_j = evaluateElectronCarrier ? phinAt(idxJ) : 0.0;
        const Real phip_i = evaluateHoleCarrier ? phipAt(idxI) : 0.0;
        const Real phip_j = evaluateHoleCarrier ? phipAt(idxJ) : 0.0;
        const Real n_i = evaluateElectronCarrier ? vela::electronDensity(
            niElectron_[idxI], Nc_[idxI], psi_i, phin_i, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real n_j = evaluateElectronCarrier ? vela::electronDensity(
            niElectron_[idxJ], Nc_[idxJ], psi_j, phin_j, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real p_i = evaluateHoleCarrier ? vela::holeDensity(
            niHole_[idxI], Nv_[idxI], psi_i, phip_i, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real p_j = evaluateHoleCarrier ? vela::holeDensity(
            niHole_[idxJ], Nv_[idxJ], psi_j, phip_j, Vt_, carrierStatisticsModel_)
            : 0.0;
        auto psiAt = [&](Index node) {
            const int nodeIndex = static_cast<int>(node);
            if (node == perturbation.psiNode && std::isfinite(perturbation.psiValue))
                return perturbation.psiValue;
            return node == idxI ? psi_i : (node == idxJ ? psi_j : psi(nodeIndex));
        };
        auto electronQfAt = [&](Index node) {
            const Real psiNode = psiAt(node);
            const Real phinNode = phinAt(node);
            const Real nNode = vela::electronDensity(
                niElectron_[node], Nc_[node], psiNode, phinNode, Vt_,
                carrierStatisticsModel_);
            return electronAvalancheQf(
                psiNode, phinNode, nNode, ni_[node]);
        };
        auto holeQfAt = [&](Index node) {
            const Real psiNode = psiAt(node);
            const Real phipNode = phipAt(node);
            const Real pNode = vela::holeDensity(
                niHole_[node], Nv_[node], psiNode, phipNode, Vt_,
                carrierStatisticsModel_);
            return holeAvalancheQf(
                psiNode, phipNode, pNode, ni_[node]);
        };
        const Real electronQf_i = evaluateElectronCarrier ? electronQfAt(idxI) : 0.0;
        const Real electronQf_j = evaluateElectronCarrier ? electronQfAt(idxJ) : 0.0;
        const Real holeQf_i = evaluateHoleCarrier ? holeQfAt(idxI) : 0.0;
        const Real holeQf_j = evaluateHoleCarrier ? holeQfAt(idxJ) : 0.0;
        const Real electricField = std::abs((psi_j - psi_i) / h) * fieldFactor;
        const Real electronQfField = std::abs((electronQf_j - electronQf_i) / h) * fieldFactor;
        const Real holeQfField = std::abs((holeQf_j - holeQf_i) / h) * fieldFactor;
        auto coefficientField = [&](Real edgeQfField, auto&& qfAt) {
            if (cellGradientQfAvalancheDrive) {
                if (impactIonizationConfig_.useElectricFieldAtGradQfContacts() &&
                    detail::edgeTouchesContactElement(mesh_, edgeCells_, e, contactNodes))
                    return electricField;
                bool validGradient = false;
                const Point2 gradient = detail::edgeAveragedCellScalarGradient(
                    edgeCells_, mesh_, e, qfAt, validGradient);
                return validGradient
                    ? gradient.norm() * fieldFactor
                    : edgeQfField;
            }
            if (rawVanOverstraetenDebug)
                return edgeQfField;
            return detail::edgeHighFieldDrivingField(
                qfImpact, edgeQfField, electricField, edgeCells_, mesh_, e, contactNodes,
                impactIonizationConfig_.useElectricFieldAtGradQfContacts(true));
        };
        const Real electronCoefficientField = evaluateElectronCarrier
            ? coefficientField(electronQfField, electronQfAt) : 0.0;
        const Real holeCoefficientField = evaluateHoleCarrier
            ? coefficientField(holeQfField, holeQfAt) : 0.0;
        const bool electronVectorMobilityFieldAffected =
            vectorQfMobility &&
            perturbation.electronQfNode < mesh_.numNodes() &&
            edgeStencilContainsNode(e, perturbation.electronQfNode);
        const bool holeVectorMobilityFieldAffected =
            vectorQfMobility &&
            perturbation.holeQfNode < mesh_.numNodes() &&
            edgeStencilContainsNode(e, perturbation.holeQfNode);
        const Real electronQfMobilityField = electronQfField;
        const std::function<Real(Index)> trialElectronCellDrive = [&](Index id) {
            return electronVectorMobilityFieldAffected
                ? detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phinAt, fieldFactor)
                : electronVectorMobilityFields[id];
        };
        const Real holeQfMobilityField = holeQfField;
        const std::function<Real(Index)> trialHoleCellDrive = [&](Index id) {
            return holeVectorMobilityFieldAffected
                ? detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phipAt, fieldFactor)
                : holeVectorMobilityFields[id];
        };
        const Real electronMobilityField = evaluateElectronCarrier
            ? detail::contactCellElectricFieldMagnitudeForMobility(
                mobilityConfig_, mesh_, edgeCells_, cellMaterials_, e,
                psiAt, fieldFactor,
                qfMobility ? electronQfMobilityField : electricField,
                nullptr, &contactNodes)
            : 0.0;
        const Real holeMobilityField = evaluateHoleCarrier
            ? detail::contactCellElectricFieldMagnitudeForMobility(
                mobilityConfig_, mesh_, edgeCells_, cellMaterials_, e,
                psiAt, fieldFactor,
                qfMobility ? holeQfMobilityField : electricField,
                nullptr, &contactNodes)
            : 0.0;
        const Real nAvg = 0.5 * (n_i + n_j);
        const Real pAvg = 0.5 * (p_i + p_j);
        const Real nMid = avalancheFluxProxyUsesMidpoint
            ? avalancheMidpointDensity(n_i, n_j, psi_i, psi_j) : 0.0;
        const Real pMid = avalancheFluxProxyUsesMidpoint
            ? avalancheMidpointDensity(p_i, p_j, psi_j, psi_i) : 0.0;
        const Real signedElectricField01 = -(psi_j - psi_i) / h * fieldFactor;
        const Real edgeArea = edgeAssemblyKernels_[e].avalancheSourceArea;

        VectorXd perturbedMobilityPsi;
        const VectorXd* psiForAvalancheMobility = &psi;
        if ((surfaceMobilityEnabled_ || cellContactMobility) &&
            perturbation.psiNode < mesh_.numNodes()) {
            perturbedMobilityPsi = psi;
            perturbedMobilityPsi(static_cast<int>(perturbation.psiNode)) =
                psiAt(perturbation.psiNode);
            psiForAvalancheMobility = &perturbedMobilityPsi;
        }
        VectorXd perturbedN, perturbedP;
        const VectorXd* nForAvalancheMobility = &n;
        const VectorXd* pForAvalancheMobility = &p;
        if (densityMobility) {
            perturbedN = n;
            perturbedP = p;
            for (Index node : {perturbation.psiNode, perturbation.electronQfNode,
                               perturbation.holeQfNode}) {
                if (node >= mesh_.numNodes()) continue;
                perturbedN(node) = vela::electronDensity(
                    niElectron_[node], Nc_[node], psiAt(node), phinAt(node), Vt_,
                    carrierStatisticsModel_);
                perturbedP(node) = vela::holeDensity(
                    niHole_[node], Nv_[node], psiAt(node), phipAt(node), Vt_,
                    carrierStatisticsModel_);
            }
            nForAvalancheMobility = &perturbedN;
            pForAvalancheMobility = &perturbedP;
        }
        const auto edgeHasEndpoint = [&](Index queryEdge, Index node) {
            if (node >= mesh_.numNodes())
                return false;
            const EdgeAssemblyKernel& query =
                edgeAssemblyKernels_[queryEdge];
            return query.n0 == node || query.n1 == node;
        };
        const auto electronFluxAffected = [&](Index queryEdge) {
            if (densityMobility && edgeHasEndpoint(queryEdge, perturbation.holeQfNode))
                return true;
            if (perturbation.psiNode < mesh_.numNodes() &&
                (surfaceMobilityEnabled_ ||
                 (cellContactMobility && edgeAssemblyKernels_[queryEdge].touchesTransportContact &&
                  edgeStencilContainsNode(queryEdge, perturbation.psiNode)) ||
                 edgeHasEndpoint(queryEdge, perturbation.psiNode))) {
                return true;
            }
            if (perturbation.electronQfNode >= mesh_.numNodes())
                return false;
            return vectorQfMobility
                ? edgeStencilContainsNode(
                    queryEdge, perturbation.electronQfNode)
                : edgeHasEndpoint(
                    queryEdge, perturbation.electronQfNode);
        };
        const auto holeFluxAffected = [&](Index queryEdge) {
            if (densityMobility && edgeHasEndpoint(queryEdge, perturbation.electronQfNode))
                return true;
            if (perturbation.psiNode < mesh_.numNodes() &&
                (surfaceMobilityEnabled_ ||
                 (cellContactMobility && edgeAssemblyKernels_[queryEdge].touchesTransportContact &&
                  edgeStencilContainsNode(queryEdge, perturbation.psiNode)) ||
                 edgeHasEndpoint(queryEdge, perturbation.psiNode))) {
                return true;
            }
            if (perturbation.holeQfNode >= mesh_.numNodes())
                return false;
            return vectorQfMobility
                ? edgeStencilContainsNode(
                    queryEdge, perturbation.holeQfNode)
                : edgeHasEndpoint(
                    queryEdge, perturbation.holeQfNode);
        };

        auto signedElectronFluxForEdge = [&](Index queryEdge) -> Real {
            ++avalancheNeighborFluxRequests;
            if (!electronFluxAffected(queryEdge)) {
                ++avalancheBaseFluxReuses;
                return avalancheBaseElectronFlux[queryEdge];
            }
            if (avalancheElectronFluxStamp[queryEdge] == fluxGeneration) {
                ++avalancheFluxCacheHits;
                return avalancheElectronFluxCache[queryEdge];
            }
            ++avalancheFluxCacheMisses;
            ++avalanchePerturbedFluxRecomputations;
            auto cacheResult = [&](Real value) {
                avalancheElectronFluxStamp[queryEdge] = fluxGeneration;
                avalancheElectronFluxCache[queryEdge] = value;
                return value;
            };
            const bool useBaseVectorMobilityField =
                !vectorQfMobility ||
                perturbation.electronQfNode >= mesh_.numNodes() ||
                !edgeStencilContainsNode(
                    queryEdge, perturbation.electronQfNode);
            return cacheResult(evaluateElectronAvalancheFlux(
                queryEdge, psiAt, phinAt, useBaseVectorMobilityField,
                psiForAvalancheMobility, nForAvalancheMobility, pForAvalancheMobility));
        };
        auto signedHoleFluxForEdge = [&](Index queryEdge) -> Real {
            ++avalancheNeighborFluxRequests;
            if (!holeFluxAffected(queryEdge)) {
                ++avalancheBaseFluxReuses;
                return avalancheBaseHoleFlux[queryEdge];
            }
            if (avalancheHoleFluxStamp[queryEdge] == fluxGeneration) {
                ++avalancheFluxCacheHits;
                return avalancheHoleFluxCache[queryEdge];
            }
            ++avalancheFluxCacheMisses;
            ++avalanchePerturbedFluxRecomputations;
            auto cacheResult = [&](Real value) {
                avalancheHoleFluxStamp[queryEdge] = fluxGeneration;
                avalancheHoleFluxCache[queryEdge] = value;
                return value;
            };
            const bool useBaseVectorMobilityField =
                !vectorQfMobility ||
                perturbation.holeQfNode >= mesh_.numNodes() ||
                !edgeStencilContainsNode(
                    queryEdge, perturbation.holeQfNode);
            return cacheResult(evaluateHoleAvalancheFlux(
                queryEdge, psiAt, phipAt, useBaseVectorMobilityField,
                psiForAvalancheMobility, nForAvalancheMobility, pForAvalancheMobility));
        };
        auto cellCurrentReconstructedFlux = [&](auto&& signedFluxForEdge) -> Real {
            if (e >= edgeCells_.size())
                return 0.0;
            Real edgeSum = 0.0;
            int adjacentCellCount = 0;
            for (Index cellId : edgeCells_[e]) {
                if (cellId >= cellEdges.size())
                    continue;
                Real cellSum = 0.0;
                int cellEdgeCount = 0;
                for (Index otherEdge : cellEdges[cellId]) {
                    cellSum += std::abs(signedFluxForEdge(otherEdge));
                    ++cellEdgeCount;
                }
                if (cellEdgeCount <= 0)
                    continue;
                edgeSum += cellSum / static_cast<Real>(cellEdgeCount);
                ++adjacentCellCount;
            }
            return adjacentCellCount > 0
                ? edgeSum / static_cast<Real>(adjacentCellCount)
                : 0.0;
        };

        auto cellVectorCurrentReconstructedFlux = [&](auto&& signedFluxForEdge) -> Real {
            if (e >= edgeCells_.size())
                return 0.0;
            Real edgeSum = 0.0;
            int adjacentCellCount = 0;
            for (Index cellId : edgeCells_[e]) {
                if (cellId >= cellEdges.size())
                    continue;
                Real a00 = 0.0;
                Real a01 = 0.0;
                Real a11 = 0.0;
                Real b0 = 0.0;
                Real b1 = 0.0;
                Real absSum = 0.0;
                int used = 0;
                for (Index otherEdge : cellEdges[cellId]) {
                    const Edge& other = mesh_.getEdge(otherEdge);
                    if (other.length <= 1.0e-30)
                        continue;
                    const Node& n0 = mesh_.getNode(other.n0);
                    const Node& n1 = mesh_.getNode(other.n1);
                    const Real tx = (n1.x - n0.x) / other.length;
                    const Real ty = (n1.y - n0.y) / other.length;
                    const Real flux = signedFluxForEdge(otherEdge);
                    a00 += tx * tx;
                    a01 += tx * ty;
                    a11 += ty * ty;
                    b0 += tx * flux;
                    b1 += ty * flux;
                    absSum += std::abs(flux);
                    ++used;
                }
                const Real det = a00 * a11 - a01 * a01;
                const Real scale = std::max({std::abs(a00 * a11), std::abs(a01 * a01), Real{1.0}});
                const Real cellMagnitude = (used >= 2 && std::abs(det) > 1.0e-24 * scale)
                    ? std::sqrt(
                        std::pow((b0 * a11 - b1 * a01) / det, 2) +
                        std::pow((a00 * b1 - a01 * b0) / det, 2))
                    : (used > 0 ? absSum / static_cast<Real>(used) : 0.0);
                if (cellMagnitude <= 0.0)
                    continue;
                edgeSum += cellMagnitude;
                ++adjacentCellCount;
            }
            return adjacentCellCount > 0
                ? edgeSum / static_cast<Real>(adjacentCellCount)
                : 0.0;
        };

        auto dualFaceVectorCurrentReconstructedFlux = [&](auto&& signedFluxForEdge) -> Real {
            std::vector<Real> signedFlux(static_cast<std::size_t>(mesh_.numEdges()), 0.0);
            for (Index otherEdge = 0; otherEdge < mesh_.numEdges(); ++otherEdge)
                signedFlux[static_cast<std::size_t>(otherEdge)] = signedFluxForEdge(otherEdge);
            return detail::medianDualFaceVectorReconstructedEdgeFluxMagnitude(
                e, signedFlux, edgeCells_, cellEdges, mesh_);
        };
        const auto nodalCurrentVector = [&](Index node, auto&& signedFluxForEdge)
            -> Point2 {
            if (node >= nodalCurrentReconstructionKernels_.size())
                return Point2::Zero();
            const NodalCurrentReconstructionKernel& reconstruction =
                nodalCurrentReconstructionKernels_[node];
            Real b0 = 0.0;
            Real b1 = 0.0;
            Point2 fallback = Point2::Zero();
            for (const NodalCurrentReconstructionTerm& term :
                 reconstruction.terms) {
                const Real flux = signedFluxForEdge(term.edgeId);
                b0 += term.weight * term.tangent.x() * flux;
                b1 += term.weight * term.tangent.y() * flux;
                fallback += term.weight * flux * term.tangent;
            }
            if (reconstruction.useLeastSquares) {
                return Point2{
                    (b0 * reconstruction.a11 - b1 * reconstruction.a01) /
                        reconstruction.determinant,
                    (reconstruction.a00 * b1 - reconstruction.a01 * b0) /
                        reconstruction.determinant};
            }
            if (reconstruction.fallbackWeight > 0.0)
                return Point2(fallback / reconstruction.fallbackWeight);
            return Point2::Zero();
        };
        detail::EdgeAveragedNodalCurrent electronNodalReconstruction;
        detail::EdgeAveragedNodalCurrent holeNodalReconstruction;
        bool hasElectronNodalReconstruction = false;
        bool hasHoleNodalReconstruction = false;
        auto reconstructedElectronNodalCurrent = [&]()
            -> const detail::EdgeAveragedNodalCurrent& {
            if (hasElectronNodalReconstruction)
                return electronNodalReconstruction;
            avalancheNodalReconstructionCalls += 2;
            const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[e];
            const Point2 current0 = nodalCurrentVector(
                edge.n0, signedElectronFluxForEdge);
            const Point2 current1 = nodalCurrentVector(
                edge.n1, signedElectronFluxForEdge);
            electronNodalReconstruction = {
                0.5 * (current0 + current1),
                0.5 * (current0.norm() + current1.norm())};
            hasElectronNodalReconstruction = true;
            return electronNodalReconstruction;
        };
        auto reconstructedHoleNodalCurrent = [&]()
            -> const detail::EdgeAveragedNodalCurrent& {
            if (hasHoleNodalReconstruction)
                return holeNodalReconstruction;
            avalancheNodalReconstructionCalls += 2;
            const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[e];
            const Point2 current0 = nodalCurrentVector(
                edge.n0, signedHoleFluxForEdge);
            const Point2 current1 = nodalCurrentVector(
                edge.n1, signedHoleFluxForEdge);
            holeNodalReconstruction = {
                0.5 * (current0 + current1),
                0.5 * (current0.norm() + current1.norm())};
            hasHoleNodalReconstruction = true;
            return holeNodalReconstruction;
        };
        Point2 edgeElectricVector = Point2::Zero();
        if (sentaurusEparallelImpact) {
            if (perturbation.psiNode >= mesh_.numNodes()) {
                edgeElectricVector = avalancheBaseElectricVector[e];
                ++avalancheElectricVectorReuses;
            } else {
                ++avalancheElectricVectorRecomputations;
                bool validElectricGradient = false;
                const Point2 electricGradient =
                    detail::edgeAveragedCellScalarGradient(
                        edgeCells_, mesh_, e, psiAt,
                        validElectricGradient);
                if (validElectricGradient) {
                    edgeElectricVector = -fieldFactor * electricGradient;
                } else {
                    const Node& node0 = mesh_.getNode(idxI);
                    const Node& node1 = mesh_.getNode(idxJ);
                    edgeElectricVector = signedElectricField01 * Point2{
                        (node1.x - node0.x) / h,
                        (node1.y - node0.y) / h};
                }
            }
        }
        const Real mun = evaluateElectronCarrier ? cachedEdgeMobility(
            e, CarrierType::Electron, electronMobilityField,
            psiForAvalancheMobility, n_i, n_j, p_i, p_j,
            nForAvalancheMobility, pForAvalancheMobility, &phinState, &phipState,
            vectorQfMobility ? &trialElectronCellDrive : nullptr) : 0.0;
        const Real mup = evaluateHoleCarrier ? cachedEdgeMobility(
            e, CarrierType::Hole, holeMobilityField,
            psiForAvalancheMobility, n_i, n_j, p_i, p_j,
            nForAvalancheMobility, pForAvalancheMobility, &phinState, &phipState,
            vectorQfMobility ? &trialHoleCellDrive : nullptr) : 0.0;
        const bool evaluateDirectElectronFlux =
            mun > 0.0 && directEdgeFluxRequired;
        const bool evaluateDirectHoleFlux =
            mup > 0.0 && directEdgeFluxRequired;
        avalancheDirectFluxEvaluations +=
            static_cast<std::uint64_t>(evaluateDirectElectronFlux) +
            static_cast<std::uint64_t>(evaluateDirectHoleFlux);
        avalancheDirectFluxSkips +=
            static_cast<std::uint64_t>(mun > 0.0 && !evaluateDirectElectronFlux) +
            static_cast<std::uint64_t>(mup > 0.0 && !evaluateDirectHoleFlux);
        const Real signedFluxN = evaluateDirectElectronFlux
            ? signedElectronFluxForEdge(e)
            : 0.0;
        const Real signedFluxP = evaluateDirectHoleFlux
            ? signedHoleFluxForEdge(e)
            : 0.0;
        const Real conservedTotalFluxMagnitude = conservedTotalCurrent
            ? detail::conservedTotalCurrentFluxMagnitude(signedFluxN, signedFluxP)
            : 0.0;

        Real electronSource = 0.0;
        if (mun > 0.0) {
            const Real electronImpactField =
                sentaurusEparallelImpact
                ? detail::sentaurusEparallelAvalancheDrivingField(
                    edgeElectricVector,
                    nodalVectorCurrentReconstructedCurrent
                        ? Point2(-reconstructedElectronNodalCurrent().vector)
                        : Point2(-perturbedEdgeCellCurrent(e, signedElectronFluxForEdge,
                            edgeCells_, cellEdges, mesh_)))
                : (currentAlignedImpact
                ? detail::parallelCurrentAvalancheDrivingField(signedElectricField01, signedFluxN)
                : interpolatedAvalancheField(
                    electronCoefficientField, electricField, nAvg,
                    impactIonizationConfig_.electronDrivingForceRefDensity));
            const Real rawFluxN = std::abs(signedFluxN);
            const Real reconstructedFluxN = dualFaceVectorCurrentMagnitude
                ? dualFaceVectorCurrentReconstructedFlux(signedElectronFluxForEdge)
                : (nodalVectorCurrentReconstructedCurrent
                    ? reconstructedElectronNodalCurrent().magnitude
                    : (cellVectorCurrentReconstructedCurrent
                    ? cellVectorCurrentReconstructedFlux(signedElectronFluxForEdge)
                    : (cellCurrentReconstructedCurrent
                        ? cellCurrentReconstructedFlux(signedElectronFluxForEdge)
                        : rawFluxN)));
            const Real fluxN = avalancheFluxProxy(
                rawFluxN,
                reconstructedFluxN,
                mun,
                nMid,
                electronImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            const Real alphaN = impactIonization_->electronCoefficient(electronImpactField);
            electronSource = alphaN * fluxN * edgeArea;
        }

        Real holeSource = 0.0;
        if (mup > 0.0) {
            const Real holeImpactField =
                sentaurusEparallelImpact
                ? detail::sentaurusEparallelAvalancheDrivingField(
                    edgeElectricVector,
                    nodalVectorCurrentReconstructedCurrent
                        ? Point2(reconstructedHoleNodalCurrent().vector)
                        : perturbedEdgeCellCurrent(e, signedHoleFluxForEdge,
                            edgeCells_, cellEdges, mesh_))
                : (currentAlignedImpact
                ? detail::parallelCurrentAvalancheDrivingField(signedElectricField01, signedFluxP)
                : interpolatedAvalancheField(
                    holeCoefficientField, electricField, pAvg,
                    impactIonizationConfig_.holeDrivingForceRefDensity));
            const Real rawFluxP = std::abs(signedFluxP);
            const Real reconstructedFluxP = dualFaceVectorCurrentMagnitude
                ? dualFaceVectorCurrentReconstructedFlux(signedHoleFluxForEdge)
                : (nodalVectorCurrentReconstructedCurrent
                    ? reconstructedHoleNodalCurrent().magnitude
                    : (cellVectorCurrentReconstructedCurrent
                    ? cellVectorCurrentReconstructedFlux(signedHoleFluxForEdge)
                    : (cellCurrentReconstructedCurrent
                        ? cellCurrentReconstructedFlux(signedHoleFluxForEdge)
                        : rawFluxP)));
            const Real fluxP = avalancheFluxProxy(
                rawFluxP,
                reconstructedFluxP,
                mup,
                pMid,
                holeImpactField,
                electricField,
                conservedTotalFluxMagnitude);
            const Real alphaP = impactIonization_->holeCoefficient(holeImpactField);
            holeSource = alphaP * fluxP * edgeArea;
        }

        detail::EdgeAvalancheDirectionalWeights weights;
        if (directionalEdgePartition) {
            if (evaluateElectronCarrier && evaluateHoleCarrier) {
                weights = detail::edgeAvalancheDirectionalWeights(
                    edgeCells_, mesh_, e, electronQfAt, holeQfAt);
            } else if (evaluateElectronCarrier) {
                const Real electronDot = detail::edgeMinusGradientUnitDot(
                    edgeCells_, mesh_, e, electronQfAt);
                weights.electronNode0 =
                    std::clamp(0.5 + 0.5 * electronDot, 0.0, 1.0);
                weights.electronNode1 = 1.0 - weights.electronNode0;
            } else if (evaluateHoleCarrier) {
                const Real holeDot = detail::edgeMinusGradientUnitDot(
                    edgeCells_, mesh_, e, holeQfAt);
                weights.holeNode1 =
                    std::clamp(0.5 + 0.5 * holeDot, 0.0, 1.0);
                weights.holeNode0 = 1.0 - weights.holeNode1;
            }
        }
        if (evaluateElectronCarrier) {
            sources.electronNode0 = weights.electronNode0 * electronSource;
            sources.electronNode1 = weights.electronNode1 * electronSource;
        }
        if (evaluateHoleCarrier) {
            sources.holeNode0 = weights.holeNode0 * holeSource;
            sources.holeNode1 = weights.holeNode1 * holeSource;
        }
        sources.node0 = sources.electronNode0 + sources.holeNode0;
        sources.node1 = sources.electronNode1 + sources.holeNode1;
        return sources;
    };

    struct EndpointState {
        Real psi, qfLocal, qfRelative;
        Real reference, logDensityRatio;
        Real eta, density, fermiDensity;
    };
    struct EndpointCache {
        Index edge = std::numeric_limits<Index>::max();
        std::array<EndpointState, 8> entries;
        std::size_t size = 0;
        std::size_t replacement = 0;
    };
    struct EdgeContribution {
        Index edge;
        int row, col;
        Real value;
    };
    struct EdgeWorker {
        std::array<EndpointCache, 2> electronEndpoints, holeEndpoints;
        std::vector<EndpointCache> electronNodes, holeNodes;
        VectorXd trialPotential;
        std::uint64_t endpointCacheHits = 0, endpointCacheMisses = 0;
        std::size_t contributionCount = 0;
        std::vector<EdgeContribution> buffer;
        std::vector<unsigned char> carrierFlags;
    };
    const bool needsTrialMobilityPotential = surfaceMobilityEnabled_ || cellContactMobility;
    const bool cacheAtNodes = fermiNodeCacheEnabled_ && usesFermiDirac_;
    const auto initWorker = [&](EdgeWorker& worker) {
        if (needsTrialMobilityPotential)
            worker.trialPotential = psi;
        if (cacheAtNodes) {
            worker.electronNodes.resize(mesh_.numNodes());
            worker.holeNodes.resize(mesh_.numNodes());
        }
    };
    // Generalized Einstein also needs the auxiliary population and eta.
    const bool needsElectronEinsteinState = !fermiNodeCacheEnabled_ ||
        carrierStatistics_.sgFormulation != FermiSgFormulation::EffectivePotential;
    if (cacheAtNodes)
        incrementPerformanceCounter("jacobian.fermi_node_cache_assemblies");
    std::uint64_t endpointCacheHits = 0, endpointCacheMisses = 0;
    const auto endpointState = [&](EdgeWorker& worker, EndpointCache& cache, Index edge,
                                   Real potential, Real localQf, Real relativeQf,
                                   Real reference, Real logDensityRatio,
                                   auto&& evaluate) {
        if (cache.edge != edge) {
            cache.edge = edge;
            cache.size = 0;
        }
        const auto same = [](Real x, Real y) {
            return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
        };
        for (std::size_t k = 0; k < cache.size; ++k) {
            const auto& value = cache.entries[k];
            if (same(value.psi, potential) && same(value.qfLocal, localQf) &&
                same(value.qfRelative, relativeQf) && same(value.reference, reference) &&
                same(value.logDensityRatio, logDensityRatio)) {
                ++worker.endpointCacheHits;
                return value;
            }
        }
        ++worker.endpointCacheMisses;
        EndpointState value = evaluate();
        value.psi = potential;
        value.qfLocal = localQf;
        value.qfRelative = relativeQf;
        value.reference = reference;
        value.logDensityRatio = logDensityRatio;
        if (cache.size < cache.entries.size())
            cache.entries[cache.size++] = value;
        else if (fermiNodeCacheEnabled_)
            cache.entries[cache.replacement++ % cache.entries.size()] = value;
        return value;
    };

    const auto withTrialMobilityPotential = [&](VectorXd& trialMobilityPotential,
                                      int i, int j, Real psiI, Real psiJ,
                                      Index extraNode, Real extraPsi,
                                      const auto& evaluate) {
        if (!needsTrialMobilityPotential)
            return evaluate(psi);
        trialMobilityPotential(i) = psiI;
        trialMobilityPotential(j) = psiJ;
        const bool hasExtraNode = extraNode < mesh_.numNodes();
        if (hasExtraNode)
            trialMobilityPotential(extraNode) = extraPsi;
        const Real value = evaluate(trialMobilityPotential);
        trialMobilityPotential(i) = psi(i);
        trialMobilityPotential(j) = psi(j);
        if (hasExtraNode)
            trialMobilityPotential(extraNode) = psi(extraNode);
        return value;
    };

    auto evaluateElectronFlux =
        [&](EdgeWorker& worker, Index e, int i, int j, Real h,
            Real psi_i, Real psi_j, Real phin_i, Real phin_j,
            Real phip_i, Real phip_j,
            Real fixedMobility, Index surfacePsiNode,
            Real surfacePsiValue) -> Real {
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real couple_e = couple_[e];
        if (h <= 1.0e-30 || couple_e <= 0.0)
            return 0.0;
        const Index idxI = static_cast<Index>(i);
        const Index idxJ = static_cast<Index>(j);
        const Real electronReferenceI =
            electronQuasiFermiReferenceAt(idxI);
        const Real electronReferenceJ =
            electronQuasiFermiReferenceAt(idxJ);
        const Real phinJLocal = phin_j;
        phin_j = referencedValueRelativeTo(
            electronReferenceJ, phin_j, electronReferenceI);
        const Real electronPsi_i = electronTransportPotential(idxI, psi_i);
        const Real electronPsi_j = electronTransportPotential(idxJ, psi_j);
        const bool phuMob = isPhuMobModel(mobilityConfig_);
        Real mun = fixedMobility;
        // Trial fields and populations are needed only if mobility is reevaluated.
        if (!(fixedMobility >= 0.0) || (phuMob && !elementBoxPhuMob)) {
            const Real dpsi = psi_j - psi_i;
            const Real electricField = std::abs(dpsi / h) * fieldFactor;
            const bool freezePhuMobFieldDerivative =
                phuMob && !mobilityConfig_.jacobianFieldDerivatives;
            const Real frozenElectronMobilityField = qfMobility
                ? std::abs((phinState(j) - phinState(i)) / h) * fieldFactor
                : std::abs((psi(j) - psi(i)) / h) * fieldFactor;
            const Real rawMobilityField = freezePhuMobFieldDerivative
                    ? frozenElectronMobilityField
                : (qfMobility
                    ? std::abs((phin_j - phin_i) / h) * fieldFactor
                    : electricField);
            const Real electronMobilityField =
                detail::contactCellElectricFieldMagnitudeForMobility(
                    mobilityConfig_, mesh_, edgeCells_, cellMaterials_, e,
                    [&](Index node) {
                        if (freezePhuMobFieldDerivative) return psi(static_cast<int>(node));
                        return node == idxI ? psi_i : (node == idxJ ? psi_j :
                            (node == surfacePsiNode ? surfacePsiValue : psi(static_cast<int>(node))));
                    }, fieldFactor, rawMobilityField, nullptr, &contactNodes);
            const Real electronDensityI = electronDensityAt(
                idxI, psi_i - electronReferenceI, phin_i);
            const Real electronDensityJ = electronDensityAt(
                idxJ, psi_j - electronReferenceJ, phinJLocal);
            const Real holeReferenceI = holeQuasiFermiReferenceAt(idxI);
            const Real holeReferenceJ = holeQuasiFermiReferenceAt(idxJ);
            const Real holeDensityI = vela::holeDensity(
                ni_[idxI], Nv_[idxI], psi_i - holeReferenceI, phip_i,
                Vt_, carrierStatisticsModel_);
            const Real holeDensityJ = vela::holeDensity(
                ni_[idxJ], Nv_[idxJ], psi_j - holeReferenceJ, phip_j,
                Vt_, carrierStatisticsModel_);
            mun = withTrialMobilityPotential(worker.trialPotential, i, j, psi_i, psi_j, surfacePsiNode, surfacePsiValue,
                [&](const VectorXd& trial) {
                    return cachedEdgeMobility(e, CarrierType::Electron, electronMobilityField,
                        &trial, electronDensityI, electronDensityJ, holeDensityI, holeDensityJ,
                        &n, &p, &phinState, &phipState,
                        vectorQfMobility ? &electronCellDrive : nullptr);
                });
        }
        if (mun <= 0.0)
            return 0.0;
        const Real coef = mun * Vt_ * fieldFactor * couple_e / h;
        if (usesFermiDirac_) {
            const auto left = endpointState(worker, fermiNodeCacheEnabled_ ? worker.electronNodes[idxI] : worker.electronEndpoints[0],
                fermiNodeCacheEnabled_ ? idxI : e, psi_i, phin_i, phin_i,
                electronReferenceI, edgeKernel.electronLogNiNc0, [&] {
                EndpointState v{};
                v.density = electronDensityAt(idxI, psi_i - electronReferenceI, phin_i);
                if (needsElectronEinsteinState) {
                    const Real psiRelative = electronPsi_i - electronReferenceI;
                    v.eta = (psiRelative - phin_i) / Vt_ + edgeKernel.electronLogNiNc0;
                    v.fermiDensity = Nc_[idxI] * fermiDiracHalf(v.eta, carrierStatisticsModel_);
                }
                return v;
            });
            const auto right = endpointState(worker, fermiNodeCacheEnabled_ ? worker.electronNodes[idxJ] : worker.electronEndpoints[1],
                fermiNodeCacheEnabled_ ? idxJ : e, psi_j, phinJLocal, phin_j,
                electronReferenceI, edgeKernel.electronLogNiNc1, [&] {
                EndpointState v{};
                v.density = electronDensityAt(idxJ, psi_j - electronReferenceJ, phinJLocal);
                if (needsElectronEinsteinState) {
                    const Real psiRelative = electronPsi_j - electronReferenceI;
                    v.eta = (psiRelative - phin_j) / Vt_ + edgeKernel.electronLogNiNc1;
                    v.fermiDensity = Nc_[idxJ] * fermiDiracHalf(v.eta, carrierStatisticsModel_);
                }
                return v;
            });
            const Real driftPotential =
                electronPsi_j - electronPsi_i + edgeKernel.electronDriftOffset;
            return sgElectronFermiDiracQuantumContinuityFlux(
                left.density, right.density, left.fermiDensity, right.fermiDensity,
                left.eta, right.eta, driftPotential,
                phin_i, phin_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
        }
        return sgElectronBoltzmannContinuityFlux(
            niElectron_[idxI], niElectron_[idxJ],
            electronPsi_i - electronReferenceI,
            electronPsi_j - electronReferenceI,
            phin_i, phin_j, Vt_, coef,
            SGBoltzmannFluxPolicy{
                bgnEnabled_, compensatedEqualNiFlux_});
    };

    auto evaluateHoleFlux =
        [&](EdgeWorker& worker, Index e, int i, int j, Real h,
            Real psi_i, Real psi_j, Real phip_i, Real phip_j,
            Real phin_i, Real phin_j,
            Real fixedMobility, Index surfacePsiNode,
            Real surfacePsiValue) -> Real {
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real couple_e = couple_[e];
        if (h <= 1.0e-30 || couple_e <= 0.0)
            return 0.0;
        const Index idxI = static_cast<Index>(i);
        const Index idxJ = static_cast<Index>(j);
        const Real holeReferenceI = holeQuasiFermiReferenceAt(idxI);
        const Real holeReferenceJ = holeQuasiFermiReferenceAt(idxJ);
        const Real phipJLocal = phip_j;
        phip_j = referencedValueRelativeTo(
            holeReferenceJ, phip_j, holeReferenceI);
        const Real dpsi = psi_j - psi_i;
        const bool phuMob = isPhuMobModel(mobilityConfig_);
        Real mup = fixedMobility;
        if (!(fixedMobility >= 0.0) || (phuMob && !elementBoxPhuMob)) {
            const Real electricField = std::abs(dpsi / h) * fieldFactor;
            const bool freezePhuMobFieldDerivative =
                phuMob && !mobilityConfig_.jacobianFieldDerivatives;
            const Real frozenHoleMobilityField = qfMobility
                ? std::abs((phipState(j) - phipState(i)) / h) * fieldFactor
                : std::abs((psi(j) - psi(i)) / h) * fieldFactor;
            const Real rawMobilityField = freezePhuMobFieldDerivative
                    ? frozenHoleMobilityField
                : (qfMobility
                    ? std::abs((phip_j - phip_i) / h) * fieldFactor
                    : electricField);
            const Real holeMobilityField =
                detail::contactCellElectricFieldMagnitudeForMobility(
                    mobilityConfig_, mesh_, edgeCells_, cellMaterials_, e,
                    [&](Index node) {
                        if (freezePhuMobFieldDerivative) return psi(static_cast<int>(node));
                        return node == idxI ? psi_i : (node == idxJ ? psi_j :
                            (node == surfacePsiNode ? surfacePsiValue : psi(static_cast<int>(node))));
                    }, fieldFactor, rawMobilityField, nullptr, &contactNodes);
            const Real electronReferenceI = electronQuasiFermiReferenceAt(idxI);
            const Real electronReferenceJ = electronQuasiFermiReferenceAt(idxJ);
            const Real electronDensityI = electronDensityAt(
                idxI, psi_i - electronReferenceI, phin_i);
            const Real electronDensityJ = electronDensityAt(
                idxJ, psi_j - electronReferenceJ, phin_j);
            const Real holeDensityI = vela::holeDensity(
                ni_[idxI], Nv_[idxI], psi_i - holeReferenceI, phip_i,
                Vt_, carrierStatisticsModel_);
            const Real holeDensityJ = vela::holeDensity(
                ni_[idxJ], Nv_[idxJ], psi_j - holeReferenceJ, phipJLocal,
                Vt_, carrierStatisticsModel_);
            mup = withTrialMobilityPotential(worker.trialPotential, i, j, psi_i, psi_j, surfacePsiNode, surfacePsiValue,
                [&](const VectorXd& trial) {
                    return cachedEdgeMobility(e, CarrierType::Hole, holeMobilityField,
                        &trial, electronDensityI, electronDensityJ, holeDensityI, holeDensityJ,
                        &n, &p, &phinState, &phipState,
                        vectorQfMobility ? &holeCellDrive : nullptr);
                });
        }
        if (mup <= 0.0)
            return 0.0;
        const Real coef = mup * Vt_ * fieldFactor * couple_e / h;
        if (usesFermiDirac_) {
            const auto left = endpointState(worker, fermiNodeCacheEnabled_ ? worker.holeNodes[idxI] : worker.holeEndpoints[0],
                fermiNodeCacheEnabled_ ? idxI : e, psi_i, phip_i, phip_i,
                holeReferenceI, edgeKernel.holeLogNiNv0, [&] {
                EndpointState v{};
                const Real psiRelative = psi_i - holeReferenceI;
                v.eta = (phip_i - psiRelative) / Vt_ + edgeKernel.holeLogNiNv0;
                v.density = scaledFermiDiracHalf(Nv_[idxI], v.eta, carrierStatisticsModel_);
                return v;
            });
            const auto right = endpointState(worker, fermiNodeCacheEnabled_ ? worker.holeNodes[idxJ] : worker.holeEndpoints[1],
                fermiNodeCacheEnabled_ ? idxJ : e, psi_j, phip_j, phip_j,
                holeReferenceI, edgeKernel.holeLogNiNv1, [&] {
                EndpointState v{};
                const Real psiRelative = psi_j - holeReferenceI;
                v.eta = (phip_j - psiRelative) / Vt_ + edgeKernel.holeLogNiNv1;
                v.density = scaledFermiDiracHalf(Nv_[idxJ], v.eta, carrierStatisticsModel_);
                return v;
            });
            const Real driftPotential = dpsi + edgeKernel.holeDriftOffset;
            return sgHoleFermiDiracContinuityFlux(
                left.density, right.density, left.eta, right.eta, driftPotential,
                phip_i, phip_j, Vt_, coef, carrierStatistics_.effectiveSgFormulation());
        }
        return sgHoleBoltzmannContinuityFlux(
            niHole_[idxI], niHole_[idxJ],
            psi_i - holeReferenceI,
            psi_j - holeReferenceI,
            phip_i, phip_j, Vt_, coef,
            SGBoltzmannFluxPolicy{
                bgnEnabled_, compensatedEqualNiFlux_});
    };

    // For the edge-projected QF drive, differentiate the HFS multiplier
    // explicitly. A finite difference of the entire live flux can straddle
    // its narrow low-field transition even when the frozen-mobility flux is
    // smooth on the same perturbation scale. Preserve the residual model and
    // the lagged-Jacobian path; surface/contact-field paths keep their
    // existing stencils below.
    const auto qfMobilityFluxDerivative = [&](
        const std::vector<Real>& lowFields,
        const FieldMobilityParameters& parameters,
        Real drivingField, Real qfDrop, Real mobility, Real flux) {
        if (!highFieldMobilityEnabled_ || lowFields.empty() ||
            qfDrop == 0.0 || mobility <= 0.0)
            return Real{0.0};
        Real response = 0.0;
        for (Real lowField : lowFields) {
            const Real power = std::pow(
                lowField * drivingField / parameters.saturationVelocity,
                parameters.beta);
            const Real fraction = power <= 1.0
                ? power / (1.0 + power) : 1.0 / (1.0 + 1.0 / power);
            response += applyFieldMobilityLimit(
                lowField, drivingField, parameters) * fraction;
        }
        // d(mu)/d(drop) = -mean(mu_k * r_k^beta/(1+r_k^beta))/drop.
        // At zero drop the base SG flux vanishes; its mobility-feedback term
        // has zero limit, including for beta <= 1.
        return -(flux / qfDrop) *
            (response / static_cast<Real>(lowFields.size()) / mobility);
    };

    // Differentiate the composed mobility of each incident triangle.
    const auto addVectorQfMobilityFeedback =
        [&](Index e, CarrierType carrier, Real mobility, Real flux,
            int offset, bool population = false) {
        if (mobility <= 0.0 || flux == 0.0)
            return;
        const auto& kernel = edgeAssemblyKernels_[e];
        const bool electron = carrier == CarrierType::Electron;
        const auto& gradients = electron ? electronCellGradients : holeCellGradients;
        const auto& fields = electron ? electronVectorMobilityFields : holeVectorMobilityFields;
        std::array<Real, maxEdgeAvalancheStencilNodes> nodalResponse{};
        for (Index cellId : edgeCells_[e]) {
            if (!detail::isTransportMaterial(cellMaterials_[cellId]) || !gradients.valid[cellId])
                continue;
            const auto& cell = mesh_.getCell(cellId);
            if (mobilityConfig_.useElectricFieldAtGradQfContacts() &&
                detail::cellTouchesContact(cell, contactNodes))
                continue;
            const Real field = fields[cellId];
            if (!(field > 0.0))
                continue;
            const Real step = std::max(1e-5 * field, std::numeric_limits<Real>::min());
            const auto displacedMobility = [&](Real displacement) {
                const std::function<Real(Index)> drive = [&](Index id) {
                    return fields[id] + (id == cellId ? displacement : 0.0);
                };
                return cachedEdgeMobility(e, carrier, 0.0, &psi,
                    n(kernel.n0), n(kernel.n1), p(kernel.n0), p(kernel.n1),
                    &n, &p, &phinState, &phipState, &drive);
            };
            const Real response = (displacedMobility(step) - displacedMobility(-step)) / (2.0 * step);
            for (std::size_t k = 0; k < kernel.avalancheStencilNodeCount; ++k) {
                const Index node = kernel.avalancheStencilNodes[k];
                if (std::find(cell.node_ids.begin(), cell.node_ids.end(), node) == cell.node_ids.end())
                    continue;
                bool valid = false;
                Real area = 0.0;
                const Point2 basis = detail::cellScalarGradient(mesh_, cell,
                    [&](Index id) { return id == node ? 1.0 : 0.0; }, valid, area);
                nodalResponse[k] += (flux / mobility) * response *
                    gradients.gradients[cellId].dot(basis) * (fieldFactor * fieldFactor / field);
            }
        }
        for (std::size_t k = 0; k < kernel.avalancheStencilNodeCount; ++k) {
            const Real derivative = nodalResponse[k];
            const int node = kernel.avalancheStencilNodes[k];
            if (population) {
                addPopulation(offset + kernel.n0, node, derivative);
                addPopulation(offset + kernel.n1, node, -derivative);
                const Real density = electron ? n(node) : p(node);
                if (density > 0.0) {
                    const Real densityDerivative = derivative * (electron ? -Vt_ : Vt_) / density;
                    addPopulation(offset + kernel.n0, offset + node, densityDerivative);
                    addPopulation(offset + kernel.n1, offset + node, -densityDerivative);
                }
            } else {
                add(offset + kernel.n0, offset + node, derivative);
                add(offset + kernel.n1, offset + node, -derivative);
            }
        }
    };

    const auto addIalFeedback = [&](Index edgeId,CarrierType carrier,Real mu,Real flux,int offset) {
        if(!mobilityConfig_.ialmobTransportFeedbackDerivatives) return;
        if (mobilityConfig_.model != "ialmob" || !transportMobilityDerivative || mu<=0.) return;
        const auto& geometry=*mobilityConfig_.ialmobGeometry;
        const auto& state=*mobilityConfig_.ialmobState;
        const auto& edge=mesh_.getEdge(edgeId);
        for (const auto& contribution:geometry.edges[edgeId]) {
            const auto& support=geometry.cells[contribution.support];
            const auto& cell=mesh_.getCell(support.cellId);
            const auto& r=state.cells[contribution.support];
            const auto& derivatives=carrier==CarrierType::Electron?r.electron.derivative:r.hole.derivative;
            for (int k=0;k<9;++k) {
                const int col=(k%3==0?psiOffset():k%3==1?phinOffset():phipOffset())+cell.node_ids[k/3];
                const Real d=flux/mu*contribution.weight*derivatives[k];
                add(offset+edge.n0,col,d);add(offset+edge.n1,col,-d);
            }
        }
    };

    const auto recordCarrier = [&](unsigned char flags, int node) {
        if (flags & 1)
            hasElectronContribution[static_cast<std::size_t>(node)] = true;
        if (flags & 2)
            hasHoleContribution[static_cast<std::size_t>(node)] = true;
    };
    const auto scatterSerial = add;
    const auto evaluateEdge = [&](Index e, EdgeWorker& worker) {
        const auto add = [&](int row, int col, Real value) {
            if (edgeExperiment.mode == EdgeAssemblyMode::Serial) {
                scatterSerial(row, col, value);
                return;
            }
            if (value == 0.0 || constrainedRows[static_cast<std::size_t>(row)])
                return;
            if (edgeExperiment.mode == EdgeAssemblyMode::Buffered) {
                worker.buffer.push_back({e, row, col, value});
                return;
            }
            const Real scaled = scaleDerivative(row, col, value);
            std::atomic_ref<Real>(jacobianValues[scatterOffset(row, col, e)])
                .fetch_add(scaled, std::memory_order_relaxed);
            if (row == col)
                std::atomic_ref<Real>(assembledDiagonal[static_cast<std::size_t>(row)])
                    .fetch_add(scaled, std::memory_order_relaxed);
            ++worker.contributionCount;
        };
        const auto markCarrier = [&](CarrierType carrier, int first, int second) {
            const unsigned char flag = carrier == CarrierType::Electron ? 1 : 2;
            if (edgeExperiment.mode == EdgeAssemblyMode::Serial) {
                recordCarrier(flag, first);
                recordCarrier(flag, second);
            } else {
                worker.carrierFlags[static_cast<std::size_t>(first)] |= flag;
                worker.carrierFlags[static_cast<std::size_t>(second)] |= flag;
            }
        };
        const auto edgeElectronTransportFlux = [&](auto... arguments) {
            return evaluateElectronFlux(worker, arguments...);
        };
        const auto edgeHoleTransportFlux = [&](auto... arguments) {
            return evaluateHoleFlux(worker, arguments...);
        };
        const EdgeAssemblyKernel& edgeKernel = edgeAssemblyKernels_[e];
        const Real h = edgeKernel.length;
        if (h < 1.0e-30) return;

        const int i = static_cast<int>(edgeKernel.n0);
        const int j = static_cast<int>(edgeKernel.n1);
        const Real psi_i = x(psiOffset() + i) * potentialScale;
        const Real psi_j = x(psiOffset() + j) * potentialScale;
        const Real phin_i = x(phinOffset() + i) * potentialScale;
        const Real phin_j = x(phinOffset() + j) * potentialScale;
        const Real phip_i = x(phipOffset() + i) * potentialScale;
        const Real phip_j = x(phipOffset() + j) * potentialScale;
        const Real phin_j_from_i = referencedValueRelativeTo(
            electronQuasiFermiReferenceAt(edgeKernel.n1), phin_j,
            electronQuasiFermiReferenceAt(edgeKernel.n0));
        const Real phip_j_from_i = referencedValueRelativeTo(
            holeQuasiFermiReferenceAt(edgeKernel.n1), phip_j,
            holeQuasiFermiReferenceAt(edgeKernel.n0));
        const Real dpsi = psi_j - psi_i;
        const Real electricField = std::abs(dpsi / h) * fieldFactor;
        const Real electronMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phin_j_from_i - phin_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);
        const Real holeMobilityField = detail::mobilityHighFieldDrivingField(
            mobilityConfig_, e,
            std::abs((phip_j_from_i - phip_i) / h) * fieldFactor,
            electricField, contactElectricMobilityFields);
        const bool contactMobilityFallbackActive = mobilityConfig_.model != "ialmob" && transportMobilityDerivative &&
            mobilityConfig_.useElectricFieldAtGradQfContacts() && qfMobility &&
            edgeKernel.touchesTransportContact;
        const bool analyticQfMobilityFeedback =
            !elementBoxMasettiField && !isPhuMobModel(mobilityConfig_) && mobilityConfig_.model != "ialmob" && transportMobilityDerivative && qfMobility && !vectorQfMobility &&
            !surfaceMobilityEnabled_ && !contactMobilityFallbackActive;
        const bool vectorQfMobilityFeedback = mobilityConfig_.model != "ialmob" && transportMobilityDerivative &&
            highFieldMobilityEnabled_ && vectorQfMobility;
        const Real u = dpsi / Vt_;
        const Real Bu = bernoulli(u);
        const Real dBu = bernoulliDerivative(u);
        const Real Bminus = bernoulli(-u);
        const Real dBminusDu = -bernoulliDerivative(-u);

        const Real G = edgeKernel.poissonCoupling;
        add(psiOffset() + i, psiOffset() + i,  G);
        add(psiOffset() + i, psiOffset() + j, -G);
        add(psiOffset() + j, psiOffset() + i, -G);
        add(psiOffset() + j, psiOffset() + j,  G);

        // Preserve the existing finite-difference path outside the smooth
        // Boltzmann density interval, including the +/-500 exponent clamps.
        const bool stablePhuMobEdge = stablePhuMobDerivative &&
            std::abs((psi_i - electronQuantumPotential_V_(i) - electronQuasiFermiReferenceAt(edgeKernel.n0) - phin_i) / Vt_) < 500.0 &&
            std::abs((psi_j - electronQuantumPotential_V_(j) - electronQuasiFermiReferenceAt(edgeKernel.n1) - phin_j) / Vt_) < 500.0 &&
            std::abs((phip_i - psi_i + holeQuasiFermiReferenceAt(edgeKernel.n0)) / Vt_) < 500.0 &&
            std::abs((phip_j - psi_j + holeQuasiFermiReferenceAt(edgeKernel.n1)) / Vt_) < 500.0;
        if (elementBoxPhuMob && edgeKernel.activeTransport && !usesFermiDirac_ && !stablePhuMobEdge)
            throw std::invalid_argument("element_box_phumob Jacobian requires the smooth Boltzmann density interval; exponent-clamped states are not qualified.");
        // Every vertex of both adjacent cells can affect this edge mobility.
        // Scatter all carrier columns with the same conservative row signs.
        auto addBoxCarrierChain = [&](CarrierType carrier,Real flux,Real mobility) {
            const int rowOffset=carrier==CarrierType::Electron?phinOffset():phipOffset();
            if (elementBoxMasettiField) {
                for (const auto& term : detail::elementBoxMasettiFieldDerivatives(
                         edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, e, carrier,
                         mobilityConfig_, psi, phinState, phipState)) {
                    const int node = static_cast<int>(term.node);
                    const Real dPsi = flux / mobility * term.potential;
                    const Real dQf = flux / mobility * term.quasiFermi;
                    add(rowOffset + i, psiOffset() + node, dPsi);
                    add(rowOffset + j, psiOffset() + node, -dPsi);
                    add(rowOffset + i, rowOffset + node, dQf);
                    add(rowOffset + j, rowOffset + node, -dQf);
                }
                return;
            }
            for(const auto& term:detail::elementBoxPhuMobDerivatives(
                    edgeCells_,mesh_,doping_,cellMaterials_,e,carrier,mobilityConfig_,n,p,&psi,&phinState,&phipState)) {
                const int node=static_cast<int>(term.node);
                const Real etaN=(psi(node)-electronQuantumPotential_V_(node)-
                    electronQuasiFermiReferenceAt(term.node)-x(phinOffset()+node)*potentialScale)/Vt_;
                const Real etaP=(x(phipOffset()+node)*potentialScale-psi(node)+holeQuasiFermiReferenceAt(term.node))/Vt_;
                if(!usesFermiDirac_ && (std::abs(etaN)>=500.0 || std::abs(etaP)>=500.0))
                    throw std::invalid_argument("element_box_phumob adjacent vertex is outside the smooth density interval.");
                // Constitutive derivatives are with respect to log density.
                // Fermi populations require F_{-1/2}/F_{1/2}, not the
                // Boltzmann value one. Preserve all adjacent-cell columns.
                const Real responseN = usesFermiDirac_ && n(node)>0.
                    ? electronDensityDerivativeEtaAt(term.node,psi(node)-electronQuasiFermiReferenceAt(term.node),
                        x(phinOffset()+node)*potentialScale)/n(node) : 1.;
                const Real responseP = usesFermiDirac_ && p(node)>0.
                    ? holeDensityDerivativeEta(niHole_[term.node],Nv_[term.node],
                        psi(node)-holeQuasiFermiReferenceAt(term.node),x(phipOffset()+node)*potentialScale,
                        Vt_,carrierStatisticsModel_)/p(node) : 1.;
                const Real dn=detail::mobilityChainProduct(flux,mobility,term.electrons,Vt_,responseN);
                const Real dp=detail::mobilityChainProduct(flux,mobility,term.holes,Vt_,responseP);
                // Freeze only the direct transport mobility QF-gradient chain.
                // Population, psi, source AD and HFS geometry stay unchanged.
                const Real qfChain = diagnosticFreezeTransportQfMobility_ ? 0. : detail::mobilityChainProduct(flux,mobility,term.quasiFermi);
                for(const auto& [column,value]:std::array<std::pair<int,Real>,3>{{
                        {psiOffset()+node,dn-dp+detail::mobilityChainProduct(flux,mobility,term.potential)},{phinOffset()+node,-dn+(carrier==CarrierType::Electron?qfChain:0.)},{phipOffset()+node,dp+(carrier==CarrierType::Hole?qfChain:0.)}}}) {
                    add(rowOffset+i,column,value);
                    add(rowOffset+j,column,-value);
                }
            }
        };
        if (separateSgBands) {
            const auto addCarrier = [&](CarrierType carrier, Real field, const VectorXd& density) {
                const bool electron = carrier == CarrierType::Electron;
                const auto* cellDrive = vectorQfMobility
                    ? (electron ? &electronCellDrive : &holeCellDrive) : nullptr;
                const Real mu = cachedEdgeMobility(e, carrier, field, &psi,
                    n(i), n(j), p(i), p(j), &n, &p, &phinState, &phipState, cellDrive);
                if (mu <= 0.0)
                    return;
                markCarrier(carrier, i, j);
                const int offset = electron ? phinOffset() : phipOffset();
                const Real sign = electron ? 1.0 : -1.0;
                const Real coefficient = mu * Vt_ * fieldFactor * edgeKernel.coupling / h;
                const Real argument = separateSgBandArgument(i, j, psi_i, psi_j, electron);
                const Real driftDerivative = -sign * coefficient / Vt_ *
                    (bernoulliDerivative(-argument) * density(i) +
                     bernoulliDerivative(argument) * density(j));
                const Real leftDensityChain = sign * coefficient / Vt_ *
                    bernoulli(-argument) * density(i);
                const Real rightDensityChain = -sign * coefficient / Vt_ *
                    bernoulli(argument) * density(j);
                const auto scatter = [&](int column, Real derivative) {
                    add(offset + i, column, derivative);
                    add(offset + j, column, -derivative);
                };
                scatter(i, -driftDerivative + leftDensityChain);
                scatter(j, driftDerivative + rightDensityChain);
                scatter(offset + i, -leftDensityChain);
                scatter(offset + j, -rightDensityChain);
                if (transportMobilityDerivative) {
                    const Real flux = legacyPopulationContinuityFlux(
                        i, j, psi_i, psi_j, density(i), density(j), coefficient, electron);
                    addBoxCarrierChain(carrier, flux, mu);
                }
            };
            addCarrier(CarrierType::Electron, electronMobilityField, n);
            addCarrier(CarrierType::Hole, holeMobilityField, p);
            return;
        }
        if (directPopulationTransport) {
            const Real logNiRatio = bgnEnabled_ && ni_[i] > 0.0 && ni_[j] > 0.0
                ? std::log(ni_[j] / ni_[i]) : 0.0;
            const auto addCarrier = [&](CarrierType carrier, Real field, Real qfDrop,
                                        const VectorXd& density) {
                const auto* cellDrive = vectorQfMobility
                    ? (carrier == CarrierType::Electron ? &electronCellDrive : &holeCellDrive)
                    : nullptr;
                const Real mu = cachedEdgeMobility(e, carrier, field, &psi,
                    n(i), n(j), p(i), p(j), &n, &p, &phinState, &phipState, cellDrive);
                if (mu <= 0.0)
                    return;
                markCarrier(carrier, i, j);
                const bool electron = carrier == CarrierType::Electron;
                const int offset = electron ? phinOffset() : phipOffset();
                const Real sign = electron ? 1.0 : -1.0;
                const Real coefficient = mu * Vt_ * fieldFactor * edgeKernel.coupling / h;
                const Real argument = sign * u + logNiRatio;
                const Real left = coefficient * bernoulli(-argument);
                const Real right = -coefficient * bernoulli(argument);
                const Real potentialDerivative = -sign * coefficient / Vt_ *
                    (bernoulliDerivative(-argument) * density(i) +
                     bernoulliDerivative(argument) * density(j));
                auto scatter = [&](int column, Real derivative) {
                    addPopulation(offset + i, column, derivative);
                    addPopulation(offset + j, column, -derivative);
                };
                scatter(i, -potentialDerivative);
                scatter(j, potentialDerivative);
                scatter(offset + i, left);
                scatter(offset + j, right);
                if (!transportMobilityDerivative ||
                    (!elementBoxMasettiField && !vectorQfMobilityFeedback && field == 0.0))
                    return;
                const Real flux = legacyPopulationContinuityFlux(i, j, psi_i, psi_j,
                    density(i), density(j), coefficient, electron);
                if (elementBoxMasettiField) {
                    for (const auto& term : detail::elementBoxMasettiFieldDerivatives(
                             edgeCells_, mesh_, doping_, *mobility_, cellMaterials_, e, carrier,
                             mobilityConfig_, psi, phinState, phipState)) {
                        const int node = static_cast<int>(term.node);
                        const Real factor = flux / mu;
                        scatter(node, factor * (term.potential + term.quasiFermi));
                        if (density(node) > 0.0)
                            scatter(offset + node, -sign * Vt_ * factor * term.quasiFermi / density(node));
                    }
                    return;
                }
                if (vectorQfMobilityFeedback) {
                    addVectorQfMobilityFeedback(e, carrier, mu, flux, offset, true);
                    return;
                }
                const Real drop = qfMobility ? qfDrop : dpsi;
                const Real mobilityDerivative = qfMobilityFluxDerivative(
                    electron ? edgeKernel.electronLowFieldMobilities : edgeKernel.holeLowFieldMobilities,
                    electron ? mobilityConfig_.electronField : mobilityConfig_.holeField,
                    field, field, mu, flux) * std::copysign(fieldFactor / h, drop);
                scatter(i, -mobilityDerivative);
                scatter(j, mobilityDerivative);
                if (qfMobility) {
                    if (density(i) > 0.0)
                        scatter(offset + i, mobilityDerivative * sign * Vt_ / density(i));
                    if (density(j) > 0.0)
                        scatter(offset + j, -mobilityDerivative * sign * Vt_ / density(j));
                }
            };
            addCarrier(CarrierType::Electron, electronMobilityField, phin_j_from_i - phin_i,
                       n);
            addCarrier(CarrierType::Hole, holeMobilityField, phip_j_from_i - phip_i,
                       p);
            return;
        }
        const Real mun = elementQfCurrent ? 0.0 : cachedEdgeMobility(
            e, CarrierType::Electron, electronMobilityField, &psi,
            n(i), n(j), p(i), p(j), &n, &p, &phinState, &phipState,
            vectorQfMobility ? &electronCellDrive : nullptr);
        if (mun > 0.0) {
            if (elementBoxPhuMob && usesFermiDirac_)
                addBoxCarrierChain(CarrierType::Electron, edgeElectronTransportFlux(
                    e,i,j,h,psi_i,psi_j,phin_i,phin_j,phip_i,phip_j,mun,noPerturbedNode,0.),mun);
            if (mobilityConfig_.model == "ialmob") {
                addIalFeedback(e, CarrierType::Electron, mun, edgeElectronTransportFlux(
                    e, i, j, h, psi_i, psi_j, phin_i, phin_j, phip_i, phip_j,
                    mun, noPerturbedNode, 0.), phinOffset());
            }
            markCarrier(CarrierType::Electron, i, j);

            if (vectorQfMobilityFeedback && !stablePhuMobEdge && !elementBoxPhuMob) {
                addVectorQfMobilityFeedback(e, CarrierType::Electron,
                    mun, edgeElectronTransportFlux(
                        e, i, j, h, psi_i, psi_j, phin_i, phin_j, phip_i, phip_j,
                        mun, noPerturbedNode, 0.0), phinOffset());
            }

            if ((transportMobilityDerivative && !stablePhuMobEdge && !elementBoxMasettiField) || usesFermiDirac_) {
                const Real vals[6] = {
                    psi_i, psi_j, phin_i, phin_j, phip_i, phip_j};
                const int cols[6] = {
                    psiOffset() + i, psiOffset() + j,
                    phinOffset() + i, phinOffset() + j,
                    phipOffset() + i, phipOffset() + j,
                };
                const Real fixedMobility =
                    elementBoxPhuMob || mobilityConfig_.model == "ialmob" || analyticQfMobilityFeedback || !transportMobilityDerivative ||
                        (vectorQfMobility && !surfaceMobilityEnabled_ && !densityMobility &&
                         (!mobilityConfig_.useElectricFieldAtGradQfContacts() ||
                          (!surfaceMobilityEnabled_ && !contactMobilityFallbackActive)))
                    ? mun : -1.0;
                const Real mobilityFeedback = analyticQfMobilityFeedback
                    ? qfMobilityFluxDerivative(
                        edgeKernel.electronLowFieldMobilities,
                        mobilityConfig_.electronField, electronMobilityField,
                        phin_j_from_i - phin_i, mun,
                        edgeElectronTransportFlux(
                            e, i, j, h, psi_i, psi_j, phin_i, phin_j, phip_i, phip_j,
                            mun, noPerturbedNode, 0.0))
                    : 0.0;
                const int derivativeCount = (isPhuMobModel(mobilityConfig_) || densityMobility) ? 6 : 4;
                for (int k = 0; k < derivativeCount; ++k) {
                    const Real step = legacyTransportJacobianStep_ * std::max(1.0, std::abs(vals[k]));
                    Real vp[6] = {
                        vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]};
                    Real vm[6] = {
                        vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]};
                    vp[k] += step;
                    vm[k] -= step;
                    const Real fp = edgeElectronTransportFlux(
                        e, i, j, h, vp[0], vp[1], vp[2], vp[3],
                        vp[4], vp[5], fixedMobility,
                        mesh_.numNodes(), 0.0);
                    const Real fm = edgeElectronTransportFlux(
                        e, i, j, h, vm[0], vm[1], vm[2], vm[3],
                        vm[4], vm[5], fixedMobility,
                        mesh_.numNodes(), 0.0);
                    const Real dF = (fp - fm) / (2.0 * step) +
                        (k == 2 ? -mobilityFeedback : k == 3 ? mobilityFeedback : 0.0);
                    add(phinOffset() + i, cols[k], dF);
                    add(phinOffset() + j, cols[k], -dF);
                    if (quantumTransport && k < 2) {
                        // At fixed mobility the electronic flux depends on
                        // psi and Lambda through the same band-edge difference.
                        addQuantum(phinOffset() + i, cols[k], -dF);
                        addQuantum(phinOffset() + j, cols[k], dF);
                    }
                }
                if (!elementBoxPhuMob && (surfaceMobilityEnabled_ || contactMobilityFallbackActive)) {
                    for (std::size_t stencilIndex = 0;
                         stencilIndex < edgeKernel.avalancheStencilNodeCount;
                         ++stencilIndex) {
                        const Index node =
                            edgeKernel.avalancheStencilNodes[stencilIndex];
                        if (node == edgeKernel.n0 || node == edgeKernel.n1)
                            continue;
                        const Real value = psi(static_cast<int>(node));
                        const Real step =
                            legacyTransportJacobianStep_ * std::max(1.0, std::abs(value));
                        const Real fp = edgeElectronTransportFlux(
                            e, i, j, h, vals[0], vals[1], vals[2], vals[3],
                            vals[4], vals[5], -1.0, node, value + step);
                        const Real fm = edgeElectronTransportFlux(
                            e, i, j, h, vals[0], vals[1], vals[2], vals[3],
                            vals[4], vals[5], -1.0, node, value - step);
                        const Real dF = (fp - fm) / (2.0 * step);
                        add(phinOffset() + i,
                            psiOffset() + static_cast<int>(node), dF);
                        add(phinOffset() + j,
                            psiOffset() + static_cast<int>(node), -dF);
                    }
                }
            } else {
                const Real coef = mun * Vt_ * fieldFactor * couple_[e] / h;
                Real dF_dpsi_i = 0.0;
                Real dF_dpsi_j = 0.0;
                Real dF_dphin_i = 0.0;
                Real dF_dphin_j = 0.0;
                const Index idxI = static_cast<Index>(i);
                const Index idxJ = static_cast<Index>(j);
                const Real electronU =
                    (dpsi - (electronQuantumPotential_V_(j)
                             - electronQuantumPotential_V_(i))) / Vt_;
                const Real eta = electronU + std::log(niElectron_[idxJ] / niElectron_[idxI]);
                const Real Bplus = bernoulli(eta);
                const Real Bminus = bernoulli(-eta);
                const Real dBplus = bernoulliDerivative(eta);
                const Real dBminusArg = bernoulliDerivative(-eta);
                const Real niI = niElectron_[idxI];
                const Real niJ = niElectron_[idxJ];
                const Real nI = niI * limitedExp(
                    (psi_i - electronQuantumPotential_V_(i)
                     - electronQuasiFermiReferenceAt(idxI) - phin_i) / Vt_);
                const Real nJ = niJ * limitedExp(
                    (psi_j - electronQuantumPotential_V_(j)
                     - electronQuasiFermiReferenceAt(idxJ) - phin_j) / Vt_);
                dF_dpsi_i = coef / Vt_ * ((dBminusArg + Bminus) * nI + dBplus * nJ);
                dF_dpsi_j = coef / Vt_ * (-dBminusArg * nI - (dBplus + Bplus) * nJ);
                dF_dphin_i = coef * Bminus * (-nI / Vt_);
                dF_dphin_j = coef * Bplus * ( nJ / Vt_);

                // Fixed-mobility partial; mobility chain terms are assembled separately.
                const Real stablePsi0 = psi_i - electronQuantumPotential_V_(i) - electronQuasiFermiReferenceAt(idxI);
                const Real stablePsi1 = psi_j - electronQuantumPotential_V_(j) - electronQuasiFermiReferenceAt(idxI);
                // Doping-only BGN changes eta but not d(eta)/d(psi). Its
                // residual already uses a stable quasi-Fermi difference;
                // differentiating that flux also preserves flat-qF equilibrium.
                if ((stableBgnPsiDerivative || ((stablePhuMobEdge || elementBoxMasettiField) && bgnEnabled_) ||
                     (!bgnEnabled_ && compensatedEqualNiFlux_ && niI == niJ)) &&
                    std::abs((stablePsi0 - phin_i) / Vt_) < 500.0 &&
                    std::abs((stablePsi1 - phin_j_from_i) / Vt_) < 500.0 &&
                    Bminus > 0.0) {
                    const Real stableFlux = sgElectronBoltzmannContinuityFlux(
                        niI, niJ, stablePsi0, stablePsi1, phin_i, phin_j_from_i,
                        Vt_, coef, SGBoltzmannFluxPolicy{bgnEnabled_,compensatedEqualNiFlux_});
                    const auto derivative = stable_sg::psiDerivative(stableFlux,
                        Bminus, dBminusArg, Vt_, true);
                    dF_dpsi_i = derivative[0]; dF_dpsi_j = derivative[1];
                }
                if (stablePhuMobEdge && !elementBoxPhuMob) {
                    const auto chain = detail::edgePhuMobLogDensityDerivatives(
                        edgeCells_, mesh_, doping_, cellMaterials_, e, CarrierType::Electron,
                        mobilityConfig_, {n(i), n(j), p(i), p(j)});
                    const Real flux = sgElectronBoltzmannContinuityFlux(
                        niI, niJ, stablePsi0, stablePsi1, phin_i, phin_j_from_i,
                        Vt_, coef, SGBoltzmannFluxPolicy{bgnEnabled_, compensatedEqualNiFlux_});
                    const Real factor = flux / mun / Vt_;
                    const Real dnI = factor * chain.electrons * (n(i) / (n(i) + n(j)));
                    const Real dnJ = factor * chain.electrons * (n(j) / (n(i) + n(j)));
                    const Real dpI = factor * chain.holes * (p(i) / (p(i) + p(j)));
                    const Real dpJ = factor * chain.holes * (p(j) / (p(i) + p(j)));
                    dF_dpsi_i += dnI - dpI;
                    dF_dpsi_j += dnJ - dpJ;
                    dF_dphin_i -= dnI;
                    dF_dphin_j -= dnJ;
                    const Real crossI = dpI;
                    const Real crossJ = dpJ;
                    add(phinOffset() + i, phipOffset() + i, crossI);
                    add(phinOffset() + i, phipOffset() + j, crossJ);
                    add(phinOffset() + j, phipOffset() + i, -crossI);
                    add(phinOffset() + j, phipOffset() + j, -crossJ);
                }
                if(elementBoxPhuMob || elementBoxMasettiField)
                    addBoxCarrierChain(CarrierType::Electron,sgElectronBoltzmannContinuityFlux(
                        niI,niJ,stablePsi0,stablePsi1,phin_i,phin_j_from_i,Vt_,coef,
                        SGBoltzmannFluxPolicy{bgnEnabled_,compensatedEqualNiFlux_}),mun);
                if (quantumTransport) {
                    addQuantum(phinOffset() + i, i, -dF_dpsi_i);
                    addQuantum(phinOffset() + j, i, dF_dpsi_i);
                    addQuantum(phinOffset() + i, j, -dF_dpsi_j);
                    addQuantum(phinOffset() + j, j, dF_dpsi_j);
                }
                add(phinOffset() + i, psiOffset() + i, dF_dpsi_i);
                add(phinOffset() + i, psiOffset() + j, dF_dpsi_j);
                add(phinOffset() + i, phinOffset() + i, dF_dphin_i);
                add(phinOffset() + i, phinOffset() + j, dF_dphin_j);
                add(phinOffset() + j, psiOffset() + i, -dF_dpsi_i);
                add(phinOffset() + j, psiOffset() + j, -dF_dpsi_j);
                add(phinOffset() + j, phinOffset() + i, -dF_dphin_i);
                add(phinOffset() + j, phinOffset() + j, -dF_dphin_j);
            }




        }

        const Real mup = elementQfCurrent ? 0.0 : cachedEdgeMobility(
            e, CarrierType::Hole, holeMobilityField, &psi,
            n(i), n(j), p(i), p(j), &n, &p, &phinState, &phipState,
            vectorQfMobility ? &holeCellDrive : nullptr);
        if (mup > 0.0) {
            if (elementBoxPhuMob && usesFermiDirac_)
                addBoxCarrierChain(CarrierType::Hole, edgeHoleTransportFlux(
                    e,i,j,h,psi_i,psi_j,phip_i,phip_j,phin_i,phin_j,mup,noPerturbedNode,0.),mup);
            if (mobilityConfig_.model == "ialmob") {
                addIalFeedback(e, CarrierType::Hole, mup, edgeHoleTransportFlux(
                    e, i, j, h, psi_i, psi_j, phip_i, phip_j, phin_i, phin_j,
                    mup, noPerturbedNode, 0.), phipOffset());
            }
            markCarrier(CarrierType::Hole, i, j);

            if (vectorQfMobilityFeedback && !stablePhuMobEdge && !elementBoxPhuMob) {
                addVectorQfMobilityFeedback(e, CarrierType::Hole,
                    mup, edgeHoleTransportFlux(
                        e, i, j, h, psi_i, psi_j, phip_i, phip_j, phin_i, phin_j,
                        mup, noPerturbedNode, 0.0), phipOffset());
            }

            if ((transportMobilityDerivative && !stablePhuMobEdge && !elementBoxMasettiField) || usesFermiDirac_) {
                const Real vals[6] = {
                    psi_i, psi_j, phip_i, phip_j, phin_i, phin_j};
                const int cols[6] = {
                    psiOffset() + i, psiOffset() + j,
                    phipOffset() + i, phipOffset() + j,
                    phinOffset() + i, phinOffset() + j,
                };
                const Real fixedMobility =
                    elementBoxPhuMob || mobilityConfig_.model == "ialmob" || analyticQfMobilityFeedback || !transportMobilityDerivative ||
                        (vectorQfMobility && !surfaceMobilityEnabled_ && !densityMobility &&
                         (!mobilityConfig_.useElectricFieldAtGradQfContacts() ||
                          (!surfaceMobilityEnabled_ && !contactMobilityFallbackActive)))
                    ? mup : -1.0;
                const Real mobilityFeedback = analyticQfMobilityFeedback
                    ? qfMobilityFluxDerivative(
                        edgeKernel.holeLowFieldMobilities,
                        mobilityConfig_.holeField, holeMobilityField,
                        phip_j_from_i - phip_i, mup,
                        edgeHoleTransportFlux(
                            e, i, j, h, psi_i, psi_j, phip_i, phip_j, phin_i, phin_j,
                            mup, noPerturbedNode, 0.0))
                    : 0.0;
                const int derivativeCount = (isPhuMobModel(mobilityConfig_) || densityMobility) ? 6 : 4;
                for (int k = 0; k < derivativeCount; ++k) {
                    const Real step = legacyTransportJacobianStep_ * std::max(1.0, std::abs(vals[k]));
                    Real vp[6] = {
                        vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]};
                    Real vm[6] = {
                        vals[0], vals[1], vals[2], vals[3], vals[4], vals[5]};
                    vp[k] += step;
                    vm[k] -= step;
                    const Real fp = edgeHoleTransportFlux(
                        e, i, j, h, vp[0], vp[1], vp[2], vp[3],
                        vp[4], vp[5], fixedMobility,
                        mesh_.numNodes(), 0.0);
                    const Real fm = edgeHoleTransportFlux(
                        e, i, j, h, vm[0], vm[1], vm[2], vm[3],
                        vm[4], vm[5], fixedMobility,
                        mesh_.numNodes(), 0.0);
                    const Real dF = (fp - fm) / (2.0 * step) +
                        (k == 2 ? -mobilityFeedback : k == 3 ? mobilityFeedback : 0.0);
                    add(phipOffset() + i, cols[k], dF);
                    add(phipOffset() + j, cols[k], -dF);
                }
                if (!elementBoxPhuMob && (surfaceMobilityEnabled_ || contactMobilityFallbackActive)) {
                    for (std::size_t stencilIndex = 0;
                         stencilIndex < edgeKernel.avalancheStencilNodeCount;
                         ++stencilIndex) {
                        const Index node =
                            edgeKernel.avalancheStencilNodes[stencilIndex];
                        if (node == edgeKernel.n0 || node == edgeKernel.n1)
                            continue;
                        const Real value = psi(static_cast<int>(node));
                        const Real step =
                            legacyTransportJacobianStep_ * std::max(1.0, std::abs(value));
                        const Real fp = edgeHoleTransportFlux(
                            e, i, j, h, vals[0], vals[1], vals[2], vals[3],
                            vals[4], vals[5], -1.0, node, value + step);
                        const Real fm = edgeHoleTransportFlux(
                            e, i, j, h, vals[0], vals[1], vals[2], vals[3],
                            vals[4], vals[5], -1.0, node, value - step);
                        const Real dF = (fp - fm) / (2.0 * step);
                        add(phipOffset() + i,
                            psiOffset() + static_cast<int>(node), dF);
                        add(phipOffset() + j,
                            psiOffset() + static_cast<int>(node), -dF);
                    }
                }
            } else {
                const Real coef = mup * Vt_ * fieldFactor * couple_[e] / h;
                Real dF_dpsi_i = 0.0;
                Real dF_dpsi_j = 0.0;
                Real dF_dphip_i = 0.0;
                Real dF_dphip_j = 0.0;
                const Index idxI = static_cast<Index>(i);
                const Index idxJ = static_cast<Index>(j);
                const Real eta = u + std::log(niHole_[idxI] / niHole_[idxJ]);
                const Real Bplus = bernoulli(eta);
                const Real Bminus = bernoulli(-eta);
                const Real dBplus = bernoulliDerivative(eta);
                const Real dBminusArg = bernoulliDerivative(-eta);
                const Real niI = niHole_[idxI];
                const Real niJ = niHole_[idxJ];
                const Real pI = niI * limitedExp(
                    (phip_i - (psi_i - holeQuasiFermiReferenceAt(idxI))) / Vt_);
                const Real pJ = niJ * limitedExp(
                    (phip_j - (psi_j - holeQuasiFermiReferenceAt(idxJ))) / Vt_);
                dF_dpsi_i = coef / Vt_ * (-(dBplus + Bplus) * pI - dBminusArg * pJ);
                dF_dpsi_j = coef / Vt_ * (dBplus * pI + (dBminusArg + Bminus) * pJ);
                dF_dphip_i = coef * Bplus * ( pI / Vt_);
                dF_dphip_j = coef * Bminus * (-pJ / Vt_);

                // Fixed-mobility partial; mobility chain terms are assembled separately.
                const Real stablePsi0 = psi_i - holeQuasiFermiReferenceAt(idxI);
                const Real stablePsi1 = psi_j - holeQuasiFermiReferenceAt(idxI);
                if ((stableBgnPsiDerivative || ((stablePhuMobEdge || elementBoxMasettiField) && bgnEnabled_) ||
                     (!bgnEnabled_ && compensatedEqualNiFlux_ && niI == niJ)) &&
                    std::abs((stablePsi0 - phip_i) / Vt_) < 500.0 &&
                    std::abs((stablePsi1 - phip_j_from_i) / Vt_) < 500.0 &&
                    Bplus > 0.0) {
                    const Real stableFlux = sgHoleBoltzmannContinuityFlux(
                        niI, niJ, stablePsi0, stablePsi1, phip_i, phip_j_from_i,
                        Vt_, coef, SGBoltzmannFluxPolicy{bgnEnabled_,compensatedEqualNiFlux_});
                    const auto derivative = stable_sg::psiDerivative(stableFlux,
                        Bplus, dBplus, Vt_, false);
                    dF_dpsi_i = derivative[0]; dF_dpsi_j = derivative[1];
                }
                if (stablePhuMobEdge && !elementBoxPhuMob) {
                    const auto chain = detail::edgePhuMobLogDensityDerivatives(
                        edgeCells_, mesh_, doping_, cellMaterials_, e, CarrierType::Hole,
                        mobilityConfig_, {n(i), n(j), p(i), p(j)});
                    const Real flux = sgHoleBoltzmannContinuityFlux(
                        niI, niJ, stablePsi0, stablePsi1, phip_i, phip_j_from_i,
                        Vt_, coef, SGBoltzmannFluxPolicy{bgnEnabled_, compensatedEqualNiFlux_});
                    const Real factor = flux / mup / Vt_;
                    const Real dnI = factor * chain.electrons * (n(i) / (n(i) + n(j)));
                    const Real dnJ = factor * chain.electrons * (n(j) / (n(i) + n(j)));
                    const Real dpI = factor * chain.holes * (p(i) / (p(i) + p(j)));
                    const Real dpJ = factor * chain.holes * (p(j) / (p(i) + p(j)));
                    dF_dpsi_i += dnI - dpI;
                    dF_dpsi_j += dnJ - dpJ;
                    dF_dphip_i += dpI;
                    dF_dphip_j += dpJ;
                    const Real crossI = -dnI;
                    const Real crossJ = -dnJ;
                    add(phipOffset() + i, phinOffset() + i, crossI);
                    add(phipOffset() + i, phinOffset() + j, crossJ);
                    add(phipOffset() + j, phinOffset() + i, -crossI);
                    add(phipOffset() + j, phinOffset() + j, -crossJ);
                }
                if(elementBoxPhuMob || elementBoxMasettiField)
                    addBoxCarrierChain(CarrierType::Hole,sgHoleBoltzmannContinuityFlux(
                        niI,niJ,stablePsi0,stablePsi1,phip_i,phip_j_from_i,Vt_,coef,
                        SGBoltzmannFluxPolicy{bgnEnabled_,compensatedEqualNiFlux_}),mup);
                add(phipOffset() + i, psiOffset() + i, dF_dpsi_i);
                add(phipOffset() + i, psiOffset() + j, dF_dpsi_j);
                add(phipOffset() + i, phipOffset() + i, dF_dphip_i);
                add(phipOffset() + i, phipOffset() + j, dF_dphip_j);
                add(phipOffset() + j, psiOffset() + i, -dF_dpsi_i);
                add(phipOffset() + j, psiOffset() + j, -dF_dpsi_j);
                add(phipOffset() + j, phipOffset() + i, -dF_dphip_i);
                add(phipOffset() + j, phipOffset() + j, -dF_dphip_j);
            }




        }

        if (sgCurrentAvalanche && !cellLocalAvalanche &&
            impactIonizationConfig_.sourceJacobianMode == "finite_difference") {
            // Finite-difference the directionally partitioned nodal avalanche
            // source with respect to the six endpoint potentials. This captures
            // the flux (carrier density), driving-field (alpha), field-dependent
            // mobility, and qF-gradient partition derivatives together.
            auto phinAt = [&](Index node) { return phinState(static_cast<int>(node)); };
            auto phipAt = [&](Index node) { return phipState(static_cast<int>(node)); };
            ++avalancheBaseEvaluations;
            const EdgeAvalancheNodeSources base = edgeAvalancheNodeSources(
                e, i, j, h, psi_i, psi_j, phinAt, phipAt,
                {noPerturbedNode, noPerturbedNode, noPerturbedNode}, nullptr);
            const auto& qfStencilNodes = edgeKernel.avalancheStencilNodes;
            const std::size_t qfStencilNodeCount =
                edgeKernel.avalancheStencilNodeCount;

            std::array<int, maxEdgeAvalancheDerivativeColumns> cols{};
            std::array<Real, maxEdgeAvalancheDerivativeColumns> dS0{};
            std::array<Real, maxEdgeAvalancheDerivativeColumns> dS1{};
            std::size_t derivativeCount = 0;
            bool anyNonzero = false;
            auto appendDerivative = [&](int col, const EdgeAvalancheNodeSources& sp,
                                        const EdgeAvalancheNodeSources& sm, Real step) {
                if (derivativeCount >= maxEdgeAvalancheDerivativeColumns) {
                    throw std::runtime_error(
                        "CoupledDDAssembler: edge avalanche derivative scratch exceeds fixed capacity");
                }
                cols[derivativeCount] = col;
                dS0[derivativeCount] =
                    (sp.node0 - sm.node0) * sourceIntegralFactor / (2.0 * step);
                dS1[derivativeCount] =
                    (sp.node1 - sm.node1) * sourceIntegralFactor / (2.0 * step);
                if (dS0[derivativeCount] != 0.0 ||
                    dS1[derivativeCount] != 0.0)
                    anyNonzero = true;
                ++derivativeCount;
            };

            const Real psiVals[2] = {psi_i, psi_j};
            const int psiCols[2] = {psiOffset() + i, psiOffset() + j};
            for (int k = 0; k < 2; ++k) {
                const Real step = legacyAvalancheJacobianStep_ * std::max(1.0, std::abs(psiVals[k]));
                Real psiP[2] = {psi_i, psi_j};
                Real psiM[2] = {psi_i, psi_j};
                psiP[k] += step;
                psiM[k] -= step;
                const Index perturbedNode = static_cast<Index>(
                    k == 0 ? i : j);
                const EdgeAvalanchePerturbation perturbation{
                    perturbedNode, noPerturbedNode, noPerturbedNode};
                avalanchePerturbedEvaluations += 2;
                const EdgeAvalancheNodeSources sp = edgeAvalancheNodeSources(
                    e, i, j, h, psiP[0], psiP[1], phinAt, phipAt,
                    perturbation, &base);
                const EdgeAvalancheNodeSources sm = edgeAvalancheNodeSources(
                    e, i, j, h, psiM[0], psiM[1], phinAt, phipAt,
                    perturbation, &base);
                appendDerivative(psiCols[k], sp, sm, step);
            }

            if (surfaceMobilityEnabled_) {
                for (std::size_t k = 0; k < qfStencilNodeCount; ++k) {
                    const Index node = qfStencilNodes[k];
                    if (node == edgeKernel.n0 || node == edgeKernel.n1) continue;
                    const Real value = psi(node);
                    const Real step = 1.0e-7 * std::max(1.0, std::abs(value));
                    avalanchePerturbedEvaluations += 2;
                    const auto plus = edgeAvalancheNodeSources(e, i, j, h, psi_i, psi_j,
                        phinAt, phipAt, {node, noPerturbedNode, noPerturbedNode, value + step}, &base);
                    const auto minus = edgeAvalancheNodeSources(e, i, j, h, psi_i, psi_j,
                        phinAt, phipAt, {node, noPerturbedNode, noPerturbedNode, value - step}, &base);
                    appendDerivative(psiOffset() + static_cast<int>(node), plus, minus, step);
                }
            }
            else if (sentaurusEparallelImpact && !nodalVectorCurrentReconstructedCurrent) {
                // Eparallel's cell-vector gradient depends on adjacent vertices
                // even without surface mobility. These use cell-pattern slots,
                // not the endpoint-only precomputed avalanche scatter table.
                for (std::size_t k=0;k<qfStencilNodeCount;++k) {
                    const Index node=qfStencilNodes[k];
                    if(node==static_cast<Index>(i) || node==static_cast<Index>(j))continue;
                    const Real value=psi(node);
                    const Real step=legacyAvalancheJacobianStep_*std::max(Real{1},std::abs(value));
                    const auto plus=edgeAvalancheNodeSources(e,i,j,h,psi_i,psi_j,phinAt,phipAt,
                        {node,noPerturbedNode,noPerturbedNode,value+step},&base);
                    const auto minus=edgeAvalancheNodeSources(e,i,j,h,psi_i,psi_j,phinAt,phipAt,
                        {node,noPerturbedNode,noPerturbedNode,value-step},&base);
                    avalanchePerturbedEvaluations+=2;
                    const Real d0=(plus.node0-minus.node0)*sourceIntegralFactor/(2*step);
                    const Real d1=(plus.node1-minus.node1)*sourceIntegralFactor/(2*step);
                    add(phinOffset()+i,psiOffset()+node,-d0);add(phipOffset()+i,psiOffset()+node,-d0);
                    add(phinOffset()+j,psiOffset()+node,-d1);add(phipOffset()+j,psiOffset()+node,-d1);
                }
            }

            for (std::size_t stencilIndex = 0;
                 stencilIndex < qfStencilNodeCount; ++stencilIndex) {
                const Index node = qfStencilNodes[stencilIndex];
                const int nodeIndex = static_cast<int>(node);
                const Real phinValue = phinState(nodeIndex);
                const Real step = legacyAvalancheJacobianStep_ * std::max(1.0, std::abs(phinValue));
                auto phinPlusAt = [&](Index queryNode) {
                    return queryNode == node ? phinValue + step
                                             : phinState(static_cast<int>(queryNode));
                };
                auto phinMinusAt = [&](Index queryNode) {
                    return queryNode == node ? phinValue - step
                                             : phinState(static_cast<int>(queryNode));
                };
                const EdgeAvalanchePerturbation perturbation{
                    noPerturbedNode, node, noPerturbedNode};
                avalanchePerturbedEvaluations += 2;
                const EdgeAvalancheNodeSources sp = edgeAvalancheNodeSources(
                    e, i, j, h, psi_i, psi_j, phinPlusAt, phipAt,
                    perturbation, &base);
                const EdgeAvalancheNodeSources sm = edgeAvalancheNodeSources(
                    e, i, j, h, psi_i, psi_j, phinMinusAt, phipAt,
                    perturbation, &base);
                appendDerivative(phinOffset() + nodeIndex, sp, sm, step);
            }

            for (std::size_t stencilIndex = 0;
                 stencilIndex < qfStencilNodeCount; ++stencilIndex) {
                const Index node = qfStencilNodes[stencilIndex];
                const int nodeIndex = static_cast<int>(node);
                const Real phipValue = phipState(nodeIndex);
                const Real step = legacyAvalancheJacobianStep_ * std::max(1.0, std::abs(phipValue));
                auto phipPlusAt = [&](Index queryNode) {
                    return queryNode == node ? phipValue + step
                                             : phipState(static_cast<int>(queryNode));
                };
                auto phipMinusAt = [&](Index queryNode) {
                    return queryNode == node ? phipValue - step
                                             : phipState(static_cast<int>(queryNode));
                };
                const EdgeAvalanchePerturbation perturbation{
                    noPerturbedNode, noPerturbedNode, node};
                avalanchePerturbedEvaluations += 2;
                const EdgeAvalancheNodeSources sp = edgeAvalancheNodeSources(
                    e, i, j, h, psi_i, psi_j, phinAt, phipPlusAt,
                    perturbation, &base);
                const EdgeAvalancheNodeSources sm = edgeAvalancheNodeSources(
                    e, i, j, h, psi_i, psi_j, phinAt, phipMinusAt,
                    perturbation, &base);
                appendDerivative(phipOffset() + nodeIndex, sp, sm, step);
            }

            if (base.node0 != 0.0 || base.node1 != 0.0 || anyNonzero) {
                const int rows[4] = {
                    phinOffset() + i, phipOffset() + i,
                    phinOffset() + j, phipOffset() + j};
                const auto& scatter = fixedJacobian_->avalancheScatter[e];
                for (std::size_t rowSlot = 0; rowSlot < 4; ++rowSlot) {
                    const auto& derivatives = rowSlot < 2 ? dS0 : dS1;
                    for (std::size_t k = 0; k < derivativeCount; ++k) {
                        addAtOffset(
                            rows[rowSlot], cols[k], -derivatives[k],
                            scatter[
                                rowSlot * maxEdgeAvalancheDerivativeColumns +
                                k]);
                    }
                }
                markCarrier(CarrierType::Electron, i, j);
                markCarrier(CarrierType::Hole, i, j);
            }
        }
    };
    const auto mergeWorkerCounters = [&](const EdgeWorker& worker) {
        assembledContributionCount += worker.contributionCount;
        endpointCacheHits += worker.endpointCacheHits;
        endpointCacheMisses += worker.endpointCacheMisses;
    };
    {
        ScopedPerformanceTimer timer("jacobian.edge_physics");
        if (edgeExperiment.mode == EdgeAssemblyMode::Serial) {
            EdgeWorker worker;
            initWorker(worker);
            for (Index e = 0; e < mesh_.numEdges(); ++e) {
                activeEdge = e;
                evaluateEdge(e, worker);
            }
            mergeWorkerCounters(worker);
        } else {
            const bool buffered = edgeExperiment.mode == EdgeAssemblyMode::Buffered;
            if (igbtBuffered)
                incrementPerformanceCounter("igbt.parallel_jacobian_calls");
            const Index workers = std::bit_floor(std::min(edgeExperiment.workers, mesh_.numEdges()));
            incrementPerformanceCounter(buffered ? "jacobian.parallel_buffered"
                                                 : "jacobian.parallel_atomic");
            incrementPerformanceCounter("jacobian.parallel_worker_ranges", workers);
            observePerformanceValue("jacobian.parallel_workers", workers);
            const auto dispatcher = requestedEdgeDispatcher();
            switch (dispatcher) {
            case EdgeDispatcher::JThread:
                incrementPerformanceCounter("jacobian.dispatch_jthread");
                break;
            case EdgeDispatcher::OpenMP:
                incrementPerformanceCounter("jacobian.dispatch_openmp");
                break;
            case EdgeDispatcher::TBB:
                incrementPerformanceCounter("jacobian.dispatch_tbb");
                break;
            }
            std::vector<EdgeWorker> scratch(workers);
            {
                ScopedPerformanceTimer computeTimer(buffered ? "jacobian.edge_parallel_compute"
                                                             : "jacobian.edge_parallel_compute_and_scatter");
                runJacobianRanges(mesh_.numEdges(), workers,
                    [&](Index index, Index first, Index last) {
                        auto& worker = scratch[index];
                        initWorker(worker);
                        worker.carrierFlags.resize(mesh_.numNodes());
                        if (buffered)
                            worker.buffer.reserve(20 * static_cast<std::size_t>(last - first));
                        for (Index e = first; e < last; ++e)
                            evaluateEdge(e, worker);
                    }, dispatcher, activePerformanceProfiler() != nullptr);
            }
            ScopedPerformanceTimer mergeTimer(buffered ? "jacobian.edge_serial_scatter"
                                                       : "jacobian.edge_parallel_merge");
            // Contiguous ranges and in-order replay preserve serial addition order.
            // In atomic mode all sparse writes completed before this merge.
            for (const auto& worker : scratch) {
                for (const auto& entry : worker.buffer) {
                    activeEdge = entry.edge;
                    scatterSerial(entry.row, entry.col, entry.value);
                }
                for (int node = 0; node < N; ++node)
                    recordCarrier(worker.carrierFlags[static_cast<std::size_t>(node)], node);
                mergeWorkerCounters(worker);
            }
        }
        activeEdge = mesh_.numEdges();
    }
    incrementPerformanceCounter(
        "jacobian.avalanche_flux_cache_hits", avalancheFluxCacheHits);
    incrementPerformanceCounter(
        "jacobian.avalanche_flux_cache_misses", avalancheFluxCacheMisses);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_source_evaluations",
        avalancheSourceEvaluations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_base_evaluations",
        avalancheBaseEvaluations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_perturbed_evaluations",
        avalanchePerturbedEvaluations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_nodal_reconstruction_calls",
        avalancheNodalReconstructionCalls);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_neighbor_flux_requests",
        avalancheNeighborFluxRequests);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_direct_flux_evaluations",
        avalancheDirectFluxEvaluations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_direct_flux_skips",
        avalancheDirectFluxSkips);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_base_flux_reuses",
        avalancheBaseFluxReuses);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_perturbed_flux_recomputations",
        avalanchePerturbedFluxRecomputations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_carrier_side_evaluations",
        avalancheCarrierSideEvaluations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_carrier_side_reuses",
        avalancheCarrierSideReuses);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_electric_vector_reuses",
        avalancheElectricVectorReuses);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_electric_vector_recomputations",
        avalancheElectricVectorRecomputations);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_precomputed_scatter_adds",
        avalanchePrecomputedScatterAdds);
    incrementPerformanceCounter(
        "jacobian.edge_avalanche_preparsed_config_evaluations",
        avalancheSourceEvaluations);

    if (elementQfCurrent) {
        for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
            activeCell = cellId;
            const Cell& cell = mesh_.getCell(cellId);
            if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3 ||
                !detail::isTransportMaterial(cellMaterials_[cellId])) {
                continue;
            }

            std::array<Real, 3> localPsi{};
            std::array<Real, 3> localPhin{};
            std::array<Real, 3> localPhip{};
            Real mobilityDoping = 0.0;
            for (int local = 0; local < 3; ++local) {
                const Index node = cell.node_ids[static_cast<std::size_t>(local)];
                localPsi[static_cast<std::size_t>(local)] =
                    psi(static_cast<int>(node));
                localPhin[static_cast<std::size_t>(local)] =
                    phinState(static_cast<int>(node));
                localPhip[static_cast<std::size_t>(local)] =
                    phipState(static_cast<int>(node));
                mobilityDoping +=
                    mobilityDopingBasis_ == MobilityDopingBasis::TotalImpurity
                    ? doping_.totalImpurity(node) : doping_.netDoping(node);
            }
            mobilityDoping /= 3.0;
            if (mobilityDopingBasis_ ==
                MobilityDopingBasis::CellReconstructedTotalImpurity) {
                mobilityDoping = detail::cellAverageTotalImpurity(
                    mesh_, doping_, cellId);
            }

            const auto evaluate = [&](const std::array<Real, 3>& psiValues,
                                      const std::array<Real, 3>& phinValues,
                                      const std::array<Real, 3>& phipValues) {
                std::array<Real, 3> electronDensityValues{};
                std::array<Real, 3> holeDensityValues{};
                for (int local = 0; local < 3; ++local) {
                    const Index node =
                        cell.node_ids[static_cast<std::size_t>(local)];
                    electronDensityValues[static_cast<std::size_t>(local)] =
                        vela::electronDensity(
                            niElectron_[node], Nc_[node],
                            psiValues[static_cast<std::size_t>(local)],
                            phinValues[static_cast<std::size_t>(local)],
                            Vt_, carrierStatisticsModel_);
                    holeDensityValues[static_cast<std::size_t>(local)] =
                        vela::holeDensity(
                            niHole_[node], Nv_[node],
                            psiValues[static_cast<std::size_t>(local)],
                            phipValues[static_cast<std::size_t>(local)],
                            Vt_, carrierStatisticsModel_);
                }

                bool valid = false;
                Real area = 0.0;
                const Point2 psiGradient = detail::cellScalarGradient(
                    mesh_, cell,
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local) {
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return psiValues[static_cast<std::size_t>(local)];
                        }
                        return Real{0.0};
                    }, valid, area);
                const Point2 electronGradient = detail::cellScalarGradient(
                    mesh_, cell,
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local) {
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return phinValues[static_cast<std::size_t>(local)];
                        }
                        return Real{0.0};
                    }, valid, area);
                const Point2 holeGradient = detail::cellScalarGradient(
                    mesh_, cell,
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local) {
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return phipValues[static_cast<std::size_t>(local)];
                        }
                        return Real{0.0};
                    }, valid, area);
                Real averageElectronDensity = 0.0;
                Real averageHoleDensity = 0.0;
                for (int local = 0; local < 3; ++local) {
                    averageElectronDensity +=
                        electronDensityValues[static_cast<std::size_t>(local)];
                    averageHoleDensity +=
                        holeDensityValues[static_cast<std::size_t>(local)];
                }
                averageElectronDensity /= 3.0;
                averageHoleDensity /= 3.0;
                const Real electricField = psiGradient.norm() * fieldFactor;
                const Real electronDrive = qfMobility
                    ? electronGradient.norm() * fieldFactor : electricField;
                const Real holeDrive = qfMobility
                    ? holeGradient.norm() * fieldFactor : electricField;
                const Material& material = cellMaterials_[cellId];
                const Real mun = mobility_->electronMobility(
                    material, mobilityDoping, averageElectronDensity,
                    averageHoleDensity, electronDrive);
                const Real mup = mobility_->holeMobility(
                    material, mobilityDoping, averageElectronDensity,
                    averageHoleDensity, holeDrive);
                return elementQfGradientCellCurrent(
                    mesh_, cell,
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local)
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return phinValues[static_cast<std::size_t>(local)];
                        return Real{0.0};
                    },
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local)
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return phipValues[static_cast<std::size_t>(local)];
                        return Real{0.0};
                    },
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local)
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return electronDensityValues[static_cast<std::size_t>(local)];
                        return Real{0.0};
                    },
                    [&](Index node) {
                        for (int local = 0; local < 3; ++local)
                            if (cell.node_ids[static_cast<std::size_t>(local)] == node)
                                return holeDensityValues[static_cast<std::size_t>(local)];
                        return Real{0.0};
                    },
                    mun, mup, fieldFactor);
            };

            const auto base = evaluate(localPsi, localPhin, localPhip);
            if (!base.valid)
                continue;
            for (const Index node : cell.node_ids) {
                hasElectronContribution[static_cast<std::size_t>(node)] = true;
                hasHoleContribution[static_cast<std::size_t>(node)] = true;
            }

            for (int variableBlock = 0; variableBlock < 3; ++variableBlock) {
                for (int localColumn = 0; localColumn < 3; ++localColumn) {
                    std::array<Real, 3> psiPlus = localPsi;
                    std::array<Real, 3> psiMinus = localPsi;
                    std::array<Real, 3> phinPlus = localPhin;
                    std::array<Real, 3> phinMinus = localPhin;
                    std::array<Real, 3> phipPlus = localPhip;
                    std::array<Real, 3> phipMinus = localPhip;
                    const Real value = variableBlock == 0
                        ? localPsi[static_cast<std::size_t>(localColumn)]
                        : (variableBlock == 1
                            ? localPhin[static_cast<std::size_t>(localColumn)]
                            : localPhip[static_cast<std::size_t>(localColumn)]);
                    const Real step = 1.0e-7 * std::max(Real{1.0}, std::abs(value));
                    if (variableBlock == 0) {
                        psiPlus[static_cast<std::size_t>(localColumn)] += step;
                        psiMinus[static_cast<std::size_t>(localColumn)] -= step;
                    } else if (variableBlock == 1) {
                        phinPlus[static_cast<std::size_t>(localColumn)] += step;
                        phinMinus[static_cast<std::size_t>(localColumn)] -= step;
                    } else {
                        phipPlus[static_cast<std::size_t>(localColumn)] += step;
                        phipMinus[static_cast<std::size_t>(localColumn)] -= step;
                    }
                    const auto plus = evaluate(psiPlus, phinPlus, phipPlus);
                    const auto minus = evaluate(psiMinus, phinMinus, phipMinus);
                    const int columnNode = static_cast<int>(
                        cell.node_ids[static_cast<std::size_t>(localColumn)]);
                    const int columnOffset = variableBlock == 0
                        ? psiOffset() : (variableBlock == 1
                            ? phinOffset() : phipOffset());
                    for (int localRow = 0; localRow < 3; ++localRow) {
                        const int rowNode = static_cast<int>(
                            cell.node_ids[static_cast<std::size_t>(localRow)]);
                        const Real electronDerivative =
                            (plus.electronResidual[static_cast<std::size_t>(localRow)] -
                             minus.electronResidual[static_cast<std::size_t>(localRow)]) /
                            (2.0 * step);
                        const Real holeDerivative =
                            (plus.holeResidual[static_cast<std::size_t>(localRow)] -
                             minus.holeResidual[static_cast<std::size_t>(localRow)]) /
                            (2.0 * step);
                        add(phinOffset() + rowNode,
                            columnOffset + columnNode, electronDerivative);
                        add(phipOffset() + rowNode,
                            columnOffset + columnNode, holeDerivative);
                    }
                }
            }
        }
        activeCell = mesh_.numCells();
    }

    {
        ScopedPerformanceTimer cellPhysicsTimer("jacobian.cell_physics");
        if (cellLocalAvalanche &&
            (impactIonizationConfig_.sourceJacobianMode == "local_ad" ||
             impactIonizationConfig_.sourceJacobianMode == "finite_difference" ||
             sourceMode == 2)) {
        const auto supportsAvalancheTransport = [&](Index cellId) {
            const Material& material =
                cellMaterials_.at(static_cast<std::size_t>(cellId));
            return material.ni > 0.0 &&
                (material.mun > 0.0 || material.mup > 0.0);
        };
        const bool useLocalAd =
            detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_) ||
            (elementEdgeGssLauxAvalanche && !surfaceMobilityEnabled_) ||
            (triangleGssAvalanche && !surfaceMobilityEnabled_ &&
             impactIonizationConfig_.sourceJacobianMode == "local_ad");
        if (useLocalAd) {
            const bool populationSource = usesLegacyPopulationState() && elementEdgeGssLauxAvalanche;
            for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
                activeCell = cellId;
                // Avalanche is a semiconductor transport source.  Evaluating
                // its AD expression in SiO2/nitride/polysilicon can leave a
                // zero-valued source with tiny nonzero derivatives; marking
                // that cell as active then suppresses the unit quasi-Fermi
                // gauge rows and creates an artificial circuit nullspace.
                if (!supportsAvalancheTransport(cellId))
                    continue;
                const Cell& cell = mesh_.getCell(cellId);
                std::array<detail::Tri3LocalForwardDual, 3> localPsi{};
                std::array<detail::Tri3LocalForwardDual, 3> localPhin{};
                std::array<detail::Tri3LocalForwardDual, 3> localPhip{};
                std::array<detail::Tri3LocalForwardDual, 3> localElectronDensity{};
                std::array<detail::Tri3LocalForwardDual, 3> localHoleDensity{};
                std::array<Real, 3> localIntrinsicDensity{};
                for (std::size_t localNode = 0; localNode < 3; ++localNode) {
                    const Index node = cell.node_ids[localNode];
                    const int nodeIndex = static_cast<int>(node);
                    localPsi[localNode] = detail::Tri3LocalForwardDual::variable(
                        psi(nodeIndex), localNode);
                    localPhin[localNode] = detail::Tri3LocalForwardDual::variable(
                        phinState(nodeIndex), 3 + localNode);
                    localPhip[localNode] = detail::Tri3LocalForwardDual::variable(
                        phipState(nodeIndex), 6 + localNode);
                    localIntrinsicDensity[localNode] = ni_[node];
                    if (populationSource) {
                        using Dual = detail::Tri3LocalForwardDual;
                        localElectronDensity[localNode] = Dual::variable(n(nodeIndex), 3 + localNode);
                        localHoleDensity[localNode] = Dual::variable(p(nodeIndex), 6 + localNode);
                        // GradQF uses the same physical potential. Seed its
                        // Boltzmann derivatives in the population basis.
                        localPhin[localNode] = Dual(phinState(nodeIndex));
                        localPhip[localNode] = Dual(phipState(nodeIndex));
                        if (ni_[node] > 0.0) {
                            localPhin[localNode].derivative[localNode] = 1.0;
                            localPhip[localNode].derivative[localNode] = 1.0;
                            localPhin[localNode].derivative[3 + localNode] = -Vt_ / n(nodeIndex);
                            localPhip[localNode].derivative[6 + localNode] = Vt_ / p(nodeIndex);
                        }
                    } else {
                        localElectronDensity[localNode] =
                            detail::Tri3LocalForwardDual(niElectron_[node]) *
                            detail::localAdLimitedExp(
                                (localPsi[localNode] - localPhin[localNode]) /
                                detail::Tri3LocalForwardDual(Vt_));
                        localHoleDensity[localNode] =
                            detail::Tri3LocalForwardDual(niHole_[node]) *
                            detail::localAdLimitedExp(
                                (localPhip[localNode] - localPsi[localNode]) /
                                detail::Tri3LocalForwardDual(Vt_));
                        if (detail::usesPhuMobElementAvalancheSource(impactIonizationConfig_)) {
                            // Differentiate the very same live populations used by
                            // the residual, including Fermi statistics and QF anchors.
                            auto& en=localElectronDensity[localNode];
                            auto& hp=localHoleDensity[localNode];
                            en=detail::Tri3LocalForwardDual(n(nodeIndex));
                            hp=detail::Tri3LocalForwardDual(p(nodeIndex));
                            const Real dn=electronDensityDerivativeEtaAt(node,
                                psi(nodeIndex)-electronQuasiFermiReferenceAt(node),x(phinOffset()+nodeIndex)*potentialScale)/Vt_;
                            const Real dp=holeDensityDerivativeEta(niHole_[node],Nv_[node],
                                psi(nodeIndex)-holeQuasiFermiReferenceAt(node),x(phipOffset()+nodeIndex)*potentialScale,Vt_,carrierStatisticsModel_)/Vt_;
                            en.derivative[localNode]=dn; en.derivative[3+localNode]=-dn;
                            hp.derivative[localNode]=-dp; hp.derivative[6+localNode]=dp;
                        }
                    }
                }
                const auto sources = sourceMode==1
                    ? detail::phumobElementAvalancheSourceIntegralsLocal(
                          impactIonizationConfig_,mobilityConfig_,mesh_,doping_,
                          cellMaterials_,cellId,localPsi,localPhin,localPhip,
                          localElectronDensity,localHoleDensity,nullptr,true)
                    : elementEdgeGssLauxAvalanche
                    ? detail::elementLocalAvalancheSourceIntegrals<
                          detail::Tri3LocalForwardDual>(
                          impactIonizationConfig_, mobilityConfig_, *mobility_,
                          cellEdges.at(static_cast<std::size_t>(cellId)),
                          mesh_, doping_, cellMaterials_, cellId, localPsi,
                          localPhin, localPhip, localElectronDensity,
                          localHoleDensity, localIntrinsicDensity, Vt_, fieldFactor, populationSource)
                    : detail::triangleGssAvalancheSourceIntegralsLocal<
                          detail::Tri3LocalForwardDual>(
                          impactIonizationConfig_, mobilityConfig_, *mobility_,
                          cellEdges.at(static_cast<std::size_t>(cellId)),
                          mesh_, doping_, cellMaterials_, cellId, localPsi,
                          localPhin, localPhip, localElectronDensity,
                          localHoleDensity, Vt_, fieldFactor);

                bool anySourceOrDerivative = false;
                for (int localRow = 0; localRow < 3; ++localRow) {
                    const auto& source =
                        sources.combined[static_cast<std::size_t>(localRow)];
                    anySourceOrDerivative = anySourceOrDerivative || source.value != 0.0;
                    const int rowNode = static_cast<int>(
                        cell.node_ids[static_cast<std::size_t>(localRow)]);
                    for (std::size_t localDof = 0;
                         localDof < detail::Tri3LocalPotentialDofCount; ++localDof) {
                        const int variableBlock = static_cast<int>(localDof / 3);
                        const int localColumn = static_cast<int>(localDof % 3);
                        const int columnNode = static_cast<int>(
                            cell.node_ids[static_cast<std::size_t>(localColumn)]);
                        const int columnOffset = variableBlock == 0
                            ? psiOffset()
                            : (variableBlock == 1 ? phinOffset() : phipOffset());
                        const Real derivative =
                            source.derivative[localDof] * sourceIntegralFactor;
                        anySourceOrDerivative =
                            anySourceOrDerivative || derivative != 0.0;
                        if (populationSource) {
                            addPopulation(phinOffset() + rowNode, columnOffset + columnNode, -derivative);
                            addPopulation(phipOffset() + rowNode, columnOffset + columnNode, -derivative);
                        } else {
                            add(phinOffset() + rowNode, columnOffset + columnNode, sourceMode==2 ? 0. : -derivative);
                            add(phipOffset() + rowNode, columnOffset + columnNode, sourceMode==2 ? 0. : -derivative);
                        }
                    }
                }
                if (anySourceOrDerivative) {
                    for (const Index node : cell.node_ids) {
                        hasElectronContribution[static_cast<std::size_t>(node)] = true;
                        hasHoleContribution[static_cast<std::size_t>(node)] = true;
                    }
                }
            }
        } else {
            auto cellNodeSources = [&](Index cellId,
                                       const VectorXd& psiValues,
                                       const VectorXd& phinValues,
                                       const VectorXd& phipValues,
                                       const VectorXd& nValues,
                                       const VectorXd& pValues) {
                VectorXd sources = VectorXd::Zero(3);
                const Cell& cell = mesh_.getCell(cellId);
                if (elementEdgeGssLauxAvalanche) {
                    const auto record =
                        detail::elementEdgeGssLauxAvalancheSourceRecordForCell(
                            impactIonizationConfig_, *impactIonization_,
                            mobilityConfig_, *mobility_,
                            cellEdges.at(static_cast<std::size_t>(cellId)),
                            mesh_, doping_, cellMaterials_, cellId, psiValues,
                            phinValues, phipValues, nValues, pValues, ni_, Vt_,
                            fieldFactor, usesLegacyPopulationState());
                    for (std::size_t localNode = 0; localNode < 3; ++localNode) {
                        sources(static_cast<int>(localNode)) +=
                            record.combinedSourceIntegrals[localNode];
                    }
                    return sources;
                }
                const auto records = detail::triangleGssAvalancheSourceRecordsForCell(
                    impactIonizationConfig_, *impactIonization_, mobilityConfig_, *mobility_,
                    cellEdges.at(static_cast<std::size_t>(cellId)),
                    mesh_, doping_, cellMaterials_, cellId, psiValues, phinValues,
                    phipValues, nValues, pValues, Vt_, fieldFactor);
                for (const auto& record : records) {
                    for (int localNode = 0; localNode < 3; ++localNode) {
                        const Index node =
                            cell.node_ids[static_cast<std::size_t>(localNode)];
                        if (node == record.node0)
                            sources(localNode) += record.node0SourceIntegral;
                        if (node == record.node1)
                            sources(localNode) += record.node1SourceIntegral;
                    }
                }
                return sources;
            };

            // Each local trial changes one node. Reuse the full state buffers
            // instead of copying all device nodes for every source derivative.
            VectorXd psiTrial = psi;
            VectorXd phinTrial = phinState;
            VectorXd phipTrial = phipState;
            VectorXd nTrial = n;
            VectorXd pTrial = p;
            for (Index cellId = 0; cellId < mesh_.numCells(); ++cellId) {
                activeCell = cellId;
                if (!supportsAvalancheTransport(cellId))
                    continue;
                const Cell& cell = mesh_.getCell(cellId);
                const VectorXd baseSources =
                    cellNodeSources(cellId, psi, phinState, phipState, n, p);

                for (int variableBlock = 0; variableBlock < 3; ++variableBlock) {
                    for (int localColumn = 0; localColumn < 3; ++localColumn) {
                        const Index node =
                            cell.node_ids[static_cast<std::size_t>(localColumn)];
                        const int nodeIndex = static_cast<int>(node);
                        const Real value = variableBlock == 0 ? psi(nodeIndex)
                            : (variableBlock == 1 ? phinState(nodeIndex)
                                                  : phipState(nodeIndex));
                        // Match the assembler-level relative perturbation in scaled
                        // coordinates: dV = relativeStep * max(V0, |V|).
                        const Real step =
                            detail::physicalPotentialCentralDifferenceStep(
                                value, potentialScale, 1.0e-7);
                        const auto trialSources = [&](Real delta) {
                            psiTrial(nodeIndex) = psi(nodeIndex) + (variableBlock == 0 ? delta : 0.0);
                            phinTrial(nodeIndex) = phinState(nodeIndex) + (variableBlock == 1 ? delta : 0.0);
                            phipTrial(nodeIndex) = phipState(nodeIndex) + (variableBlock == 2 ? delta : 0.0);
                            nTrial(nodeIndex) = vela::electronDensity(niElectron_[node], Nc_[node],
                                psiTrial(nodeIndex), phinTrial(nodeIndex), Vt_, carrierStatisticsModel_);
                            pTrial(nodeIndex) = vela::holeDensity(niHole_[node], Nv_[node],
                                psiTrial(nodeIndex), phipTrial(nodeIndex), Vt_, carrierStatisticsModel_);
                            return cellNodeSources(cellId, psiTrial, phinTrial, phipTrial, nTrial, pTrial);
                        };
                        const VectorXd plusSources = trialSources(step);
                        const VectorXd minusSources = trialSources(-step);
                        psiTrial(nodeIndex) = psi(nodeIndex);
                        phinTrial(nodeIndex) = phinState(nodeIndex);
                        phipTrial(nodeIndex) = phipState(nodeIndex);
                        nTrial(nodeIndex) = n(nodeIndex);
                        pTrial(nodeIndex) = p(nodeIndex);
                        const VectorXd derivative =
                            (plusSources - minusSources) * sourceIntegralFactor /
                            (2.0 * step);
                        const int column = (variableBlock == 0 ? psiOffset()
                            : (variableBlock == 1 ? phinOffset() : phipOffset())) +
                            nodeIndex;
                        for (int localRow = 0; localRow < 3; ++localRow) {
                            const int rowNode = static_cast<int>(
                                cell.node_ids[static_cast<std::size_t>(localRow)]);
                            add(phinOffset() + rowNode, column, -derivative(localRow));
                            add(phipOffset() + rowNode, column, -derivative(localRow));
                        }
                    }
                }
                if (baseSources.squaredNorm() > 0.0) {
                    for (const Index node : cell.node_ids) {
                        hasElectronContribution[static_cast<std::size_t>(node)] = true;
                        hasHoleContribution[static_cast<std::size_t>(node)] = true;
                    }
                }
            }
        }
        }
        activeCell = mesh_.numCells();
    }

    {
        ScopedPerformanceTimer nodeSourcesTimer("jacobian.node_sources");
        for (Index i = 0; i < Nidx; ++i) {
        activeNode = i;
        const int ii = static_cast<int>(i);
        const Real electronReference = electronQuasiFermiReferenceAt(i);
        const Real holeReference = holeQuasiFermiReferenceAt(i);
        const Real electronIncrement =
            x(phinOffset() + ii) * potentialScale;
        const Real holeIncrement =
            x(phipOffset() + ii) * potentialScale;
        const Real psiRelativeN = psi(ii) - electronReference;
        const Real psiRelativeP = psi(ii) - holeReference;
        const Real dnDeta = electronDensityDerivativeEtaAt(
            i, psiRelativeN, electronIncrement);
        const Real dpDeta = holeDensityDerivativeEta(
            niHole_[i], Nv_[i], psiRelativeP,
            holeIncrement, Vt_,
            carrierStatisticsModel_);
        const Real dni_dpsi = dnDeta / Vt_;
        const Real dni_dphin = -dnDeta / Vt_;
        const Real dpi_dpsi = -dpDeta / Vt_;
        const Real dpi_dphip = dpDeta / Vt_;

        add(psiOffset() + ii, psiOffset() + ii,
            poissonChargePotentialDerivative(i, dni_dpsi, dpi_dpsi));
        add(psiOffset() + ii, phinOffset() + ii,
            constants::q * dni_dphin * poissonElectronVol_[i] *
                chargeAreaFactor);
        add(psiOffset() + ii, phipOffset() + ii,
            -constants::q * dpi_dphip * poissonHoleVol_[i] *
                chargeAreaFactor);

        if (const auto boundaryIt = bcs.thermionic.find(i);
            boundaryIt != bcs.thermionic.end()) {
            const CoupledDDThermionicBoundary& boundary = boundaryIt->second;
            const Real surfaceFactor = scaling_.enabled
                ? scaling_.unitSystem.velocityMPerSPerInternal()
                    * scaling_.unitSystem.concentrationM3PerInternal()
                    / scaling_.unitSystem.currentDensityAM2PerInternal()
                : 1.0;
            const Real measureFactor = boundary.boundaryMeasure * surfaceFactor;
            add(phinOffset() + ii, psiOffset() + ii,
                boundary.electronVelocity * dni_dpsi * measureFactor);
            add(phinOffset() + ii, phinOffset() + ii,
                boundary.electronVelocity * dni_dphin * measureFactor);
            add(phipOffset() + ii, psiOffset() + ii,
                boundary.holeVelocity * dpi_dpsi * measureFactor);
            add(phipOffset() + ii, phipOffset() + ii,
                boundary.holeVelocity * dpi_dphip * measureFactor);
            hasElectronContribution[static_cast<std::size_t>(ii)] = true;
            hasHoleContribution[static_cast<std::size_t>(ii)] = true;
        }

        const Real ni = ni_[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            if (recombinationVol_[i] != srhVol_[i] || !recombinationNodes_[i] ||
                (effectiveBandSg_ && !electronQuantumPotentialConfig_.enabled)) {
                const auto source=nodeRecombinationDifferential(i,x,n(ii),p(ii));
                const bool activeCarrierRows=hasElectronContribution[static_cast<std::size_t>(ii)] ||
                    hasHoleContribution[static_cast<std::size_t>(ii)];
                if (source.rate!=0. || activeCarrierRows) {
                    const int columns[3]={psiOffset()+ii,phinOffset()+ii,phipOffset()+ii};
                    for(int k=0;k<3;++k) {
                        add(phinOffset()+ii,columns[k],source.derivative[k]*recombinationVol_[i]*sourceIntegralFactor);
                        add(phipOffset()+ii,columns[k],source.derivative[k]*recombinationVol_[i]*sourceIntegralFactor);
                    }
                    hasElectronContribution[static_cast<std::size_t>(ii)]=true;
                    hasHoleContribution[static_cast<std::size_t>(ii)]=true;
                }
            } else {
                const Real dPhi = referencedDifference(
                    electronReference, electronIncrement,
                    holeReference, holeIncrement);
                const Real nSrh = electronSrhDensityAt(
                    i, psiRelativeN, electronIncrement);
                const Real dnSrhDeta = electronSrhDensityDerivativeEtaAt(
                    i, psiRelativeN, electronIncrement);
                const Real dopingConcentration =
                    recombination_.srhDopingConcentration(
                        doping_.donors(i), doping_.acceptors(i));

                const Real srhShift_V = srhElectronBandEdgeShiftAt(i);
                const GeneralizedSrhCarrierState srhState =
                    generalizedSrhCarrierState(
                        nSrh, p(ii), ni, Nc_[i], Nv_[i], dPhi, Vt_,
                        carrierStatisticsModel_, srhShift_V);
                const GeneralizedSrhCarrierState augerState =
                    srhShift_V == 0.0 && std::bit_cast<std::uint64_t>(nSrh) ==
                        std::bit_cast<std::uint64_t>(n(ii))
                    ? srhState : generalizedSrhCarrierState(
                        n(ii), p(ii), ni, Nc_[i], Nv_[i], dPhi, Vt_,
                        carrierStatisticsModel_);

                const auto degeneracyDerivativeEta = [&](Real density,
                                                          Real densityDerivativeEta,
                                                          Real degeneracy) {
                    if (!usesFermiDirac_ || !(density > 0.0))
                        return Real{0.0};
                    return degeneracy * (densityDerivativeEta / density - 1.0);
                };
                const Real dSrhGammaNDeta = degeneracyDerivativeEta(
                    nSrh, dnSrhDeta, srhState.electronDegeneracy);
                const Real dAugerGammaNDeta = degeneracyDerivativeEta(
                    n(ii), dnDeta, augerState.electronDegeneracy);
                const Real dGammaPDeta = degeneracyDerivativeEta(
                    p(ii), dpDeta, srhState.holeDegeneracy);

                const Real dnTransport[3] = {
                    dni_dpsi, dni_dphin, Real{0.0}};
                const Real dnSrh[3] = {
                    dnSrhDeta / Vt_, -dnSrhDeta / Vt_, Real{0.0}};
                const Real dp[3] = {
                    dpi_dpsi, Real{0.0}, dpi_dphip};
                const Real dGammaNSrh[3] = {
                    dSrhGammaNDeta / Vt_, -dSrhGammaNDeta / Vt_, Real{0.0}};
                const Real dGammaNAuger[3] = {
                    dAugerGammaNDeta / Vt_, -dAugerGammaNDeta / Vt_, Real{0.0}};
                const Real dGammaP[3] = {
                    -dGammaPDeta / Vt_, Real{0.0}, dGammaPDeta / Vt_};
                const Real dNormalizedSplitting[3] = {
                    Real{0.0}, -1.0 / Vt_, 1.0 / Vt_};

                const auto logDegeneracyDerivativeEta=[&](Real density,Real slope) {
                    return usesFermiDirac_ && density>0.?slope/density-1.:0.;
                };
                const Real lnN=logDegeneracyDerivativeEta(nSrh,dnSrhDeta)/Vt_;
                const Real lnA=logDegeneracyDerivativeEta(n(ii),dnDeta)/Vt_;
                const Real lnP=logDegeneracyDerivativeEta(p(ii),dpDeta)/Vt_;
                const Real dLogGammaNSrh[3]={lnN,-lnN,0.};
                const Real dLogGammaNAuger[3]={lnA,-lnA,0.};
                const Real dLogGammaP[3]={-lnP,0.,lnP};
                const auto excessDerivative = [&](const GeneralizedSrhCarrierState& state,
                    Real dLogN,Real dLogP,Real dSplitting) {
                    return generalizedSrhExcessDirectionalDerivative(state,dLogN,dLogP,dSplitting);
                };

                const auto srhDerivatives =
                    recombination_.srhRateGeneralizedDerivativesFromExcessProduct(
                        srhState.excessProduct, nSrh, p(ii), ni, ni,
                        srhState.electronDegeneracy,
                        srhState.holeDegeneracy,
                        dopingConcentration);
                const auto classicalAuger=classicalAugerProduct(n(ii),p(ii),ni);
                const Real augerExcessProduct =
                    recombination_.usesClassicalAugerExcessProduct()
                    ? classicalAuger.value
                    : augerState.excessProduct;
                const auto augerDerivatives =
                    recombination_.augerRateDerivativesFromExcessProduct(
                        augerExcessProduct, n(ii), p(ii));
                const int columns[3] = {
                    psiOffset() + ii, phinOffset() + ii, phipOffset() + ii};
                const Real recombinationRate = nodeRecombinationRate(
                    i, n(ii), nSrh, p(ii), dPhi, &srhState, &augerState);
                const bool activeRecombination = recombinationRate != 0.0 ||
                    hasElectronContribution[static_cast<std::size_t>(ii)] ||
                    hasHoleContribution[static_cast<std::size_t>(ii)];
                if (quantumTransport &&
                    (recombination_.augerEnabled() ||
                     (recombination_.srhEnabled() && !usesSentaurusDefaultSrhDensityCoupling()))) {
                    Real derivative = 0.;
                    if (activeRecombination) {
                        const auto sourceAtShift = [&](Real shift) {
                            const Real density = vela::electronDensity(
                                ni, Nc_[i], psiRelativeN - shift, electronIncrement, Vt_,
                                carrierStatisticsModel_);
                            const Real srhDensity = usesSentaurusDefaultSrhDensityCoupling() ? nSrh : density;
                            const auto srh = generalizedSrhCarrierState(
                                srhDensity, p(ii), ni, Nc_[i], Nv_[i], dPhi, Vt_, carrierStatisticsModel_,
                                recombinationConfig_.srhDopingDependence.usesQuantumBandEdge() ? shift : 0.);
                            const auto auger = generalizedSrhCarrierState(
                                density, p(ii), ni, Nc_[i], Nv_[i], dPhi, Vt_, carrierStatisticsModel_);
                            return nodeRecombinationRate(i, density, srhDensity, p(ii), dPhi, &srh, &auger);
                        };
                        constexpr Real step = 1.e-6;
                        const Real shift = electronQuantumPotential_V_(ii);
                        derivative = (sourceAtShift(shift + step) - sourceAtShift(shift - step))
                            * (srhVol_[i] * sourceIntegralFactor / (2. * step));
                    }
                    addQuantum(phinOffset() + ii, ii, derivative);
                    addQuantum(phipOffset() + ii, ii, derivative);
                }
                if (activeRecombination) {
                for (int k = 0; k < 3; ++k) {
                    Real derivative = 0.0;
                    if (recombination_.srhEnabled()) {
                        const Real dExcess = excessDerivative(
                            srhState, dLogGammaNSrh[k], dLogGammaP[k],
                            dNormalizedSplitting[k]);
                        derivative += srhDerivatives.dRateDn * dnSrh[k]
                            + srhDerivatives.dRateDp * dp[k]
                            + (srhDerivatives.dRateDExcess == 0. ? 0. : srhDerivatives.dRateDExcess * dExcess)
                            + srhDerivatives.dRateDElectronDegeneracy *
                                dGammaNSrh[k]
                            + srhDerivatives.dRateDHoleDegeneracy * dGammaP[k];
                    }
                    if (recombination_.augerEnabled()) {
                        const Real dExcess =
                            recombination_.usesClassicalAugerExcessProduct()
                            ? classicalAuger.dN * dnTransport[k] + classicalAuger.dP * dp[k]
                            : excessDerivative(
                                augerState, dLogGammaNAuger[k], dLogGammaP[k],
                                dNormalizedSplitting[k]);
                        derivative += augerDerivatives.dRateDn * dnTransport[k]
                            + augerDerivatives.dRateDp * dp[k]
                            + (augerDerivatives.dRateDExcess == 0. ? 0. : augerDerivatives.dRateDExcess * dExcess);
                    }
                    add(phinOffset() + ii, columns[k],
                        derivative * srhVol_[i] * sourceIntegralFactor);
                    add(phipOffset() + ii, columns[k],
                        derivative * srhVol_[i] * sourceIntegralFactor);
                }
                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
                }
            }
        }

        if (impactIonizationCoupled_ && sgCurrentAvalanche) {
            // The SG edge-current avalanche probe has nonlocal edge derivatives.
            // Omit source derivatives here rather than applying the legacy
            // node-local approximation to the wrong discretization.
        } else if (impactIonizationCoupled_ &&
                   impactIonizationConfig_.sourceJacobianMode ==
                       "finite_difference") {
            const Real electronImpactField = detail::electronAvalancheDrivingField(
                impactIonizationConfig_, nodeElectronDrivingFields[i], nodeElectricFields[i], n(ii));
            const Real holeImpactField = detail::holeAvalancheDrivingField(
                impactIonizationConfig_, nodeHoleDrivingFields[i], nodeElectricFields[i], p(ii));
            const Real alphaN = impactIonization_->electronCoefficient(electronImpactField);
            const Real alphaP = impactIonization_->holeCoefficient(holeImpactField);
            const Real G = detail::impactIonizationGenerationRate(
                impactIonizationConfig_,
                *impactIonization_,
                mobilityConfig_,
                *mobility_,
                nodeCells_,
                mesh_,
                doping_,
                cellMaterials_,
                i,
                nodeElectricFields[i],
                nodeElectronDrivingFields[i],
                nodeHoleDrivingFields[i],
                n(ii),
                p(ii));
            if (G != 0.0) {
                // Local carrier-density derivatives are included in the analytic Jacobian.
                // Driving-field and mobility derivatives are intentionally omitted because
                // both use edge/node max operations; finite-difference Jacobian remains
                // available for exact derivatives of configured avalanche runs.
                Real electronFactor = 0.0;
                Real holeFactor = 0.0;
                if (impactIonizationConfig_.generation == "current_density") {
                    const Real mun = detail::nodeMobility(
                        nodeCells_,
                        mesh_,
                        doping_,
                        *mobility_,
                        cellMaterials_,
                        i,
                        CarrierType::Electron,
                        electronImpactField,
                        &mobilityConfig_, n(ii), p(ii));
                    const Real mup = detail::nodeMobility(
                        nodeCells_,
                        mesh_,
                        doping_,
                        *mobility_,
                        cellMaterials_,
                        i,
                        CarrierType::Hole,
                        holeImpactField,
                        &mobilityConfig_, n(ii), p(ii));
                    electronFactor = alphaN * mun * std::abs(electronImpactField);
                    holeFactor = alphaP * mup * std::abs(holeImpactField);
                } else {
                    const Real denominator = alphaN * n(ii) + alphaP * p(ii);
                    const Real velocity = (denominator != 0.0) ? (G / denominator) : 0.0;
                    electronFactor = velocity * alphaN;
                    holeFactor = velocity * alphaP;
                }
                const Real dG_dpsi = electronFactor * dni_dpsi + holeFactor * dpi_dpsi;
                const Real dG_dphin = electronFactor * dni_dphin;
                const Real dG_dphip = holeFactor * dpi_dphip;

                add(phinOffset() + ii, psiOffset() + ii, -dG_dpsi * vol_[i] * sourceIntegralFactor);
                add(phinOffset() + ii, phinOffset() + ii, -dG_dphin * vol_[i] * sourceIntegralFactor);
                add(phinOffset() + ii, phipOffset() + ii, -dG_dphip * vol_[i] * sourceIntegralFactor);
                add(phipOffset() + ii, psiOffset() + ii, -dG_dpsi * vol_[i] * sourceIntegralFactor);
                add(phipOffset() + ii, phinOffset() + ii, -dG_dphin * vol_[i] * sourceIntegralFactor);
                add(phipOffset() + ii, phipOffset() + ii, -dG_dphip * vol_[i] * sourceIntegralFactor);

                hasElectronContribution[static_cast<std::size_t>(ii)] = true;
                hasHoleContribution[static_cast<std::size_t>(ii)] = true;
            }
        }
    }

    for (Index i = 0; i < Nidx; ++i) {
        const int ii = static_cast<int>(i);
        if (!hasElectronContribution[static_cast<std::size_t>(ii)])
            addGauge(phinOffset() + ii, phinOffset() + ii, 1.0);
        if (!hasHoleContribution[static_cast<std::size_t>(ii)])
            addGauge(phipOffset() + ii, phipOffset() + ii, 1.0);
    }

    if (recombination_.bandToBandEnabled() &&
        recombination_.bandToBand().config().jacobian ==
            "potential_finite_difference") {
        const Real relativeStep =
            recombination_.bandToBand().config().jacobianRelativeStep;
        auto sourcesForPotential = [&](const VectorXd& potential) {
            return detail::bandToBandGenerationNodeSourceIntegrals(
                recombination_.bandToBand(), scaling_.unitSystem, mesh_,
                cellMaterials_, potential, fieldFactor);
        };

        VectorXd plusPotential = psi;
        VectorXd minusPotential = psi;
        for (Index columnNode = 0; columnNode < Nidx; ++columnNode) {
            const int column = static_cast<int>(columnNode);
            const Real step = relativeStep *
                std::max<Real>(1.0, std::abs(psi(column)));
            plusPotential(column) += step;
            minusPotential(column) -= step;
            const std::vector<Real> plusSources =
                sourcesForPotential(plusPotential);
            const std::vector<Real> minusSources =
                sourcesForPotential(minusPotential);
            plusPotential(column) = psi(column);
            minusPotential(column) = psi(column);

            for (Index rowNode = 0; rowNode < Nidx; ++rowNode) {
                if (ni_[rowNode] <= 0.0)
                    continue;
                const Real derivative =
                    (plusSources[rowNode] - minusSources[rowNode]) / (2.0 * step);
                if (derivative == 0.0)
                    continue;
                const int row = static_cast<int>(rowNode);
                const Real contribution = -derivative * sourceIntegralFactor;
                add(phinOffset() + row, psiOffset() + column, contribution);
                add(phipOffset() + row, psiOffset() + column, contribution);
            }
        }
    }

    if (includeCarrierDiagonalFloor && carrierDiagonalFloor_.enabled &&
        carrierDiagonalFloor_.scale > 0.0 &&
        recombination_.srhEnabled()) {
        const Real tauSum = recombinationConfig_.taun + recombinationConfig_.taup;
        if (tauSum > 0.0 && std::isfinite(tauSum)) {
            auto addCarrierFloor = [&](int row, Real carrierDensity, Real ni, Real volume, Real fallbackSign) {
                if (constrainedRows[static_cast<std::size_t>(row)] || ni <= 0.0 || volume <= 0.0)
                    return;
                if (!(carrierDensity < carrierDiagonalFloor_.minorityDensityRatio * ni))
                    return;
                const Real rawFloor = carrierDiagonalFloor_.scale * volume * ni *
                    sourceIntegralFactor / (tauSum * Vt_);
                const Real floor = scaleDerivative(row, row, rawFloor);
                if (!(floor > 0.0) || !std::isfinite(floor))
                    return;
                const Real diagonal = assembledDiagonal[static_cast<std::size_t>(row)];
                const Real absDiagonal = std::abs(diagonal);
                if (!(absDiagonal < floor))
                    return;
                const Real sign = diagonal < 0.0 ? -1.0 : (diagonal > 0.0 ? 1.0 : fallbackSign);
                const Real addition = sign * (floor - absDiagonal);
                jacobianValues[scatterOffset(row, row, activeEdge)] += addition;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,row,addition);
                ++assembledContributionCount;
                assembledDiagonal[static_cast<std::size_t>(row)] += addition;
            };

            for (Index i = 0; i < Nidx; ++i) {
                activeNode = i;
                const int ii = static_cast<int>(i);
                const Real ni = ni_[i];
                // In a depleted SRH generation row, dR/dqF is O(ni / ((taun + taup) Vt));
                // multiplying by nodal volume gives an absolute Jacobian scale.
                addCarrierFloor(phinOffset() + ii, n(ii), ni, srhVol_[i], -1.0);
                addCarrierFloor(phipOffset() + ii, p(ii), ni, srhVol_[i], 1.0);
            }
        }
        }
    }

    {
        ScopedPerformanceTimer boundaryRowsTimer("jacobian.boundary_rows");
        activeEdge = mesh_.numEdges();
        activeCell = mesh_.numCells();
        activeNode = mesh_.numNodes();
        for (const auto& [node, value] : bcs.psi) {
            (void)value;
            const int row = psiOffset() + static_cast<int>(node);
            jacobianValues[fixedJacobianOffset(row, row)] += 1.0;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,row,1.0);
            ++assembledContributionCount;
        }
        for (const auto& [node, value] : bcs.phin) {
            (void)value;
            const int row = phinOffset() + static_cast<int>(node);
            jacobianValues[fixedJacobianOffset(row, row)] += 1.0;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,row,1.0);
            ++assembledContributionCount;
        }
        for (const auto& [node, value] : bcs.phip) {
            (void)value;
            const int row = phipOffset() + static_cast<int>(node);
            jacobianValues[fixedJacobianOffset(row, row)] += 1.0;
            experimental::AssemblyAuditScope::add(activeEdge,activeCell,activeNode,row,row,1.0);
            ++assembledContributionCount;
        }
    }

    {
        ScopedPerformanceTimer finalizeTimer("jacobian.finalize_triplets");
        // Values are already accumulated directly through precomputed offsets.
    }
    if (PerformanceProfiler* profiler = activePerformanceProfiler();
        profiler != nullptr && profiler->enabled()) {
        const std::size_t tripletCount = assembledContributionCount;
        const std::size_t structuralNonzeroCount =
            static_cast<std::size_t>(J.nonZeros());
        const std::size_t numericNonzeroCount = static_cast<std::size_t>(
            std::count_if(J.valuePtr(), J.valuePtr() + J.nonZeros(),
                          [](double value) { return value != 0.0; }));
        observePerformanceValue("jacobian.triplet_count",
                                static_cast<double>(tripletCount));
        observePerformanceValue("jacobian.triplet_capacity",
                                0.0);
        observePerformanceValue("jacobian.nonzero_count",
                                static_cast<double>(numericNonzeroCount));
        observePerformanceValue("jacobian.structural_nonzero_count",
                                static_cast<double>(structuralNonzeroCount));
        observePerformanceValue("jacobian.duplicate_count",
                                static_cast<double>(tripletCount - numericNonzeroCount));
        const std::uint64_t pattern = sparsePatternHash(J);
        constexpr std::uint64_t exactDoubleMask = (std::uint64_t{1} << 52) - 1;
        observePerformanceValue("jacobian.pattern_hash_52bit",
                                static_cast<double>(pattern & exactDoubleMask));
        incrementPerformanceCounter("jacobian.pattern_observations");
        if (hasObservedJacobianPattern_ && pattern != lastObservedJacobianPattern_)
            incrementPerformanceCounter("jacobian.pattern_change_count");
        hasObservedJacobianPattern_ = true;
        lastObservedJacobianPattern_ = pattern;
    }
    experimental::AssemblyAuditScope::end(J);
    incrementPerformanceCounter("jacobian.endpoint_cache_hits", endpointCacheHits);
    incrementPerformanceCounter("jacobian.endpoint_cache_misses", endpointCacheMisses);
    if (quantumTransport) {
        quantumTransport->resize(3 * N, N);
        quantumTransport->setFromTriplets(quantumEntries.begin(), quantumEntries.end());
    }
    if (usesLegacyPopulationState()) {
        auto transformed = legacyPopulationJacobian(J, state, fermiEta, bcs);
        if (!populationEntries.empty()) {
            SparseMatrixd direct(J.rows(), J.cols());
            direct.setFromTriplets(populationEntries.begin(), populationEntries.end());
            transformed += direct;
        }
        return transformed;
    }
    return J;
}

Real CoupledDDAssembler::separateSgBandArgument(
    Index i, Index j, Real psi0, Real psi1, bool electron) const
{
    const auto& bands = *impactIonizationConfig_.sgBandOffsets;
    const Real inverseVt = 1.0 / Vt_;
    return detail::sgSeparateBandArgument(psi0 * inverseVt, psi1 * inverseVt,
                                          bands[i], bands[j], electron);
}

Real CoupledDDAssembler::legacyPopulationContinuityFlux(
    Index i, Index j, Real psi0, Real psi1, Real population0, Real population1,
    Real coefficient, bool electron) const
{
    if (impactIonizationConfig_.sgBandOffsets) {
        const Real argument = separateSgBandArgument(i, j, psi0, psi1, electron);
        return sgBoltzmannPopulationContinuityFluxFromDrift(
            population0, population1, numerics::SplitCoordinate{argument, 0.0},
            Vt_, coefficient, 0.0, 0.0, 0.0);
    }
    return sgBoltzmannPopulationContinuityFlux(population0, population1, ni_[i], ni_[j],
        electron ? psi1 - psi0 : -(psi1 - psi0), Vt_, coefficient, bgnEnabled_);
}

SparseMatrixd CoupledDDAssembler::finiteDifferenceJacobian(
    const VectorXd& x,
    const CoupledDDBoundaryConditions& bcs,
    Real relativeStep) const
{
    if (relativeStep <= 0.0)
        throw std::invalid_argument(
            "CoupledDDAssembler::finiteDifferenceJacobian: relativeStep must be positive.");

    const int M = x.size();
    const VectorXd r0 = residual(x, bcs);
    std::vector<Eigen::Triplet<double>> triplets;
    // Heuristic: for a 2-D mesh with M = 3*N unknowns and sparse connectivity
    // (average ~6-7 neighbours per node), the Jacobian has O(N * 7 * 9) ~= 63*N
    // non-zeros.  Reserving M * 7 avoids the M^2 allocation that would OOM for
    // any realistically-sized mesh while still keeping reallocations rare.
    triplets.reserve(static_cast<std::size_t>(M) * 7);

    // Minimum absolute perturbation to prevent h == 0 when x(col) == 0.
    constexpr Real minAbsStep = 1.0e-15;

    for (int col = 0; col < M; ++col) {
        const Real h = std::max(relativeStep * std::max(1.0, std::abs(x(col))), minAbsStep);
        VectorXd xp = x;
        xp(col) += h;
        const VectorXd rp = residual(xp, bcs);
        const VectorXd dr = (rp - r0) / h;
        for (int row = 0; row < M; ++row) {
            if (dr(row) != 0.0)
                triplets.emplace_back(row, col, dr(row));
        }
    }

    SparseMatrixd J(M, M);
    J.setFromTriplets(triplets.begin(), triplets.end());
    return J;
}

std::string CoupledDDAssembler::impactIonizationConfigurationFingerprint() const
{
    const auto base=bvProcessConfigurationFingerprint(mobilityConfig_, impactIonizationConfig_);
    return scaling_.coupledOperator=="legacy" ? base : base+";coupled_operator="+scaling_.coupledOperator+";statistics="+carrierStatistics_.model;
}

std::string CoupledDDAssembler::impactIonizationActiveBranchFingerprint(
    const VectorXd& x) const
{
    ScopedPerformanceTimer timer("dd.active_branch_fingerprint");
    incrementPerformanceCounter("dd.active_branch_fingerprint_calls");
    if (hasCachedActiveBranchFingerprint_ &&
        cachedActiveBranchFingerprintState_.size() == x.size() &&
        (cachedActiveBranchFingerprintState_.array() == x.array()).all()) {
        incrementPerformanceCounter(
            "dd.active_branch_fingerprint_cache_hits");
        return cachedActiveBranchFingerprint_;
    }
    incrementPerformanceCounter("dd.active_branch_fingerprint_cache_misses");
    const CoupledDDState state = unpack(x);
    const Real potentialScale = scaling_.enabled ? scaling_.V0 : 1.0;

    DDSolution solution;
    solution.psi = state.psi * potentialScale;
    solution.phin = state.phin * potentialScale;
    solution.phip = state.phip * potentialScale;
    for (Index i=0;i<mesh_.numNodes();++i) {
        solution.phin[i]=referencedValueRelativeTo(electronQuasiFermiReferenceAt(i),solution.phin[i],0.);
        solution.phip[i]=referencedValueRelativeTo(holeQuasiFermiReferenceAt(i),solution.phip[i],0.);
    }
    solution.n = electronDensity(x);
    solution.p = holeDensity(x);

    const BVProcessProbeResult probe = evaluateBVProcessProbe(
        mesh_,
        doping_,
        solution,
        mobilityConfig_,
        impactIonizationConfig_,
        bandgapNarrowingConfig_,
        matdb_,
        Vt_ * constants::q / constants::kb,
        scaling_.enabled ? scaling_.fieldFromCoordinateDeltaFactor : 1.0);

    std::string canonical = probe.configurationFingerprint;
    for (const BVProcessProbeRecord& record : probe.records) {
        canonical.push_back('|');
        canonical += record.activeBranchFingerprint;
    }
    cachedActiveBranchFingerprintState_ = x;
    cachedActiveBranchFingerprint_ = fnv1a64(canonical);
    hasCachedActiveBranchFingerprint_ = true;
    return cachedActiveBranchFingerprint_;
}

} // namespace vela
