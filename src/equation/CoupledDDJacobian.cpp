#include "CoupledDDParallel.h"
#include "vela/physics/FieldMobility.h"
#include "CoupledDDTransport.h"
#include "vela/physics/detail/MobilityChainProduct.h"
#include "vela/equation/experimental/PopulationCapture.h"
#include "vela/equation/experimental/AssemblyAudit.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/discretization/StableSGDerivative.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/Bernoulli.h"
#include "vela/discretization/ElementQfGradient.h"
#include <optional>
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/BandToBandSource.h"
#include "vela/numerics/FiniteDifference.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <bit>
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace vela {

using detail::limitedExp;
using detail::applyFieldMobilityLimit;
using detail::referencedDifference;
using detail::referencedValueRelativeTo;
using assembly::runJacobianRanges;
using assembly::igbtAssemblyWorkers;
using assembly::EdgeDispatcher;

namespace {

enum class EdgeAssemblyMode { Serial, Buffered, Atomic };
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
    if (&state == &x)
        refreshIalMobility(x, &n, &p);
    else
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
    const AvalancheFields avalanche(*this, impactIonizationCoupled_, psi, phinState, phipState,
                                    n, p, fieldFactor, recombination_.bandToBandEnabled());
    const auto& nodeElectricFields = avalanche.electric;
    const bool qfImpact = avalanche.quasiFermi;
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
    const auto& nodeElectronDrivingFields = avalanche.electron();
    const auto& nodeHoleDrivingFields = avalanche.hole();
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
            // For a symmetric tangent projector P, the derivative of |P g|
            // along a basis gradient b uses (P g) dot b / |P g|.
            if (valid && mobilityConfig_.projectsCarrier(electron))
                cache.gradients[cell] = detail::mobilityGradient(cache.gradients[cell], cell, &mobilityConfig_);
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
    const bool sgCurrentAvalanche = avalanche.edgeCurrent;
    const bool triangleGssAvalanche = avalanche.triangle;
    const bool elementEdgeGssLauxAvalanche = avalanche.element;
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
            bands_.niElectron[a], bands_.Nc[a], psiA, phinA, Vt_, carrierStatisticsModel_);
        const Real nB = vela::electronDensity(
            bands_.niElectron[b], bands_.Nc[b], psiB, phinB, Vt_, carrierStatisticsModel_);
        const Real qfA = electronAvalancheQf(
            psiA, phinA, nA, bands_.ni[a]);
        const Real qfB = electronAvalancheQf(
            psiB, phinB, nB, bands_.ni[b]);
        const Real electricField =
            std::abs((psiB - psiA) / edge.length) * fieldFactor;
        const Real mobilityField = qfMobility
            ? std::abs((qfB - qfA) / edge.length) * fieldFactor : electricField;
        const std::function<Real(Index)> cellDrive = [&](Index id) {
            return useBaseVectorMobilityField ? electronVectorMobilityFields[id] :
                detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phinAt, fieldFactor, &mobilityConfig_);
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
            return sgFlux(CarrierType::Electron).fermi({nA, nB},
                {{etaA, etaB}, {nA, nB}, driftPotential}, {phinA, phinB},
                coefficient, carrierStatistics_.effectiveSgFormulation());
        }
        return sgFlux(CarrierType::Electron).boltzmann(
            {bands_.niElectron[a], bands_.niElectron[b]}, {psiA, psiB}, {phinA, phinB}, coefficient);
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
            bands_.niHole[a], bands_.Nv[a], psiA, phipA, Vt_, carrierStatisticsModel_);
        const Real pB = vela::holeDensity(
            bands_.niHole[b], bands_.Nv[b], psiB, phipB, Vt_, carrierStatisticsModel_);
        const Real qfA = holeAvalancheQf(
            psiA, phipA, pA, bands_.ni[a]);
        const Real qfB = holeAvalancheQf(
            psiB, phipB, pB, bands_.ni[b]);
        const Real electricField =
            std::abs((psiB - psiA) / edge.length) * fieldFactor;
        const Real mobilityField = qfMobility
            ? std::abs((qfB - qfA) / edge.length) * fieldFactor : electricField;
        const std::function<Real(Index)> cellDrive = [&](Index id) {
            return useBaseVectorMobilityField ? holeVectorMobilityFields[id] :
                detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phipAt, fieldFactor, mobilityConfig_.projectionFor(false));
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
            return sgFlux(CarrierType::Hole).fermi({pA, pB},
                {{etaA, etaB}, {pA, pB}, driftPotential}, {phipA, phipB},
                coefficient, carrierStatistics_.effectiveSgFormulation());
        }
        return sgFlux(CarrierType::Hole).boltzmann(
            {bands_.niHole[a], bands_.niHole[b]}, {psiA, psiB}, {phipA, phipB}, coefficient);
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
        const Real niI = bands_.ni[idxI];
        const Real niJ = bands_.ni[idxJ];
        const Real phin_i = evaluateElectronCarrier ? phinAt(idxI) : 0.0;
        const Real phin_j = evaluateElectronCarrier ? phinAt(idxJ) : 0.0;
        const Real phip_i = evaluateHoleCarrier ? phipAt(idxI) : 0.0;
        const Real phip_j = evaluateHoleCarrier ? phipAt(idxJ) : 0.0;
        const Real n_i = evaluateElectronCarrier ? vela::electronDensity(
            bands_.niElectron[idxI], bands_.Nc[idxI], psi_i, phin_i, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real n_j = evaluateElectronCarrier ? vela::electronDensity(
            bands_.niElectron[idxJ], bands_.Nc[idxJ], psi_j, phin_j, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real p_i = evaluateHoleCarrier ? vela::holeDensity(
            bands_.niHole[idxI], bands_.Nv[idxI], psi_i, phip_i, Vt_, carrierStatisticsModel_)
            : 0.0;
        const Real p_j = evaluateHoleCarrier ? vela::holeDensity(
            bands_.niHole[idxJ], bands_.Nv[idxJ], psi_j, phip_j, Vt_, carrierStatisticsModel_)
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
                bands_.niElectron[node], bands_.Nc[node], psiNode, phinNode, Vt_,
                carrierStatisticsModel_);
            return electronAvalancheQf(
                psiNode, phinNode, nNode, bands_.ni[node]);
        };
        auto holeQfAt = [&](Index node) {
            const Real psiNode = psiAt(node);
            const Real phipNode = phipAt(node);
            const Real pNode = vela::holeDensity(
                bands_.niHole[node], bands_.Nv[node], psiNode, phipNode, Vt_,
                carrierStatisticsModel_);
            return holeAvalancheQf(
                psiNode, phipNode, pNode, bands_.ni[node]);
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
                ? detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phinAt, fieldFactor, &mobilityConfig_)
                : electronVectorMobilityFields[id];
        };
        const Real holeQfMobilityField = holeQfField;
        const std::function<Real(Index)> trialHoleCellDrive = [&](Index id) {
            return holeVectorMobilityFieldAffected
                ? detail::localHighFieldMagnitude(mesh_, mesh_.getCell(id), phipAt, fieldFactor, mobilityConfig_.projectionFor(false))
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
                    bands_.niElectron[node], bands_.Nc[node], psiAt(node), phinAt(node), Vt_,
                    carrierStatisticsModel_);
                perturbedP(node) = vela::holeDensity(
                    bands_.niHole[node], bands_.Nv[node], psiAt(node), phipAt(node), Vt_,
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
            const Real alphaN = detail::edgeIonizationCoefficient(
                impactIonizationConfig_, *impactIonization_, edgeCells_, mesh_, e, electronImpactField, true);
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
            const Real alphaP = detail::edgeIonizationCoefficient(
                impactIonizationConfig_, *impactIonization_, edgeCells_, mesh_, e, holeImpactField, false);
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
                bands_.ni[idxI], bands_.Nv[idxI], psi_i - holeReferenceI, phip_i,
                Vt_, carrierStatisticsModel_);
            const Real holeDensityJ = vela::holeDensity(
                bands_.ni[idxJ], bands_.Nv[idxJ], psi_j - holeReferenceJ, phip_j,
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
                    v.fermiDensity = bands_.Nc[idxI] * fermiDiracHalf(v.eta, carrierStatisticsModel_);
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
                    v.fermiDensity = bands_.Nc[idxJ] * fermiDiracHalf(v.eta, carrierStatisticsModel_);
                }
                return v;
            });
            const Real driftPotential =
                electronPsi_j - electronPsi_i + edgeKernel.electronDriftOffset;
            return sgFlux(CarrierType::Electron).fermi({left.density, right.density},
                {{left.eta, right.eta}, {left.fermiDensity, right.fermiDensity}, driftPotential},
                {phin_i, phin_j}, coef, carrierStatistics_.effectiveSgFormulation());
        }
        return sgFlux(CarrierType::Electron).boltzmann(
            {bands_.niElectron[idxI], bands_.niElectron[idxJ]}, {electronPsi_i - electronReferenceI, electronPsi_j - electronReferenceI},
            {phin_i, phin_j}, coef);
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
                bands_.ni[idxI], bands_.Nv[idxI], psi_i - holeReferenceI, phip_i,
                Vt_, carrierStatisticsModel_);
            const Real holeDensityJ = vela::holeDensity(
                bands_.ni[idxJ], bands_.Nv[idxJ], psi_j - holeReferenceJ, phipJLocal,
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
                v.density = scaledFermiDiracHalf(bands_.Nv[idxI], v.eta, carrierStatisticsModel_);
                return v;
            });
            const auto right = endpointState(worker, fermiNodeCacheEnabled_ ? worker.holeNodes[idxJ] : worker.holeEndpoints[1],
                fermiNodeCacheEnabled_ ? idxJ : e, psi_j, phip_j, phip_j,
                holeReferenceI, edgeKernel.holeLogNiNv1, [&] {
                EndpointState v{};
                const Real psiRelative = psi_j - holeReferenceI;
                v.eta = (phip_j - psiRelative) / Vt_ + edgeKernel.holeLogNiNv1;
                v.density = scaledFermiDiracHalf(bands_.Nv[idxJ], v.eta, carrierStatisticsModel_);
                return v;
            });
            const Real driftPotential = dpsi + edgeKernel.holeDriftOffset;
            return sgFlux(CarrierType::Hole).fermi({left.density, right.density},
                {{left.eta, right.eta}, {left.density, right.density}, driftPotential},
                {phip_i, phip_j}, coef, carrierStatistics_.effectiveSgFormulation());
        }
        return sgFlux(CarrierType::Hole).boltzmann(
            {bands_.niHole[idxI], bands_.niHole[idxJ]}, {psi_i - holeReferenceI, psi_j - holeReferenceI},
            {phip_i, phip_j}, coef);
    };

    // For the edge-projected QF drive, differentiate the HFS multiplier
    // explicitly. A finite difference of the entire live flux can straddle
    // its narrow low-field transition even when the frozen-mobility flux is
    // smooth on the same perturbation scale. Preserve the residual model and
    // the lagged-Jacobian path; surface/contact-field paths keep their
    // existing stencils below.
    const auto qfMobilityFluxDerivative = [&](
        const std::vector<Real>& lowFields,
        Index edge, bool electron,
        Real drivingField, Real qfDrop, Real mobility, Real flux) {
        if (!highFieldMobilityEnabled_ || lowFields.empty() ||
            qfDrop == 0.0 || mobility <= 0.0)
            return Real{0.0};
        Real response = 0.0;
        for (std::size_t k = 0; k < lowFields.size(); ++k) {
            const Real lowField = lowFields[k];
            const auto* field = sampleField(edge, electron, k);
            if (!field) continue;
            const auto& parameters = *field;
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
                    ? holeDensityDerivativeEta(bands_.niHole[term.node],bands_.Nv[term.node],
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
            const Real logNiRatio = bgnEnabled_ && bands_.ni[i] > 0.0 && bands_.ni[j] > 0.0
                ? std::log(bands_.ni[j] / bands_.ni[i]) : 0.0;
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
                    e, electron,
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
                        e, true, electronMobilityField,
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
                const Real eta = electronU + std::log(bands_.niElectron[idxJ] / bands_.niElectron[idxI]);
                const Real Bplus = bernoulli(eta);
                const Real Bminus = bernoulli(-eta);
                const Real dBplus = bernoulliDerivative(eta);
                const Real dBminusArg = bernoulliDerivative(-eta);
                const Real niI = bands_.niElectron[idxI];
                const Real niJ = bands_.niElectron[idxJ];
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
                const bool stableDerivative = (stableBgnPsiDerivative || ((stablePhuMobEdge || elementBoxMasettiField) && bgnEnabled_) ||
                     (!bgnEnabled_ && compensatedEqualNiFlux_ && niI == niJ)) &&
                    std::abs((stablePsi0 - phin_i) / Vt_) < 500.0 &&
                    std::abs((stablePsi1 - phin_j_from_i) / Vt_) < 500.0 &&
                    Bminus > 0.0;
                const bool mobilityChain = stablePhuMobEdge && !elementBoxPhuMob;
                const bool boxChain = elementBoxPhuMob || elementBoxMasettiField;
                const Real stableFlux = stableDerivative || mobilityChain || boxChain
                    ? sgFlux(CarrierType::Electron).boltzmann({niI, niJ}, {stablePsi0, stablePsi1},
                        {phin_i, phin_j_from_i}, coef) : 0.0;
                if (stableDerivative) {
                    const auto derivative = stable_sg::psiDerivative(stableFlux,
                        Bminus, dBminusArg, Vt_, true);
                    dF_dpsi_i = derivative[0]; dF_dpsi_j = derivative[1];
                }
                if (mobilityChain) {
                    const auto chain = detail::edgePhuMobLogDensityDerivatives(
                        edgeCells_, mesh_, doping_, cellMaterials_, e, CarrierType::Electron,
                        mobilityConfig_, {n(i), n(j), p(i), p(j)});
                    const Real factor = stableFlux / mun / Vt_;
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
                if (boxChain)
                    addBoxCarrierChain(CarrierType::Electron, stableFlux, mun);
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
                        e, false, holeMobilityField,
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
                const Real eta = u + std::log(bands_.niHole[idxI] / bands_.niHole[idxJ]);
                const Real Bplus = bernoulli(eta);
                const Real Bminus = bernoulli(-eta);
                const Real dBplus = bernoulliDerivative(eta);
                const Real dBminusArg = bernoulliDerivative(-eta);
                const Real niI = bands_.niHole[idxI];
                const Real niJ = bands_.niHole[idxJ];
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
                const bool stableDerivative = (stableBgnPsiDerivative || ((stablePhuMobEdge || elementBoxMasettiField) && bgnEnabled_) ||
                     (!bgnEnabled_ && compensatedEqualNiFlux_ && niI == niJ)) &&
                    std::abs((stablePsi0 - phip_i) / Vt_) < 500.0 &&
                    std::abs((stablePsi1 - phip_j_from_i) / Vt_) < 500.0 &&
                    Bplus > 0.0;
                const bool mobilityChain = stablePhuMobEdge && !elementBoxPhuMob;
                const bool boxChain = elementBoxPhuMob || elementBoxMasettiField;
                const Real stableFlux = stableDerivative || mobilityChain || boxChain
                    ? sgFlux(CarrierType::Hole).boltzmann({niI, niJ}, {stablePsi0, stablePsi1},
                        {phip_i, phip_j_from_i}, coef) : 0.0;
                if (stableDerivative) {
                    const auto derivative = stable_sg::psiDerivative(stableFlux,
                        Bplus, dBplus, Vt_, false);
                    dF_dpsi_i = derivative[0]; dF_dpsi_j = derivative[1];
                }
                if (mobilityChain) {
                    const auto chain = detail::edgePhuMobLogDensityDerivatives(
                        edgeCells_, mesh_, doping_, cellMaterials_, e, CarrierType::Hole,
                        mobilityConfig_, {n(i), n(j), p(i), p(j)});
                    const Real factor = stableFlux / mup / Vt_;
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
                if (boxChain)
                    addBoxCarrierChain(CarrierType::Hole, stableFlux, mup);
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
                            bands_.niElectron[node], bands_.Nc[node],
                            psiValues[static_cast<std::size_t>(local)],
                            phinValues[static_cast<std::size_t>(local)],
                            Vt_, carrierStatisticsModel_);
                    holeDensityValues[static_cast<std::size_t>(local)] =
                        vela::holeDensity(
                            bands_.niHole[node], bands_.Nv[node],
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
                    localIntrinsicDensity[localNode] = bands_.ni[node];
                    if (populationSource) {
                        using Dual = detail::Tri3LocalForwardDual;
                        localElectronDensity[localNode] = Dual::variable(n(nodeIndex), 3 + localNode);
                        localHoleDensity[localNode] = Dual::variable(p(nodeIndex), 6 + localNode);
                        // GradQF uses the same physical potential. Seed its
                        // Boltzmann derivatives in the population basis.
                        localPhin[localNode] = Dual(phinState(nodeIndex));
                        localPhip[localNode] = Dual(phipState(nodeIndex));
                        if (bands_.ni[node] > 0.0) {
                            localPhin[localNode].derivative[localNode] = 1.0;
                            localPhip[localNode].derivative[localNode] = 1.0;
                            localPhin[localNode].derivative[3 + localNode] = -Vt_ / n(nodeIndex);
                            localPhip[localNode].derivative[6 + localNode] = Vt_ / p(nodeIndex);
                        }
                    } else {
                        localElectronDensity[localNode] =
                            detail::Tri3LocalForwardDual(bands_.niElectron[node]) *
                            detail::localAdLimitedExp(
                                (localPsi[localNode] - localPhin[localNode]) /
                                detail::Tri3LocalForwardDual(Vt_));
                        localHoleDensity[localNode] =
                            detail::Tri3LocalForwardDual(bands_.niHole[node]) *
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
                            const Real dp=holeDensityDerivativeEta(bands_.niHole[node],bands_.Nv[node],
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
                            phinValues, phipValues, nValues, pValues, bands_.ni, Vt_,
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
                            nTrial(nodeIndex) = vela::electronDensity(bands_.niElectron[node], bands_.Nc[node],
                                psiTrial(nodeIndex), phinTrial(nodeIndex), Vt_, carrierStatisticsModel_);
                            pTrial(nodeIndex) = vela::holeDensity(bands_.niHole[node], bands_.Nv[node],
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
            bands_.niHole[i], bands_.Nv[i], psiRelativeP,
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

        const Real ni = bands_.ni[i];
        if (ni <= 0.0)
            continue;

        if (recombination_.srhEnabled() || recombination_.augerEnabled()) {
            if (!regionalSources_.empty() || recombinationVol_[i] != srhVol_[i] || !recombinationNodes_[i] ||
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
                        nSrh, p(ii), ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_,
                        carrierStatisticsModel_, srhShift_V);
                const GeneralizedSrhCarrierState augerState =
                    srhShift_V == 0.0 && std::bit_cast<std::uint64_t>(nSrh) ==
                        std::bit_cast<std::uint64_t>(n(ii))
                    ? srhState : generalizedSrhCarrierState(
                        n(ii), p(ii), ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_,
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
                                ni, bands_.Nc[i], psiRelativeN - shift, electronIncrement, Vt_,
                                carrierStatisticsModel_);
                            const Real srhDensity = usesSentaurusDefaultSrhDensityCoupling() ? nSrh : density;
                            const auto srh = generalizedSrhCarrierState(
                                srhDensity, p(ii), ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_, carrierStatisticsModel_,
                                recombinationConfig_.srhDopingDependence.usesQuantumBandEdge() ? shift : 0.);
                            const auto auger = generalizedSrhCarrierState(
                                density, p(ii), ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_, carrierStatisticsModel_);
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
                if (bands_.ni[rowNode] <= 0.0)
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
                const Real ni = bands_.ni[i];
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

} // namespace vela
