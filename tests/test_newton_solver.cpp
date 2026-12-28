#include <cstdlib>
#include "vela/equation/experimental/ResidualReplay.h"
#include "vela/equation/experimental/AssemblyAudit.h"
#include "vela/core/experimental/CacheAudit.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <Eigen/SparseLU>
#include <nlohmann/json.hpp>

#include "vela/core/PhysicalConstants.h"
#include "vela/solver/experimental/NewtonAudit.h"
#include "vela/solver/experimental/ExactValueBits.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/UnitScaling.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/DDAssembler.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/numerics/ResidualNorm.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/DopingModel.h"
#include "vela/post/ContactCurrent.h"
#include "vela/solver/GummelSolver.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/NewtonSolver.h"
#include "vela/solver/experimental/NewtonCapture.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/solver/detail/ContinuityTermCache.h"
#include "vela/equation/detail/AssemblyThreadBudget.h"
#include "vela/io/DDSolutionState.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using namespace vela;

TEST_CASE("Refinement recovers a weak carrier direction through its configured solve",
          "[newton][linear-refinement]")
{
    SparseMatrixd J(2, 2);
    J.insert(0, 0) = 1.0;
    J.insert(0, 1) = 0.5;
    J.insert(1, 0) = 1e-30;
    J.insert(1, 1) = 2e-30;
    const VectorXd expected = (VectorXd(2) << 2.0, -3.0).finished();
    const VectorXd F = -(J * expected);
    const VectorXd weights = (VectorXd(2) << 1.0, 1e18).finished();
    const VectorXd initial = VectorXd::Zero(2);
    int calls = 0;
    LinearSolver solver;
    const auto conditionedSolve = [&](const SparseMatrixd& matrix, const VectorXd& rhs) {
        ++calls;
        SparseMatrixd normalized = matrix;
        VectorXd normalizedRhs = rhs;
        for (int row = 0; row < 2; ++row) {
            const double scale = 1.0 / matrix.coeff(row, row);
            normalizedRhs(row) *= scale;
            for (int col = 0; col < 2; ++col) normalized.coeffRef(row, col) *= scale;
        }
        return solver.solve(normalized, normalizedRhs);
    };
    const auto step = linear_refinement::refineWithSolve(J, F, weights, initial,
        conditionedSolve, 2, [&](int iteration, const VectorXd& direction,
                                 const linear_refinement::Defect& cached) {
            const auto fresh = linear_refinement::highPrecisionDefect(J, F, direction);
            CAPTURE(iteration);
            CHECK(experimental::exactValueBits(cached.values) ==
                  experimental::exactValueBits(fresh.values));
            CHECK(experimental::exactValueBits(cached.componentwiseBackwardErrors) ==
                  experimental::exactValueBits(fresh.componentwiseBackwardErrors));
            CHECK(experimental::exactValueBits(cached.backwardMax) ==
                  experimental::exactValueBits(fresh.backwardMax));
        });
    REQUIRE(calls == 2);
    CHECK((step - expected).norm() < 1e-13);
    const auto defect = linear_refinement::highPrecisionDefect(J, F, step);
    CHECK(defect.componentwiseBackwardErrors(1) < 1e-14);
    CHECK(defect.backwardMax < 1e-14);
    CHECK(linear_refinement::highPrecisionDefect(J, F, initial)
              .componentwiseBackwardErrors(1) == 1.0);
}

static DeviceMesh makePNMesh();
static DopingModel makePNDoping(const DeviceMesh& mesh);

TEST_CASE("Population production defaults are scoped and have an explicit rollback",
          "[newton][population_defaults]")
{
    const auto legacy=newtonConfigFromJson(nlohmann::json::object());
    REQUIRE(legacy.stateVariables=="potential_quasi_fermi");
    REQUIRE(legacy.primaryVariableCoordinates=="physical");
    REQUIRE(legacy.populationStoppingRule=="legacy");
    REQUIRE(legacy.populationMinimumDensity_cm3==0.);
    const auto population=newtonConfigFromJson({{"coupled_operator","bvmethods_tri3_qf"},
        {"carrier_statistics",{{"model","fermi_dirac_joyce_dixon"}}}});
    REQUIRE(population.stateVariables=="potential_density");
    REQUIRE(population.primaryVariableCoordinates=="unit");
    REQUIRE(population.populationDerivativeRecovery=="after_protection");
    REQUIRE(population.populationStoppingRule=="native_approx");
    REQUIRE(population.populationUpdate.protection=="local_nonpositive");
    REQUIRE(population.populationUpdate.localRetainedFraction==.01);
    REQUIRE(population.populationMinimumDensity_cm3==1e-100);
    const auto rollback=newtonConfigFromJson({{"coupled_operator","bvmethods_tri3_qf"},
        {"carrier_statistics",{{"model","fermi_dirac_joyce_dixon"}}},
        {"state_variables","potential_quasi_fermi"}});
    REQUIRE(rollback.primaryVariableCoordinates=="physical");
    REQUIRE(rollback.populationDerivativeRecovery=="full");
    REQUIRE(rollback.populationStoppingRule=="legacy");
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"primary_variable_coordinates","unit"}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"population_stopping_rule","native_approx"}}),std::invalid_argument);
}

TEST_CASE("Newton JSON parses opt-in compensated equal-ni SG evaluation",
          "[newton][sg][equal_ni]")
{
    const NewtonConfig legacy = newtonConfigFromJson(nlohmann::json{
        {"bandgap_narrowing", {{"model", "none"}}},
    });
    REQUIRE(legacy.bandgapNarrowing.equalNiFluxEvaluation ==
            "legacy_factor_difference");

    const NewtonConfig compensated = newtonConfigFromJson(nlohmann::json{
        {"bandgap_narrowing", {
            {"model", "none"},
            {"equal_ni_flux_evaluation", "compensated_log_expm1"},
        }},
    });
    REQUIRE(compensated.bandgapNarrowing.equalNiFluxEvaluation ==
            "compensated_log_expm1");
}

TEST_CASE("Newton JSON parses opt-in initial-state QF recentering",
          "[newton][quasi_fermi_reference]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"warm_start", true},
        {"quasi_fermi_reference", "contact_basin"},
        {"quasi_fermi_recenter_on_initial_state", true},
    });
    REQUIRE(cfg.warmStart);
    REQUIRE(cfg.quasiFermiReference == "contact_basin");
    REQUIRE(cfg.quasiFermiRecenterOnInitialState);
    CHECK_FALSE(cfg.quasiFermiRecenterOnStall);
    CHECK(newtonConfigFromJson(nlohmann::json{
        {"quasi_fermi_recenter_on_stall", true}}).quasiFermiRecenterOnStall);
}


TEST_CASE("Newton JSON parses Sentaurus electron density-gradient controls",
          "[newton][density_gradient]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"electron_quantum_potential", {
            {"enabled", true},
            {"coupling_mode", "frozen"},
            {"transport_coupling", "sentaurus_exponential"},
            {"transport_coupling_weight", 0.75},
            {"formulation", "density_based"},
            {"gamma", 3.6},
            {"effective_mass_ratio", 1.0},
            {"coefficient_mass_ratio", 1.09},
            {"include_insulators", true},
            {"insulator_gamma", 1.0},
            {"insulator_effective_mass_ratio", 0.42},
            {"insulator_coefficient_mass_ratio", 0.40},
            {"interface_boundary", "sentaurus_step"},
            {"theta", 0.5},
            {"conduction_band_narrowing_fraction", 0.5},
            {"max_iterations", 12},
            {"outer_max_iterations", 9},
            {"relative_tolerance", 2.0e-7},
            {"absolute_tolerance_V", 3.0e-10},
            {"outer_absolute_tolerance_V", 5.0e-4},
            {"damping", 0.4},
            {"max_update_V", 0.08},
            {"outer_acceleration", "aitken"},
            {"outer_relaxation", 0.6},
            {"outer_relaxation_min", 0.2},
            {"outer_relaxation_max", 1.2},
            {"residual_diagnostic_prefix", "eq231/audit"},
            {"residual_diagnostic_use_initial_state", true},
            {"global_discretization", "gss_density_fitted"},
            {"sentaurus_interface_insulator_half_jump_offset", 0.02012},
            {"sentaurus_interface_silicon_half_jump_offset", -4.6e-5},
            {"sentaurus_interface_polysilicon_half_jump_offset", 0.00267},
            {"sentaurus_interface_silicon_reaction_weight", 0.34},
            {"sentaurus_interface_polysilicon_reaction_weight", 1.04},
            {"sentaurus_interface_insulator_at_silicon_reaction_weight", 2.57},
            {"sentaurus_interface_insulator_at_polysilicon_reaction_weight", 2.59},
            {"sentaurus_interface_silicon_reaction_offset_V", -2.0e-4},
            {"sentaurus_interface_polysilicon_reaction_offset_V", 3.0e-4},
            {"sentaurus_interface_insulator_at_silicon_reaction_offset_V", -1.5e-3},
            {"sentaurus_interface_insulator_at_polysilicon_reaction_offset_V", 1.7e-3},
            {"sentaurus_insulator_reentrant_corner_reaction_weight", 0.97},
            {"oxide_boundary", "none"},
            {"oxide_quantum_mass_ratio", 0.14},
            {"oxide_barrier_mass_ratio", 0.4},
            {"oxide_barrier_height_V", 3.15},
        }},
    });
    REQUIRE(cfg.electronQuantumPotential.enabled);
    REQUIRE(cfg.electronQuantumPotential.couplingMode == "frozen");
    REQUIRE(cfg.electronQuantumPotential.transportCoupling ==
            "sentaurus_exponential");
    REQUIRE(cfg.electronQuantumPotential.transportCouplingWeight ==
            Catch::Approx(0.75));
    REQUIRE(cfg.electronQuantumPotential.formulation == "density_based");
    REQUIRE(cfg.electronQuantumPotential.gamma == Catch::Approx(3.6));
    REQUIRE(cfg.electronQuantumPotential.effectiveMassRatio ==
            Catch::Approx(1.0));
    REQUIRE(cfg.electronQuantumPotential.coefficientMassRatio ==
            Catch::Approx(1.09));
    REQUIRE(cfg.electronQuantumPotential.includeInsulators);
    REQUIRE(cfg.electronQuantumPotential.insulatorGamma == Catch::Approx(1.0));
    REQUIRE(cfg.electronQuantumPotential.insulatorEffectiveMassRatio ==
            Catch::Approx(0.42));
    REQUIRE(cfg.electronQuantumPotential.insulatorCoefficientMassRatio ==
            Catch::Approx(0.40));
    REQUIRE(cfg.electronQuantumPotential.interfaceBoundary == "sentaurus_step");
    REQUIRE(cfg.electronQuantumPotential.theta == Catch::Approx(0.5));
    REQUIRE(cfg.electronQuantumPotential.conductionBandNarrowingFraction ==
            Catch::Approx(0.5));
    REQUIRE(cfg.electronQuantumPotential.maxIterations == 12);
    REQUIRE(cfg.electronQuantumPotential.outerMaxIterations == 9);
    REQUIRE(cfg.electronQuantumPotential.relativeTolerance == Catch::Approx(2.0e-7));
    REQUIRE(cfg.electronQuantumPotential.absoluteTolerance_V == Catch::Approx(3.0e-10));
    REQUIRE(cfg.electronQuantumPotential.outerAbsoluteTolerance_V.has_value());
    REQUIRE(cfg.electronQuantumPotential.outerAbsoluteTolerance_V.value() ==
            Catch::Approx(5.0e-4));
    REQUIRE(cfg.electronQuantumPotential.damping == Catch::Approx(0.4));
    REQUIRE(cfg.electronQuantumPotential.maxUpdate_V == Catch::Approx(0.08));
    REQUIRE(cfg.electronQuantumPotential.outerAcceleration == "aitken");
    REQUIRE(cfg.electronQuantumPotential.outerRelaxation == Catch::Approx(0.6));
    REQUIRE(cfg.electronQuantumPotential.outerRelaxationMin == Catch::Approx(0.2));
    REQUIRE(cfg.electronQuantumPotential.outerRelaxationMax == Catch::Approx(1.2));
    REQUIRE(cfg.electronQuantumPotential.residualDiagnosticPrefix ==
            "eq231/audit");
    REQUIRE(cfg.electronQuantumPotential.residualDiagnosticUseInitialState);
    REQUIRE(cfg.electronQuantumPotential.globalDiscretization ==
            "gss_density_fitted");
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorHalfJumpOffset ==
            Catch::Approx(0.02012));
    REQUIRE(cfg.electronQuantumPotential.sentaurusInterfaceSiliconHalfJumpOffset ==
            Catch::Approx(-4.6e-5));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfacePolysiliconHalfJumpOffset ==
            Catch::Approx(0.00267));
    REQUIRE(cfg.electronQuantumPotential.sentaurusInterfaceSiliconReactionWeight ==
            Catch::Approx(0.34));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfacePolysiliconReactionWeight ==
            Catch::Approx(1.04));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtSiliconReactionWeight ==
            Catch::Approx(2.57));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtPolysiliconReactionWeight ==
            Catch::Approx(2.59));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceSiliconReactionOffset_V ==
            Catch::Approx(-2.0e-4));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfacePolysiliconReactionOffset_V ==
            Catch::Approx(3.0e-4));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtSiliconReactionOffset_V ==
            Catch::Approx(-1.5e-3));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInterfaceInsulatorAtPolysiliconReactionOffset_V ==
            Catch::Approx(1.7e-3));
    REQUIRE(cfg.electronQuantumPotential.
                sentaurusInsulatorReentrantCornerReactionWeight ==
            Catch::Approx(0.97));
    REQUIRE(cfg.electronQuantumPotential.oxideBoundary == "none");
    REQUIRE(cfg.electronQuantumPotential.oxideQuantumMassRatio ==
            Catch::Approx(0.14));
    REQUIRE(cfg.electronQuantumPotential.oxideBarrierMassRatio ==
            Catch::Approx(0.4));
    REQUIRE(cfg.electronQuantumPotential.oxideBarrierHeight_V ==
            Catch::Approx(3.15));
}


TEST_CASE("Newton JSON rejects unknown density-gradient transport coupling",
          "[newton][density_gradient]")
{
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"electron_quantum_potential", {
                {"enabled", true},
                {"transport_coupling", "unknown"},
            }},
        }),
        std::invalid_argument);
}


TEST_CASE("Newton JSON parses and validates Sentaurus-default SRH density coupling",
          "[newton][density_gradient][srh][json]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"srh_density_coupling", "sentaurus_default"},
    });
    REQUIRE(cfg.srhDopingDependence.densityCoupling == "sentaurus_default");
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"srh_density_coupling", "unknown"},
        }),
        std::invalid_argument);
}


TEST_CASE("Newton JSON rejects explicit oxide plus WKB quantum closure",
          "[newton][density_gradient]")
{
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"electron_quantum_potential", {
                {"enabled", true},
                {"include_insulators", true},
                {"oxide_boundary", "devsim_wkb"},
            }},
        }),
        std::invalid_argument);
}


TEST_CASE("Frozen electron quantum potential shifts density and preserves flat-QF flux",
          "[newton][density_gradient][jacobian]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    const Real thermalVoltage = constants::Vt_300;
    const MobilityModelConfig mobility;
    const RecombinationModelConfig recombination =
        recombinationModelConfig({"none"});
    DensityGradientQuantumPotentialConfig quantumConfig;
    quantumConfig.enabled = true;
    CoupledDDAssembler assembler(
        mesh, materials, doping, thermalVoltage, mobility, recombination,
        {}, {}, {}, {}, {}, {}, {}, quantumConfig);
    VectorXd quantum = VectorXd::Constant(static_cast<int>(mesh.numNodes()), 0.04);
    assembler.setElectronQuantumPotential(quantum);
    CoupledDDState state;
    state.psi = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phin = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phip = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    const VectorXd x = assembler.pack(state);
    const VectorXd density = assembler.electronDensity(x);
    REQUIRE(density(0) / assembler.intrinsicDensity().at(0) ==
            Catch::Approx(std::exp(-0.04 / thermalVoltage)).epsilon(1.0e-12));

    CoupledDDBoundaryConditions boundaries;
    const auto diagnostics = assembler.sgEdgeFluxDiagnostics(x, boundaries);
    for (const auto& edge : diagnostics) {
        REQUIRE(std::abs(edge.electronFlux) < 1.0e-12);
        REQUIRE(edge.electronDensity0_m3 == Catch::Approx(density(edge.node0)));
        REQUIRE(edge.electronDensity1_m3 == Catch::Approx(density(edge.node1)));
    }

    const SparseMatrixd analytic = assembler.assembleJacobian(x, boundaries);
    const SparseMatrixd finiteDifference =
        assembler.finiteDifferenceJacobian(x, boundaries, 1.0e-7);
    const Real denominator = std::max<Real>(finiteDifference.norm(), 1.0e-30);
    REQUIRE((analytic - finiteDifference).norm() / denominator < 5.0e-5);
}


TEST_CASE("Carrier transport couple override changes SG residual and Jacobian but not Poisson",
          "[newton][sg][carrier_transport_profile][jacobian]")
{
    DeviceMesh baselineMesh = makePNMesh();
    DeviceMesh candidateMesh = makePNMesh();
    const Edge target = candidateMesh.getEdge(0);
    candidateMesh.setTransportCouple(0, 0.5 * target.couple);

    MaterialDatabase materials;
    DopingModel baselineDoping(baselineMesh.numNodes());
    DopingModel candidateDoping(candidateMesh.numNodes());
    const RecombinationModelConfig noRecombination =
        recombinationModelConfig({"none"});
    CoupledDDAssembler baseline(
        baselineMesh, materials, baselineDoping, constants::Vt_300,
        MobilityModelConfig{}, noRecombination);
    CoupledDDAssembler candidate(
        candidateMesh, materials, candidateDoping, constants::Vt_300,
        MobilityModelConfig{}, noRecombination);

    const int n = static_cast<int>(candidateMesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(n, -0.02, 0.03);
    state.phin = VectorXd::LinSpaced(n, -0.01, 0.02);
    state.phip = VectorXd::LinSpaced(n, 0.015, -0.01);
    CoupledDDBoundaryConditions boundaries;
    const VectorXd baselineX = baseline.pack(state);
    const VectorXd candidateX = candidate.pack(state);

    const auto baselinePoisson = baseline.poissonTermDiagnostics(
        baselineX, boundaries);
    const auto candidatePoisson = candidate.poissonTermDiagnostics(
        candidateX, boundaries);
    for (Index node = 0; node < candidateMesh.numNodes(); ++node) {
        REQUIRE(candidatePoisson[node].dielectricFlux ==
                Catch::Approx(baselinePoisson[node].dielectricFlux));
    }

    const auto baselineEdges = baseline.sgEdgeFluxDiagnostics(
        baselineX, boundaries);
    const auto candidateEdges = candidate.sgEdgeFluxDiagnostics(
        candidateX, boundaries);
    const auto matchesTarget = [&](const CoupledDDEdgeFluxDiagnostic& edge) {
        return edge.node0 == target.n0 && edge.node1 == target.n1;
    };
    const auto baselineTarget = std::find_if(
        baselineEdges.begin(), baselineEdges.end(), matchesTarget);
    const auto candidateTarget = std::find_if(
        candidateEdges.begin(), candidateEdges.end(), matchesTarget);
    REQUIRE(baselineTarget != baselineEdges.end());
    REQUIRE(candidateTarget != candidateEdges.end());
    REQUIRE(candidateTarget->couple_m == Catch::Approx(0.5 * baselineTarget->couple_m));
    REQUIRE(candidateTarget->electronFlux ==
            Catch::Approx(0.5 * baselineTarget->electronFlux));
    REQUIRE(candidateTarget->holeFlux ==
            Catch::Approx(0.5 * baselineTarget->holeFlux));

    const SparseMatrixd analytic = candidate.assembleJacobian(
        candidateX, boundaries);
    const SparseMatrixd finiteDifference = candidate.finiteDifferenceJacobian(
        candidateX, boundaries, 1.0e-7);
    REQUIRE((analytic - finiteDifference).norm() /
            std::max<Real>(finiteDifference.norm(), 1.0e-30) < 5.0e-5);
}


TEST_CASE("Sentaurus exponential DG coupling multiplies classical Fermi density",
          "[newton][density_gradient][fermi]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    const Real thermalVoltage = constants::Vt_300;
    const MobilityModelConfig mobility;
    const RecombinationModelConfig recombination =
        recombinationModelConfig({"none"});
    const CarrierStatisticsConfig statistics{"fermi_dirac"};

    DensityGradientQuantumPotentialConfig directConfig;
    directConfig.enabled = true;
    directConfig.transportCoupling = "direct_band_edge";
    DensityGradientQuantumPotentialConfig exponentialConfig = directConfig;
    exponentialConfig.transportCoupling = "sentaurus_exponential";
    DensityGradientQuantumPotentialConfig classicalConfig;

    auto makeAssembler = [&](const DensityGradientQuantumPotentialConfig& config) {
        return CoupledDDAssembler(
            mesh, materials, doping, thermalVoltage, mobility, recombination,
            {}, {}, {}, {}, {}, {}, statistics, config);
    };
    CoupledDDAssembler direct = makeAssembler(directConfig);
    CoupledDDAssembler exponential = makeAssembler(exponentialConfig);
    CoupledDDAssembler classical = makeAssembler(classicalConfig);
    const VectorXd quantum =
        VectorXd::Constant(static_cast<int>(mesh.numNodes()), 0.04);
    direct.setElectronQuantumPotential(quantum);
    exponential.setElectronQuantumPotential(quantum);

    CoupledDDState state;
    state.psi = VectorXd::Constant(static_cast<int>(mesh.numNodes()), 0.8);
    state.phin = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phip = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    const VectorXd directDensity = direct.electronDensity(direct.pack(state));
    const VectorXd exponentialDensity =
        exponential.electronDensity(exponential.pack(state));
    const VectorXd classicalDensity =
        classical.electronDensity(classical.pack(state));

    REQUIRE(exponentialDensity(0) / classicalDensity(0) ==
            Catch::Approx(std::exp(-0.04 / thermalVoltage)).epsilon(1.0e-12));
    REQUIRE(std::abs(exponentialDensity(0) / directDensity(0) - 1.0) > 1.0e-3);

    CoupledDDBoundaryConditions boundaries;
    const auto diagnostics = exponential.sgEdgeFluxDiagnostics(
        exponential.pack(state), boundaries);
    for (const auto& edge : diagnostics)
        REQUIRE(std::abs(edge.electronFlux) < 1.0e-12);
}


TEST_CASE("SG edge diagnostic converts native line flux to particles per metre",
          "[newton][sg][unit_scaling]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = 1.0;
    scaling.C0 = 1.0;
    scaling.D0 = 1.0;
    scaling.L0 = 1.0;
    scaling.mu0 = 1.0;
    scaling.unitSystem = PhysicalUnitSystem::tcadInternal();
    scaling.fieldFromCoordinateDeltaFactor =
        scaling.unitSystem.fieldFromCoordinateDeltaFactor();
    scaling.currentDensityLineIntegralFactor =
        scaling.unitSystem.currentDensityAM2PerInternal() *
        scaling.unitSystem.lengthMPerInternal();
    CoupledDDAssembler assembler(
        mesh, materials, doping, constants::Vt_300, {},
        recombinationModelConfig({"none"}), {}, {}, {}, {}, scaling);
    CoupledDDState state;
    state.psi = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phin = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phip = VectorXd::Zero(static_cast<int>(mesh.numNodes()));
    state.phin(1) = 0.01;
    CoupledDDBoundaryConditions boundaries;
    const auto diagnostics = assembler.sgEdgeFluxDiagnostics(
        assembler.pack(state), boundaries);
    bool foundNonzero = false;
    bool foundZeroCoupleResponse = false;
    for (const auto& edge : diagnostics) {
        REQUIRE(std::isfinite(edge.electronMobilityField_V_m));
        REQUIRE(edge.electronGeneralizedEinsteinFactor >= 1.0);
        REQUIRE(edge.electronBernoulliArgument == Catch::Approx(
            edge.electronDriftPotential_V /
            (constants::Vt_300 * edge.electronGeneralizedEinsteinFactor)));
        REQUIRE(edge.electronQuasiFermiArgument == Catch::Approx(
            (edge.phin1_V - edge.phin0_V) /
            (constants::Vt_300 * edge.electronGeneralizedEinsteinFactor)));
        REQUIRE(std::isfinite(edge.electronBernoulliPlus));
        REQUIRE(std::isfinite(edge.electronBernoulliMinus));
        if (edge.couple_m == 0.0 &&
            std::abs(edge.electronFluxPerInternalCouple) > 1.0e-30) {
            foundZeroCoupleResponse = true;
            REQUIRE(edge.electronFlux == 0.0);
            REQUIRE(edge.electronParticleLineFlux_per_m_s == 0.0);
        }
        if (std::abs(edge.electronFlux) < 1.0e-30)
            continue;
        foundNonzero = true;
        REQUIRE(edge.electronSgBoltzmannDecompositionAvailable);
        REQUIRE(edge.electronSgStableFluxScaled ==
                Catch::Approx(edge.electronFlux).epsilon(1.0e-12));
        REQUIRE(edge.electronSgHighPrecisionReferenceFluxScaled ==
                Catch::Approx(edge.electronFlux).epsilon(1.0e-12));
        REQUIRE(edge.electronSgRightFactorFluxScaled *
                    std::expm1(edge.electronSgLogLeftOverRight) ==
                Catch::Approx(edge.electronFlux).epsilon(1.0e-12));
        REQUIRE(edge.electronSgCancellationCondition >= 1.0);
        REQUIRE(edge.electronFluxPerInternalCouple ==
                Catch::Approx(edge.electronFlux / edge.couple_m));
        REQUIRE(edge.electronParticleLineFlux_per_m_s ==
                Catch::Approx(
                    edge.electronFlux * scaling.currentDensityLineIntegralFactor));
        REQUIRE(edge.electronParticleLineFluxPerInternalCouple_per_m_s ==
                Catch::Approx(
                    edge.electronParticleLineFlux_per_m_s / edge.couple_m));
    }
    REQUIRE(foundNonzero);
    REQUIRE(foundZeroCoupleResponse);
}

TEST_CASE("Surface-mobility SG diagnostics are independent of residual call order",
          "[newton][sg][surface_mobility][diagnostic]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("phumob_lombardi");
    mobility.surface.surfaceRegion = "n_region";
    mobility.surface.surfaceInterface = {"n_region", "p_region"};
    mobility.surface.thetaElectron = 2.0e-6;
    mobility.surface.thetaHole = 1.0e-6;
    const RecombinationModelConfig recombination =
        recombinationModelConfig({"none"});

    auto makeAssembler = [&]() {
        return CoupledDDAssembler(
            mesh, materials, doping, constants::Vt_300, mobility,
            recombination);
    };
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(
        static_cast<int>(mesh.numNodes()), -0.15, 0.20);
    state.phin = VectorXd::LinSpaced(
        static_cast<int>(mesh.numNodes()), -0.02, 0.03);
    state.phip = VectorXd::LinSpaced(
        static_cast<int>(mesh.numNodes()), 0.01, -0.015);
    CoupledDDBoundaryConditions boundaries;

    CoupledDDAssembler direct = makeAssembler();
    const VectorXd directState = direct.pack(state);
    const auto directEdges = direct.sgEdgeFluxDiagnostics(
        directState, boundaries);

    CoupledDDAssembler afterResidual = makeAssembler();
    const VectorXd residualState = afterResidual.pack(state);
    static_cast<void>(afterResidual.residual(residualState, boundaries));
    const auto residualFirstEdges = afterResidual.sgEdgeFluxDiagnostics(
        residualState, boundaries);

    REQUIRE(directEdges.size() == residualFirstEdges.size());
    bool foundSurfaceResponse = false;
    for (std::size_t edge = 0; edge < directEdges.size(); ++edge) {
        const auto& lhs = directEdges[edge];
        const auto& rhs = residualFirstEdges[edge];
        CHECK(lhs.edgeId == rhs.edgeId);
        CHECK(lhs.electronFlux == Catch::Approx(rhs.electronFlux)
            .epsilon(1.0e-13).margin(1.0e-24));
        CHECK(lhs.electronMobility_m2_V_s ==
              Catch::Approx(rhs.electronMobility_m2_V_s)
                  .epsilon(1.0e-13).margin(1.0e-24));
        foundSurfaceResponse = foundSurfaceResponse ||
            lhs.electronMobility_m2_V_s > 0.0;
    }
    REQUIRE(foundSurfaceResponse);
}

static DeviceMesh makePNMesh()
{
    DeviceMesh mesh;
    const double L = 1.0e-6;

    Node n0; n0.id = 0; n0.x = 0.0;     n0.y = 0.0;     mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = L;       n1.y = 0.0;     mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = L;       n2.y = L;       mesh.addNode(n2);
    Node n3; n3.id = 3; n3.x = 0.0;     n3.y = L;       mesh.addNode(n3);
    Node n4; n4.id = 4; n4.x = 0.5 * L; n4.y = 0.5 * L; mesh.addNode(n4);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 4}; mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 0; c1.node_ids = {1, 2, 4}; mesh.addCell(c1);
    Cell c2; c2.id = 2; c2.type = CellType::Tri3; c2.region_id = 1; c2.node_ids = {2, 3, 4}; mesh.addCell(c2);
    Cell c3; c3.id = 3; c3.type = CellType::Tri3; c3.region_id = 1; c3.node_ids = {3, 0, 4}; mesh.addCell(c3);

    Region r0; r0.id = 0; r0.name = "n_region"; r0.material = "Si"; r0.cell_ids = {0, 1}; mesh.addRegion(r0);
    Region r1; r1.id = 1; r1.name = "p_region"; r1.material = "Si"; r1.cell_ids = {2, 3}; mesh.addRegion(r1);

    Contact cathode; cathode.id = 0; cathode.name = "cathode"; cathode.region_id = 0; cathode.node_ids = {1, 2}; mesh.addContact(cathode);
    Contact anode; anode.id = 1; anode.name = "anode"; anode.region_id = 1; anode.node_ids = {0, 3}; mesh.addContact(anode);

    mesh.buildEdges();
    return mesh;
}

static DopingModel makePNDoping(const DeviceMesh& mesh)
{
    std::vector<RegionDopingSpec> specs = {
        {"n_region", 1.0e21, 0.0},
        {"p_region", 0.0, 1.0e21},
    };
    return DopingModel::fromMeshAndRegions(mesh, specs);
}

TEST_CASE("Poisson initialization keeps carrier references within each semiconductor",
          "[newton][poisson_initialization]")
{
    DeviceMesh mesh;
    const std::array<Real, 4> x{0.0, 1.0e-6, 1.02e-6, 1.12e-6};
    for (Index i = 0; i < x.size(); ++i) {
        mesh.addNode(Node{2 * i, x[i], 0.0});
        mesh.addNode(Node{2 * i + 1, x[i], 0.1e-6});
    }
    for (Index i = 0; i + 1 < x.size(); ++i) {
        const Index a = 2 * i;
        mesh.addCell(Cell{a, CellType::Tri3, i, {a, a + 2, a + 3}});
        mesh.addCell(Cell{a + 1, CellType::Tri3, i, {a, a + 3, a + 1}});
    }
    mesh.addRegion(Region{0, "substrate", "Si", {0, 1}});
    mesh.addRegion(Region{1, "oxide", "SiO2", {2, 3}});
    mesh.addRegion(Region{2, "gate", "Si", {4, 5}});
    mesh.addContact(Contact{0, "source", 0, {0, 1}, {}});
    mesh.addContact(Contact{1, "gate", 2, {6, 7}, {}});
    mesh.buildEdges();

    const MaterialDatabase materials;
    const auto doping = DopingModel::fromMeshAndRegions(
        mesh, {{"substrate", 1.0e22, 0.0}, {"gate", 1.0e22, 0.0}});
    NewtonConfig config;
    config.maxIter = 100;
    const NewtonSolver solver(mesh, materials, doping,
                             {{"source", 0.0}, {"gate", 1.0}}, config);
    const auto initial = solver.buildPoissonBlockInitialization().coldInitial;
    const auto poisson = solver.solvePoissonOnly(initial);

    REQUIRE(poisson.converged);
    // Both interface nodes are much closer to the gate contact than the source.
    for (int node : {2, 3}) {
        CHECK(poisson.solution.phin(node) == Catch::Approx(0.0).margin(1e-14));
        CHECK(poisson.solution.phip(node) == Catch::Approx(0.0).margin(1e-14));
    }
    for (int node : {4, 5}) {
        CHECK(poisson.solution.phin(node) == Catch::Approx(1.0));
        CHECK(poisson.solution.phip(node) == Catch::Approx(1.0));
    }
}

TEST_CASE("Compensated population Newton retains forward current conservation",
          "[newton][pn2d_population][precision]")
{
    const auto mesh = makePNMesh();
    const MaterialDatabase materials;
    const auto doping = makePNDoping(mesh);
    NewtonConfig cfg;
    cfg.stateVariables = "potential_density";
    cfg.primaryVariableCoordinates = "unit";
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    cfg.compensatedPopulationState = true;
    cfg.contactBoundaryMinorityElectronRelaxation = false;
    const auto mobility = GENERATE("masetti", "constant");
    CAPTURE(mobility);
    cfg.mobility = mobilityModelConfig(mobility);
    cfg.maxIter = 100;
    cfg.warmStart = true;
    auto equilibrium = NewtonSolver(mesh,materials,doping,{{"anode",0.},{"cathode",0.}},cfg).solve();
    REQUIRE(equilibrium.converged);
    auto seed = equilibrium.solution;
    for (int step = 1; step <= 20; ++step) {
        const Real voltage = 0.05*step;
        const NewtonSolver solver(mesh,materials,doping,{{"anode",voltage},{"cathode",0.}},cfg);
        const auto result = solver.solve(seed);
        CAPTURE(voltage,result.failureDiagnostics.failureReason);
        REQUIRE(result.converged);
        REQUIRE(result.solution.populationLow.size() == 3*mesh.numNodes());
        seed = result.solution;
        if (step == 20) {
            const Real anode = solver.evaluateStateTerminalCurrent(seed,"anode",1.);
            const Real cathode = solver.evaluateStateTerminalCurrent(seed,"cathode",1.);
            REQUIRE(anode > 0.);
            REQUIRE(std::abs(anode+cathode) <= 1e-10*std::abs(anode));
        }
    }
}

TEST_CASE("Compensated Fermi SG retains a sub-ULP drive at a biased contact",
          "[newton][population][precision]")
{
    const auto mesh = makePNMesh();
    const MaterialDatabase materials;
    const auto doping = DopingModel::fromMeshAndRegions(
        mesh, {{"n_region", 1e23, 0.}, {"p_region", 1e23, 0.}});
    const int count = static_cast<int>(mesh.numNodes());
    DDScalingSpec scale;
    scale.enabled = true;
    scale.stateVariables = "potential_density";
    scale.V0 = constants::Vt_300;
    CarrierStatisticsConfig statistics{"fermi_dirac", FermiSgFormulation::EffectivePotential};
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobilityModelConfig("constant"), recombinationModelConfig({"none"}),
        {}, {}, {}, {}, scale, {}, statistics);
    const VectorXd psi = VectorXd::Constant(count, 1.1);
    const VectorXd n = VectorXd::Constant(count, 1e23);
    const VectorXd p = VectorXd::Constant(count, 1e14);
    VectorXd tail = VectorXd::Zero(3 * count);
    tail[0] = 7e-17;
    REQUIRE(psi[0] + tail[0] == psi[0]);

    SparseMatrixd jacobian;
    const auto positive = assembler.compensatedPopulationDiagnostics(psi, n, p, tail, {}, false, &jacobian);
    const auto negative = assembler.compensatedPopulationDiagnostics(psi, n, p, -tail, {}, false);
    // The high part of psi is unchanged. Both terminals must see the low
    // part of this particular state, including after reversal.
    ContactCurrent ports(mesh, materials, doping, mobilityModelConfig("constant"),
                         300., scale, {}, statistics);
    DDSolution sample;
    sample.psi = psi;
    sample.n = n;
    sample.p = p;
    sample.populationLow = tail;
    const auto forward = ports.computeCompensatedContacts(sample);
    sample.populationLow = -tail;
    const auto reversed = ports.computeCompensatedContacts(sample);
    REQUIRE(forward.size() == mesh.numContacts());
    for (const auto& contact : mesh.contacts()) {
        Real flux = 0.;
        for (auto i : contact.node_ids)
            flux += positive.residual[2*count+i] - positive.residual[count+i];
        const Real current = forward.at(contact.name).totals.totalCurrent;
        const Real expected = constants::q * assembler.continuityResidualScale() *
            scale.currentDensityLineIntegralFactor * flux;
        REQUIRE(current == Catch::Approx(expected).epsilon(1e-12));
        REQUIRE(reversed.at(contact.name).totals.totalCurrent == Catch::Approx(-current).epsilon(1e-12));
    }
    REQUIRE(forward.at("anode").totals.totalCurrent != 0.);
    const auto electrons = positive.residual.segment(count, count);
    const auto holes = positive.residual.tail(count);
    REQUIRE(electrons[0] < 0.);
    REQUIRE(holes[0] > 0.);
    CHECK(std::abs(electrons.sum()) <= 1e-15 * electrons.norm());
    CHECK(std::abs(holes.sum()) <= 1e-15 * holes.norm());
    CHECK((electrons + negative.residual.segment(count, count)).norm() <= 1e-13 * electrons.norm());
    CHECK((holes + negative.residual.tail(count)).norm() <= 1e-13 * holes.norm());

    VectorXd direction = VectorXd::Zero(3 * count);
    direction[0] = tail[0] / scale.V0;
    const VectorXd tangent = jacobian * direction;
    CHECK((tangent.segment(count, count) - electrons).norm() <= 1e-13 * electrons.norm());
    CHECK((tangent.tail(count) - holes).norm() <= 1e-13 * holes.norm());
}

TEST_CASE("PN junction concentration Jacobian differentiates fixed-population Poisson and carrier fluxes",
          "[newton][pn2d_population][jacobian]")
{
    const auto mesh = makePNMesh();
    const auto doping = makePNDoping(mesh);
    const MaterialDatabase materials;
    const int count = static_cast<int>(mesh.numNodes());
    const auto mobility = mobilityModelConfig("masetti");
    const auto recombination = recombinationModelConfig({"srh"});
    CoupledDDAssembler qf(mesh, materials, doping, constants::Vt_300, mobility, recombination);
    DDScalingSpec scaling;
    scaling.stateVariables = "potential_density";
    CoupledDDAssembler density(mesh, materials, doping, constants::Vt_300,
                              mobility, recombination, {}, {}, {}, {}, scaling);
    CoupledDDState physical;
    physical.psi = (VectorXd(count) << -.08, .04, .11, -.03, .025).finished();
    physical.phin = (VectorXd(count) << -.01, .02, .05, -.02, .012).finished();
    physical.phip = (VectorXd(count) << .02, -.03, .01, .04, -.015).finished();
    const VectorXd x = qf.pack(physical);
    const VectorXd y = density.packPopulation(physical.psi, qf.electronDensity(x), qf.holeDensity(x));
    CoupledDDBoundaryConditions boundary;
    boundary.psi[0] = -.07;
    boundary.phin[0] = .01;
    boundary.phip[0] = .01;
    const VectorXd f = qf.residual(x, {});
    const VectorXd fDensity = density.residual(y, {});
    const auto jacobian = density.assembleJacobian(y, boundary);
    VectorXd direction = VectorXd::Constant(3 * count, 0.025);
    direction.segment(count, count) = 0.4 * y.segment(count, count);
    direction.tail(count) = -0.3 * y.tail(count);
    constexpr Real h = 1e-5;
    const VectorXd fd = (density.residual(y + h * direction, boundary) -
                         density.residual(y - h * direction, boundary)) / (2.0 * h);
    const VectorXd analytic = jacobian * direction;
    for (int block = 0; block < 3; ++block) {
        CAPTURE(block);
        const auto reference = f.segment(block * count, count);
        REQUIRE((fDensity.segment(block * count, count) - reference).norm() < 1e-12 * reference.norm());
        const auto derivative = fd.segment(block * count, count);
        REQUIRE((analytic.segment(block * count, count) - derivative).norm() < 1e-6 * derivative.norm());
    }
}

TEST_CASE("PN2D direct population columns follow field mobility and avalanche residuals",
          "[newton][pn2d_population][jacobian]")
{
    const auto mesh = makePNMesh();
    const auto doping = makePNDoping(mesh);
    const MaterialDatabase materials;
    const int count = static_cast<int>(mesh.numNodes());
    auto mobility = mobilityModelConfig("masetti_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.electronField.saturationVelocity = 3e3;
    mobility.holeField.saturationVelocity = 2e3;
    const auto recombination = recombinationModelConfig({"none"});
    BandgapNarrowingConfig bgn;
    bgn.model = "old_slotboom";
    ImpactIonizationModelConfig impact;
    impact.model = "selberherr";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.generation = "current_density";
    impact.currentApproximation = "element_edge_sg_gss_laux";
    impact.sourceMappingMode = "element_vertex_box_measure";
    impact.quasiFermiGradientDiscretization = "cell_gradient";
    impact.sourceJacobianMode = "local_ad";
    impact.electronA = 8e5;
    impact.holeA = 5e5;
    impact.electronB = 3e5;
    impact.holeB = 4e5;

    DDScalingSpec scaling;
    scaling.stateVariables = "potential_density";
    CoupledDDAssembler qf(mesh, materials, doping, constants::Vt_300,
                          mobility, recombination, bgn, impact);
    CoupledDDAssembler density(mesh, materials, doping, constants::Vt_300,
                               mobility, recombination, bgn, impact, {}, {}, scaling);
    auto observe = impact;
    observe.couplingMode = "postprocess_only";
    CoupledDDAssembler transport(mesh, materials, doping, constants::Vt_300,
                                  mobility, recombination, bgn, observe, {}, {}, scaling);
    CoupledDDState fields;
    fields.psi = (VectorXd(count) << -.08, .04, .11, -.03, .025).finished();
    fields.phin = (VectorXd(count) << -.01, .02, .05, -.02, .012).finished();
    fields.phip = (VectorXd(count) << .02, -.03, .01, .04, -.015).finished();
    const auto x = qf.pack(fields);
    const auto y = density.packPopulation(fields.psi, qf.electronDensity(x), qf.holeDensity(x));
    SECTION("Compensated avalanche contributes to the accepted residual only") {
        auto scaled = scaling;
        scaled.enabled = true;
        scaled.V0 = constants::Vt_300;
        CoupledDDAssembler coupled(mesh, materials, doping, constants::Vt_300,
            mobility, recombination, bgn, impact, {}, {}, scaled);
        const auto n = qf.electronDensity(x);
        const auto p = qf.holeDensity(x);
        const VectorXd tail = VectorXd::LinSpaced(3 * count, -1e-19, 1e-19);
        SparseMatrixd a, b;
        const auto accepted = coupled.compensatedPopulationDiagnostics(fields.psi,n,p,tail,{},true);
        const auto full = coupled.compensatedPopulationDiagnostics(fields.psi,n,p,tail,{},true,&a);
        const auto transportOnly = coupled.compensatedPopulationDiagnostics(fields.psi,n,p,tail,{},false,&b);
        CHECK((accepted.residual.array() == full.residual.array()).all());
        CHECK((a - b).norm() == 0.);
        CHECK((full.residual - transportOnly.residual).norm() > 0.);
    }
    CoupledDDBoundaryConditions boundary;
    boundary.psi[0] = -.07;
    boundary.phin[0] = .01;
    boundary.phip[0] = .01;
    const auto jacobian = density.assembleJacobian(y, boundary);
    const auto transportJacobian = transport.assembleJacobian(y, boundary);
    constexpr Real h = 1e-5;
    for (int columnBlock = 0; columnBlock < 3; ++columnBlock) {
        CAPTURE(columnBlock);
        VectorXd direction = VectorXd::Zero(3 * count);
        if (columnBlock == 0)
            direction.head(count) << -.02, .03, .01, -.025, .04;
        else
            direction.segment(columnBlock * count, count) =
                y.segment(columnBlock * count, count).cwiseProduct(
                    (VectorXd(count) << .2, -.3, .4, .1, -.25).finished());
        const VectorXd plus = y + h * direction;
        const VectorXd minus = y - h * direction;
        const VectorXd fd = (density.residual(plus, boundary) -
                             density.residual(minus, boundary)) / (2 * h);
        const VectorXd transportFd = (transport.residual(plus, boundary) -
                                      transport.residual(minus, boundary)) / (2 * h);
        const VectorXd analytic = jacobian * direction;
        const VectorXd transportAnalytic = transportJacobian * direction;
        for (int rowBlock : {1, 2}) {
            CAPTURE(rowBlock);
            const auto t = transportFd.segment(rowBlock * count, count);
            const VectorXd source = (fd - transportFd).segment(rowBlock * count, count);
            const auto transportBlock = transportAnalytic.segment(rowBlock * count, count);
            if (columnBlock == 0 || columnBlock == rowBlock) {
                REQUIRE(t.norm() > 0.0);
                REQUIRE((transportBlock - t).norm() < 1e-6 * t.norm());
            } else {
                REQUIRE(t.isZero(0.0));
                REQUIRE(transportBlock.isZero(0.0));
            }
            REQUIRE(source.norm() > 0.0);
            REQUIRE(((analytic - transportAnalytic).segment(rowBlock * count, count) - source).norm() <
                    1e-6 * source.norm());
        }
    }
}

TEST_CASE("Surface and HFS transport Jacobian follows live residual in every carrier block",
          "[newton][mobility][surface][composition_order][jacobian]")
{
    const DeviceMesh mesh = makePNMesh();
    const MaterialDatabase materials;
    const DopingModel doping = makePNDoping(mesh);
    const int n = static_cast<int>(mesh.numNodes());
    for (const std::string family : {"masetti_field_surface", "masetti_field_lombardi"}) {
        for (const std::string drive : {"electric_field", "quasi_fermi_gradient"}) {
            CAPTURE(family, drive);
            auto mobility = mobilityModelConfig(family);
            mobility.highFieldDrivingForce = drive;
            mobility.surface.thetaElectron = 1.0e-5;
            mobility.surface.thetaHole = 2.0e-5;
            // Keep saturation active on this micron-scale test mesh.
            mobility.electronField.saturationVelocity = 2.0e3;
            mobility.holeField.saturationVelocity = 2.0e3;
            CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
                mobility, recombinationModelConfig({"none"}));
            CoupledDDState state;
            state.psi = (VectorXd(n) << -.08, .04, .11, -.03, .025).finished();
            state.phin = (VectorXd(n) << -.01, .02, .05, -.02, .012).finished();
            state.phip = (VectorXd(n) << .02, -.03, .01, .04, -.015).finished();
            const VectorXd x = assembler.pack(state);
            const CoupledDDBoundaryConditions boundaries;
            const Eigen::MatrixXd analytic = assembler.assembleJacobian(x, boundaries);
            const Eigen::MatrixXd fd = assembler.finiteDifferenceJacobian(x, boundaries, 1.0e-7);
            // Do not let a large Poisson block hide carrier/field errors.
            for (int block = 1; block <= 2; ++block) {
                CAPTURE(block);
                const auto expected = fd.middleRows(block * n, n);
                CHECK((analytic.middleRows(block * n, n) - expected).norm() /
                      expected.norm() < 5.0e-5);
            }
            mobility.jacobianFieldDerivatives = false;
            CoupledDDAssembler frozen(mesh, materials, doping, constants::Vt_300,
                mobility, recombinationModelConfig({"none"}));
            const Eigen::MatrixXd frozenJacobian = frozen.assembleJacobian(x, boundaries);
            CHECK((analytic.bottomRows(2 * n) - frozenJacobian.bottomRows(2 * n)).norm() >
                  1.0e-5 * analytic.bottomRows(2 * n).norm());
        }
    }
}

TEST_CASE("Newton warm restart keeps increments below reference rounding",
          "[newton][warm_start][qf-reference][precision]")
{
    DeviceMesh mesh=makePNMesh();
    MaterialDatabase materials;
    DopingModel doping=makePNDoping(mesh);
    constexpr int N=5;
    DDSolution initial;
    initial.psi=VectorXd::Zero(N);
    initial.phin=VectorXd::Constant(N,.05);
    initial.phip=VectorXd::Constant(N,.05);
    initial.n=VectorXd::Constant(N,1e16);
    initial.p=VectorXd::Constant(N,1e16);
    initial.electronQfReference_V=.05;
    initial.holeQfReference_V=.05;
    initial.phinIncrement=VectorXd::Zero(N);
    initial.phipIncrement=VectorXd::Zero(N);
    initial.phinIncrement(4)=1e-40;
    initial.phipIncrement(4)=-2e-40;
    REQUIRE(.05+initial.phinIncrement(4)==.05);
    NewtonConfig cfg;
    cfg.warmStart=true;cfg.maxIter=0;cfg.abstol=1e-300;cfg.reltol=0.;cfg.verbose=false;
    cfg.quasiFermiReference="contact_majority";
    const auto result=runNewton(mesh,materials,doping,{{"cathode",.05},{"anode",.05}},initial,cfg);
    REQUIRE(result.iters==0);
    REQUIRE(result.solution.phinIncrement(4)!=0.);
    REQUIRE(result.solution.phipIncrement(4)!=0.);
    REQUIRE(result.solution.phinIncrement(4)==Catch::Approx(1e-40).epsilon(1e-14));
    REQUIRE(result.solution.phipIncrement(4)==Catch::Approx(-2e-40).epsilon(1e-14));
}

TEST_CASE("Extended Poisson restart retains normalized free-node coordinates", "[newton][warm_start][precision]")
{
    auto mesh=makePNMesh();MaterialDatabase materials;auto doping=makePNDoping(mesh);
    NewtonConfig cfg;cfg.warmStart=true;cfg.maxIter=0;cfg.verbose=false;cfg.abstol=1e-300;
    cfg.poissonResidualPrecision="binary128";cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh,materials,doping,{{"cathode",0.},{"anode",0.}},cfg);
    DDSolution initial;initial.psi=initial.phin=initial.phip=VectorXd::Zero(5);
    initial.n=initial.p=VectorXd::Constant(5,1e16);
    const Real scale=solver.evaluateResidual(initial).potentialScale;
    initial.packedPotentialScale_V=scale;initial.packedState=VectorXd::Zero(15);
    initial.packedState(4)=-0x1.e53059760fd30p+3;
    // Select a nearby representable witness for the active constants profile.
    // A single fixed bit pattern need not lose a bit for both thermal voltages.
    for (int i=0;i<1024 && (initial.packedState(4)*scale)/scale==initial.packedState(4);++i)
        initial.packedState(4)=std::nextafter(initial.packedState(4),
            -std::numeric_limits<Real>::infinity());
    initial.psi(4)=initial.packedState(4)*scale;
    initial.phinIncrement=initial.phipIncrement=VectorXd::Zero(5);
    REQUIRE(initial.hasConsistentPackedState());REQUIRE(initial.psi(4)/scale!=initial.packedState(4));
    const auto first=solver.solve(initial);const auto second=solver.solve(first.solution);
    REQUIRE(first.iters==0);REQUIRE(second.iters==0);
    REQUIRE(first.solution.packedState(4)==initial.packedState(4));
    REQUIRE((first.solution.packedState.array()==second.solution.packedState.array()).all());
    REQUIRE((solver.evaluateResidual(first.solution).raw.array()==solver.evaluateResidual(second.solution).raw.array()).all());
    auto changed=first.solution;changed.psi(4)+=.01;
    REQUIRE_FALSE(changed.hasConsistentPackedState());
    const auto edited=solver.solve(changed);
    REQUIRE(edited.solution.psi(4)==Catch::Approx(changed.psi(4)).epsilon(1e-14));
}

static DeviceMesh makeOxideMesh()
{
    DeviceMesh mesh;
    const double L = 1.0e-6;

    Node n0; n0.id = 0; n0.x = 0.0; n0.y = 0.0; mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = L;   n1.y = 0.0; mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = L;   n2.y = L;   mesh.addNode(n2);
    Node n3; n3.id = 3; n3.x = 0.0; n3.y = L;   mesh.addNode(n3);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 2}; mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 0; c1.node_ids = {0, 2, 3}; mesh.addCell(c1);

    Region r0; r0.id = 0; r0.name = "oxide"; r0.material = "SiO2"; r0.cell_ids = {0, 1}; mesh.addRegion(r0);

    mesh.buildEdges();
    return mesh;
}

static DeviceMesh makeSiliconOxideInterfaceMesh(double L = 1.0e-6)
{
    DeviceMesh mesh;

    for (int row = 0; row < 3; ++row) {
        for (int column = 0; column < 2; ++column) {
            Node node;
            node.id = static_cast<Index>(2 * row + column);
            node.x = column * L;
            node.y = row * L;
            mesh.addNode(node);
        }
    }

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 3}; mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 0; c1.node_ids = {0, 3, 2}; mesh.addCell(c1);
    Cell c2; c2.id = 2; c2.type = CellType::Tri3; c2.region_id = 1; c2.node_ids = {2, 3, 5}; mesh.addCell(c2);
    Cell c3; c3.id = 3; c3.type = CellType::Tri3; c3.region_id = 1; c3.node_ids = {2, 5, 4}; mesh.addCell(c3);

    Region silicon; silicon.id = 0; silicon.name = "Silicon_1"; silicon.material = "Si"; silicon.cell_ids = {0, 1}; mesh.addRegion(silicon);
    Region oxide; oxide.id = 1; oxide.name = "Oxide_1"; oxide.material = "SiO2"; oxide.cell_ids = {2, 3}; mesh.addRegion(oxide);

    mesh.buildEdges();
    return mesh;
}

static DeviceMesh makeContactedOxideMesh()
{
    DeviceMesh mesh = makeOxideMesh();
    Contact gate;
    gate.id = 0;
    gate.name = "gate";
    gate.region_id = 0;
    gate.node_ids = {0, 1, 2, 3};
    mesh.addContact(gate);
    return mesh;
}

static DeviceMesh makePartiallyContactedOxideMesh()
{
    DeviceMesh mesh = makeOxideMesh();
    Contact gate;
    gate.id = 0;
    gate.name = "gate";
    gate.region_id = 0;
    gate.node_ids = {0};
    mesh.addContact(gate);
    return mesh;
}

static std::unordered_map<std::string, Real> zeroBias()
{
    return {{"anode", 0.0}, {"cathode", 0.0}};
}

static NewtonConfig newtonConfig()
{
    NewtonConfig cfg;
    cfg.maxIter = 10;
    cfg.reltol = 1.0e-7;
    cfg.abstol = 1.0e-20;
    cfg.dampingFactor = 1.0;
    cfg.lineSearch = true;
    cfg.verbose = false;
    return cfg;
}

static void requireFiniteNewtonSolution(const NewtonResult& result, Index nodeCount);

TEST_CASE("Passive Newton capture preserves the solve and bounds retained iterations",
          "[newton][update_error_capture]")
{
    auto mesh = makePNMesh();
    MaterialDatabase materials;
    auto doping = makePNDoping(mesh);
    auto cfg = newtonConfig();
    cfg.diagnostics = true;
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    auto initial = NewtonSolver(mesh, materials, doping, zeroBias(), cfg).solve().solution;
    // Force a real Newton update: the cold equilibrium initializer can already
    // satisfy the floor without entering the iteration loop.
    initial.psi(4) += 0.01;
    initial.packedState.resize(0);
    cfg.warmStart = true;
    const auto run = [&] { return NewtonSolver(mesh, materials, doping, zeroBias(), cfg).solve(initial); };
    const auto baseline = run();
    const auto sameVector = [](const VectorXd& a, const VectorXd& b) {
        return a.size() == b.size() &&
            (a.size() == 0 || std::memcmp(a.data(), b.data(), a.size()*sizeof(Real)) == 0);
    };
    for (std::size_t limit : {std::size_t{0}, std::size_t{1}, std::size_t{32}}) {
        experimental::NewtonCapture capture;
        capture.limit = limit;
        NewtonResult result;
        {
            experimental::NewtonCaptureScope scope(&capture);
            result = run();
        }
        REQUIRE(capture.initialized);
        REQUIRE_FALSE(capture.failed);
        REQUIRE_FALSE(capture.unsupported);
        CHECK(capture.iterations.size() <= limit);
        CHECK(result.converged == baseline.converged);
        CHECK(result.iters == baseline.iters);
        CHECK(result.finalResidualNorm == baseline.finalResidualNorm);
        CHECK(result.convergenceReason == baseline.convergenceReason);
        CHECK(sameVector(result.solution.psi, baseline.solution.psi));
        CHECK(sameVector(result.solution.phin, baseline.solution.phin));
        CHECK(sameVector(result.solution.phip, baseline.solution.phip));
        CHECK(sameVector(result.solution.n, baseline.solution.n));
        CHECK(sameVector(result.solution.p, baseline.solution.p));
        REQUIRE(result.trace.size() == baseline.trace.size());
        for (std::size_t i=0; i<result.trace.size(); ++i) {
            const auto& a = result.trace[i]; const auto& b = baseline.trace[i];
            CHECK(a.residualNorm == b.residualNorm);
            CHECK(a.stepNorm == b.stepNorm);
            CHECK(a.dampingFactor == b.dampingFactor);
            CHECK(a.event == b.event);
            REQUIRE(a.lineSearchHistory.size() == b.lineSearchHistory.size());
            for (std::size_t j=0; j<a.lineSearchHistory.size(); ++j) {
                CHECK(a.lineSearchHistory[j].residualNorm == b.lineSearchHistory[j].residualNorm);
                CHECK(a.lineSearchHistory[j].rejectionReason == b.lineSearchHistory[j].rejectionReason);
                CHECK(a.lineSearchHistory[j].accepted == b.lineSearchHistory[j].accepted);
            }
        }
        if (limit == 32) {
            REQUIRE_FALSE(capture.iterations.empty());
            CHECK(capture.iterations.front().hasLinearDirection);
            CHECK(capture.iterations.front().hasSearch);
            CHECK(capture.iterations.front().jacobian.rows() == 3*mesh.numNodes());
            for (const auto& event : capture.iterations) {
                REQUIRE(event.population.present);
                REQUIRE_FALSE(event.population.failed);
                CHECK(sameVector(event.x, event.population.x));
                CHECK(event.population.electrons.size() == mesh.numNodes());
                CHECK(event.population.holes.size() == mesh.numNodes());
                CHECK(event.population.electrons.allFinite());
                CHECK(event.population.holes.allFinite());
            }
        }
    }
}

TEST_CASE("NewtonSolver: PN diode equilibrium converges", "[newton]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());

    REQUIRE(result.converged);
    REQUIRE(result.iters >= 0);
    REQUIRE(result.finalResidualNorm <= result.initialResidualNorm);
}

TEST_CASE("Newton local writeback observer leaves the accepted path unchanged", "[newton][update_diagnostics]")
{
    auto mesh=makePNMesh();MaterialDatabase matdb;auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();auto seed=runNewton(mesh,matdb,doping,zeroBias(),cfg).solution;
    seed.phin(4)+=1e-4;seed.phinIncrement(4)+=1e-4;
    cfg.warmStart=true;cfg.stallResidualFloor=0.;
    const auto plain=NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve(seed);
    const auto folder=std::filesystem::temp_directory_path()/
        ("vela_update_trace_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directory(folder);
    cfg.localUpdateDiagnostics.enabled=true;cfg.localUpdateDiagnostics.csvFile=(folder/"trace.csv").string();
    cfg.localUpdateDiagnostics.nodes={4};cfg.localUpdateDiagnostics.everyIterations=1;
    const auto traced=NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve(seed);
    REQUIRE(plain.converged);REQUIRE(plain.iters>0);
    REQUIRE(plain.converged==traced.converged);REQUIRE(plain.iters==traced.iters);
    REQUIRE(plain.finalResidualNorm==traced.finalResidualNorm);
    REQUIRE((plain.solution.psi.array()==traced.solution.psi.array()).all());
    REQUIRE((plain.solution.phin.array()==traced.solution.phin.array()).all());
    REQUIRE((plain.solution.phip.array()==traced.solution.phip.array()).all());
    std::ifstream f(folder/"trace.csv");std::string header,row;
    REQUIRE(static_cast<bool>(std::getline(f,header)));REQUIRE(static_cast<bool>(std::getline(f,row)));
    REQUIRE(header.find("selected_coordinate_change_V")!=std::string::npos);
    REQUIRE(std::count(header.begin(),header.end(),',')==std::count(row.begin(),row.end(),','));
    f.close();std::filesystem::remove(folder/"trace.csv");std::filesystem::remove(folder);
}

TEST_CASE("NewtonSolver BankRose parses explicit selection and rejects conflicting algorithms", "[newton][bank_rose]")
{
    const auto cfg = newtonConfigFromJson(nlohmann::json{
        {"line_search",false}, {"bank_rose",{{"enabled",true},{"not_damped",0},{"omega",.01}}}});
    REQUIRE(cfg.bankRose.enabled);
    REQUIRE(cfg.bankRose.notDamped == 0);
    REQUIRE(cfg.bankRose.sufficientDecrease == .01);
    REQUIRE_FALSE(NewtonConfig{}.bankRose.enabled);
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"bank_rose",{{"enabled",true}}}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"line_search",false},
        {"bank_rose",{{"enabled",true}}},{"line_search_mode","block_filter"}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"line_search",false},
        {"bank_rose",{{"enabled",true}}},{"damping_factor",.5}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"bank_rose",{{"max_trials",0}}}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"bank_rose",true}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"bank_rose",{{"not_damped",1.5}}}}));
    REQUIRE_THROWS(newtonConfigFromJson(nlohmann::json{{"bank_rose",{{"NotDamped",25}}}}));
    auto mesh=makePNMesh(); MaterialDatabase matdb; auto doping=makePNDoping(mesh);
    auto invalid=newtonConfig(); invalid.bankRose.enabled=true;
    REQUIRE_THROWS(NewtonSolver(mesh,matdb,doping,zeroBias(),invalid));
}

TEST_CASE("NewtonSolver BankRose solves perturbed PN state and resets between solves", "[newton][bank_rose]")
{
    auto mesh=makePNMesh(); MaterialDatabase matdb; auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();
    auto seed=runNewton(mesh,matdb,doping,zeroBias(),cfg).solution;
    seed.phin(4)+=1e-4; seed.phinIncrement(4)+=1e-4;
    cfg.warmStart=true; cfg.lineSearch=false;
    cfg.bankRose.enabled=true; cfg.bankRose.notDamped=0;
    cfg.diagnostics=true; cfg.maxIter=30; cfg.stallResidualFloor=0;
    const auto first=runNewton(mesh,matdb,doping,zeroBias(),seed,cfg);
    REQUIRE(first.converged);
    REQUIRE(first.iters>0);
    REQUIRE(first.finalResidualNorm<first.initialResidualNorm);
    REQUIRE_FALSE(first.history.front().lineSearchHistory.empty());
    REQUIRE(first.history.front().lineSearchHistory.front().bankRoseActive);
    const auto repeated=runNewton(mesh,matdb,doping,zeroBias(),seed,cfg);
    REQUIRE(repeated.converged);
    REQUIRE(repeated.iters == first.iters);
    REQUIRE((repeated.solution.psi-first.solution.psi).norm() == 0);
    cfg.bankRose.notDamped=25;
    const auto delayed=runNewton(mesh,matdb,doping,zeroBias(),seed,cfg);
    REQUIRE(delayed.converged);
    cfg.bankRose.enabled=false;
    const auto disabled=runNewton(mesh,matdb,doping,zeroBias(),seed,cfg);
    REQUIRE(disabled.converged);
    REQUIRE(delayed.iters == disabled.iters);
    REQUIRE((delayed.solution.phin-disabled.solution.phin).norm() == 0);
}

TEST_CASE("NewtonSolver BankRose Poisson initializer reduces electrostatic residual", "[newton][bank_rose][poisson_only]")
{
    auto mesh=makePNMesh(); MaterialDatabase matdb; auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig(); cfg.inputScaling.mode=UnitScalingMode::UnitScaling;
    cfg.recombination={"none"};
    auto seed=runNewton(mesh,matdb,doping,zeroBias(),cfg).solution;
    seed.psi(4)+=1e-5;
    cfg.warmStart=true; cfg.lineSearch=false; cfg.bankRose.enabled=true;
    cfg.bankRose.notDamped=0; cfg.diagnostics=true;
    cfg.abstol=1e-12; cfg.maxIter=30;
    const auto result=runNewtonPoissonOnly(mesh,matdb,doping,zeroBias(),seed,cfg);
    REQUIRE(result.converged);
    REQUIRE(result.iters>0);
    REQUIRE(result.finalResidualNorm<result.initialResidualNorm);
    REQUIRE_FALSE(result.history.front().lineSearchHistory.empty());
    REQUIRE(result.history.front().lineSearchHistory.front().bankRoseActive);
}


TEST_CASE("Independent witness and report capture preserve every NewtonResult field", "[newton][update_error_capture]") {
    using namespace vela::experimental;
    auto mesh=makePNMesh();MaterialDatabase matdb;auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();cfg.diagnostics=true;
    cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    auto initial=NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve().solution;
    initial.psi(4)+=.01;initial.packedState.resize(0);cfg.warmStart=true;
    auto run=[&](){return NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve(initial);};
    const auto baseline=exactValueBits(run());
    REQUIRE(exactValueBits(run())==baseline);
    std::string expectedAudit;
    for(int mode=0;mode<8;++mode) for(int repeat=0;repeat<2;++repeat) {
        INFO("mode="<<mode<<" repeat="<<repeat);
        NewtonAudit audit;NewtonCapture capture;
        const bool auditOn=mode==1||mode==3||mode==4||mode==6;
        const bool reportOn=mode==2||mode==3||mode==5||mode==7;
        if(mode==4)audit.limit=0;if(mode==5)capture.limit=0;
        NewtonResult result;
        {
            NewtonAuditScope a(auditOn?&audit:nullptr);
            NewtonCaptureScope c(reportOn?&capture:nullptr);
            if(mode==6)NewtonAuditScope::record([](auto&){throw 42;});
            if(mode==7)NewtonCaptureScope::record([](auto&){throw 42;});
            result=run();
        }
        REQUIRE(exactValueBits(result)==baseline);
        if(mode==1||mode==3) {
            REQUIRE(audit.started);REQUIRE_FALSE(audit.unsupported);
            REQUIRE_FALSE(audit.failed);REQUIRE_FALSE(audit.truncated);
            REQUIRE_FALSE(audit.iterations.empty());
            const auto encoded=exactValueBits(audit.iterations);
            if(expectedAudit.empty())expectedAudit=encoded;
            REQUIRE(encoded==expectedAudit);
        }
        if(mode==3) {
            REQUIRE(audit.iterations.size()==capture.iterations.size());
            for(std::size_t i=0;i<audit.iterations.size();++i) {
                const auto& a=audit.iterations[i];const auto& c=capture.iterations[i];
                REQUIRE(exactValueBits(a.jacobian)==exactValueBits(c.jacobian));
                REQUIRE(exactValueBits(a.residual)==exactValueBits(c.residual));
                REQUIRE(exactValueBits(a.searched)==exactValueBits(c.searched));
            }
        }
        if(mode==4){REQUIRE(audit.truncated);REQUIRE(audit.iterations.empty());}
        if(mode==5){REQUIRE(capture.truncated);REQUIRE(capture.iterations.empty());}
        if(mode==6){REQUIRE(audit.failed);REQUIRE(audit.iterations.empty());}
        if(mode==7){REQUIRE(capture.failed);REQUIRE(capture.iterations.empty());}
    }
}

TEST_CASE("NewtonSolver: sequential linear context does not retain nonlinear state",
          "[newton][linear_reuse]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    auto seed = runNewton(mesh, matdb, doping, zeroBias(), cfg).solution;
    seed.phin(4) += 1e-4;
    seed.phinIncrement(4) += 1e-4;
    cfg.warmStart = true;
    cfg.stallResidualFloor = 0.0;
    const auto baseline = runNewton(mesh, matdb, doping, zeroBias(), seed, cfg);
    REQUIRE(baseline.converged);
    cfg.sequentialLinearSolver = std::make_shared<LinearSolver>("sparselu");
    const auto first = runNewton(mesh, matdb, doping, zeroBias(), seed, cfg);
    REQUIRE(first.converged);
    REQUIRE(first.iters > 0);
    const auto analyses = cfg.sequentialLinearSolver->patternAnalysisCount();
    REQUIRE(analyses > 0);
    cfg.sequentialLinearSolver->clearNumericCache();
    const auto repeated = runNewton(mesh, matdb, doping, zeroBias(), seed, cfg);
    REQUIRE(repeated.converged);
    REQUIRE(cfg.sequentialLinearSolver->patternAnalysisCount() == analyses);
    REQUIRE(repeated.iters == baseline.iters);
    REQUIRE((repeated.solution.psi - baseline.solution.psi).norm() < 1e-12);
    REQUIRE((repeated.solution.phin - baseline.solution.phin).norm() < 1e-12);
    REQUIRE((repeated.solution.phip - baseline.solution.phip).norm() < 1e-12);
}


TEST_CASE("NewtonSolver: accepts a qualified initial numerical-floor restart",
          "[newton][restart][stall_floor]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    const NewtonResult equilibrium =
        runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());
    REQUIRE(equilibrium.converged);

    DDSolution restart = equilibrium.solution;
    restart.psi(4) += 1.0e-10;

    NewtonConfig cfg = newtonConfig();
    cfg.warmStart = true;
    cfg.abstol = 1.0e-30;
    NewtonSolver auditSolver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResidualEvaluation audit = auditSolver.evaluateResidual(restart);
    REQUIRE(audit.blockNorms.combined > cfg.abstol);
    cfg.stallResidualFloor = 2.0 * audit.blockNorms.combined;

    const NewtonResult reclosed =
        runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE(reclosed.converged);
    REQUIRE(reclosed.iters == 0);
    REQUIRE(reclosed.convergenceReason == "initial_stall_residual_floor");

    DDSolution unsafeRestart = restart;
    unsafeRestart.phin(4) += 1.0e-3;
    NewtonSolver unsafeAuditSolver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResidualEvaluation unsafeAudit =
        unsafeAuditSolver.evaluateResidual(unsafeRestart);
    NewtonConfig guardedCfg = cfg;
    guardedCfg.maxIter = 1;
    guardedCfg.stallResidualFloor = 2.0 * unsafeAudit.blockNorms.combined;
    const NewtonResult guarded =
        runNewton(mesh, matdb, doping, zeroBias(), unsafeRestart, guardedCfg);
    REQUIRE(guarded.convergenceReason != "initial_stall_residual_floor");
    REQUIRE(guarded.convergenceReason != "max_iter_stall_residual_floor");
}

TEST_CASE("Density update RMS follows physical populations and includes contact aliases",
          "[newton][density_update_convergence]")
{
    auto mesh = makePNMesh(); MaterialDatabase materials; auto doping = makePNDoping(mesh);
    auto cfg = newtonConfig();
    cfg.carrierStatistics.model = GENERATE("boltzmann", "fermi_dirac");
    auto seed = runNewton(mesh, materials, doping, zeroBias(), cfg).solution;
    NewtonSolver solver(mesh, materials, doping, zeroBias(), cfg);
    const auto x = solver.packArclengthState(seed);
    VectorXd direction = VectorXd::Zero(x.size());
    const int N = mesh.numNodes();
    direction(4) = 1e-5; direction(N+4) = -2e-5; direction(2*N+4) = 4e-5;
    DensityUpdateConvergenceConfig metric; metric.mode = "report";
    const auto evaluate = solver.makeArclengthUpdateErrorEvaluator("anode", metric);
    const Real rawVoltage = 2e-5, afterVoltage = .001;
    const auto after = x + .2*direction;
    const auto report = evaluate(x, direction, after, afterVoltage, rawVoltage);
    REQUIRE(report.valid);
    REQUIRE(report.counts[0] == N);
    std::size_t aliases = 0;
    for (const auto& contact : mesh.contacts()) if (contact.name == "anode") aliases = contact.node_ids.size();
    REQUIRE(report.counts[3] == aliases);
    REQUIRE(report.counts[1] > 0); REQUIRE(report.counts[2] > 0);
    // Independent central difference of the production populations, including
    // both psi and QF directions; the metric numerator is never alpha*dx.
    constexpr Real h = .001;
    const auto plus = solver.unpackArclengthState(x+h*direction);
    const auto minus = solver.unpackArclengthState(x-h*direction);
    const auto accepted = solver.unpackArclengthState(after);
    const Real dn = (plus.n(4)-minus.n(4))/(2*h)*1e-6;
    const Real dp = (plus.p(4)-minus.p(4))/(2*h)*1e-6;
    REQUIRE(report.blockRms[1] == Catch::Approx(
        1e5*std::abs(dn)/(accepted.n(4)*1e-6+1e10)/std::sqrt(report.counts[1])).epsilon(1e-6));
    REQUIRE(report.blockRms[2] == Catch::Approx(
        1e5*std::abs(dp)/(accepted.p(4)*1e-6+1e10)/std::sqrt(report.counts[2])).epsilon(1e-6));
    REQUIRE(report.blockRms[3] == Catch::Approx(1e5*rawVoltage/(afterVoltage+.025852)));
    const auto shrunk = evaluate(x, direction*.01, after, afterVoltage, rawVoltage*.01);
    REQUIRE(shrunk.rms == Catch::Approx(report.rms*.01).epsilon(1e-12));
    REQUIRE_THROWS(solver.makeArclengthUpdateErrorEvaluator("missing", metric));
    REQUIRE_FALSE(evaluate(x, VectorXd::Zero(1), after, afterVoltage, 0).valid);
}

TEST_CASE("Closure report separates absolute mismatch from cancelling net scale",
          "[newton][global_continuity_closure]")
{
    std::vector<CoupledDDCarrierTermDiagnostic> rows(4);
    rows[0].electronFlux = 1.; rows[1].electronFlux = -1.+2e-10;
    rows[2].electronRecombination = 1.; rows[3].electronImpact = -1.+1e-10;
    NewtonGlobalContinuityClosureConfig cfg; cfg.mode="report"; cfg.sourceFloor=1e-14;
    auto report = evaluateGlobalContinuityClosure(rows, {0,1}, {}, cfg);
    REQUIRE_FALSE(report.enforced); REQUIRE_FALSE(report.satisfied);
    REQUIRE(report.electron.ratio == Catch::Approx(.5));
    REQUIRE(std::abs(report.electron.mismatch) < 2e-10);
    REQUIRE(report.electron.contactNodeFluxAbsSum == Catch::Approx(2.));
    REQUIRE(report.electron.integratedSourceAbsSum == Catch::Approx(2.));
    REQUIRE(report.electron.netScale < 3e-10);
}

TEST_CASE("Packed coupled acceptance evaluates actual carrier and global closure gates",
          "[newton][coupled_acceptance][carrier_row_convergence]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    const DopingModel doping = makePNDoping(mesh);
    const auto equilibrium = runNewton(mesh, materials, doping, zeroBias(), newtonConfig());
    REQUIRE(equilibrium.converged);
    DDSolution perturbed = equilibrium.solution;
    perturbed.phin(4) += 1e-3;
    if (perturbed.hasReferencedElectronQuasiFermi()) perturbed.phinIncrement(4) += 1e-3;
    NewtonConfig cfg = newtonConfig();
    cfg.carrierRowConvergence.mode = "enforce";
    cfg.carrierRowConvergence.minSourceScaleFraction = 0;
    cfg.carrierRowConvergence.minCarrierDensity_m3 = 1;
    cfg.globalContinuityClosure.mode = "enforce";
    cfg.globalContinuityClosure.sourceFloor = 1e-30;
    NewtonSolver solver(mesh, materials, doping, zeroBias(), cfg);
    const auto evaluator = solver.makeArclengthConvergenceEvaluator("anode");
    const auto x = solver.packArclengthState(perturbed);
    const auto actual = evaluator(x, 0);
    const auto terms = solver.evaluateCarrierTermDiagnostics(perturbed, true);
    const auto expected = evaluateCarrierRowConvergence(terms.rows, cfg.carrierRowConvergence);
    REQUIRE(actual.carrierRows.enforced);
    REQUIRE_FALSE(actual.carrierRows.satisfied);
    REQUIRE(actual.carrierRows.maxRatio == Catch::Approx(expected.maxRatio).epsilon(1e-10));
    REQUIRE(actual.carrierRows.violations.size() == expected.violations.size());
    REQUIRE(actual.globalContinuity.enforced);
    REQUIRE_FALSE(actual.globalContinuity.satisfied);
    REQUIRE(actual.globalContinuity.electron.ratio > cfg.globalContinuityClosure.tolerance);
    REQUIRE(actual.blockNorms.phin == Catch::Approx(terms.residual.blockNorms.phin).epsilon(1e-10));
    const auto biased = evaluator(x, .05);
    REQUIRE(biased.blockNorms.psi > actual.blockNorms.psi);
    REQUIRE((x - solver.packArclengthState(perturbed)).norm() == 0);
}

TEST_CASE("NewtonSolver: enforced block absolute convergence prevents scalar tolerance masking",
          "[newton][convergence][block_absolute]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const NewtonResult equilibrium =
        runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());
    REQUIRE(equilibrium.converged);

    DDSolution restart = equilibrium.solution;
    restart.phin(4) += 1.0e-7;
    NewtonConfig cfg = newtonConfig();
    cfg.warmStart = true;
    cfg.maxIter = 0;
    cfg.stallResidualFloor = 0.0;
    const NewtonResidualEvaluation audit =
        NewtonSolver(mesh, matdb, doping, zeroBias(), cfg).evaluateResidual(restart);
    cfg.abstol = 1.0e100;

    const NewtonResult scalarAccepted =
        runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE(scalarAccepted.converged);
    REQUIRE(scalarAccepted.convergenceReason == "initial_abstol");

    cfg.blockAbsoluteConvergence.mode = "enforce";
    cfg.blockAbsoluteConvergence.psiResidualCeiling = 1.0e100;
    cfg.blockAbsoluteConvergence.electronResidualCeiling =
        std::max(0.5 * audit.blockNorms.phin, 1.0e-30);
    cfg.blockAbsoluteConvergence.holeResidualCeiling = 1.0e100;
    const NewtonResult blockRejected =
        runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE_FALSE(blockRejected.converged);
    REQUIRE(blockRejected.failureDiagnostics.failureReason ==
            "block_absolute_convergence");

    cfg.blockAbsoluteConvergence.electronResidualCeiling = 1.0e100;
    const NewtonResult blockAccepted =
        runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE(blockAccepted.converged);
    REQUIRE(blockAccepted.convergenceReason == "initial_block_abstol");
}


TEST_CASE("NewtonSolver: block filter corrects local rows inside absolute ceilings",
          "[newton][block_filter][carrier_row_convergence]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.verbose = false;
    const NewtonResult equilibrium = runNewton(mesh, matdb, doping, zeroBias(), cfg);
    REQUIRE(equilibrium.converged);
    DDSolution restart = equilibrium.solution;
    restart.phin(4) += 1.0e-6;
    REQUIRE(restart.hasReferencedElectronQuasiFermi());
    restart.phinIncrement(4) += 1.0e-6;
    cfg.warmStart = true;
    cfg.lineSearchMode = "block_filter";
    cfg.stallResidualFloor = 0.0;
    const auto terms = NewtonSolver(mesh, matdb, doping, zeroBias(), cfg)
                           .evaluateCarrierTermDiagnostics(restart);
    // Deliberately qualify all global blocks to isolate the additional local
    // contract. Device regression controls retain their physical ceilings.
    cfg.blockAbsoluteConvergence.mode = "enforce";
    cfg.blockAbsoluteConvergence.psiResidualCeiling = 1e100;
    cfg.blockAbsoluteConvergence.electronResidualCeiling = 1e100;
    cfg.blockAbsoluteConvergence.holeResidualCeiling = 1e100;
    cfg.carrierRowConvergence.mode = "enforce";
    cfg.carrierRowConvergence.epsRow = 1e-3;
    // At zero bias every equilibrium flux vanishes. Use the perturbed flux
    // scale so the local criterion measures correction of that perturbation,
    // rather than division by a vanishing equilibrium current.
    cfg.carrierRowConvergence.scaleFloor =
        1e-3 * terms.rows[4].electronFluxAbsSum;
    REQUIRE(cfg.carrierRowConvergence.scaleFloor > 0.0);
    cfg.carrierRowConvergence.minCarrierDensity_m3 = 1.0;

    SECTION("enforced local imbalance must receive a correcting update") {
        const NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
        INFO(result.failureDiagnostics.failureReason);
        INFO(result.finalCarrierRowConvergence.maxRatio);
        REQUIRE_FALSE(result.trace.front().carrierRowConvergence.satisfied);
        REQUIRE(result.converged);
        REQUIRE(result.iters > 0);
        REQUIRE(result.trace.back().carrierRowConvergence.satisfied);
        CHECK(std::abs(result.solution.phin(4) - equilibrium.solution.phin(4)) < 1e-8);
        for (const auto& iteration : result.trace) {
            CHECK(iteration.blockResiduals.psi <= cfg.blockAbsoluteConvergence.psiResidualCeiling);
            CHECK(iteration.blockResiduals.phin <= cfg.blockAbsoluteConvergence.electronResidualCeiling);
            CHECK(iteration.blockResiduals.phip <= cfg.blockAbsoluteConvergence.holeResidualCeiling);
        }
    }
    SECTION("reporting alone preserves initial block acceptance") {
        cfg.carrierRowConvergence.mode = "report";
        const NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
        REQUIRE(result.converged);
        REQUIRE(result.iters == 0);
        REQUIRE(result.convergenceReason == "initial_block_abstol");
        REQUIRE_FALSE(result.trace.front().carrierRowConvergence.satisfied);
    }
}


TEST_CASE("NewtonSolver: preserves the best accepted iterate on failure",
          "[newton][diagnostics][best_iterate]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const NewtonResult equilibrium =
        runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());
    REQUIRE(equilibrium.converged);

    DDSolution restart = equilibrium.solution;
    restart.psi(4) += 1.0e-7;
    NewtonConfig cfg = newtonConfig();
    cfg.warmStart = true;
    cfg.maxIter = 0;
    cfg.abstol = 0.0;
    cfg.stallResidualFloor = 0.0;
    const NewtonResult failed =
        runNewton(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE_FALSE(failed.converged);
    REQUIRE(failed.hasBestSolution);
    REQUIRE(failed.bestIteration == 0);
    REQUIRE(failed.bestResidualNorm == Catch::Approx(failed.initialResidualNorm));
    REQUIRE((failed.bestSolution.psi - failed.solution.psi).norm() ==
            Catch::Approx(0.0).margin(1.0e-20));
}


TEST_CASE("NewtonSolver: contact-majority branch guard rejects unsafe convergence",
          "[newton][contact][branch_guard]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, 1.0e21, 0.0);

    NewtonConfig cfg = newtonConfig();
    cfg.warmStart = true;
    cfg.maxIter = 0;
    cfg.abstol = 1.0e100;
    cfg.stallResidualFloor = 0.0;
    cfg.contactMajorityQfBranchDropLimit_V = 1.0e-6;

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution unsafe;
    unsafe.psi = VectorXd::Zero(n);
    unsafe.phin = VectorXd::Zero(n);
    unsafe.phip = VectorXd::Zero(n);
    unsafe.n = VectorXd::Constant(n, 1.0e21);
    unsafe.p = VectorXd::Constant(n, 1.0e21);
    unsafe.phin(4) = 1.0e-3;

    const NewtonResult rejected =
        runNewton(mesh, matdb, doping, zeroBias(), unsafe, cfg);
    REQUIRE_FALSE(rejected.converged);
    REQUIRE(rejected.failureDiagnostics.failureReason ==
            "contact_majority_qf_branch_guard");
    REQUIRE_FALSE(rejected.hasBestSolution);
}


TEST_CASE("NewtonSolver: ohmic contact BC resists compensated-node polarity flips",
          "[newton][contact_bc]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    // Inject an opposite-sign outlier on one anode node to mimic imported
    // compensated/tie ownership artifacts.
    doping.setNodeDoping(0, 8.0e20, 0.0);

    NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());
    REQUIRE(result.converged);

    // Both anode nodes should keep p-side built-in sign (negative psi at 0 V).
    REQUIRE(result.solution.psi(0) < 0.0);
    REQUIRE(result.solution.psi(3) < 0.0);
}


TEST_CASE("NewtonSolver: PN diode equilibrium converges with unit_scaling state",
          "[newton][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};

    NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), cfg);

    REQUIRE(result.converged);
    REQUIRE(result.iters >= 0);
    REQUIRE(result.finalResidualNorm <= result.initialResidualNorm);
    requireFiniteNewtonSolution(result, mesh.numNodes());
}


TEST_CASE("NewtonSolver: pseudo-arclength corrector advances a converged device point",
          "[newton][arclength]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};

    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    ArclengthSystem system = solver.makeArclengthSystem("anode");

    ArclengthState point;
    point.x = solver.packArclengthState(equilibrium.solution);
    point.lambda = 0.0;

    // The packed equilibrium state already satisfies F(x, lambda = 0) ~ 0, so the
    // bordered corrector reuses the same scaled residual as the Newton solve.
    const VectorXd f0 = system.residual(point.x, point.lambda);
    REQUIRE(f0.lpNorm<Eigen::Infinity>() < 1.0e-6);

    PseudoArclengthConfig arcCfg;
    arcCfg.enabled = true;
    arcCfg.initialStep = 0.02;
    arcCfg.minStep = 1.0e-5;
    arcCfg.maxStep = 0.1;
    arcCfg.growthFactor = 1.1;
    arcCfg.shrinkFactor = 0.5;
    arcCfg.maxCorrectorIterations = 40;
    arcCfg.correctorTolerance = 1.0e-7;
    arcCfg.maxStepRetries = 8;
    arcCfg.parameterScale = 1.0;

    PseudoArclengthContinuation continuation(system, arcCfg);
    const ArclengthTangent tangent = continuation.computeTangent(point, +1.0);

    const ArclengthStepResult result =
        continuation.step(point, tangent, arcCfg.initialStep);
    REQUIRE(result.converged);
    REQUIRE(result.residualNorm <= arcCfg.correctorTolerance);

    // The continuation parameter (anode bias) advanced off equilibrium and the
    // corrected device state still solves the coupled drift-diffusion residual.
    REQUIRE(std::abs(result.state.lambda) > 1.0e-6);
    const VectorXd f1 = system.residual(result.state.x, result.state.lambda);
    REQUIRE(f1.lpNorm<Eigen::Infinity>() < 1.0e-6);
}

TEST_CASE("NewtonSolver: terminal-current adjoint closes the transpose system",
          "[newton][adjoint][terminal-current]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    const auto evaluation = solver.evaluateTerminalCurrentAdjoint(
        equilibrium.solution, "anode", 1.0e-6);
    REQUIRE(evaluation.nodeCount == static_cast<int>(mesh.numNodes()));
    REQUIRE(evaluation.stateDerivative.size() ==
            3 * static_cast<int>(mesh.numNodes()));
    REQUIRE(evaluation.adjoint.size() == evaluation.stateDerivative.size());
    REQUIRE(evaluation.stateDerivative.allFinite());
    REQUIRE(evaluation.adjoint.allFinite());
    REQUIRE(evaluation.adjointRelativeResidual < 1.0e-9);

    const VectorXd x = solver.packArclengthState(equilibrium.solution);
    const SparseMatrixd jacobian =
        solver.makeArclengthSystem("anode").jacobian(x, 0.0);
    VectorXd direction = VectorXd::LinSpaced(x.size(), -0.3, 0.4);
    const Real direct = evaluation.stateDerivative.dot(direction);
    const Real adjoint = evaluation.adjoint.dot(jacobian * direction);
    REQUIRE(adjoint == Catch::Approx(direct).epsilon(1.0e-9).margin(1.0e-20));

    const ArclengthScalarFunctional current =
        solver.makeArclengthContactCurrentFunctional("anode", 1.0e-6);
    constexpr Real h = 1.0e-7;
    const Real finiteDifference =
        (current.value(x + h * direction, 0.0) -
         current.value(x - h * direction, 0.0)) / (2.0 * h);
    REQUIRE(finiteDifference ==
            Catch::Approx(direct).epsilon(2.0e-5).margin(1.0e-20));
}

TEST_CASE("NewtonSolver: resistor device and named port derivatives share packed state",
          "[newton][resistor_contract]")
{
    DeviceMesh mesh=makePNMesh();
    MaterialDatabase db;
    const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();
    cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    // This direct double-difference control isolates transport/charge/port
    // coupling. SRH cross-carrier changes can disappear when added to the full
    // residual; the following complete-increment test retains SRH and checks
    // all blocks at the same 1e-5 tolerance using audited source increments.
    cfg.recombination={"none"};
    NewtonSolver solver(mesh,db,doping,zeroBias(),cfg);
    const auto equilibrium=solver.solve();
    REQUIRE(equilibrium.converged);
    auto system=solver.makeArclengthSystem("anode");
    auto port=solver.makeArclengthContactCurrentFunctional("anode",1e-6);
    VectorXd x=solver.packArclengthState(equilibrium.solution);
    // At equilibrium dJ/dpsi is an exact zero-current control and its
    // finite-difference residue cannot qualify a relative derivative test.
    // Use a resolvable frozen transport state for the cross-block check.
    const int n=mesh.numNodes();
    x(n+4)+=.001;
    x(2*n+4)-=.002;
    const VectorXd baseline=system.residual(x,0);
    const SparseMatrixd j=system.jacobian(x,0);
    const auto fv=system.parameterDerivative(x,0);
    const auto i=port.linearize(x,0);
    REQUIRE_THROWS(solver.makeArclengthContactCurrentFunctional("missing",1e-6));
    // A retained boundary row allows independent x and v perturbations;
    // the derivative must include its nonzero contact mismatch response.
    for(int block=0;block<4;++block) {
        VectorXd direction=VectorXd::Zero(x.size());
        const Real dv=block==3 ? 1e-3 : 0;
        if(block<3) for(int k=0;k<n;++k) direction(block*n+k)=.01*(k+1)/n;
        const VectorXd analytic=j*direction+fv*dv;
        const Real analyticCurrent=i.stateDerivative.dot(direction)+i.parameterDerivative*dv;
        for(Real h:{1e-3,3e-4,1e-4}) {
            const VectorXd plus=x+h*direction,minus=x-h*direction;
            const VectorXd fd=(system.residual(plus,h*dv)-system.residual(minus,-h*dv))/(2*h);
            for(int b=0;b<3;++b) {
                CAPTURE(block,b,h);
                const Real scale=analytic.segment(b*n,n).norm();
                CAPTURE(scale);
                if(scale>0) CHECK((fd.segment(b*n,n)-analytic.segment(b*n,n)).norm()/scale<=1e-5);
                else CHECK(fd.segment(b*n,n).norm()==0);
            }
            const Real fdCurrent=(port.value(plus,h*dv)-port.value(minus,-h*dv))/(2*h);
            if(analyticCurrent!=0) CHECK(std::abs(fdCurrent-analyticCurrent)/std::abs(analyticCurrent)<=1e-5);
            else CHECK(fdCurrent==0);
        }
    }
    // Rejected evaluations must not change the next evaluation of the parent.
    REQUIRE((system.residual(x,0).array()==baseline.array()).all());
    REQUIRE((system.jacobian(x,0)-j).norm()==0);
    REQUIRE(port.value(x,0)==i.value);
}

TEST_CASE("NewtonSolver: captured complete residual increments retain sub-ULP source response",
          "[newton][residual_increment]")
{
    DeviceMesh mesh=makePNMesh();
    MaterialDatabase db;
    const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();
    cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh,db,doping,zeroBias(),cfg);
    const auto equilibrium=solver.solve();
    REQUIRE(equilibrium.converged);
    auto system=solver.makeArclengthSystem("anode");
    auto port=solver.makeArclengthContactCurrentFunctional("anode",1e-6);
    VectorXd x=solver.packArclengthState(equilibrium.solution);
    // At equilibrium dJ/dpsi is an exact zero-current control and its
    // finite-difference residue cannot qualify a relative derivative test.
    // Use a resolvable frozen transport state for the cross-block check.
    const int n=mesh.numNodes();
    x(n+4)+=.001;
    x(2*n+4)-=.002;
    const VectorXd baseline=system.residual(x,0);
    const SparseMatrixd j=system.jacobian(x,0);
    const auto fv=system.parameterDerivative(x,0);
    const auto i=port.linearize(x,0);
    REQUIRE_THROWS(solver.makeArclengthContactCurrentFunctional("missing",1e-6));
    // A retained boundary row allows independent x and v perturbations;
    // the derivative must include its nonzero contact mismatch response.
    for(int block=0;block<4;++block) {
        VectorXd direction=VectorXd::Zero(x.size());
        const Real dv=block==3 ? 1e-3 : 0;
        if(block<3) for(int k=0;k<n;++k) direction(block*n+k)=.01*(k+1)/n;
        const VectorXd analytic=j*direction+fv*dv;
        const Real analyticCurrent=i.stateDerivative.dot(direction)+i.parameterDerivative*dv;
        for(Real h:{1e-3,3e-4,1e-4}) {
            const VectorXd plus=x+h*direction,minus=x-h*direction;
            experimental::ResidualAudit ap,am;
            VectorXd fp,fm;
            { experimental::ResidualAuditScope capture(&ap);fp=system.residual(plus,h*dv); }
            { experimental::ResidualAuditScope capture(&am);fm=system.residual(minus,-h*dv); }
            const VectorXd offPlus=system.residual(plus,h*dv);
            const VectorXd offMinus=system.residual(minus,-h*dv);
            REQUIRE(std::memcmp(fp.data(),offPlus.data(),fp.size()*sizeof(Real))==0);
            REQUIRE(std::memcmp(fm.data(),offMinus.data(),fm.size()*sizeof(Real))==0);
            const auto rp=experimental::replayResidual<double>(ap);
            const auto rm=experimental::replayResidual<double>(am);
            for(int row=0;row<fp.size();++row) {
                REQUIRE(std::memcmp(&rp[row],&fp(row),sizeof(Real))==0);
                REQUIRE(std::memcmp(&rm[row],&fm(row),sizeof(Real))==0);
            }
            const VectorXd fd=experimental::residualAuditIncrement(am,ap)/(2*h);
            for(int b=0;b<3;++b) {
                CAPTURE(block,b,h);
                const Real scale=analytic.segment(b*n,n).norm();
                CAPTURE(scale);
                if(scale>0) CHECK((fd.segment(b*n,n)-analytic.segment(b*n,n)).norm()/scale<=1e-5);
                else CHECK(fd.segment(b*n,n).norm()==0);
            }
            const Real fdCurrent=(port.value(plus,h*dv)-port.value(minus,-h*dv))/(2*h);
            if(analyticCurrent!=0) CHECK(std::abs(fdCurrent-analyticCurrent)/std::abs(analyticCurrent)<=1e-5);
            else CHECK(fdCurrent==0);
        }
    }
    experimental::ResidualAudit truncated;truncated.limit=1;
    VectorXd truncatedResult;
    {experimental::ResidualAuditScope capture(&truncated);truncatedResult=system.residual(x,0);}
    REQUIRE(truncated.truncated);
    REQUIRE((truncatedResult.array()==baseline.array()).all());
    REQUIRE_THROWS(experimental::replayResidual<double>(truncated));
    // Rejected evaluations must not change the next evaluation of the parent.
    REQUIRE((system.residual(x,0).array()==baseline.array()).all());
    REQUIRE((system.jacobian(x,0)-j).norm()==0);
    REQUIRE(port.value(x,0)==i.value);
}

TEST_CASE("NewtonSolver: electron transport factor endpoints equal production terms",
          "[newton][transport_factor][diagnostic]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    DDSolution replacement = equilibrium.solution;
    replacement.psi(4) += 1.0e-3;
    replacement.phin(4) += 4.0e-4;
    replacement.phip(4) -= 2.0e-4;
    const auto rows = solver.evaluateElectronTransportFactorDiagnostics(
        equilibrium.solution, replacement);
    const int nodeCount = static_cast<int>(mesh.numNodes());
    REQUIRE(rows.size() == static_cast<std::size_t>(16 * nodeCount));

    const auto baseline = solver.evaluateCarrierTermDiagnostics(
        equilibrium.solution, true);
    const auto changed = solver.evaluateCarrierTermDiagnostics(replacement, true);
    for (int node = 0; node < nodeCount; ++node) {
        const auto& empty = rows[static_cast<std::size_t>(node)];
        const auto& full = rows[static_cast<std::size_t>(15 * nodeCount + node)];
        CHECK(empty.mask == 0);
        CHECK(full.mask == 15);
        CHECK(empty.electronFlux == Catch::Approx(
            baseline.rows[static_cast<std::size_t>(node)].electronFlux));
        CHECK(full.electronFlux == Catch::Approx(
            changed.rows[static_cast<std::size_t>(node)].electronFlux));
    }
}

TEST_CASE("NewtonSolver: SG secant factors close production transport endpoints",
          "[newton][sg_secant][diagnostic]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    DDSolution replacement = equilibrium.solution;
    replacement.psi(4) += 1.0e-3;
    replacement.phin(4) += 4.0e-4;
    replacement.phip(4) -= 2.0e-4;
    const auto evaluation = solver.evaluateElectronTransportSecantFactorDiagnostics(
        equilibrium.solution, replacement);
    const auto& rows = evaluation.nodes;
    const int nodeCount = static_cast<int>(mesh.numNodes());
    REQUIRE(rows.size() == static_cast<std::size_t>(8 * nodeCount));
    REQUIRE(evaluation.edges.size() ==
            static_cast<std::size_t>(8 * mesh.numEdges()));

    const auto baseline = solver.evaluateCarrierTermDiagnostics(
        equilibrium.solution, true);
    const auto changed = solver.evaluateCarrierTermDiagnostics(replacement, true);
    for (int node = 0; node < nodeCount; ++node) {
        const auto& empty = rows[static_cast<std::size_t>(node)];
        const auto& full = rows[static_cast<std::size_t>(7 * nodeCount + node)];
        CHECK(empty.mask == 0);
        CHECK(full.mask == 7);
        CHECK(empty.electronFlux == Catch::Approx(
            baseline.rows[static_cast<std::size_t>(node)].electronFlux));
        CHECK(full.electronFlux == Catch::Approx(
            changed.rows[static_cast<std::size_t>(node)].electronFlux));
    }
    for (const auto& row : rows)
        CHECK(std::isfinite(row.electronFlux));
    for (int mask = 0; mask < 8; ++mask) {
        VectorXd reconstructed = VectorXd::Zero(nodeCount);
        for (const auto& edge : evaluation.edges) {
            if (edge.mask != mask)
                continue;
            CHECK(std::isfinite(edge.electronFlux));
            if (!edge.node0Constrained)
                reconstructed(static_cast<int>(edge.node0)) += edge.electronFlux;
            if (!edge.node1Constrained)
                reconstructed(static_cast<int>(edge.node1)) -= edge.electronFlux;
        }
        for (int node = 0; node < nodeCount; ++node) {
            CHECK(reconstructed(node) == Catch::Approx(
                rows[static_cast<std::size_t>(mask * nodeCount + node)]
                    .electronFlux));
        }
    }
}

TEST_CASE("NewtonSolver: arclength quasi-Fermi cap uniformly scales bordered update",
          "[newton][arclength][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const int interiorNode = 4;
    doping.setNodeDoping(interiorNode, 0.0, 1.0e21);

    NewtonConfig uncappedCfg = newtonConfig();
    uncappedCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver uncappedSolver(mesh, matdb, doping, zeroBias(), uncappedCfg);
    ArclengthSystem uncappedSystem = uncappedSolver.makeArclengthSystem("anode");
    REQUIRE_FALSE(static_cast<bool>(uncappedSystem.limitUpdate));

    NewtonConfig cappedCfg = uncappedCfg;
    cappedCfg.quasiFermiUpdateLimit_V = 0.05;
    cappedCfg.quasiFermiUpdateLimitMinority_V = 0.01;
    NewtonSolver cappedSolver(mesh, matdb, doping, zeroBias(), cappedCfg);
    ArclengthSystem cappedSystem = cappedSolver.makeArclengthSystem("anode");
    REQUIRE(static_cast<bool>(cappedSystem.limitUpdate));

    const NewtonResult equilibrium = cappedSolver.solve();
    REQUIRE(equilibrium.converged);
    const Real potentialScale = cappedSolver.evaluateResidual(equilibrium.solution).potentialScale;
    const int N = static_cast<int>(mesh.numNodes());

    const VectorXd x = cappedSolver.packArclengthState(equilibrium.solution);
    VectorXd deltaX = VectorXd::Zero(3 * N);
    deltaX(interiorNode) = 2.0;
    deltaX(N + interiorNode) = 2.0;
    deltaX(2 * N + interiorNode) = -2.0;
    Real deltaLambda = 0.25;

    cappedSystem.limitUpdate(x, deltaX, deltaLambda);

    const Real expectedScale =
        cappedCfg.quasiFermiUpdateLimitMinority_V / (2.0 * potentialScale);
    REQUIRE(deltaX(interiorNode) == Catch::Approx(2.0 * expectedScale));
    REQUIRE(deltaLambda == Catch::Approx(0.25 * expectedScale));
    REQUIRE(std::abs(deltaX(N + interiorNode) * potentialScale) ==
            Catch::Approx(cappedCfg.quasiFermiUpdateLimitMinority_V).margin(1.0e-12));
    REQUIRE(std::abs(deltaX(2 * N + interiorNode) * potentialScale) ==
            Catch::Approx(cappedCfg.quasiFermiUpdateLimitMinority_V).margin(1.0e-12));
}

TEST_CASE("NewtonSolver: positive density trials preserve tangent and physical densities",
          "[newton][arclength][positive_density][scaling]")
{
    const auto mode = GENERATE(UnitScalingMode::LegacySI, UnitScalingMode::UnitScaling);
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{mode};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const auto equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);
    const Real scale = solver.evaluateResidual(equilibrium.solution).potentialScale;
    const Real vt = constants::Vt_300 * cfg.temperature_K / 300.0;
    const int n = static_cast<int>(mesh.numNodes());
    const int i = 4;
    const auto original = solver.makeArclengthSystem("anode");
    REQUIRE_FALSE(static_cast<bool>(original.trialState));
    const auto system = solver.makeArclengthSystem("anode", 1.0e-4, true);
    REQUIRE(static_cast<bool>(system.trialState));
    REQUIRE_FALSE(static_cast<bool>(system.limitUpdate));
    const VectorXd x = solver.packArclengthState(equilibrium.solution);
    VectorXd dx = VectorXd::Zero(3 * n);
    dx(i) = 0.01 / scale;
    dx(n + i) = -0.02 / scale;
    dx(2 * n + i) = 0.04 / scale;
    const Real alpha = 1.0e-5;
    const VectorXd tangent = (system.trialState(x, dx, alpha) - x) / alpha;
    REQUIRE((tangent - dx).norm() / dx.norm() < 2.0e-5);
    // The residual and its Jacobian must remain exactly the original system.
    REQUIRE((system.residual(x, 0.0) - original.residual(x, 0.0)).norm() == 0.0);
    REQUIRE((system.jacobian(x, 0.0) - original.jacobian(x, 0.0)).norm() == 0.0);

    // A huge density increase and an otherwise negative density proposal
    // both produce finite positive carrier densities after the nonlinear map.
    dx.setZero();
    dx(n + i) = -1.0e9 * vt / scale;
    dx(2 * n + i) = -2.0 * vt / scale;
    const auto initial = solver.unpackArclengthState(x);
    const VectorXd trial = system.trialState(x, dx, 1.0);
    const auto updated = solver.unpackArclengthState(trial);
    REQUIRE(updated.n(i) > 0.0);
    REQUIRE(updated.p(i) > 0.0);
    REQUIRE(std::isfinite(updated.n(i)));
    REQUIRE(updated.n(i) / initial.n(i) == Catch::Approx(1.0e9 + 1.0).epsilon(1.0e-10));
    REQUIRE(updated.p(i) / initial.p(i) == Catch::Approx(0.1).epsilon(1.0e-10));
    REQUIRE_THROWS_AS(system.trialState(x, dx, -1.0), std::invalid_argument);

    cfg.quasiFermiUpdateLimit_V = 0.02;
    NewtonSolver cappedSolver(mesh, matdb, doping, zeroBias(), cfg);
    const auto capped = cappedSolver.makeArclengthSystem("anode", 1.0e-4, true);
    const VectorXd cappedStep = capped.trialState(x, dx, 1.0) - x;
    REQUIRE(cappedStep.tail(2 * n).lpNorm<Eigen::Infinity>() * scale <= 0.02 + 1.0e-14);
    REQUIRE_FALSE(static_cast<bool>(capped.limitUpdate));
}

TEST_CASE("NewtonSolver: positive density trials reject unsupported statistics",
          "[newton][arclength][positive_density]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    SECTION("Fermi Dirac") { cfg.carrierStatistics.model = "fermi_dirac"; }
    SECTION("Quantum potential") { cfg.electronQuantumPotential.enabled = true; }
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    REQUIRE_THROWS_AS(solver.makeArclengthSystem("anode", 1.0e-4, true), std::invalid_argument);
}

TEST_CASE("NewtonSolver: high-doping unit-scaled PN cold start reaches near-zero 0V current",
          "[newton][scaling][bgn]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"n_region", 1.0e23, 0.0},
        {"p_region", 0.0, 1.0e23},
    });

    NewtonConfig cfg;
    cfg.maxIter = 30;
    cfg.reltol = 1.0e-6;
    cfg.abstol = 1.0e-18;
    cfg.dampingFactor = 1.0;
    cfg.lineSearch = true;
    cfg.verbose = false;
    cfg.maxUpdate = 5.0;
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    cfg.mobility = mobilityModelConfig("caughey_thomas_field");
    cfg.recombination = {"srh", "auger"};
    cfg.bandgapNarrowing = bandgapNarrowingConfig("slotboom");

    const NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), cfg);

    REQUIRE(result.converged);
    requireFiniteNewtonSolution(result, mesh.numNodes());
    ContactCurrent current(mesh, matdb, doping, cfg.mobility, cfg.temperature_K);
    const ContactCurrentResult anode = current.compute(result.solution, "anode");
    REQUIRE(std::abs(anode.totalCurrent) < 1.0e-9);
}


TEST_CASE("ContactCurrent: preserved edge hole QF drop changes reporting only",
          "[contact_current][qf_floor]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"n_region", 1.0e23, 0.0},
        {"p_region", 0.0, 1.0e23},
    });

    DDSolution solution;
    const int N = static_cast<int>(mesh.numNodes());
    solution.psi = VectorXd::Constant(N, -13.2);
    solution.phin = VectorXd::Constant(N, -12.8);
    solution.phip = VectorXd::Constant(N, -12.8);
    solution.n = VectorXd::Constant(N, 1.0e10);
    solution.p = VectorXd::Constant(N, 1.0e23);

    MobilityModelConfig mobility = mobilityModelConfig("masetti_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    ContactCurrent current(mesh, matdb, doping, mobility, 300.0);

    const ContactCurrentDetailedResult baseline =
        current.computeDetailed(solution, "anode");
    REQUIRE(std::abs(baseline.totals.holeCurrent) < 1.0e-30);

    REQUIRE_FALSE(baseline.edges.empty());
    const Index edgeId = baseline.edges.front().edgeId;
    ContactCurrentEdgeOverrides overrides;
    const Real ulpAtBias = std::abs(std::nextafter(-12.8, -std::numeric_limits<Real>::infinity()) + 12.8);
    overrides.holeQuasiFermiDropByEdge[edgeId] = -5.0 * ulpAtBias;

    const ContactCurrentDetailedResult reported =
        current.computeDetailed(solution, "anode", overrides);

    REQUIRE(reported.totals.electronCurrent ==
            Catch::Approx(baseline.totals.electronCurrent));
    REQUIRE(std::abs(reported.totals.holeCurrent) > 1.0e-30);
    REQUIRE(reported.totals.totalCurrent ==
            Catch::Approx(reported.totals.electronCurrent - reported.totals.holeCurrent));
    REQUIRE(reported.totals.totalCurrent !=
            Catch::Approx(baseline.totals.totalCurrent));

    const auto changed = std::find_if(
        reported.edges.begin(),
        reported.edges.end(),
        [edgeId](const ContactCurrentEdgeDiagnostic& edge) {
            return edge.edgeId == edgeId;
        });
    REQUIRE(changed != reported.edges.end());
    REQUIRE(changed->holeQfDropOverrideApplied);
    REQUIRE(changed->phip1 - changed->phip0 ==
            Catch::Approx(-5.0 * ulpAtBias));
}


TEST_CASE("ContactCurrent: raw residual method matches SG flux without avalanche",
          "[contact_current][residual]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    MobilityModelConfig mobility = mobilityModelConfig("constant");
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});
    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        mobility,
        noRecombination);

    CoupledDDState state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.03);
    state.phin = VectorXd::LinSpaced(N, -0.04, 0.01);
    state.phip = VectorXd::LinSpaced(N, 0.02, -0.03);

    const VectorXd x = assembler.pack(state);
    DDSolution solution;
    solution.psi = state.psi;
    solution.phin = state.phin;
    solution.phip = state.phip;
    solution.n = assembler.electronDensity(x);
    solution.p = assembler.holeDensity(x);

    ContactCurrent current(mesh, matdb, doping, mobility, constants::T0);
    const ContactCurrentResult sgFlux = current.compute(solution, "anode");
    const ContactCurrentResult residual =
        current.computeFromResidual(assembler, x, "anode");

    REQUIRE(residual.electronCurrent == Catch::Approx(sgFlux.electronCurrent));
    REQUIRE(residual.holeCurrent == Catch::Approx(sgFlux.holeCurrent));
    REQUIRE(residual.totalCurrent == Catch::Approx(sgFlux.totalCurrent));
}


TEST_CASE("ContactCurrent: Fermi-Dirac generalized SG matches coupled residual",
          "[contact_current][residual][fermi_dirac]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    MobilityModelConfig mobility = mobilityModelConfig("constant");
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, mobility, noRecombination,
        {}, {}, {}, {}, {}, {}, statistics);

    CoupledDDState state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.01, 0.72);
    state.phin = VectorXd::LinSpaced(N, -0.025, 0.015);
    state.phip = VectorXd::LinSpaced(N, 0.01, -0.02);

    const VectorXd x = assembler.pack(state);
    DDSolution solution;
    solution.psi = state.psi;
    solution.phin = state.phin;
    solution.phip = state.phip;
    solution.n = assembler.electronDensity(x);
    solution.p = assembler.holeDensity(x);

    ContactCurrent current(
        mesh, matdb, doping, mobility, constants::T0, {}, {}, statistics);
    const ContactCurrentResult sgFlux = current.compute(solution, "anode");
    const ContactCurrentResult residual =
        current.computeFromResidual(assembler, x, "anode");

    REQUIRE(residual.electronCurrent == Catch::Approx(sgFlux.electronCurrent));
    REQUIRE(residual.holeCurrent == Catch::Approx(sgFlux.holeCurrent));
    REQUIRE(residual.totalCurrent == Catch::Approx(sgFlux.totalCurrent));
    REQUIRE(sgFlux.electronCurrent == Catch::Approx(
        sgFlux.electronDriftCurrent + sgFlux.electronDiffusionCurrent)
        .epsilon(1.0e-12).margin(1.0e-18));
    REQUIRE(sgFlux.holeCurrent == Catch::Approx(
        sgFlux.holeDriftCurrent + sgFlux.holeDiffusionCurrent)
        .epsilon(1.0e-12).margin(1.0e-18));
}


TEST_CASE("ContactCurrent: unit-scaled residual method matches SG flux without avalanche",
          "[contact_current][residual][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0;
    scaling.mu0 = 1.0;
    scaling.D0 = 1.0;
    scaling.L0 = 1.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    scaling.fieldFromCoordinateDeltaFactor = 1.0e4;
    scaling.currentDensityLineIntegralFactor = 1.0e-2;

    MobilityModelConfig mobility = mobilityModelConfig("constant");
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});
    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        mobility,
        noRecombination,
        BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{},
        {},
        {},
        scaling);

    CoupledDDState state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.03) / scaling.V0;
    state.phin = VectorXd::LinSpaced(N, -0.04, 0.01) / scaling.V0;
    state.phip = VectorXd::LinSpaced(N, 0.02, -0.03) / scaling.V0;

    const VectorXd x = assembler.pack(state);
    DDSolution solution;
    solution.psi = state.psi * scaling.V0;
    solution.phin = state.phin * scaling.V0;
    solution.phip = state.phip * scaling.V0;
    solution.n = assembler.electronDensity(x);
    solution.p = assembler.holeDensity(x);

    ContactCurrent current(mesh, matdb, doping, mobility, constants::T0, scaling);
    const ContactCurrentResult sgFlux = current.compute(solution, "anode");
    const ContactCurrentResult residual =
        current.computeFromResidual(assembler, x, "anode");

    REQUIRE(residual.electronCurrent == Catch::Approx(sgFlux.electronCurrent));
    REQUIRE(residual.holeCurrent == Catch::Approx(sgFlux.holeCurrent));
    REQUIRE(residual.totalCurrent == Catch::Approx(sgFlux.totalCurrent));
}


TEST_CASE("ContactCurrent: referenced quasi-Fermi increments preserve residual current",
          "[contact_current][residual][qf-reference]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}));
    assembler.setQuasiFermiReferences(0.0, -20.0);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -20.02, 0.03);
    state.phin = VectorXd::LinSpaced(N, -0.04, 0.01);
    state.phip = VectorXd::Constant(N, -20.0);
    state.phip(N / 2) += 2.0e-15;
    const VectorXd x = assembler.pack(state);

    DDSolution solution;
    solution.psi = state.psi;
    solution.phin = state.phin;
    solution.phip = state.phip;
    solution.phinIncrement = x.segment(N, N);
    solution.phipIncrement = x.segment(2 * N, N);
    solution.electronQfReference_V = 0.0;
    solution.holeQfReference_V = -20.0;
    solution.n = assembler.electronDensity(x);
    solution.p = assembler.holeDensity(x);

    ContactCurrent current(mesh, matdb, doping, mobility, constants::T0);
    const ContactCurrentResult sgFlux = current.compute(solution, "anode");
    const ContactCurrentResult residual =
        current.computeFromResidual(assembler, x, "anode");
    REQUIRE(residual.electronCurrent ==
            Catch::Approx(sgFlux.electronCurrent).epsilon(1.0e-12));
    REQUIRE(residual.holeCurrent ==
            Catch::Approx(sgFlux.holeCurrent).epsilon(1.0e-12));
    REQUIRE(residual.totalCurrent ==
            Catch::Approx(sgFlux.totalCurrent).epsilon(1.0e-12));
}


TEST_CASE("ContactCurrent: electron reference preserves a sub-ULP contact drop",
          "[contact_current][residual][qf-reference][deep-off]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    BandgapNarrowingConfig bgn;
    bgn.model = "old_slotboom";
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), bgn);
    assembler.setQuasiFermiReferences(1.1, 0.0);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.03);
    state.phin = VectorXd::Constant(N, 1.1);
    state.phip = VectorXd::Zero(N);
    VectorXd x = assembler.pack(state);
    x(N + 4) = 5.0e-18;

    DDSolution solution;
    const CoupledDDState physical = assembler.unpack(x);
    solution.psi = physical.psi;
    solution.phin = physical.phin;
    solution.phip = physical.phip;
    solution.phinIncrement = x.segment(N, N);
    solution.phipIncrement = x.segment(2 * N, N);
    solution.electronQfReference_V = 1.1;
    solution.holeQfReference_V = 0.0;
    solution.n = assembler.electronDensity(x);
    solution.p = assembler.holeDensity(x);

    // The physical output cannot represent this drop around 1.1 V, while the
    // reference-coordinate state still retains it for residual and terminal
    // current evaluation.
    REQUIRE(solution.phin(0) == solution.phin(4));
    REQUIRE(solution.phinIncrement(0) != solution.phinIncrement(4));

    ContactCurrent current(
        mesh, matdb, doping, mobility, constants::T0, {}, bgn);
    const ContactCurrentResult sgFlux = current.compute(solution, "anode");
    const ContactCurrentResult residual =
        current.computeFromResidual(assembler, x, "anode");
    CAPTURE(sgFlux.electronCurrent, residual.electronCurrent,
            sgFlux.totalCurrent, residual.totalCurrent,
            residual.electronCurrent / sgFlux.electronCurrent);
    REQUIRE(sgFlux.electronCurrent != 0.0);
    REQUIRE(residual.electronCurrent ==
            Catch::Approx(sgFlux.electronCurrent).epsilon(1.0e-12));
    REQUIRE(residual.totalCurrent ==
            Catch::Approx(sgFlux.totalCurrent).epsilon(1.0e-12));
}


TEST_CASE("ContactCurrent: contact-basin references preserve local sub-ULP flux",
          "[contact_current][qf-reference][contact-basin][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    BandgapNarrowingConfig bgn;
    bgn.model = "old_slotboom";
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), bgn);
    assembler.setQuasiFermiReferences(1.1, 0.0);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.03);
    state.phin = VectorXd::Constant(N, 1.1);
    state.phip = VectorXd::Zero(N);
    VectorXd x = assembler.pack(state);
    x(N + 4) = 5.0e-18;

    DDSolution global;
    const CoupledDDState physical = assembler.unpack(x);
    global.psi = physical.psi;
    global.phin = physical.phin;
    global.phip = physical.phip;
    global.phinIncrement = x.segment(N, N);
    global.phipIncrement = x.segment(2 * N, N);
    global.electronQfReference_V = 1.1;
    global.holeQfReference_V = 0.0;
    global.n = assembler.electronDensity(x);
    global.p = assembler.holeDensity(x);

    DDSolution partitioned = global;
    partitioned.electronQfReference.resize(N);
    partitioned.electronQfReference << 1.1, 0.0, 0.0, 1.1, 1.1;
    partitioned.holeQfReference = VectorXd::Zero(N);
    for (int i = 0; i < N; ++i) {
        if (partitioned.electronQfReference(i) ==
            global.electronQfReference_V) {
            partitioned.phinIncrement(i) = global.phinIncrement(i);
            continue;
        }
        const long double physicalQf =
            static_cast<long double>(global.electronQfReference_V) +
            static_cast<long double>(global.phinIncrement(i));
        partitioned.phinIncrement(i) = static_cast<Real>(
            physicalQf - static_cast<long double>(
                partitioned.electronQfReference(i)));
    }

    ContactCurrent current(
        mesh, matdb, doping, mobility, constants::T0, {}, bgn,
        CarrierStatisticsConfig{"fermi_dirac"});
    const ContactCurrentDetailedResult globalResult =
        current.computeDetailed(global, "anode");
    const ContactCurrentDetailedResult partitionedResult =
        current.computeDetailed(partitioned, "anode");

    REQUIRE(globalResult.totals.electronCurrent != 0.0);
    int sameBasinEdges = 0;
    for (const ContactCurrentEdgeDiagnostic& partitionEdge :
         partitionedResult.edges) {
        const int node0 = static_cast<int>(partitionEdge.node0);
        const int node1 = static_cast<int>(partitionEdge.node1);
        if (partitioned.electronQfReference(node0) !=
            partitioned.electronQfReference(node1)) {
            continue;
        }
        const auto globalEdge = std::find_if(
            globalResult.edges.begin(), globalResult.edges.end(),
            [&](const ContactCurrentEdgeDiagnostic& candidate) {
                return candidate.edgeId == partitionEdge.edgeId;
            });
        REQUIRE(globalEdge != globalResult.edges.end());
        const Real edgeScale = std::max<Real>(
            1.0e-300, std::abs(globalEdge->electronCurrent));
        REQUIRE(std::abs(
                    partitionEdge.electronCurrent -
                    globalEdge->electronCurrent) <=
                1.0e-13 * edgeScale);
        ++sameBasinEdges;
    }
    REQUIRE(sameBasinEdges > 0);
    const Real comparisonScale = std::max<Real>(
        1.0e-300, std::abs(partitionedResult.totals.electronCurrent));
    REQUIRE(std::abs(
                partitionedResult.precision.electronCurrentCompensated -
                partitionedResult.totals.electronCurrent) <=
            1.0e-15 * comparisonScale);
    REQUIRE(std::isfinite(
        partitionedResult.precision.electronCurrentLongDoubleReference));
    REQUIRE(partitionedResult.precision.electronCurrentLongDoubleReference != 0.0);
}


TEST_CASE("CoupledDDAssembler: nodal quasi-Fermi repartition preserves equations",
          "[newton][qf-reference][contact-basin][invariance]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    BandgapNarrowingConfig bgn;
    bgn.model = "old_slotboom";
    CarrierStatisticsConfig statistics;
    statistics.model = "fermi_dirac";
    CoupledDDAssembler global(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), bgn, {}, {}, {}, {}, {}, statistics);
    CoupledDDAssembler partitioned(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), bgn, {}, {}, {}, {}, {}, statistics);
    global.setQuasiFermiReferences(1.1, 0.0);
    VectorXd electronReference(5);
    electronReference << 0.0, 1.1, 1.1, 0.0, 0.0;
    const VectorXd holeReference = VectorXd::Zero(5);
    partitioned.setQuasiFermiReferenceFields(
        electronReference, holeReference);

    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(5, -0.03, 0.08);
    state.phin.resize(5);
    state.phin << 0.0, 1.1, 1.1, 0.0, 0.27;
    state.phip = VectorXd::LinSpaced(5, -0.01, 0.02);
    const VectorXd globalX = global.pack(state);
    const VectorXd partitionedX = partitioned.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const VectorXd globalResidual = global.residual(globalX, bcs);
    const VectorXd partitionedResidual = partitioned.residual(partitionedX, bcs);
    const Real residualScale = std::max<Real>(1.0, globalResidual.norm());
    REQUIRE((partitionedResidual - globalResidual).norm() <=
            2.0e-12 * residualScale);
    REQUIRE((partitioned.electronDensity(partitionedX) -
             global.electronDensity(globalX)).norm() <=
            2.0e-13 * global.electronDensity(globalX).norm());
    REQUIRE((partitioned.holeDensity(partitionedX) -
             global.holeDensity(globalX)).norm() <=
            2.0e-13 * global.holeDensity(globalX).norm());

    const SparseMatrixd globalJacobian = global.assembleJacobian(globalX, bcs);
    const SparseMatrixd partitionedJacobian =
        partitioned.assembleJacobian(partitionedX, bcs);
    const Real jacobianScale = std::max<Real>(1.0, globalJacobian.norm());
    REQUIRE((partitionedJacobian - globalJacobian).norm() <=
            2.0e-9 * jacobianScale);
}


TEST_CASE("CoupledDDAssembler: source-basin coordinate retains sub-ULP Newton update",
          "[newton][qf-reference][contact-basin][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    CoupledDDAssembler global(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}));
    CoupledDDAssembler partitioned(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}));
    global.setQuasiFermiReferences(1.1, 0.0);
    VectorXd electronReference(5);
    electronReference << 0.0, 1.1, 1.1, 0.0, 0.0;
    partitioned.setQuasiFermiReferenceFields(
        electronReference, VectorXd::Zero(5));

    CoupledDDState state;
    state.psi = VectorXd::Zero(5);
    state.phin.resize(5);
    state.phin << 0.0, 1.1, 1.1, 0.0, 0.0;
    state.phip = VectorXd::Zero(5);
    VectorXd globalX = global.pack(state);
    VectorXd partitionedX = partitioned.pack(state);
    const int sourceInteriorRow = static_cast<int>(mesh.numNodes()) + 4;
    const Real delta = 5.0e-18;
    const Real globalBefore = globalX(sourceInteriorRow);
    const Real partitionedBefore = partitionedX(sourceInteriorRow);
    globalX(sourceInteriorRow) += delta;
    partitionedX(sourceInteriorRow) += delta;

    REQUIRE(globalX(sourceInteriorRow) == globalBefore);
    REQUIRE(partitionedX(sourceInteriorRow) != partitionedBefore);
    REQUIRE(partitioned.unpack(partitionedX).phin(4) == delta);
}


TEST_CASE("NewtonSolver: mixed source-body contact seeds both carrier reference basins",
          "[newton][qf-reference][contact-basin][mixed-contact]")
{
    const DeviceMesh base = makePNMesh();
    DeviceMesh mesh;
    for (Node node : base.nodes()) {
        if (node.id == 4) {
            node.x = 0.1e-6;
            node.y = 0.1e-6;
        }
        mesh.addNode(node);
    }
    for (const Cell& cell : base.cells()) mesh.addCell(cell);
    for (const Region& region : base.regions()) mesh.addRegion(region);
    for (const Contact& contact : base.contacts()) mesh.addContact(contact);
    mesh.buildEdges();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, 1e21, 0.0);
    doping.setNodeDoping(3, 0.0, 1e23); // The source/body mean is p-type.
    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.warmStart = true;
    cfg.quasiFermiReference = "contact_basin";
    cfg.contactBoundaryReconstruction = "legacy_node_local";
    DDSolution state;
    state.psi = state.phin = state.phip = VectorXd::Zero(5);
    state.n = state.p = VectorXd::Constant(5, 1e16);
    const auto result = runNewton(mesh, matdb, doping,
        {{"anode", 0.0}, {"cathode", 1.1}}, state, cfg);
    REQUIRE(result.solution.electronQfReference.size() == 5);
    CHECK(result.solution.electronQuasiFermiReferenceAt(0) == 0.0);
    CHECK(result.solution.electronQuasiFermiReferenceAt(4) == 0.0);
    CHECK(result.solution.electronQuasiFermiReferenceAt(1) == 1.1);
    CHECK(result.solution.holeQuasiFermiReferenceAt(3) == 0.0);
    // This is a coordinate change: the reconstructed interior potentials
    // supplied by the caller remain unchanged without a Newton iteration.
    CHECK(result.solution.electronQuasiFermiAt(4) == 0.0);
    CHECK(result.solution.holeQuasiFermiAt(4) == 0.0);
}


TEST_CASE("NewtonSolver: state-nearest contact references preserve tiny carrier coordinates",
          "[newton][qf-reference][contact-nearest-state]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    const DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.warmStart = true;
    cfg.quasiFermiReference = "contact_nearest_state";
    DDSolution state;
    state.psi = state.phin = state.phip = VectorXd::Zero(5);
    state.n = state.p = VectorXd::Constant(5, 1e16);
    state.phin(4) = 1.1;
    state.electronQfReference = VectorXd::Constant(5, 1.1);
    state.holeQfReference = VectorXd::Zero(5);
    state.phinIncrement = VectorXd::Constant(5, -1.1);
    state.phipIncrement = VectorXd::Zero(5);
    state.phinIncrement(4) = 1e-20;
    state.phipIncrement(4) = -2e-20;
    state.phip(4) = -2e-20;
    const auto result = runNewton(mesh, matdb, doping,
        {{"anode", 0.0}, {"cathode", 1.1}}, state, cfg);
    CHECK(result.solution.electronQuasiFermiReferenceAt(4) == 1.1);
    CHECK(result.solution.holeQuasiFermiReferenceAt(4) == 0.0);
    CHECK(result.solution.phinIncrement(4) / 1e-20 == Catch::Approx(1.0));
    CHECK(result.solution.phipIncrement(4) / 1e-20 == Catch::Approx(-2.0));
    CHECK(result.solution.electronQuasiFermiAt(0) == 0.0);
    CHECK(result.solution.electronQuasiFermiAt(1) == 1.1);

    // A state without saved coordinates is also accepted. The closest
    // terminal is selected independently for electrons and holes.
    state.phinIncrement.resize(0);
    state.phipIncrement.resize(0);
    state.phin(4) = 0.9;
    state.phip(4) = 0.1;
    const auto ordinary = runNewton(mesh, matdb, doping,
        {{"anode", 0.0}, {"cathode", 1.1}}, state, cfg);
    CHECK(ordinary.solution.electronQuasiFermiReferenceAt(4) == 1.1);
    CHECK(ordinary.solution.holeQuasiFermiReferenceAt(4) == 0.0);
    CHECK(ordinary.solution.electronQuasiFermiAt(4) == Catch::Approx(0.9));
    CHECK(ordinary.solution.holeQuasiFermiAt(4) == Catch::Approx(0.1));
    CHECK(newtonConfigFromJson(nlohmann::json{
        {"quasi_fermi_reference", "contact_nearest_state"}}).quasiFermiReference
        == "contact_nearest_state");
}


TEST_CASE("NewtonSolver: Gummel initial guess reduces Newton iterations", "[newton]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    NewtonResult fromDefault = runNewton(mesh, matdb, doping, zeroBias(), cfg);

    GummelConfig gcfg;
    gcfg.maxIter = 8;
    gcfg.reltol = 1.0e-6;
    gcfg.dampingPsi = 0.5;
    DDSolution gummel = runGummel(mesh, matdb, doping, zeroBias(), gcfg);
    NewtonResult fromGummel = runNewton(mesh, matdb, doping, zeroBias(), gummel, cfg);

    REQUIRE(fromDefault.converged);
    REQUIRE(fromGummel.converged);
    REQUIRE(fromGummel.iters <= fromDefault.iters);
}


TEST_CASE("NewtonSolver: unit_scaling accepts a physical Gummel warm initial guess",
          "[newton][scaling][warm_start]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    GummelConfig gcfg;
    gcfg.maxIter = 8;
    gcfg.reltol = 1.0e-6;
    gcfg.dampingPsi = 0.5;
    gcfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    DDSolution gummel = runGummel(mesh, matdb, doping, zeroBias(), gcfg);

    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    cfg.warmStart = true;

    NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), gummel, cfg);

    REQUIRE(result.converged);
    REQUIRE(result.finalResidualNorm <= result.initialResidualNorm);
    requireFiniteNewtonSolution(result, mesh.numNodes());
}


TEST_CASE("NewtonSolver: no NaN or Inf and carriers stay positive", "[newton]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), newtonConfig());
    REQUIRE(result.converged);

    for (int i = 0; i < static_cast<int>(mesh.numNodes()); ++i) {
        REQUIRE(std::isfinite(result.solution.psi(i)));
        REQUIRE(std::isfinite(result.solution.phin(i)));
        REQUIRE(std::isfinite(result.solution.phip(i)));
        REQUIRE(std::isfinite(result.solution.n(i)));
        REQUIRE(std::isfinite(result.solution.p(i)));
        REQUIRE(result.solution.n(i) > 0.0);
        REQUIRE(result.solution.p(i) > 0.0);
    }
}


TEST_CASE("CoupledDDAssembler: zero-mobility continuity rows are pinned", "[newton][coupled]")
{
    DeviceMesh mesh = makeOxideMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300, 1.0e-6, 1.0e-6);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(N);
    state.phin = VectorXd::LinSpaced(N, 0.1, 0.4);
    state.phip = VectorXd::LinSpaced(N, -0.4, -0.1);
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    for (Index i = 0; i < mesh.numNodes(); ++i)
        bcs.psi[i] = 0.0;

    const VectorXd r = assembler.residual(x, bcs);
    for (int i = 0; i < N; ++i) {
        REQUIRE(r(N + i) == Catch::Approx(state.phin(i)));
        REQUIRE(r(2 * N + i) == Catch::Approx(state.phip(i)));
    }

    const SparseMatrixd J = assembler.finiteDifferenceJacobian(x, bcs);
    for (int i = 0; i < N; ++i) {
        REQUIRE(J.coeff(N + i, N + i) == Catch::Approx(1.0));
        REQUIRE(J.coeff(2 * N + i, 2 * N + i) == Catch::Approx(1.0));
    }

    Eigen::SparseLU<SparseMatrixd> lu;
    lu.compute(J);
    REQUIRE(lu.info() == Eigen::Success);
}


TEST_CASE("CoupledDDAssembler: profiling separates Jacobian assembly phases",
          "[newton][coupled][performance_profiler]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, 1.0e-6, 1.0e-6);

    const int nodeCount = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(nodeCount);
    state.phin = VectorXd::Zero(nodeCount);
    state.phip = VectorXd::Zero(nodeCount);
    const VectorXd x = assembler.pack(state);
    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = 0.0;
    bcs.phin[0] = 0.0;
    bcs.phip[0] = 0.0;

    PerformanceProfiler profiler({true, "unused.json"});
    VectorXd perturbed = x;
    perturbed(1) += 0.01;
    perturbed(nodeCount + 1) -= 0.002;
    perturbed(2 * nodeCount + 1) += 0.003;
    {
        ActivePerformanceProfilerScope active(&profiler);
        (void)assembler.assembleJacobian(x, bcs);
        (void)assembler.assembleJacobian(perturbed, bcs);
    }

    const nlohmann::json profile = profiler.toJson();
    std::unordered_map<std::string, std::uint64_t> stageCalls;
    for (const auto& stage : profile.at("stages"))
        stageCalls[stage.at("name").get<std::string>()] =
            stage.at("calls").get<std::uint64_t>();
    for (const std::string name : {
             "jacobian.topology", "jacobian.edge_physics",
             "jacobian.cell_physics", "jacobian.node_sources",
             "jacobian.boundary_rows", "jacobian.initialize_values",
             "jacobian.finalize_triplets"}) {
        REQUIRE(stageCalls.at(name) == 2);
    }
    REQUIRE(profile.at("counters").at("jacobian.pattern_observations") == 2);
    REQUIRE(profile.at("counters").value("jacobian.pattern_change_count", 0) == 0);
    REQUIRE(profile.at("counters").at("jacobian.pattern_build_calls") == 1);
    REQUIRE(profile.at("observations").at("jacobian.triplet_count").at("min") > 0.0);
    REQUIRE(profile.at("observations").at("jacobian.triplet_capacity").at("max") == 0.0);
    REQUIRE(profile.at("observations").at("jacobian.nonzero_count").at("min") > 0.0);
    REQUIRE(profile.at("observations")
                .at("jacobian.structural_nonzero_count").at("min") >=
            profile.at("observations").at("jacobian.nonzero_count").at("max"));
}


TEST_CASE("CoupledDDAssembler: edge avalanche profiling counters preserve exact accounting",
          "[newton][coupled][performance_profiler][impact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    MobilityModelConfig mobility = mobilityModelConfig("constant");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";

    ImpactIonizationModelConfig impact;
    impact.model = "selberherr";
    impact.drivingForce = "eparallel";
    impact.generation = "current_density";
    impact.currentApproximation = "nodal_vector_current_reconstructed";
    impact.sourceVolumePolicy = "edge_box";
    impact.electronA = 1.0e8;
    impact.electronB = 1.0e-30;
    impact.holeA = 1.0e8;
    impact.holeB = 1.0e-30;

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        mobility,
        recombinationModelConfig({"none"}),
        BandgapNarrowingConfig{},
        impact);

    const int nodeCount = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(nodeCount, 0.0, -0.8);
    state.phin = VectorXd::LinSpaced(nodeCount, 0.0, -1.4);
    state.phip = VectorXd::LinSpaced(nodeCount, -0.2, -0.9);
    const VectorXd x = assembler.pack(state);

    PerformanceProfiler profiler({true, "unused.json"});
    {
        ActivePerformanceProfilerScope active(&profiler);
        (void)assembler.assembleJacobian(x, {});
    }

    const nlohmann::json counters = profiler.toJson().at("counters");
    const std::uint64_t evaluations =
        counters.at("jacobian.edge_avalanche_source_evaluations");
    const std::uint64_t baseEvaluations =
        counters.at("jacobian.edge_avalanche_base_evaluations");
    const std::uint64_t perturbedEvaluations =
        counters.at("jacobian.edge_avalanche_perturbed_evaluations");
    const std::uint64_t fluxRequests =
        counters.at("jacobian.edge_avalanche_neighbor_flux_requests");
    const std::uint64_t fluxHits =
        counters.at("jacobian.avalanche_flux_cache_hits");
    const std::uint64_t fluxMisses =
        counters.at("jacobian.avalanche_flux_cache_misses");
    const std::uint64_t baseFluxReuses =
        counters.at("jacobian.edge_avalanche_base_flux_reuses");
    const std::uint64_t perturbedFluxRecomputations =
        counters.at("jacobian.edge_avalanche_perturbed_flux_recomputations");
    const std::uint64_t carrierSideEvaluations =
        counters.at("jacobian.edge_avalanche_carrier_side_evaluations");
    const std::uint64_t carrierSideReuses =
        counters.at("jacobian.edge_avalanche_carrier_side_reuses");
    const std::uint64_t electricVectorReuses =
        counters.at("jacobian.edge_avalanche_electric_vector_reuses");
    const std::uint64_t electricVectorRecomputations =
        counters.at("jacobian.edge_avalanche_electric_vector_recomputations");

    REQUIRE(baseEvaluations > 0);
    REQUIRE(perturbedEvaluations > baseEvaluations);
    REQUIRE(evaluations == baseEvaluations + perturbedEvaluations);
    REQUIRE(fluxRequests == fluxHits + fluxMisses + baseFluxReuses);
    REQUIRE(perturbedFluxRecomputations == fluxMisses);
    REQUIRE(carrierSideEvaluations + carrierSideReuses == 2 * evaluations);
    REQUIRE(carrierSideReuses > 0);
    REQUIRE(electricVectorReuses + electricVectorRecomputations <= evaluations);
    REQUIRE(electricVectorReuses > 0);
    REQUIRE(electricVectorRecomputations > 0);
    REQUIRE(counters.at(
        "jacobian.edge_avalanche_precomputed_scatter_adds") > 0);
    REQUIRE(counters.at(
        "jacobian.edge_avalanche_preparsed_config_evaluations") ==
        evaluations);
    REQUIRE(counters.at("jacobian.edge_avalanche_nodal_reconstruction_calls") > 0);
    REQUIRE(counters.at("jacobian.edge_avalanche_direct_flux_evaluations") == 0);
    REQUIRE(counters.at("jacobian.edge_avalanche_direct_flux_skips") > 0);
}


TEST_CASE("CoupledDDAssembler: nodal Eparallel avalanche Jacobian matches residual finite differences",
          "[newton][coupled][impact][edge_flux_audit]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    MobilityModelConfig mobility = mobilityModelConfig("masetti_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.jacobianFieldDerivatives = true;

    ImpactIonizationModelConfig impact =
        impactIonizationModelConfig("van_overstraeten");
    impact.couplingMode = "self_consistent";
    impact.drivingForce = "eparallel";
    impact.generation = "current_density";
    impact.currentApproximation = "nodal_vector_current_reconstructed";
    impact.currentMagnitudeMode = "edge_scalar_abs";
    impact.sourceVolumePolicy = "genius_truncated";
    impact.sourceMappingMode = "node_F_node_alpha_node_G";

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0;
    scaling.mu0 = 1.0;
    scaling.D0 = 1.0;
    scaling.L0 = 1.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    scaling.fieldFromCoordinateDeltaFactor = 1.0e4;
    scaling.currentDensityLineIntegralFactor = 1.0e-2;

    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    const auto makeAssembler = [&](const ImpactIonizationModelConfig& config) {
        return std::make_unique<CoupledDDAssembler>(
            mesh, matdb, doping, constants::Vt_300, mobility,
            recombinationModelConfig({"none"}), BandgapNarrowingConfig{},
            config, std::vector<RegionFixedChargeSpec>{},
            std::vector<InterfaceSheetChargeSpec>{}, scaling,
            CarrierDiagonalFloorRegularizationConfig{}, statistics);
    };
    const auto baseline = makeAssembler(ImpactIonizationModelConfig{});
    const auto coupled = makeAssembler(impact);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.10, 0.85) / scaling.V0;
    state.phin = VectorXd::LinSpaced(N, -0.15, 0.20) / scaling.V0;
    state.phip = VectorXd::LinSpaced(N, 0.10, -0.35) / scaling.V0;
    const VectorXd x = coupled->pack(state);

    const Eigen::MatrixXd analyticImpact = Eigen::MatrixXd(
        coupled->assembleJacobian(x, {}) - baseline->assembleJacobian(x, {}));
    const Eigen::MatrixXd residualFiniteDifferenceImpact = Eigen::MatrixXd(
        coupled->finiteDifferenceJacobian(x, {}, 1.0e-7) -
        baseline->finiteDifferenceJacobian(x, {}, 1.0e-7));
    const Real relativeError =
        (analyticImpact - residualFiniteDifferenceImpact).norm() /
        std::max<Real>(1.0, residualFiniteDifferenceImpact.norm());
    CAPTURE(relativeError);
    REQUIRE(relativeError < 5.0e-4);
}


TEST_CASE("CoupledDDAssembler: contact-referenced quasi-Fermi coordinates preserve physical state",
          "[newton][coupled][qf-reference]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    CoupledDDAssembler absolute(
        mesh, matdb, doping, constants::Vt_300, 1.0e-6, 1.0e-6);
    CoupledDDAssembler referenced(
        mesh, matdb, doping, constants::Vt_300, 1.0e-6, 1.0e-6);
    referenced.setQuasiFermiReferences(0.3, -0.2);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.05, 0.05);
    state.phin = VectorXd::LinSpaced(N, 0.299, 0.301);
    state.phip = VectorXd::LinSpaced(N, -0.201, -0.199);

    const VectorXd absoluteX = absolute.pack(state);
    const VectorXd referencedX = referenced.pack(state);
    const CoupledDDState roundTrip = referenced.unpack(referencedX);
    REQUIRE((roundTrip.psi - state.psi).norm() == Catch::Approx(0.0));
    REQUIRE((roundTrip.phin - state.phin).norm() == Catch::Approx(0.0).margin(1.0e-15));
    REQUIRE((roundTrip.phip - state.phip).norm() == Catch::Approx(0.0).margin(1.0e-15));

    CoupledDDBoundaryConditions bcs;
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    const VectorXd absoluteResidual = absolute.residual(absoluteX, bcs);
    const VectorXd referencedResidual = referenced.residual(referencedX, bcs);
    REQUIRE((referencedResidual - absoluteResidual).norm()
            <= 1.0e-12 * std::max<Real>(1.0, absoluteResidual.norm()));
}



TEST_CASE("CoupledDDAssembler: analytic pinned rows suppress zero-rate recombination derivatives", "[newton][coupled]")
{
    DeviceMesh mesh = makeOxideMesh();
    MaterialDatabase matdb;
    Material zeroMobilitySemiconductor;
    zeroMobilitySemiconductor.name = "SiO2";
    zeroMobilitySemiconductor.eps_r = 11.7;
    zeroMobilitySemiconductor.ni = 1.0e16;
    zeroMobilitySemiconductor.mun = 0.0;
    zeroMobilitySemiconductor.mup = 0.0;
    matdb.addMaterial(zeroMobilitySemiconductor);

    DopingModel doping(mesh.numNodes());
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300, 1.0e-7, 1.0e-7);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(N);
    state.phin = VectorXd::LinSpaced(N, 0.05, 0.2);
    state.phip = state.phin;
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    const SparseMatrixd J = assembler.assembleJacobian(x, bcs);
    const Eigen::MatrixXd dense = Eigen::MatrixXd(J);

    for (int i = 0; i < N; ++i) {
        const int electronRow = N + i;
        const int holeRow = 2 * N + i;
        for (int col = 0; col < 3 * N; ++col) {
            REQUIRE(dense(electronRow, col) == Catch::Approx(col == electronRow ? 1.0 : 0.0));
            REQUIRE(dense(holeRow, col) == Catch::Approx(col == holeRow ? 1.0 : 0.0));
        }
    }
}

static Real triangleArea(const DeviceMesh& mesh, const Cell& cell)
{
    const Node& a = mesh.getNode(cell.node_ids[0]);
    const Node& b = mesh.getNode(cell.node_ids[1]);
    const Node& c = mesh.getNode(cell.node_ids[2]);
    return 0.5 * std::abs(
        (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
}

static Real nodeVolume(const DeviceMesh& mesh, Index node)
{
    Real volume = 0.0;
    for (const Cell& cell : mesh.cells()) {
        if (std::find(cell.node_ids.begin(), cell.node_ids.end(), node) != cell.node_ids.end())
            volume += triangleArea(mesh, cell) / static_cast<Real>(cell.node_ids.size());
    }
    return volume;
}


TEST_CASE("CoupledDDAssembler: TCAD SRH source scaling covers residual diagnostics and Jacobian",
          "[newton][coupled][scaling][source_units][srh]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    DDScalingSpec legacyScaling;
    legacyScaling.enabled = true;
    legacyScaling.V0 = 1.0;
    legacyScaling.C0 = 1.0;
    legacyScaling.mu0 = 1.0;
    legacyScaling.D0 = 1.0;
    legacyScaling.L0 = 1.0;
    legacyScaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    legacyScaling.unitSystem = PhysicalUnitSystem::legacySI();

    DDScalingSpec tcadScaling = legacyScaling;
    tcadScaling.unitSystem = PhysicalUnitSystem::tcadInternal();

    const RecombinationModelConfig noRecombination =
        recombinationModelConfig({"none"});
    const RecombinationModelConfig srh =
        recombinationModelConfig({"srh"}, 1.0e-7, 2.0e-7);

    const auto makeAssembler = [&](const RecombinationModelConfig& recombination,
                                   const DDScalingSpec& scaling) {
        return CoupledDDAssembler(
            mesh,
            matdb,
            doping,
            constants::Vt_300,
            mobilityModelConfig("constant"),
            recombination,
            BandgapNarrowingConfig{},
            ImpactIonizationModelConfig{},
            {},
            {},
            scaling);
    };

    CoupledDDAssembler baseline = makeAssembler(noRecombination, legacyScaling);
    CoupledDDAssembler legacy = makeAssembler(srh, legacyScaling);
    CoupledDDAssembler tcad = makeAssembler(srh, tcadScaling);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(N);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);
    const VectorXd x = legacy.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const auto legacyTerms = legacy.carrierContinuityTermDiagnostics(x, bcs);
    const auto tcadTerms = tcad.carrierContinuityTermDiagnostics(x, bcs);
    const Index node = 4;
    REQUIRE(std::abs(legacyTerms[node].electronRecombination) > 0.0);
    REQUIRE(tcadTerms[node].electronRecombination ==
            Catch::Approx(legacyTerms[node].electronRecombination * 1.0e-4)
                .epsilon(1.0e-12));
    REQUIRE(tcadTerms[node].holeRecombination ==
            Catch::Approx(legacyTerms[node].holeRecombination * 1.0e-4)
                .epsilon(1.0e-12));

    const VectorXd legacySourceResidual =
        legacy.residual(x, bcs).segment(N, 2 * N);
    const VectorXd tcadSourceResidual =
        tcad.residual(x, bcs).segment(N, 2 * N);
    REQUIRE(tcadSourceResidual.norm() ==
            Catch::Approx(legacySourceResidual.norm() * 1.0e-4)
                .epsilon(1.0e-12));

    const Eigen::MatrixXd baselineJacobian =
        Eigen::MatrixXd(baseline.assembleJacobian(x, bcs));
    const Eigen::MatrixXd legacySourceJacobian =
        Eigen::MatrixXd(legacy.assembleJacobian(x, bcs)) - baselineJacobian;
    const Eigen::MatrixXd tcadSourceJacobian =
        Eigen::MatrixXd(tcad.assembleJacobian(x, bcs)) - baselineJacobian;
    REQUIRE(legacySourceJacobian.norm() > 0.0);
    REQUIRE(tcadSourceJacobian.norm() ==
            Catch::Approx(legacySourceJacobian.norm() * 1.0e-4)
                .epsilon(1.0e-5));
}


TEST_CASE("CoupledDDAssembler: TCAD impact source scaling covers residual diagnostics and Jacobian",
          "[newton][coupled][scaling][source_units][impact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    DDScalingSpec legacyScaling;
    legacyScaling.enabled = true;
    legacyScaling.V0 = 1.0;
    legacyScaling.C0 = 1.0;
    legacyScaling.mu0 = 1.0;
    legacyScaling.D0 = 1.0;
    legacyScaling.L0 = 1.0;
    legacyScaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    legacyScaling.unitSystem = PhysicalUnitSystem::legacySI();

    DDScalingSpec tcadScaling = legacyScaling;
    tcadScaling.unitSystem = PhysicalUnitSystem::tcadInternal();

    MobilityModelConfig mobility = mobilityModelConfig("constant");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";

    ImpactIonizationModelConfig impact;
    impact.model = "selberherr";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.generation = "current_density";
    impact.currentApproximation = "cell_reconstructed";
    impact.sourceVolumePolicy = "edge_box";
    impact.electronA = 1.0e8;
    impact.electronB = 1.0e-30;
    impact.holeA = 1.0e8;
    impact.holeB = 1.0e-30;

    const auto makeAssembler = [&](const ImpactIonizationModelConfig& impactConfig,
                                   const DDScalingSpec& scaling) {
        return CoupledDDAssembler(
            mesh,
            matdb,
            doping,
            constants::Vt_300,
            mobility,
            recombinationModelConfig({"none"}),
            BandgapNarrowingConfig{},
            impactConfig,
            {},
            {},
            scaling);
    };

    CoupledDDAssembler baseline =
        makeAssembler(ImpactIonizationModelConfig{}, legacyScaling);
    CoupledDDAssembler legacy = makeAssembler(impact, legacyScaling);
    CoupledDDAssembler tcad = makeAssembler(impact, tcadScaling);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, 0.0, -0.8);
    state.phin = VectorXd::LinSpaced(N, 0.0, -1.4);
    state.phip = VectorXd::LinSpaced(N, -0.2, -0.9);
    const VectorXd x = legacy.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const auto legacyTerms = legacy.carrierContinuityTermDiagnostics(x, bcs);
    const auto tcadTerms = tcad.carrierContinuityTermDiagnostics(x, bcs);
    Real legacyImpactNorm = 0.0;
    Real tcadImpactNorm = 0.0;
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        legacyImpactNorm += std::abs(legacyTerms[node].electronImpact);
        tcadImpactNorm += std::abs(tcadTerms[node].electronImpact);
    }
    REQUIRE(legacyImpactNorm > 0.0);
    REQUIRE(tcadImpactNorm ==
            Catch::Approx(legacyImpactNorm * 1.0e-4).epsilon(1.0e-10));

    const VectorXd legacyResidual = legacy.residual(x, bcs);
    const VectorXd tcadResidual = tcad.residual(x, bcs);
    for (int node = 0; node < N; ++node) {
        REQUIRE(legacyResidual(N + node) - tcadResidual(N + node) ==
                Catch::Approx(
                    legacyTerms[static_cast<Index>(node)].electronImpact -
                    tcadTerms[static_cast<Index>(node)].electronImpact)
                    .epsilon(1.0e-8));
        REQUIRE(legacyResidual(2 * N + node) - tcadResidual(2 * N + node) ==
                Catch::Approx(
                    legacyTerms[static_cast<Index>(node)].holeImpact -
                    tcadTerms[static_cast<Index>(node)].holeImpact)
                    .epsilon(1.0e-8));
    }

    const Eigen::MatrixXd baselineJacobian =
        Eigen::MatrixXd(baseline.assembleJacobian(x, bcs));
    const Eigen::MatrixXd legacySourceJacobian =
        Eigen::MatrixXd(legacy.assembleJacobian(x, bcs)) - baselineJacobian;
    const Eigen::MatrixXd tcadSourceJacobian =
        Eigen::MatrixXd(tcad.assembleJacobian(x, bcs)) - baselineJacobian;
    REQUIRE(legacySourceJacobian.norm() > 0.0);
    REQUIRE(tcadSourceJacobian.norm() ==
            Catch::Approx(legacySourceJacobian.norm() * 1.0e-4)
                .epsilon(1.0e-4));
}


TEST_CASE("CoupledDDAssembler: carrier diagonal floor anchors depleted minority row", "[newton][coupled]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    RecombinationModelConfig recombinationConfig = recombinationModelConfig({"srh"}, 1.0e-7, 1.0e-7);
    CarrierDiagonalFloorRegularizationConfig floorConfig;
    floorConfig.enabled = true;

    CoupledDDAssembler baseline(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationConfig);
    CoupledDDAssembler regularized(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationConfig,
        BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{},
        {},
        {},
        {},
        floorConfig);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::Zero(N);
    state.phin = VectorXd::Zero(N);
    state.phip = VectorXd::Zero(N);
    const Index depletedNode = 4;
    state.phin(static_cast<int>(depletedNode)) = 600.0 * constants::Vt_300;
    const VectorXd x = baseline.pack(state);

    CoupledDDBoundaryConditions bcs;
    const SparseMatrixd J0 = baseline.assembleJacobian(x, bcs);
    const SparseMatrixd J1 = regularized.assembleJacobian(x, bcs);
    const SparseMatrixd physical = regularized.assembleJacobian(x, bcs, false);
    CHECK((physical - J0).norm() == 0.0);
    CHECK((regularized.assembleJacobian(x, bcs) - J1).norm() == 0.0);
    CHECK((regularized.residual(x, bcs) - baseline.residual(x, bcs)).norm() == 0.0);

    const int electronRow = N + static_cast<int>(depletedNode);
    const Real ni = baseline.intrinsicDensity().at(static_cast<std::size_t>(depletedNode));
    const Real expectedFloor =
        nodeVolume(mesh, depletedNode) * ni / ((recombinationConfig.taun + recombinationConfig.taup) * constants::Vt_300);

    REQUIRE(std::abs(J0.coeff(electronRow, electronRow)) < expectedFloor);
    REQUIRE(std::abs(J1.coeff(electronRow, electronRow)) ==
            Catch::Approx(expectedFloor).epsilon(1.0e-12));

    const int normalElectronRow = N;
    REQUIRE(J1.coeff(normalElectronRow, normalElectronRow) ==
            Catch::Approx(J0.coeff(normalElectronRow, normalElectronRow)));
}

TEST_CASE("CoupledDDAssembler: analytic Jacobian matches finite differences on small mesh", "[newton][coupled]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300, 1.0e-7, 1.0e-7);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.04, 0.05);
    state.phin = VectorXd::LinSpaced(N, 0.01, -0.015);
    state.phip = VectorXd::LinSpaced(N, -0.02, 0.012);
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = state.psi(0);
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    bcs.psi[2] = state.psi(2);
    bcs.phin[2] = state.phin(2);
    bcs.phip[2] = state.phip(2);

    const SparseMatrixd Ja = assembler.assembleJacobian(x, bcs);
    const SparseMatrixd Jfd = assembler.finiteDifferenceJacobian(x, bcs, 1.0e-7);
    const Eigen::MatrixXd diff = Eigen::MatrixXd(Ja - Jfd);
    const Eigen::MatrixXd ref = Eigen::MatrixXd(Jfd);
    const Real rel = diff.norm() / std::max<Real>(1.0, ref.norm());

    REQUIRE(rel < 5.0e-5);
}

TEST_CASE("CoupledDDAssembler: Fermi SRH coupling modes have analytic DG Jacobians",
          "[newton][coupled][density_gradient][srh][fermi][jacobian]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    CarrierStatisticsConfig statistics{"fermi_dirac"};
    DensityGradientQuantumPotentialConfig quantum;
    quantum.enabled = true;
    quantum.couplingMode = "frozen";

    RecombinationModelConfig srh =
        recombinationModelConfig({"srh"}, 1.1e-7, 2.3e-7);
    const auto coupling = GENERATE("sentaurus_default", "quantum_band_edge");
    srh.srhDopingDependence.densityCoupling = coupling;
    RecombinationModelConfig none = recombinationModelConfig({"none"});
    CoupledDDAssembler withSrh(
        mesh, matdb, doping, constants::Vt_300, {}, srh, {}, {}, {}, {}, {}, {},
        statistics, quantum);
    CoupledDDAssembler withoutSrh(
        mesh, matdb, doping, constants::Vt_300, {}, none, {}, {}, {}, {}, {}, {},
        statistics, quantum);

    const int N = static_cast<int>(mesh.numNodes());
    VectorXd quantumPotential = VectorXd::LinSpaced(N, 0.018, 0.047);
    withSrh.setElectronQuantumPotential(quantumPotential);
    withoutSrh.setElectronQuantumPotential(quantumPotential);
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.035, 0.052);
    state.phin = VectorXd::LinSpaced(N, 0.012, -0.019);
    state.phip = VectorXd::LinSpaced(N, -0.016, 0.014);
    const VectorXd x = withSrh.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const Eigen::MatrixXd analyticSource = Eigen::MatrixXd(
        withSrh.assembleJacobian(x, bcs) -
        withoutSrh.assembleJacobian(x, bcs));
    const Eigen::MatrixXd finiteDifferenceSource = Eigen::MatrixXd(
        withSrh.finiteDifferenceJacobian(x, bcs, 1.0e-8) -
        withoutSrh.finiteDifferenceJacobian(x, bcs, 1.0e-8));
    const Real relativeError =
        (analyticSource - finiteDifferenceSource).norm() /
        std::max<Real>(1.0e-30, finiteDifferenceSource.norm());
    REQUIRE(finiteDifferenceSource.norm() > 0.0);
    REQUIRE(relativeError < 2.0e-4);

    RecombinationModelConfig quantumSrh = srh;
    quantumSrh.srhDopingDependence.densityCoupling = "quantum";
    CoupledDDAssembler quantumCoupled(
        mesh, matdb, doping, constants::Vt_300, {}, quantumSrh, {}, {}, {}, {},
        {}, {}, statistics, quantum);
    quantumCoupled.setElectronQuantumPotential(quantumPotential);
    REQUIRE((withSrh.residual(x, bcs) - quantumCoupled.residual(x, bcs)).norm() >
            0.0);

    const VectorXd zeroQuantum = VectorXd::Zero(N);
    withSrh.setElectronQuantumPotential(zeroQuantum);
    quantumCoupled.setElectronQuantumPotential(zeroQuantum);
    REQUIRE((withSrh.residual(x, bcs) - quantumCoupled.residual(x, bcs)).norm() ==
            Catch::Approx(0.0).margin(1.0e-18));
}


TEST_CASE("CoupledDDAssembler: shared recombination states preserve additive sources and derivatives",
          "[newton][coupled][recombination_reuse][fermi][jacobian]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    const DopingModel doping = makePNDoping(mesh);
    const int N = static_cast<int>(mesh.numNodes());
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    for (const std::string coupling : {"sentaurus_default", "quantum", "quantum_band_edge"}) {
    for (const std::string excess : {"generalized_fermi", "classical_np"}) {
    for (const bool generation : {false, true}) {
    for (const Real quantumShift : {0.0, 0.03}) {
        CAPTURE(coupling, excess, quantumShift, generation);
        auto both = recombinationModelConfig({"srh", "auger"}, 1.1e-7, 2.3e-7);
        both.srhDopingDependence.densityCoupling = coupling;
        both.augerExcessProduct = excess;
        both.augerWithGeneration = generation;
        // Resolve the source against transport subtraction round-off.
        both.augerCn = 2.9e-28;
        both.augerCp = 1.028e-28;
        auto srh = both;
        srh.mechanisms = {"srh"};
        auto auger = both;
        auger.mechanisms = {"auger"};
        auto none = both;
        none.mechanisms = {"none"};
        DensityGradientQuantumPotentialConfig quantum;
        quantum.enabled = true;
        quantum.couplingMode = "frozen";
        CoupledDDAssembler combined(mesh, materials, doping, constants::Vt_300,
            {}, both, {}, {}, {}, {}, {}, {}, statistics, quantum);
        CoupledDDAssembler srhOnly(mesh, materials, doping, constants::Vt_300,
            {}, srh, {}, {}, {}, {}, {}, {}, statistics, quantum);
        CoupledDDAssembler augerOnly(mesh, materials, doping, constants::Vt_300,
            {}, auger, {}, {}, {}, {}, {}, {}, statistics, quantum);
        CoupledDDAssembler noSources(mesh, materials, doping, constants::Vt_300,
            {}, none, {}, {}, {}, {}, {}, {}, statistics, quantum);
        const VectorXd q = VectorXd::Constant(N, quantumShift);
        for (auto* assembler : {&combined, &srhOnly, &augerOnly, &noSources})
            assembler->setElectronQuantumPotential(q);
        CoupledDDState state;
        state.psi = VectorXd::LinSpaced(N, -0.06, 0.08);
        state.phin = VectorXd::LinSpaced(N, 0.03, -0.025);
        state.phip = VectorXd::LinSpaced(N, -0.04, 0.02);
        const VectorXd x = combined.pack(state);
        const CoupledDDBoundaryConditions bcs;
        const VectorXd base = noSources.residual(x, bcs);
        const VectorXd source = combined.residual(x, bcs) - base;
        const VectorXd independent = (srhOnly.residual(x, bcs) - base)
            + (augerOnly.residual(x, bcs) - base);
        REQUIRE(source.norm() > 0.0);
        REQUIRE((source-independent).norm()/source.norm() < 1.0e-10);
        const Eigen::MatrixXd jacobian = Eigen::MatrixXd(
            combined.assembleJacobian(x, bcs) - noSources.assembleJacobian(x, bcs));
        const Eigen::MatrixXd finiteDifference = Eigen::MatrixXd(
            combined.finiteDifferenceJacobian(x, bcs, 1.0e-8)
            - noSources.finiteDifferenceJacobian(x, bcs, 1.0e-8));
        REQUIRE((jacobian-finiteDifference).norm()/finiteDifference.norm() < 2.0e-4);
    }
    }
    }
    }
}


TEST_CASE("CoupledDDAssembler: classical Fermi Auger source has analytic Jacobian",
          "[newton][coupled][auger][fermi][jacobian]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const CarrierStatisticsConfig statistics{"fermi_dirac"};

    RecombinationModelConfig classical = recombinationModelConfig({"auger"});
    classical.augerExcessProduct = "classical_np";
    // Amplify the source above transport subtraction round-off in this
    // source-only analytic-versus-finite-difference comparison.
    classical.augerCn = 2.9e-28;
    classical.augerCp = 1.028e-28;
    RecombinationModelConfig generalized = classical;
    generalized.augerExcessProduct = "generalized_fermi";
    const RecombinationModelConfig none = recombinationModelConfig({"none"});

    CoupledDDAssembler withClassical(
        mesh, matdb, doping, constants::Vt_300, {}, classical, {}, {}, {}, {},
        {}, {}, statistics);
    CoupledDDAssembler withGeneralized(
        mesh, matdb, doping, constants::Vt_300, {}, generalized, {}, {}, {}, {},
        {}, {}, statistics);
    CoupledDDAssembler withoutAuger(
        mesh, matdb, doping, constants::Vt_300, {}, none, {}, {}, {}, {}, {}, {},
        statistics);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.06, 0.08);
    state.phin = VectorXd::LinSpaced(N, 0.03, -0.025);
    state.phip = VectorXd::LinSpaced(N, -0.04, 0.02);
    const VectorXd x = withClassical.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const Eigen::MatrixXd analyticSource = Eigen::MatrixXd(
        withClassical.assembleJacobian(x, bcs) -
        withoutAuger.assembleJacobian(x, bcs));
    const Eigen::MatrixXd finiteDifferenceSource = Eigen::MatrixXd(
        withClassical.finiteDifferenceJacobian(x, bcs, 1.0e-8) -
        withoutAuger.finiteDifferenceJacobian(x, bcs, 1.0e-8));
    const Real relativeError =
        (analyticSource - finiteDifferenceSource).norm() /
        std::max<Real>(1.0e-30, finiteDifferenceSource.norm());

    REQUIRE(finiteDifferenceSource.norm() > 0.0);
    REQUIRE(relativeError < 2.0e-4);
    REQUIRE((withClassical.residual(x, bcs) -
             withGeneralized.residual(x, bcs)).norm() > 0.0);
}


TEST_CASE("CoupledDDAssembler: analytic Jacobian matches finite differences with varying intrinsic density",
          "[newton][coupled][bgn]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"n_region", 1.0e24, 0.0},
        {"p_region", 0.0, 1.0e21},
    });

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationModelConfig({"none"}),
        bandgapNarrowingConfig("slotboom"));

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.025);
    state.phin = VectorXd::LinSpaced(N, 0.006, -0.008);
    state.phip = VectorXd::LinSpaced(N, -0.007, 0.005);
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = state.psi(0);
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    bcs.psi[2] = state.psi(2);
    bcs.phin[2] = state.phin(2);
    bcs.phip[2] = state.phip(2);

    const SparseMatrixd Ja = assembler.assembleJacobian(x, bcs);
    const SparseMatrixd Jfd = assembler.finiteDifferenceJacobian(x, bcs, 1.0e-7);
    const Eigen::MatrixXd diff = Eigen::MatrixXd(Ja - Jfd);
    const Eigen::MatrixXd ref = Eigen::MatrixXd(Jfd);
    const Real rel = diff.norm() / std::max<Real>(1.0, ref.norm());

    REQUIRE(rel < 1.0e-4);
}


TEST_CASE("CoupledDDAssembler: analytic Jacobian matches finite differences at BV absolute potential scale",
          "[newton][coupled][bgn][bv]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"n_region", 1.0e24, 0.0},
        {"p_region", 0.0, 1.0e21},
    });

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationModelConfig({"none"}),
        bandgapNarrowingConfig("slotboom"));

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi.resize(N);
    state.phin.resize(N);
    state.phip.resize(N);
    state.psi << -13.20365, -13.20340, -13.20315, -13.20390, -13.20355;
    state.phin << -12.79890, -12.79930, -12.79970, -12.80010, -12.79910;
    state.phip << -12.80020, -12.79980, -12.79940, -12.80000, -12.79960;
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = state.psi(0);
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    bcs.psi[1] = state.psi(1);
    bcs.phin[1] = state.phin(1);
    bcs.phip[1] = state.phip(1);
    bcs.psi[2] = state.psi(2);
    bcs.phin[2] = state.phin(2);
    bcs.phip[2] = state.phip(2);
    bcs.psi[3] = state.psi(3);
    bcs.phin[3] = state.phin(3);
    bcs.phip[3] = state.phip(3);

    const SparseMatrixd Ja = assembler.assembleJacobian(x, bcs);
    const SparseMatrixd Jfd = assembler.finiteDifferenceJacobian(x, bcs, 1.0e-8);
    const Eigen::MatrixXd diff = Eigen::MatrixXd(Ja - Jfd);
    const Eigen::MatrixXd ref = Eigen::MatrixXd(Jfd);
    const Real rel = diff.norm() / std::max<Real>(1.0, ref.norm());

    REQUIRE(rel < 1.0e-5);
}


TEST_CASE("CoupledDDAssembler: transport Jacobian captures quasi-Fermi high-field mobility",
          "[newton][coupled][mobility][field]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"n_region", 1.0e23, 0.0},
        {"p_region", 0.0, 1.0e23},
    });

    MobilityModelConfig mobility = mobilityModelConfig("masetti_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        mobility,
        recombinationModelConfig({"none"}),
        BandgapNarrowingConfig{});

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.025);
    state.phin = VectorXd::LinSpaced(N, 0.7, -0.7);
    state.phip = VectorXd::LinSpaced(N, -0.65, 0.65);
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = state.psi(0);
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    bcs.psi[2] = state.psi(2);
    bcs.phin[2] = state.phin(2);
    bcs.phip[2] = state.phip(2);

    const SparseMatrixd Ja = assembler.assembleJacobian(x, bcs);
    const SparseMatrixd Jfd = assembler.finiteDifferenceJacobian(x, bcs, 1.0e-7);
    const Eigen::MatrixXd diff = Eigen::MatrixXd(Ja - Jfd);
    const Eigen::MatrixXd ref = Eigen::MatrixXd(Jfd);
    const Real rel = diff.norm() / std::max<Real>(1.0, ref.norm());

    REQUIRE(rel < 1.0e-4);

    mobility.jacobianFieldDerivatives = false;
    CoupledDDAssembler frozenJacobianAssembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        mobility,
        recombinationModelConfig({"none"}),
        BandgapNarrowingConfig{});
    const SparseMatrixd frozenJa = frozenJacobianAssembler.assembleJacobian(x, bcs);
    const Real frozenRel = Eigen::MatrixXd(frozenJa - Jfd).norm() /
        std::max<Real>(1.0, ref.norm());

    REQUIRE(frozenRel > rel * 10.0);
}


TEST_CASE("CoupledDDAssembler: Lombardi normal-field Jacobian includes the cell psi stencil",
          "[newton][coupled][mobility][surface][lombardi]")
{
    DeviceMesh mesh = makeSiliconOxideInterfaceMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 1.0e23, 0.0},
        {"Oxide_1", 0.0, 0.0},
    });

    MobilityModelConfig mobility = mobilityModelConfig("masetti_field_lombardi");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};

    CoupledDDAssembler assembler(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}), BandgapNarrowingConfig{});

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi.resize(N);
    state.phin.resize(N);
    state.phip.resize(N);
    state.psi << 0.01, 0.04, 0.18, 0.25, 0.34, 0.43;
    state.phin << 0.08, 0.02, -0.03, -0.09, 0.0, 0.0;
    state.phip << -0.05, -0.01, 0.04, 0.07, 0.0, 0.0;
    const VectorXd x = assembler.pack(state);
    const CoupledDDBoundaryConditions bcs;

    const Eigen::MatrixXd analytic = Eigen::MatrixXd(
        assembler.assembleJacobian(x, bcs));
    const Eigen::MatrixXd finiteDifference = Eigen::MatrixXd(
        assembler.finiteDifferenceJacobian(x, bcs, 1.0e-7));
    const Eigen::MatrixXd analyticSurfaceBlock =
        analytic.block(N, 0, 2 * N, N);
    const Eigen::MatrixXd finiteDifferenceSurfaceBlock =
        finiteDifference.block(N, 0, 2 * N, N);
    const Real reference = finiteDifferenceSurfaceBlock.norm();

    REQUIRE(reference > 0.0);
    REQUIRE((analyticSurfaceBlock - finiteDifferenceSurfaceBlock).norm() /
                reference < 2.0e-4);
}

TEST_CASE("CoupledDDAssembler: surface mobility retains endpoint derivatives with vector GradQF",
          "[newton][coupled][mobility][surface][lombardi]")
{
    const DeviceMesh mesh = makeSiliconOxideInterfaceMesh(1.0e-8);
    MaterialDatabase matdb;
    const DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 1.0e23, 0.0}, {"Oxide_1", 0.0, 0.0}});
    auto mobility = mobilityModelConfig("masetti_field_lombardi");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{});
    CoupledDDState state;
    state.psi.resize(6); state.phin.resize(6); state.phip.resize(6);
    state.psi << .01, .04, .18, .25, .34, .43;
    state.phin << .08, .02, -.03, -.09, 0, 0;
    state.phip << -.05, -.01, .04, .07, 0, 0;
    const VectorXd x = assembler.pack(state);
    const Eigen::MatrixXd jacobian = assembler.assembleJacobian(x, {});
    for (const Real h : {1.0e-6, 1.0e-7}) {
        for (int column = 0; column < x.size(); ++column) {
            VectorXd plus = x, minus = x;
            plus(column) += h; minus(column) -= h;
            const VectorXd fd = (assembler.residual(plus, {}) -
                assembler.residual(minus, {})) / (2.0 * h);
            const VectorXd actual = jacobian.col(column);
            for (int carrier = 1; carrier <= 2; ++carrier) {
                const auto reference = fd.segment(carrier * 6, 6);
                const Real error = (actual.segment(carrier * 6, 6) - reference).norm();
                INFO("column=" << column << " carrier=" << carrier << " h=" << h);
                CHECK(error <= 2.0e-6 * std::max<Real>(1.0, reference.norm()));
            }
        }
    }
}


TEST_CASE("CoupledDDAssembler: density-dependent surface mobility matches all coupled derivatives",
          "[newton][coupled][mobility][surface][lombardi]")
{
    const DeviceMesh mesh = makeSiliconOxideInterfaceMesh(1.0e-8);
    MaterialDatabase matdb;
    const DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 1.0e23, 0.0}, {"Oxide_1", 0.0, 0.0}});
    auto mobility = mobilityModelConfig("masetti_field_lombardi");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    mobility.electronLombardi.alpha = 2.0e-19;
    mobility.holeLombardi.alpha = 3.0e-19;
    mobility.electronLombardi.nu = mobility.holeLombardi.nu = 0.1;
    mobility.electronLombardi.aOther = mobility.holeLombardi.aOther = 0.7;
    REQUIRE(mobilityDependsOnCarrierDensity(mobility));
    bool referenced = false;
    DDScalingSpec scaling;
    CarrierStatisticsConfig statistics;
    SECTION("vector GradQF") {}
    SECTION("edge GradQF") { mobility.highFieldGradientDiscretization = "edge_projection"; }
    SECTION("electric field") { mobility.highFieldDrivingForce = "electric_field"; }
    SECTION("contact references") { referenced = true; }
    SECTION("scaled potentials") {
        scaling.enabled = true;
        scaling.V0 = constants::Vt_300;
    }
    SECTION("Fermi carrier statistics") { statistics.model = "fermi_dirac"; }
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{}, std::vector<RegionFixedChargeSpec>{},
        std::vector<InterfaceSheetChargeSpec>{}, scaling,
        CarrierDiagonalFloorRegularizationConfig{}, statistics);
    CoupledDDState state;
    state.psi.resize(6); state.phin.resize(6); state.phip.resize(6);
    state.psi << .01, .04, .18, .25, .34, .43;
    state.phin << -.15, -.12, -.06, -.04, 0, 0;
    state.phip << .25, .27, .38, .42, 0, 0;
    if (scaling.enabled) {
        state.psi /= scaling.V0; state.phin /= scaling.V0; state.phip /= scaling.V0;
    }
    if (referenced) assembler.setQuasiFermiReferences(0.3, -0.2);
    const VectorXd x = assembler.pack(state);
    const Eigen::MatrixXd jacobian = assembler.assembleJacobian(x, {});
    // With no pair sources, these cross-carrier blocks arise only from mu(n,p).
    REQUIRE(jacobian.block(6, 12, 6, 6).norm() > 1.0);
    REQUIRE(jacobian.block(12, 6, 6, 6).norm() > 1.0);
    auto frozenDensity = mobility;
    frozenDensity.electronLombardi.alpha = frozenDensity.holeLombardi.alpha = 0.0;
    CoupledDDAssembler zeroDensityModel(mesh, matdb, doping, constants::Vt_300,
        frozenDensity, recombinationModelConfig({"none"}), BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{}, std::vector<RegionFixedChargeSpec>{},
        std::vector<InterfaceSheetChargeSpec>{}, scaling,
        CarrierDiagonalFloorRegularizationConfig{}, statistics);
    if (referenced) zeroDensityModel.setQuasiFermiReferences(0.3, -0.2);
    REQUIRE((assembler.residual(x, {}) - zeroDensityModel.residual(x, {})).norm() > 1.0);
    // Cross-carrier mobility feedback is much smaller than the transport
    // residual being differenced. At 1e-7 V the edge GradQF difference
    // no longer resolves this weak derivative to the tolerance in binary64;
    // at 1e-5 V the nonlinear truncation error is visible in another column.
    // Check three intermediate steps with the original 2e-6 derivative gate.
    for (const Real physicalStep : {3.0e-6, 2.0e-6, 1.0e-6}) {
        const Real h = physicalStep / (scaling.enabled ? scaling.V0 : 1.0);
        for (int column = 0; column < x.size(); ++column) {
            VectorXd plus = x, minus = x;
            plus(column) += h; minus(column) -= h;
            const VectorXd fd = (assembler.residual(plus, {}) -
                assembler.residual(minus, {})) / (2.0 * h);
            const VectorXd actual = jacobian.col(column);
            for (int carrier = 1; carrier <= 2; ++carrier) {
                const auto reference = fd.segment(carrier * 6, 6);
                const Real error = (actual.segment(carrier * 6, 6) - reference).norm();
                INFO("column=" << column << " carrier=" << carrier << " h=" << h);
                CHECK(error <= 2.0e-6 * std::max<Real>(1.0, reference.norm()));
            }
        }
    }
}


TEST_CASE("CoupledDDAssembler: density-dependent mobility propagates into avalanche source derivatives",
          "[newton][coupled][mobility][surface][lombardi]")
{
    const DeviceMesh mesh = makeSiliconOxideInterfaceMesh(1.0e-8);
    MaterialDatabase matdb;
    const DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 1.0e23, 0.0}, {"Oxide_1", 0.0, 0.0}});
    auto mobility = mobilityModelConfig("masetti_field_lombardi");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    mobility.electronLombardi.alpha = 2.0e-19;
    mobility.holeLombardi.alpha = 3.0e-19;
    mobility.electronLombardi.nu = mobility.holeLombardi.nu = 0.1;
    mobility.electronLombardi.aOther = mobility.holeLombardi.aOther = 0.7;
    ImpactIonizationModelConfig impact = impactIonizationModelConfig("selberherr");
    impact.generation = "current_density";
    impact.currentApproximation = "grad_qf";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.electronA = impact.holeA = 1.0e8;
    impact.electronB = impact.holeB = 1.0;
    SECTION("edge source") {}
    SECTION("triangle source with surface uses full finite differences") {
        impact.currentApproximation = "cell_reconstructed";
        impact.cellReconstructedMidpointDensity = "gss_logistic";
        impact.quasiFermiGradientDiscretization = "cell_gradient";
        impact.sourceMappingMode = "triangle_gss_gradqf_truncated";
        impact.sourceJacobianMode = "local_ad";
    }
    CoupledDDAssembler coupled(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{}, impact);
    CoupledDDAssembler baseline(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{});
    CoupledDDState state;
    state.psi = (VectorXd(6) << .01, .04, .18, .25, .34, .43).finished();
    state.phin = (VectorXd(6) << -.15, -.12, -.06, -.04, 0, 0).finished();
    state.phip = (VectorXd(6) << .25, .27, .38, .42, 0, 0).finished();
    const VectorXd x = coupled.pack(state);
    const Eigen::MatrixXd analytic = Eigen::MatrixXd(coupled.assembleJacobian(x, {}) -
        baseline.assembleJacobian(x, {}));
    REQUIRE(analytic.norm() > 1.0);
    for (const Real h : {1.0e-6, 1.0e-7}) {
        Eigen::MatrixXd reference(x.size(), x.size());
        for (int col = 0; col < x.size(); ++col) {
            VectorXd plus = x, minus = x;
            plus(col) += h; minus(col) -= h;
            reference.col(col) = ((coupled.residual(plus, {}) - baseline.residual(plus, {})) -
                (coupled.residual(minus, {}) - baseline.residual(minus, {}))) / (2.0 * h);
        }
        const Real relativeError = (analytic - reference).norm() / reference.norm();
        CAPTURE(h, relativeError);
        REQUIRE(relativeError < 2.0e-5);
    }
}


TEST_CASE("CoupledDDAssembler: IALMob includes density and interface dependencies in every carrier block",
          "[newton][coupled][mobility][ialmob]")
{
    const DeviceMesh mesh = makeSiliconOxideInterfaceMesh(1e-8);
    MaterialDatabase matdb;
    const DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 8e22, 3e22}, {"Oxide_1", 0, 0}});
    auto mobility = mobilityModelConfig("ialmob_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    mobility.slotIalMobility.electron.alpha_sr = 5e-22;
    mobility.slotIalMobility.electron.l_crit = mobility.slotIalMobility.hole.l_crit = 1e-6;
    mobility.slotIalMobility.electron.l_crit_c = mobility.slotIalMobility.hole.l_crit_c = 1e-6;
    bool referenced = false;
    DDScalingSpec scaling;
    CarrierStatisticsConfig statistics;
    SECTION("vector GradQF") {}
    SECTION("edge GradQF") { mobility.highFieldGradientDiscretization = "edge_projection"; }
    SECTION("electric field") { mobility.highFieldDrivingForce = "electric_field"; }
    SECTION("contact references") { referenced = true; }
    SECTION("scaled potentials") { scaling.enabled = true; scaling.V0 = constants::Vt_300; }
    SECTION("Fermi carrier statistics") { statistics.model = "fermi_dirac"; }
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{}, std::vector<RegionFixedChargeSpec>{},
        std::vector<InterfaceSheetChargeSpec>{}, scaling,
        CarrierDiagonalFloorRegularizationConfig{}, statistics);
    CoupledDDState state;
    state.psi = (VectorXd(6) << .01, .04, .18, .25, .34, .43).finished();
    // High injection makes both carrier-screening derivatives observable.
    // In a depleted state a cross-carrier perturbation changes a large flux
    // below the precision of a double-precision residual difference.
    state.phin = state.psi - (VectorXd(6) << .45, .445, .44, .435, .43, .425).finished();
    state.phip = state.psi + (VectorXd(6) << .44, .436, .432, .428, .424, .42).finished();
    if (scaling.enabled) {
        state.psi /= scaling.V0; state.phin /= scaling.V0; state.phip /= scaling.V0;
    }
    if (referenced) assembler.setQuasiFermiReferences(.3, -.2);
    const VectorXd x = assembler.pack(state);
    const Eigen::MatrixXd jacobian = assembler.assembleJacobian(x, {});
    REQUIRE(jacobian.block(6, 12, 6, 6).norm() > 1.0);
    REQUIRE(jacobian.block(12, 6, 6, 6).norm() > 1.0);
    for (Real physicalStep : {1e-6, 1e-7}) {
        const Real h = physicalStep / (scaling.enabled ? scaling.V0 : 1.0);
        for (int column = 0; column < x.size(); ++column) {
            VectorXd plus = x, minus = x;
            plus(column) += h; minus(column) -= h;
            const VectorXd fd = (assembler.residual(plus, {}) - assembler.residual(minus, {})) / (2 * h);
            for (int carrier = 1; carrier <= 2; ++carrier) {
                const VectorXd reference = fd.segment(carrier * 6, 6);
                const Real error = (jacobian.col(column).segment(carrier * 6, 6) - reference).norm();
                INFO("column=" << column << " carrier=" << carrier << " physical step=" << physicalStep);
                CHECK(error <= 2e-6 * std::max<Real>(1.0, reference.norm()));
            }
        }
    }
}


TEST_CASE("CoupledDDAssembler: IALMob derivatives propagate into impact ionization sources",
          "[newton][coupled][mobility][ialmob][avalanche]")
{
    const DeviceMesh mesh = makeSiliconOxideInterfaceMesh(1e-8);
    MaterialDatabase matdb;
    const DopingModel doping = DopingModel::fromMeshAndRegions(mesh, {
        {"Silicon_1", 8e22, 3e22}, {"Oxide_1", 0, 0}});
    auto mobility = mobilityModelConfig("ialmob_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.surface.surfaceInterface = {"Silicon_1", "Oxide_1"};
    mobility.slotIalMobility.electron.alpha_sr = 5e-22;
    auto impact = impactIonizationModelConfig("selberherr");
    impact.generation = "current_density";
    impact.currentApproximation = "grad_qf";
    impact.drivingForce = "quasi_fermi_gradient";
    impact.electronA = impact.holeA = 1e8;
    impact.electronB = impact.holeB = 1;
    SECTION("edge source") {}
    SECTION("triangle source requests local_ad and uses complete surface finite differences") {
        impact.currentApproximation = "cell_reconstructed";
        impact.cellReconstructedMidpointDensity = "gss_logistic";
        impact.quasiFermiGradientDiscretization = "cell_gradient";
        impact.sourceMappingMode = "triangle_gss_gradqf_truncated";
        impact.sourceJacobianMode = "local_ad";
    }
    SECTION("element-edge SG GSS-Laux source retains full IALMob dependencies") {
        impact.currentApproximation = "element_edge_sg_gss_laux";
        impact.cellReconstructedMidpointDensity = "bernoulli";
        impact.quasiFermiGradientDiscretization = "cell_gradient";
        impact.sourceMappingMode = "element_vertex_box_measure";
        impact.sourceJacobianMode = "local_ad";
    }
    CoupledDDAssembler coupled(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{}, impact);
    CoupledDDAssembler baseline(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), BandgapNarrowingConfig{});
    CoupledDDState state;
    state.psi = (VectorXd(6) << .01, .04, .18, .25, .34, .43).finished();
    state.phin = (VectorXd(6) << -.15, -.12, -.06, -.04, 0, 0).finished();
    state.phip = (VectorXd(6) << .25, .27, .38, .42, 0, 0).finished();
    const VectorXd x = coupled.pack(state);
    const auto terms = coupled.carrierContinuityTermDiagnostics(x, {});
    // These two vertices belong only to oxide, even though their triangles
    // share the silicon interface vertices with finite carrier populations.
    for (Index node : {Index{4}, Index{5}}) {
        CHECK(terms[node].impactCombinedSource == 0.0);
        CHECK_FALSE(terms[node].electronContinuityActive);
        CHECK_FALSE(terms[node].holeContinuityActive);
    }
    const Eigen::MatrixXd jacobian = Eigen::MatrixXd(coupled.assembleJacobian(x, {}) -
        baseline.assembleJacobian(x, {}));
    REQUIRE(jacobian.norm() > 1.0);
    for (Real h : {1e-6, 1e-7}) {
        Eigen::MatrixXd reference(x.size(), x.size());
        for (int column = 0; column < x.size(); ++column) {
            VectorXd plus = x, minus = x;
            plus(column) += h; minus(column) -= h;
            reference.col(column) = ((coupled.residual(plus, {}) - baseline.residual(plus, {})) -
                (coupled.residual(minus, {}) - baseline.residual(minus, {}))) / (2 * h);
        }
        const Real error = (jacobian - reference).norm() / reference.norm();
        CAPTURE(h, error);
        CHECK(error < 2e-5);
    }
}


TEST_CASE("CoupledDDAssembler: Slotboom BGN uses total impurity at compensated nodes",
          "[newton][coupled][bgn][doping]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(4, 1.0e23, 1.0e23);

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationModelConfig({"none"}),
        bandgapNarrowingConfig("slotboom"));

    const Material& si = matdb.getMaterial("Si");
    const SlotboomBandgapNarrowing bgn(bandgapNarrowingConfig("slotboom"));
    const Real expected = effectiveIntrinsicDensity(
        si.ni,
        constants::Vt_300,
        bgn.deltaEg(doping.totalImpurity(4), 0.0, 0.0));

    REQUIRE(doping.netDoping(4) == Catch::Approx(0.0));
    REQUIRE(expected > si.ni);
    REQUIRE(assembler.intrinsicDensity().at(4) == Catch::Approx(expected));
}

TEST_CASE("CoupledDDAssembler: Bennett Wilson keeps compensated doping in ni",
          "[newton][coupled][bgn][bennett][doping]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(4, 5e25, 5e25);
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        MobilityModelConfig{}, recombinationModelConfig({"none"}),
        bandgapNarrowingConfig("bennett_wilson"));
    const Real ni = matdb.getMaterial("Si").ni;
    CHECK(doping.netDoping(4) == 0.0);
    CHECK(assembler.intrinsicDensity().at(4) ==
          Catch::Approx(ni * std::exp(0.08160036080352656 / (2 * constants::Vt_300)))
              .epsilon(1e-12));
    CHECK(assembler.intrinsicDensity().at(0) == Catch::Approx(ni));
}


TEST_CASE("CoupledDDAssembler: scaled state residual and Jacobian are consistent",
          "[newton][coupled][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    UnitScalingSystem::AutoInputs inputs =
        UnitScalingSystem::autoInputsFrom(mesh, doping, matdb, 1.0e16);
    const UnitScalingSystem sc = UnitScalingSystem::fromInputs(
        300.0, constants::eps0 * 11.7, inputs);

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = sc.V0();
    scaling.C0 = sc.C0();
    scaling.mu0 = sc.mu0();
    scaling.D0 = sc.D0();
    scaling.L0 = sc.L0();
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;

    CoupledDDAssembler assembler(
        mesh,
        matdb,
        doping,
        constants::Vt_300,
        MobilityModelConfig{},
        recombinationModelConfig({"none"}),
        BandgapNarrowingConfig{},
        ImpactIonizationModelConfig{},
        {},
        {},
        scaling);

    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(N, -0.04, 0.05) / scaling.V0;
    state.phin = VectorXd::LinSpaced(N, 0.01, -0.015) / scaling.V0;
    state.phip = VectorXd::LinSpaced(N, -0.02, 0.012) / scaling.V0;
    const VectorXd x = assembler.pack(state);

    CoupledDDBoundaryConditions bcs;
    bcs.psi[0] = state.psi(0);
    bcs.phin[0] = state.phin(0);
    bcs.phip[0] = state.phip(0);
    bcs.psi[2] = state.psi(2);
    bcs.phin[2] = state.phin(2);
    bcs.phip[2] = state.phip(2);

    const VectorXd r = assembler.residual(x, bcs);
    REQUIRE(r.allFinite());
    REQUIRE(r.norm() < 1.0e8);

    const SparseMatrixd Ja = assembler.assembleJacobian(x, bcs);
    const SparseMatrixd Jfd = assembler.finiteDifferenceJacobian(x, bcs, 1.0e-7);
    const Eigen::MatrixXd diff = Eigen::MatrixXd(Ja - Jfd);
    const Eigen::MatrixXd ref = Eigen::MatrixXd(Jfd);
    const Real rel = diff.norm() / std::max<Real>(1.0, ref.norm());
    REQUIRE(rel < 1.0e-8);
}


TEST_CASE("NewtonSolver: evaluateStep reports one physical Newton correction", "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonStepEvaluation step = solver.evaluateStep(state);

    REQUIRE(step.residual.raw.size() == 3 * N);
    REQUIRE(step.deltaPsi.size() == N);
    REQUIRE(step.deltaPhin.size() == N);
    REQUIRE(step.deltaPhip.size() == N);
    REQUIRE(step.trialSolution.psi.size() == N);
    REQUIRE(step.stepNorm > 0.0);
    REQUIRE(step.rawStepNorm > 0.0);
    REQUIRE(step.trialSolution.psi(0) ==
            Catch::Approx(state.psi(0) + step.deltaPsi(0)));
    REQUIRE(step.trialSolution.phin(1) ==
            Catch::Approx(state.phin(1) + step.deltaPhin(1)));
    REQUIRE(step.trialSolution.phip(2) ==
            Catch::Approx(state.phip(2) + step.deltaPhip(2)));
    REQUIRE(step.trialResidual.blockNorms.combined < step.residual.blockNorms.combined);

    // Exercise the same optional linear controls used by production Newton.
    cfg.continuityRowScaling.enabled = true;
    cfg.linearEquilibration.mode = "l2_row_column";
    cfg.linearRefinementIterations = 3;
    cfg.exactDirichletUpdates = true;
    NewtonSolver conditioned(mesh, matdb, doping, biases, cfg);
    const auto audited = conditioned.evaluateStep(state, 1e-6);
    REQUIRE(audited.rawLinearDefect.size() == 3 * N);
    REQUIRE(audited.rawLinearBackwardErrors.maxCoeff() < 1e-12);
    const auto change = audited.directionalAnalyticChange;
    const auto difference = audited.directionalFiniteDifferenceChange;
    CHECK((change - difference).norm() / std::max(change.norm(), difference.norm()) < 1e-5);
    CHECK(audited.rawDeltaPsi.allFinite());
    CHECK(audited.cappedLinearBackwardErrors.allFinite());
    CHECK_THROWS_AS(conditioned.evaluateStep(state, -1), std::invalid_argument);
    CHECK_THROWS_AS(conditioned.evaluateStep(state, std::numeric_limits<Real>::infinity()),
                    std::invalid_argument);
}


TEST_CASE("NewtonSolver: feedback substitutions share one Jacobian and preserve boundary rows",
          "[newton][diagnostics][feedback-substitution]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.warmStart = true;

    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    DDSolution replacement = equilibrium.solution;
    replacement.phin(4) += 0.01;
    replacement.phip(4) -= 0.015;
    replacement.n(4) *= 1.5;
    replacement.p(4) *= 0.75;

    const auto variants =
        solver.evaluateFeedbackSubstitutions(equilibrium.solution, replacement);
    REQUIRE(variants.size() == 8);
    REQUIRE(variants[0].variant == "baseline");
    REQUIRE(variants[1].variant == "electron_density_only");
    REQUIRE(variants[2].variant == "hole_density_only");
    REQUIRE(variants[3].variant == "density_only");
    REQUIRE(variants[4].variant == "electron_qfp_only");
    REQUIRE(variants[5].variant == "hole_qfp_only");
    REQUIRE(variants[6].variant == "qfp_only");
    REQUIRE(variants[7].variant == "density_qfp");
    REQUIRE_FALSE(variants[0].replacesDensity);
    REQUIRE_FALSE(variants[0].replacesQuasiFermi);
    REQUIRE(variants[1].replacesDensity);
    REQUIRE_FALSE(variants[1].replacesQuasiFermi);
    REQUIRE(variants[2].replacesDensity);
    REQUIRE_FALSE(variants[2].replacesQuasiFermi);
    REQUIRE(variants[4].replacesQuasiFermi);
    REQUIRE(variants[5].replacesQuasiFermi);
    REQUIRE(variants[7].replacesDensity);
    REQUIRE(variants[7].replacesQuasiFermi);

    const int N = static_cast<int>(mesh.numNodes());
    const std::vector<int> contactNodes = {0, 1, 2, 3};
    for (const auto& variant : variants) {
        REQUIRE(variant.residual.raw.size() == 3 * N);
        REQUIRE(variant.desiredResidual.size() == 3 * N);
        REQUIRE(variant.carrierTerms.size() == static_cast<std::size_t>(N));
        REQUIRE(variant.deltaPsi.allFinite());
        REQUIRE(variant.deltaPhin.allFinite());
        REQUIRE(variant.deltaPhip.allFinite());
        REQUIRE(variant.carrierOnlyDeltaPhin.allFinite());
        REQUIRE(variant.carrierOnlyDeltaPhip.allFinite());
        REQUIRE((variant.desiredResidual - variants[0].desiredResidual).norm() ==
                Catch::Approx(0.0).margin(0.0));
        for (const int node : contactNodes) {
            REQUIRE(variant.residual.raw(node) == variants[0].residual.raw(node));
            REQUIRE(variant.residual.raw(N + node) ==
                    variants[0].residual.raw(N + node));
            REQUIRE(variant.residual.raw(2 * N + node) ==
                    variants[0].residual.raw(2 * N + node));
        }
        const auto& center = variant.carrierTerms[4];
        const Real electronSum = center.electronFlux
            + center.electronRecombination
            + center.electronImpact
            + center.electronGauge
            + center.electronBoundary;
        const Real holeSum = center.holeFlux
            + center.holeRecombination
            + center.holeImpact
            + center.holeGauge
            + center.holeBoundary;
        REQUIRE(electronSum ==
                Catch::Approx(variant.residual.raw(N + 4)).margin(1.0e-12));
        REQUIRE(holeSum ==
                Catch::Approx(variant.residual.raw(2 * N + 4)).margin(1.0e-12));
    }
    REQUIRE((variants[1].residual.raw - variants[0].residual.raw).norm() > 0.0);
    REQUIRE((variants[4].residual.raw - variants[0].residual.raw).norm() > 0.0);
}


TEST_CASE("NewtonSolver: Poisson-QFP cross-block decomposition closes to full Newton step",
          "[newton][diagnostics][poisson-qfp-cross-block]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.warmStart = true;

    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    DDSolution replacement = equilibrium.solution;
    replacement.phin(4) += 0.01;
    replacement.phip(4) -= 0.015;
    const auto evaluation =
        solver.evaluatePoissonQfpCrossBlockDecomposition(
            equilibrium.solution, replacement);
    const int N = static_cast<int>(mesh.numNodes());

    REQUIRE(evaluation.residual.raw.size() == 3 * N);
    REQUIRE(evaluation.jacobianPsiPsi.rows() == N);
    REQUIRE(evaluation.jacobianPsiPsi.cols() == N);
    REQUIRE(evaluation.jacobianPsiQfp.rows() == N);
    REQUIRE(evaluation.jacobianPsiQfp.cols() == 2 * N);
    REQUIRE(evaluation.jacobianQfpPsi.rows() == 2 * N);
    REQUIRE(evaluation.jacobianQfpPsi.cols() == N);
    REQUIRE(evaluation.jacobianQfpQfp.rows() == 2 * N);
    REQUIRE(evaluation.jacobianQfpQfp.cols() == 2 * N);
    REQUIRE(evaluation.effectiveSchurLoop.rows() == 2 * N);
    REQUIRE(evaluation.effectiveSchurLoop.cols() == 2 * N);
    REQUIRE(evaluation.loopComponents.size() == 3);
    REQUIRE(evaluation.jacobianPsiQfpNorm > 0.0);
    REQUIRE(evaluation.jacobianQfpPsiNorm > 0.0);

    REQUIRE(
        (evaluation.noPsiQfpDeltaPsi - evaluation.independentDeltaPsi).norm()
        == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(
        (evaluation.noQfpPsiDeltaPhin - evaluation.independentDeltaPhin).norm()
        == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(
        (evaluation.noQfpPsiDeltaPhip - evaluation.independentDeltaPhip).norm()
        == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(
        (evaluation.schurDeltaPsi - evaluation.fullRawDeltaPsi).norm()
        == Catch::Approx(0.0).margin(1.0e-10));
    REQUIRE(
        (evaluation.schurDeltaPhin - evaluation.fullRawDeltaPhin).norm()
        == Catch::Approx(0.0).margin(1.0e-10));
    REQUIRE(
        (evaluation.schurDeltaPhip - evaluation.fullRawDeltaPhip).norm()
        == Catch::Approx(0.0).margin(1.0e-10));
    REQUIRE(evaluation.fullLinearClosureNorm < 1.0e-8);
    REQUIRE(evaluation.schurRelativeClosure < 1.0e-10);
    REQUIRE(evaluation.loopComponentClosureNorm < 1.0e-8);
    REQUIRE(evaluation.psiQfpProduct.size() == N);
    REQUIRE(evaluation.qfpPsiProduct.size() == 2 * N);
    REQUIRE(evaluation.qfpFiniteDifferenceDirectionPhin.size() == N);
    REQUIRE(evaluation.psiFiniteDifferenceDirection.size() == N);
    REQUIRE(
        evaluation.psiQfpDirectionalDerivativeRelativeError < 1.0e-4);
    INFO("C analytic norm: "
         << evaluation.analyticQfpPsiDirectionalDerivative.norm());
    INFO("C finite-difference norm: "
         << evaluation.finiteDifferenceQfpPsiDirectionalDerivative.norm());
    INFO("C relative error: "
         << evaluation.qfpPsiDirectionalDerivativeRelativeError);
    REQUIRE(
        evaluation.qfpPsiDirectionalDerivativeRelativeError < 1.0e-4);
    REQUIRE(evaluation.jacobianPsiPsiCondition.numericalRank > 0);
    REQUIRE(evaluation.jacobianQfpQfpCondition.numericalRank > 0);
    REQUIRE(evaluation.schurCondition.numericalRank > 0);

    const auto withoutConditionEstimates =
        solver.evaluatePoissonQfpCrossBlockDecomposition(
            equilibrium.solution, replacement, false);
    REQUIRE(withoutConditionEstimates.schurRelativeClosure ==
            Catch::Approx(evaluation.schurRelativeClosure).margin(1.0e-14));
    REQUIRE(withoutConditionEstimates.jacobianPsiPsiCondition.numericalRank == 0);
    REQUIRE(withoutConditionEstimates.jacobianQfpQfpCondition.numericalRank == 0);
    REQUIRE(withoutConditionEstimates.schurCondition.numericalRank == 0);
}


TEST_CASE("NewtonSolver: evaluateDirectionalDerivative compares analytic and finite-difference Jv",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    DDSolution perturbation;
    perturbation.psi = VectorXd::Zero(N);
    perturbation.phin = VectorXd::Zero(N);
    perturbation.phip = VectorXd::Zero(N);
    perturbation.psi(4) = 0.5e-6;
    perturbation.phin(4) = -0.5e-6;

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonDirectionalDerivativeEvaluation jvp =
        solver.evaluateDirectionalDerivative(state, perturbation);

    REQUIRE(jvp.residual.raw.size() == 3 * N);
    REQUIRE(jvp.analyticJv.size() == 3 * N);
    REQUIRE(jvp.finiteDifferenceJv.size() == 3 * N);
    REQUIRE(jvp.perturbationPsi.size() == N);
    REQUIRE(jvp.perturbationPhin.size() == N);
    REQUIRE(jvp.perturbationPhip.size() == N);
    REQUIRE(jvp.analyticJv.norm() > 0.0);
    REQUIRE(jvp.finiteDifferenceJv.norm() > 0.0);
    REQUIRE(jvp.relativeError < 1.0e-6);
    REQUIRE(jvp.perturbationPsi(4) == Catch::Approx(0.5e-6));
    REQUIRE(jvp.perturbationPhin(4) == Catch::Approx(-0.5e-6));

    cfg.quasiFermiReference = "contact_majority";
    NewtonSolver referencedSolver(mesh, matdb, doping, biases, cfg);
    const NewtonDirectionalDerivativeEvaluation referencedJvp =
        referencedSolver.evaluateDirectionalDerivative(state, perturbation);
    REQUIRE(referencedJvp.perturbationNorm ==
            Catch::Approx(jvp.perturbationNorm).epsilon(1.0e-12));
    REQUIRE((referencedJvp.analyticJv - jvp.analyticJv).norm() <
            1.0e-11 * std::max<Real>(1.0, jvp.analyticJv.norm()));
    REQUIRE((referencedJvp.finiteDifferenceJv - jvp.finiteDifferenceJv).norm() <
            1.0e-8 * std::max<Real>(1.0, jvp.finiteDifferenceJv.norm()));
}


TEST_CASE("NewtonSolver: constant-field contact HFS Jacobian uses limited mobility",
          "[newton][diagnostics][mobility][contact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant_field";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.mobility.contactElectricFieldFallback = true;
    cfg.mobility.electronField.saturationVelocity = 1.0e4;
    cfg.mobility.holeField.saturationVelocity = 1.0e4;

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::LinSpaced(N, -0.2, 0.2);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    DDSolution perturbation;
    perturbation.psi = VectorXd::Zero(N);
    perturbation.phin = VectorXd::Zero(N);
    perturbation.phip = VectorXd::Zero(N);
    perturbation.phin(4) = 1.0e-7;

    NewtonSolver solver(
        mesh, matdb, doping,
        {{"anode", -0.1}, {"cathode", 0.0}}, cfg);
    const NewtonDirectionalDerivativeEvaluation jvp =
        solver.evaluateDirectionalDerivative(state, perturbation);

    INFO("analytic norm: " << jvp.analyticNorm);
    INFO("finite-difference norm: " << jvp.finiteDifferenceNorm);
    INFO("relative error: " << jvp.relativeError);
    REQUIRE(jvp.finiteDifferenceNorm > 0.0);
    REQUIRE(jvp.relativeError < 1.0e-6);
}


TEST_CASE("NewtonSolver: Fermi contact HFS honors frozen field Jacobian",
          "[newton][diagnostics][mobility][contact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.carrierStatistics.model = "fermi_dirac";
    cfg.mobility.model = "constant_field";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.mobility.contactElectricFieldFallback = true;
    cfg.mobility.electronField.saturationVelocity = 1.0e4;
    cfg.mobility.holeField.saturationVelocity = 1.0e4;

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::LinSpaced(N, -0.2, 0.2);
    state.phin = VectorXd::LinSpaced(N, -0.03, 0.02);
    state.phip = VectorXd::LinSpaced(N, 0.025, -0.015);

    DDSolution perturbation;
    perturbation.psi = VectorXd::Zero(N);
    perturbation.phin = VectorXd::Zero(N);
    perturbation.phip = VectorXd::Zero(N);
    perturbation.psi(4) = 1.0e-7;

    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1}, {"cathode", 0.0}};
    NewtonSolver liveSolver(mesh, matdb, doping, biases, cfg);
    const NewtonDirectionalDerivativeEvaluation live =
        liveSolver.evaluateDirectionalDerivative(state, perturbation);

    cfg.mobility.jacobianFieldDerivatives = false;
    NewtonSolver frozenSolver(mesh, matdb, doping, biases, cfg);
    const NewtonDirectionalDerivativeEvaluation frozen =
        frozenSolver.evaluateDirectionalDerivative(state, perturbation);

    REQUIRE((live.finiteDifferenceJv - frozen.finiteDifferenceJv).norm() ==
            Catch::Approx(0.0).margin(1.0e-12));
    REQUIRE((live.analyticJv - frozen.analyticJv).norm() > 1.0e-12);
    REQUIRE(live.relativeError < 1.0e-10);
    REQUIRE(live.relativeError < frozen.relativeError);

    // Match the differentiated residual to the intentionally lagged Jacobian.
    // Both retain the same nonlinear base residual and Jacobian; only the
    // diagnostic perturbations hold transport mobility fixed.
    const auto matched =
        frozenSolver.evaluateDirectionalDerivative(state, perturbation, true);
    REQUIRE((matched.residual.raw - frozen.residual.raw).norm() == 0.0);
    REQUIRE((matched.analyticJv - frozen.analyticJv).norm() == 0.0);
    REQUIRE(matched.absoluteError / matched.finiteDifferenceNorm < 1.0e-5);
    REQUIRE(matched.absoluteError < frozen.absoluteError);
    REQUIRE_THROWS_AS(
        liveSolver.evaluateDirectionalDerivative(state, perturbation, true),
        std::invalid_argument);

    perturbation.psi.setZero();
    perturbation.phin(4) = 1.0e-7;
    const auto matchedCarrier =
        frozenSolver.evaluateDirectionalDerivative(state, perturbation, true);
    REQUIRE(matchedCarrier.absoluteError / matchedCarrier.finiteDifferenceNorm < 1.0e-5);
}


TEST_CASE("NewtonSolver: edge QF HFS feedback resolves narrow mobility transitions",
          "[newton][diagnostics][mobility][hfs-chain-rule]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    const DopingModel doping = makePNDoping(mesh);
    const int N = static_cast<int>(mesh.numNodes());
    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.carrierStatistics.model = "fermi_dirac";
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant_field";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    // An intentionally narrow HFS transition makes the production whole-flux
    // 1e-6 V secant distinguishable from an independent local derivative.
    cfg.mobility.electronField.saturationVelocity = 0.1;
    cfg.mobility.holeField.saturationVelocity = 0.1;
    cfg.mobility.contactElectricFieldFallback = false;
    for (Real sign : {-1.0, 1.0}) {
        DDSolution state;
        state.psi = VectorXd::Zero(N);
        state.phin = VectorXd::Zero(N);
        state.phip = VectorXd::Zero(N);
        state.phin(4) = sign * 2.0e-7;
        state.phip(4) = -sign * 2.0e-7;
        NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
        for (int carrier : {1, 2}) {
            for (Real amplitude : {1.0e-9, 1.0e-10}) {
                DDSolution direction;
                direction.psi = VectorXd::Zero(N);
                direction.phin = VectorXd::Zero(N);
                direction.phip = VectorXd::Zero(N);
                (carrier == 1 ? direction.phin : direction.phip)(4) = amplitude;
                const auto evaluation =
                    solver.evaluateDirectionalDerivative(state, direction);
                const VectorXd analytic = evaluation.analyticJv.segment(carrier * N, N);
                const VectorXd numeric = evaluation.finiteDifferenceJv.segment(carrier * N, N);
                REQUIRE(numeric.norm() > 0.0);
                INFO("carrier=" << carrier << " sign=" << sign
                     << " h=" << amplitude);
                REQUIRE((analytic - numeric).norm() / numeric.norm() < 2.0e-6);
            }
        }
    }
}


TEST_CASE("NewtonSolver: evaluateJacobianBlockAudit reports finite block rows",
          "[newton][diagnostics][coupled]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"srh"};
    cfg.warmStart = true;
    cfg.impactIonization.model = "van_overstraeten";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "density_gradient";

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::LinSpaced(N, -0.015, 0.015);
    state.phip = VectorXd::LinSpaced(N, 0.012, -0.012);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(state, 1.0e-7);
    const auto hasBlock = [&](const std::string& name) {
        return std::any_of(rows.begin(), rows.end(), [&](const auto& row) {
            return row.block == name &&
                   std::isfinite(row.analyticNorm) &&
                   std::isfinite(row.fdNorm) &&
                   std::isfinite(row.diffNorm) &&
                   std::isfinite(row.relDiff) &&
                   std::isfinite(row.analyticPsiColumnNorm) &&
                   std::isfinite(row.fdPsiColumnNorm) &&
                   std::isfinite(row.diffPsiColumnNorm) &&
                   std::isfinite(row.relPsiColumnDiff) &&
                   std::isfinite(row.analyticPhinColumnNorm) &&
                   std::isfinite(row.fdPhinColumnNorm) &&
                   std::isfinite(row.diffPhinColumnNorm) &&
                   std::isfinite(row.relPhinColumnDiff) &&
                   std::isfinite(row.analyticPhipColumnNorm) &&
                   std::isfinite(row.fdPhipColumnNorm) &&
                   std::isfinite(row.diffPhipColumnNorm) &&
                   std::isfinite(row.relPhipColumnDiff);
        });
    };

    REQUIRE(hasBlock("poisson"));
    REQUIRE(hasBlock("transport"));
    REQUIRE(hasBlock("srh_auger"));
    REQUIRE(hasBlock("sg_avalanche"));
    REQUIRE(hasBlock("dirichlet_or_gauge"));
}


TEST_CASE("NewtonSolver: evaluateJacobianBlockAudit can restrict expensive block rows",
          "[newton][diagnostics][coupled]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"srh"};
    cfg.warmStart = true;
    cfg.impactIonization.model = "van_overstraeten";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "density_gradient";

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::LinSpaced(N, -0.015, 0.015);
    state.phip = VectorXd::LinSpaced(N, 0.012, -0.012);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().block == "sg_avalanche");
    REQUIRE(std::isfinite(rows.front().analyticNorm));
    REQUIRE(std::isfinite(rows.front().fdNorm));
    REQUIRE(std::isfinite(rows.front().diffNorm));
    REQUIRE(std::isfinite(rows.front().relDiff));

    cfg.recombination = {"auger"};
    cfg.augerExcessProduct = "classical_np";
    cfg.carrierStatistics.model = "fermi_dirac";
    NewtonSolver sourceSolver(mesh, matdb, doping, biases, cfg);
    const auto sourceRows = sourceSolver.evaluateJacobianBlockAudit(
        state,
        1.0e-7,
        std::vector<std::string>{"srh_auger"},
        "double_symmetric",
        std::vector<Index>{4});
    REQUIRE(sourceRows.size() == 1);
    REQUIRE(sourceRows.front().block == "srh_auger");
    REQUIRE(sourceRows.front().analyticNorm > 0.);
    REQUIRE(sourceRows.front().relDiff < 1.0e-5);
    cfg.augerCn*=1e-12;cfg.augerCp*=1e-12;
    NewtonSolver weakSourceSolver(mesh,matdb,doping,biases,cfg);
    const auto weak=weakSourceSolver.evaluateJacobianBlockAudit(state,1e-7,{"srh_auger"},"double_symmetric",{4});
    REQUIRE(weak.front().analyticNorm>0.);
    CHECK(weak.front().relDiff<1e-5);
    // Selecting every node reproduces the full analytic audit; selecting one
    // node differentiates all three physical variables, including transport.
    const auto selected = sourceSolver.evaluateJacobianBlockAudit(
        state,1e-7,{"poisson","transport","dirichlet_or_gauge"},"double_symmetric",{4});
    REQUIRE(selected.size()==3);
    for (const auto& row:selected) {
        CHECK(std::isfinite(row.relDiff));
        CHECK(row.relDiff < 1e-5);
    }
    std::vector<Index> allNodes;
    for(int i=0;i<N;++i) allNodes.push_back(i);
    const auto full=sourceSolver.evaluateJacobianBlockAudit(state,1e-7,{"transport"});
    const auto all=sourceSolver.evaluateJacobianBlockAudit(state,1e-7,{"transport"},"double_symmetric",allNodes);
    CHECK(all.front().analyticNorm==Catch::Approx(full.front().analyticNorm).epsilon(1e-14));
}



TEST_CASE("NewtonSolver: element-edge avalanche block audit is independently source-only",
          "[newton][diagnostics][impact][element_edge]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "element_edge_sg_gss_laux";
    cfg.impactIonization.sourceMappingMode = "element_vertex_box_measure";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    state.psi = (VectorXd(5) << 0.05, -0.30, -0.75, -0.10, -0.42).finished();
    state.phin = (VectorXd(5) << 0.02, -0.65, -1.10, -0.08, -0.27).finished();
    state.phip = (VectorXd(5) << -0.15, -0.35, -0.82, -0.60, -0.24).finished();

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto sourceRows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});
    const auto branchResolvedRows = solver.evaluateJacobianBlockAudit(
        state,
        1.0e-15,
        std::vector<std::string>{"sg_avalanche"},
        "multiprecision_branch_resolved");
    const auto transportRows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"transport"});

    REQUIRE(sourceRows.size() == 1);
    REQUIRE(branchResolvedRows.size() == 1);
    REQUIRE(transportRows.size() == 1);
    REQUIRE(sourceRows.front().analyticNorm > 0.0);
    REQUIRE(sourceRows.front().fdNorm > 0.0);
    REQUIRE(sourceRows.front().relDiff <= 1.0e-8);
    REQUIRE(sourceRows.front().analyticElectronPhinNorm > 0.0);
    REQUIRE(sourceRows.front().analyticElectronPhipNorm > 0.0);
    REQUIRE(sourceRows.front().analyticHolePhinNorm > 0.0);
    REQUIRE(sourceRows.front().analyticHolePhipNorm > 0.0);
    REQUIRE(sourceRows.front().relElectronPhinDiff <= 5.0e-5);
    REQUIRE(sourceRows.front().relElectronPhipDiff <= 5.0e-5);
    REQUIRE(sourceRows.front().relHolePhinDiff <= 5.0e-5);
    REQUIRE(sourceRows.front().relHolePhipDiff <= 5.0e-5);
    REQUIRE(branchResolvedRows.front().relDiff <= 1.0e-8);
    REQUIRE_FALSE(sourceRows.front().configurationFingerprint.empty());
    REQUIRE_FALSE(sourceRows.front().activeBranchFingerprint.empty());
    REQUIRE(
        branchResolvedRows.front().configurationFingerprint ==
        sourceRows.front().configurationFingerprint);
    REQUIRE(
        branchResolvedRows.front().activeBranchFingerprint ==
        sourceRows.front().activeBranchFingerprint);
    REQUIRE(sourceRows.front().analyticNorm != Catch::Approx(transportRows.front().analyticNorm));
    REQUIRE(sourceRows.front().fdNorm != Catch::Approx(transportRows.front().fdNorm));
}

TEST_CASE("NewtonSolver: cell-reconstructed SG avalanche Jacobian matches midpoint residual",
          "[newton][diagnostics][impact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "cell_reconstructed";
    cfg.impactIonization.sourceVolumePolicy = "edge_box";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, 0.0, -0.8);
    state.phin = VectorXd::LinSpaced(N, 0.0, -1.4);
    state.phip = VectorXd::LinSpaced(N, -0.2, -0.9);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().block == "sg_avalanche");
    REQUIRE(rows.front().fdNorm > 0.0);
    REQUIRE(rows.front().analyticNorm > 0.0);
    REQUIRE(rows.front().relDiff < 5.0e-3);
}


TEST_CASE("NewtonSolver: triangle GSS local-AD Jacobian matches the nine-column cell residual",
          "[newton][diagnostics][impact][triangle_gss]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "cell_reconstructed";
    cfg.impactIonization.currentMagnitudeMode = "edge_scalar_abs";
    cfg.impactIonization.cellReconstructedMidpointDensity = "gss_logistic";
    cfg.impactIonization.quasiFermiGradientDiscretization = "cell_gradient";
    cfg.impactIonization.sourceVolumePolicy = "genius_truncated";
    cfg.impactIonization.sourceVolumeFactor = 0.0;
    cfg.impactIonization.sourceGeometryScale = 1.0;
    cfg.impactIonization.edgeSourcePartition = "symmetric";
    cfg.impactIonization.sourceMappingMode = "triangle_gss_gradqf_truncated";
    cfg.impactIonization.sourceJacobianMode = "local_ad";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    state.psi = (VectorXd(5) << 0.05, -0.30, -0.75, -0.10, -0.42).finished();
    state.phin = (VectorXd(5) << 0.02, -0.65, -1.10, -0.08, -0.27).finished();
    state.phip = (VectorXd(5) << -0.15, -0.35, -0.82, -0.60, -0.24).finished();

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().block == "sg_avalanche");
    REQUIRE(rows.front().fdNorm > 0.0);
    REQUIRE(rows.front().analyticNorm > 0.0);
    REQUIRE(rows.front().relDiff < 2.0e-5);
}


TEST_CASE("NewtonSolver: frozen triangle GSS avalanche Jacobian keeps only the residual",
          "[newton][diagnostics][impact][triangle_gss]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "cell_reconstructed";
    cfg.impactIonization.currentMagnitudeMode = "edge_scalar_abs";
    cfg.impactIonization.cellReconstructedMidpointDensity = "gss_logistic";
    cfg.impactIonization.quasiFermiGradientDiscretization = "cell_gradient";
    cfg.impactIonization.sourceVolumePolicy = "genius_truncated";
    cfg.impactIonization.sourceVolumeFactor = 0.0;
    cfg.impactIonization.sourceGeometryScale = 1.0;
    cfg.impactIonization.edgeSourcePartition = "symmetric";
    cfg.impactIonization.sourceMappingMode = "triangle_gss_gradqf_truncated";
    cfg.impactIonization.sourceJacobianMode = "frozen";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    state.psi = (VectorXd(5) << 0.05, -0.30, -0.75, -0.10, -0.42).finished();
    state.phin = (VectorXd(5) << 0.02, -0.65, -1.10, -0.08, -0.27).finished();
    state.phip = (VectorXd(5) << -0.15, -0.35, -0.82, -0.60, -0.24).finished();

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().fdNorm > 0.0);
    REQUIRE(rows.front().analyticNorm == Catch::Approx(0.0).margin(1.0e-30));
}


TEST_CASE("NewtonSolver: arithmetic cell-reconstructed SG avalanche Jacobian matches residual",
          "[newton][diagnostics][impact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "cell_reconstructed";
    cfg.impactIonization.cellReconstructedMidpointDensity = "arithmetic";
    cfg.impactIonization.sourceVolumePolicy = "edge_box";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, 0.0, -0.8);
    state.phin = VectorXd::LinSpaced(N, 0.0, -1.4);
    state.phip = VectorXd::LinSpaced(N, -0.2, -0.9);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto rows = solver.evaluateJacobianBlockAudit(
        state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().block == "sg_avalanche");
    REQUIRE(rows.front().fdNorm > 0.0);
    REQUIRE(rows.front().analyticNorm > 0.0);
    REQUIRE(rows.front().relDiff < 5.0e-3);
}


TEST_CASE("NewtonSolver: conserved-total-current SG avalanche Jacobian matches residual",
          "[newton][diagnostics][impact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.mobility.model = "constant";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.model = "selberherr";
    cfg.impactIonization.drivingForce = "quasi_fermi_gradient";
    cfg.impactIonization.generation = "current_density";
    cfg.impactIonization.currentApproximation = "conserved_total_current";
    cfg.impactIonization.sourceVolumePolicy = "edge_box";
    cfg.impactIonization.electronA = 1.0;
    cfg.impactIonization.electronB = 1.0e-30;
    cfg.impactIonization.holeA = 1.0;
    cfg.impactIonization.holeB = 1.0e-30;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, 0.0, -0.8);
    state.phin = VectorXd::LinSpaced(N, 0.0, -1.4);
    state.phip = VectorXd::LinSpaced(N, -0.2, -0.9);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    PerformanceProfiler profiler({true, "unused.json"});
    const auto rows = [&] {
        ActivePerformanceProfilerScope active(&profiler);
        return solver.evaluateJacobianBlockAudit(
            state, 1.0e-7, std::vector<std::string>{"sg_avalanche"});
    }();

    REQUIRE(rows.size() == 1);
    REQUIRE(rows.front().block == "sg_avalanche");
    REQUIRE(rows.front().fdNorm > 0.0);
    REQUIRE(rows.front().analyticNorm > 0.0);
    REQUIRE(rows.front().relDiff < 5.0e-3);
    REQUIRE(profiler.toJson().at("counters").at(
        "jacobian.edge_avalanche_carrier_side_reuses") == 0);
}


TEST_CASE("NewtonSolver: evaluateBlockStep freezes complementary unknown blocks",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonBlockStepEvaluation poisson =
        solver.evaluateBlockStep(state, "poisson_only");
    const NewtonBlockStepEvaluation carriers =
        solver.evaluateBlockStep(state, "carrier_only");

    REQUIRE(poisson.mode == "poisson_only");
    REQUIRE(carriers.mode == "carrier_only");
    REQUIRE(poisson.residual.raw.size() == 3 * N);
    REQUIRE(carriers.residual.raw.size() == 3 * N);
    REQUIRE(poisson.deltaPsi.size() == N);
    REQUIRE(carriers.deltaPhin.size() == N);
    REQUIRE(poisson.deltaPsi.norm() > 0.0);
    REQUIRE(poisson.deltaPhin.norm() == Catch::Approx(0.0));
    REQUIRE(poisson.deltaPhip.norm() == Catch::Approx(0.0));
    REQUIRE(carriers.deltaPsi.norm() == Catch::Approx(0.0));
    REQUIRE(carriers.deltaPhin.norm() + carriers.deltaPhip.norm() > 0.0);
    REQUIRE(poisson.trialSolution.psi(0) ==
            Catch::Approx(state.psi(0) + poisson.deltaPsi(0)));
    REQUIRE(carriers.trialSolution.phin(1) ==
            Catch::Approx(state.phin(1) + carriers.deltaPhin(1)));
}

TEST_CASE("Fermi local carrier diagnostic preserves complementary fields and damping",
          "[newton][local_carrier]")
{
    auto mesh=makePNMesh(); MaterialDatabase matdb; auto doping=makePNDoping(mesh);
    NewtonConfig cfg; cfg.inputScaling.mode=UnitScalingMode::UnitScaling;
    cfg.carrierStatistics.model="fermi_dirac"; cfg.recombination={"none"};
    const int N=static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi=VectorXd::LinSpaced(N,-.02,.02);
    state.phin=VectorXd::Constant(N,-.01);state.phip=VectorXd::LinSpaced(N,-.03,.04);
    NewtonSolver solver(mesh,matdb,doping,{{"anode",-.1},{"cathode",0.}},cfg);
    // Find a noncontact active hole row, independent of mesh node numbering.
    int node=-1;
    for(int k=0;k<N;++k) {
        try { (void)solver.evaluateBlockStep(state,"carrier_local",1.,{N+k});node=k;break; }
        catch(const std::invalid_argument&) {}
    }
    REQUIRE(node>=0);
    const auto full=solver.evaluateBlockStep(state,"carrier_local",1.,{N+node});
    const auto half=solver.evaluateBlockStep(state,"carrier_local",.5,{N+node});
    CHECK(full.deltaPsi.norm()==0.);CHECK(full.deltaPhin.norm()==0.);
    REQUIRE(full.deltaPhip[node]!=0.);
    CHECK(half.deltaPhip[node]==Catch::Approx(.5*full.deltaPhip[node]));
    CHECK(half.trialSolution.psi.isApprox(state.psi,1e-14));
    for(int k=0;k<N;++k) if(k!=node) CHECK(half.deltaPhip[k]==0.);
    CHECK(half.trialSolution.p.allFinite());
    CHECK_THROWS(solver.evaluateBlockStep(state,"carrier_local",.5,{N+node,N+node}));
    CHECK_THROWS(solver.evaluateBlockStep(state,"carrier_local",.5,{-1}));
    CHECK_THROWS(solver.evaluateBlockStep(state,"carrier_local",0.,{N+node}));
}


TEST_CASE("NewtonSolver: density candidate solves fixed-field linear carrier transport",
          "[newton][carrier_density_candidate]")
{
    DeviceMesh mesh=makePNMesh();MaterialDatabase matdb;auto doping=makePNDoping(mesh);
    NewtonConfig cfg;cfg.recombination={"none"};cfg.warmStart=true;
    const std::unordered_map<std::string,Real> biases={{"anode",0.},{"cathode",0.}};
    const int N=static_cast<int>(mesh.numNodes());DDSolution state;
    state.psi=VectorXd::LinSpaced(N,-.02,.02);
    state.phin=VectorXd::Constant(N,-.02);state.phip=VectorXd::Constant(N,.02);
    for (const auto& contact:mesh.contacts()) for(Index node:contact.node_ids) {
        state.phin[node]=0.;state.phip[node]=0.;
    }
    NewtonSolver solver(mesh,matdb,doping,biases,cfg);
    const auto step=solver.evaluateBlockStep(state,"carrier_density");
    CHECK(step.deltaPsi.norm()==0.);
    CHECK(step.trialSolution.n.minCoeff()>0.);CHECK(step.trialSolution.p.minCoeff()>0.);
    // With fixed mobility and no source, the continuity equations are linear
    // in density. An admissible density Newton candidate solves them directly.
    CHECK(step.trialResidual.raw.tail(2*N).norm()<1e-8*step.residual.raw.tail(2*N).norm());
    DDSolution far=state;
    far.phin=VectorXd::Constant(N,-.25);far.phip=VectorXd::Constant(N,.25);
    for(const auto& contact:mesh.contacts()) for(Index node:contact.node_ids) {
        far.phin[node]=0.;far.phip[node]=0.;
    }
    const auto limited=solver.evaluateBlockStep(far,"carrier_density");
    CHECK(limited.trialSolution.n.minCoeff()>0.);CHECK(limited.trialSolution.p.minCoeff()>0.);
    CHECK(limited.trialResidual.raw.tail(2*N).norm()<.5*limited.residual.raw.tail(2*N).norm());
    far.phin[mesh.contacts().front().node_ids.front()]=.01;
    CHECK_THROWS(solver.evaluateBlockStep(far,"carrier_density"));
    cfg.carrierStatistics.model="fermi_dirac";
    CHECK_THROWS(NewtonSolver(mesh,matdb,doping,biases,cfg).evaluateBlockStep(state,"carrier_density"));
}

TEST_CASE("NewtonSolver: builds a Poisson-block initialized cold state",
          "[newton][poisson_block_initialization]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    std::unordered_map<std::string, Real> biases = {
        {"anode", -1.0e-14},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.maxUpdate = 0.0;

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);

    const auto init = solver.buildPoissonBlockInitialization();
    const auto coldResidual = solver.evaluateResidual(init.coldInitial);
    const auto poissonResidual = solver.evaluateResidual(init.poissonBlockInitial);

    REQUIRE(init.coldInitial.psi.size() == init.poissonBlockInitial.psi.size());
    REQUIRE(init.rawStepNorm > 0.0);
    REQUIRE(poissonResidual.blockNorms.psi < coldResidual.blockNorms.psi);
    REQUIRE(poissonResidual.blockNorms.phin ==
            Catch::Approx(coldResidual.blockNorms.phin));
    REQUIRE(poissonResidual.blockNorms.phip ==
            Catch::Approx(coldResidual.blockNorms.phip));
}


TEST_CASE("NewtonSolver: ABA Poisson solve reconstructs contact-basin QFs",
          "[newton][poisson_only][aba]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.maxIter = 100;
    cfg.reltol = 1.0e-8;
    cfg.abstol = 1.0e-8;

    const std::unordered_map<std::string, Real> equilibriumBiases = {
        {"anode", 0.0}, {"cathode", 0.0}};
    const NewtonResult equilibrium = runNewton(
        mesh, matdb, doping, equilibriumBiases, cfg);
    REQUIRE(equilibrium.converged);

    const std::unordered_map<std::string, Real> biasedContacts = {
        {"anode", -0.05}, {"cathode", 0.0}};
    const NewtonResult aba = runNewtonPoissonOnly(
        mesh, matdb, doping, biasedContacts, equilibrium.solution, cfg);
    REQUIRE(aba.converged);
    REQUIRE(aba.convergenceReason.find("poisson_only") != std::string::npos);

    // Node 4 is the sole interior node. Its carrier state is recomputed from
    // the nearest majority-carrier contact basins, while both contact QFs are
    // still projected exactly.
    REQUIRE(aba.solution.n(4) > 0.0);
    REQUIRE(aba.solution.p(4) > 0.0);
    REQUIRE(aba.solution.phin(0) == Catch::Approx(-0.05));
    REQUIRE(aba.solution.phip(0) == Catch::Approx(-0.05));
    REQUIRE((aba.solution.psi - equilibrium.solution.psi).norm() > 0.0);
}


TEST_CASE("NewtonSolver: Poisson-only correction can preserve imported quasi-Fermi fields",
          "[newton][poisson_only][restart]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.maxIter = 100;
    cfg.reltol = 1.0e-8;
    cfg.abstol = 1.0e-8;

    const std::unordered_map<std::string, Real> equilibriumBiases = {
        {"anode", 0.0}, {"cathode", 0.0}};
    const NewtonResult equilibrium = runNewton(
        mesh, matdb, doping, equilibriumBiases, cfg);
    REQUIRE(equilibrium.converged);

    DDSolution imported = equilibrium.solution;
    imported.phin(4) = 0.0123;
    imported.phip(4) = -0.0045;
    cfg.poissonOnlyQuasiFermiInitialization = "preserve_initial";
    const std::unordered_map<std::string, Real> biasedContacts = {
        {"anode", -0.05}, {"cathode", 0.0}};
    const NewtonResult corrected = runNewtonPoissonOnly(
        mesh, matdb, doping, biasedContacts, imported, cfg);

    REQUIRE(corrected.converged);
    REQUIRE(corrected.solution.phin(4) == Catch::Approx(imported.phin(4)));
    REQUIRE(corrected.solution.phip(4) == Catch::Approx(imported.phip(4)));
    REQUIRE(corrected.solution.phin(0) == Catch::Approx(-0.05));
    REQUIRE(corrected.solution.phip(0) == Catch::Approx(-0.05));
}


TEST_CASE("NewtonSolver: Poisson initialization retains only requested restart coordinates",
          "[newton][poisson_only][restart][qf-reference][precision][scaling]")
{
    const auto mode = GENERATE(UnitScalingMode::LegacySI, UnitScalingMode::UnitScaling);
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{mode};
    cfg.quasiFermiReference = "contact_majority";
    cfg.maxIter = 0;
    cfg.abstol = 0.0;
    cfg.reltol = 0.0;
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.7}, {"cathode", 1.1}};
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(n);
    initial.phin = VectorXd::Constant(n, 1.1);
    initial.phip = VectorXd::Constant(n, -0.7);
    initial.n = VectorXd::Ones(n);
    initial.p = VectorXd::Ones(n);
    initial.phinIncrement = VectorXd::Zero(n);
    initial.phipIncrement = VectorXd::Zero(n);
    initial.electronQfReference = VectorXd::Constant(n, 1.1);
    initial.holeQfReference = VectorXd::Constant(n, -0.7);
    initial.phinIncrement(4) = 1.0e-22;
    initial.phipIncrement(4) = -2.0e-22;
    REQUIRE(initial.electronQuasiFermiAt(4) == initial.phin(4));
    REQUIRE(initial.holeQuasiFermiAt(4) == initial.phip(4));

    SECTION("preserve_initial retains both sub-ULP coordinates") {
        cfg.poissonOnlyQuasiFermiInitialization = "preserve_initial";
        const NewtonResult result = runNewtonPoissonOnly(
            mesh, matdb, doping, biases, initial, cfg);
        CHECK(result.solution.phinIncrement(4) / initial.phinIncrement(4) ==
              Catch::Approx(1.0));
        CHECK(result.solution.phipIncrement(4) / initial.phipIncrement(4) ==
              Catch::Approx(1.0));
        CHECK(result.solution.phin(1) == Catch::Approx(1.1));
        CHECK(result.solution.phip(0) == Catch::Approx(-0.7));
    }
    SECTION("contact_basin intentionally replaces saved coordinates") {
        cfg.poissonOnlyQuasiFermiInitialization = "contact_basin";
        const NewtonResult result = runNewtonPoissonOnly(
            mesh, matdb, doping, biases, initial, cfg);
        CHECK(result.solution.phinIncrement(4) == 0.0);
        CHECK(result.solution.phipIncrement(4) == 0.0);
        CHECK(result.solution.phin(4) == Catch::Approx(1.1));
        CHECK(result.solution.phip(4) == Catch::Approx(-0.7));
    }
}


TEST_CASE("NewtonSolver: arclength packing respects edited absolute QFs per carrier",
          "[newton][arclength][restart][qf-reference][precision][scaling]")
{
    const auto mode = GENERATE(UnitScalingMode::LegacySI, UnitScalingMode::UnitScaling);
    const bool editElectron = GENERATE(false, true);
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{mode};
    cfg.quasiFermiReference = "contact_majority";
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.7}, {"cathode", 1.1}};
    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(n);
    initial.phin = VectorXd::Constant(n, 1.1);
    initial.phip = VectorXd::Constant(n, -0.7);
    initial.phinIncrement = VectorXd::Zero(n);
    initial.phipIncrement = VectorXd::Zero(n);
    initial.electronQfReference = VectorXd::Constant(n, 1.1);
    initial.holeQfReference = VectorXd::Constant(n, -0.7);
    initial.phinIncrement(4) = 1.0e-22;
    initial.phipIncrement(4) = -2.0e-22;
    // An external caller may update a physical field without rebuilding its
    // optional restart coordinates. Only that carrier must fall back to it.
    if (editElectron)
        initial.phin(4) += 0.0123;
    else
        initial.phip(4) -= 0.0045;
    const DDSolution restored = solver.unpackArclengthState(
        solver.packArclengthState(initial));
    CHECK(restored.phin(4) == Catch::Approx(initial.phin(4)));
    CHECK(restored.phip(4) == Catch::Approx(initial.phip(4)));
    if (editElectron)
        CHECK(restored.phipIncrement(4) / initial.phipIncrement(4) == Catch::Approx(1.0));
    else
        CHECK(restored.phinIncrement(4) / initial.phinIncrement(4) == Catch::Approx(1.0));
}


TEST_CASE("NewtonSolver: evaluateRegularizedCarrierStep damps carrier-only correction",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.maxUpdate = 0.0;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonBlockStepEvaluation baseline =
        solver.evaluateBlockStep(state, "carrier_only");
    const NewtonRegularizedCarrierStepEvaluation zero =
        solver.evaluateRegularizedCarrierStep(state, 0.0);
    const NewtonRegularizedCarrierStepEvaluation damped =
        solver.evaluateRegularizedCarrierStep(state, 10.0);

    REQUIRE(zero.regularizationScale == Catch::Approx(0.0));
    REQUIRE(damped.regularizationScale == Catch::Approx(10.0));
    REQUIRE(zero.deltaPsi.norm() == Catch::Approx(0.0));
    REQUIRE(damped.deltaPsi.norm() == Catch::Approx(0.0));
    REQUIRE((zero.deltaPhin - baseline.deltaPhin).norm() ==
            Catch::Approx(0.0).margin(1.0e-12));
    REQUIRE((zero.deltaPhip - baseline.deltaPhip).norm() ==
            Catch::Approx(0.0).margin(1.0e-12));
    REQUIRE(damped.rawStepNorm < baseline.rawStepNorm);
}


TEST_CASE("NewtonSolver: evaluateCarrierRowDiagnostics reports carrier row stiffness",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.maxUpdate = 1.0;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonCarrierRowDiagnosticsEvaluation rows =
        solver.evaluateCarrierRowDiagnostics(state);

    REQUIRE(rows.rows.size() == static_cast<std::size_t>(N));
    REQUIRE(rows.rawCarrierStepNorm > 0.0);
    REQUIRE(rows.cappedCarrierStepNorm > 0.0);
    REQUIRE(rows.rows[0].nodeId == 0);
    REQUIRE(rows.rows[0].electronRowAbsSum >= std::abs(rows.rows[0].electronDiagonal));
    REQUIRE(rows.rows[0].holeRowAbsSum >= std::abs(rows.rows[0].holeDiagonal));
    REQUIRE(rows.rows[0].electronRowL2Norm >= 0.0);
    REQUIRE(rows.rows[0].holeRowL2Norm >= 0.0);
    REQUIRE(rows.rows[0].electronRowAbsSum ==
            Catch::Approx(
                rows.rows[0].electronPsiColumnAbsSum +
                rows.rows[0].electronPhinColumnAbsSum +
                rows.rows[0].electronPhipColumnAbsSum)
                .epsilon(1.0e-12));
    REQUIRE(rows.rows[0].electronRowAbsSum ==
            Catch::Approx(
                rows.rows[0].electronContactColumnAbsSum +
                rows.rows[0].electronFreeColumnAbsSum)
                .epsilon(1.0e-12));
    REQUIRE(rows.rows[0].electronRowAbsSum ==
            Catch::Approx(
                rows.rows[0].electronPsiContactColumnAbsSum +
                rows.rows[0].electronPsiFreeColumnAbsSum +
                rows.rows[0].electronPhinContactColumnAbsSum +
                rows.rows[0].electronPhinFreeColumnAbsSum +
                rows.rows[0].electronPhipContactColumnAbsSum +
                rows.rows[0].electronPhipFreeColumnAbsSum)
                .epsilon(1.0e-12));
    REQUIRE(rows.rows[0].rawDeltaPhin_V != Catch::Approx(0.0));
    REQUIRE(std::abs(rows.rows[0].cappedDeltaPhin_V) <=
            cfg.maxUpdate * rows.potentialScale + 1.0e-12);
}


TEST_CASE("NewtonSolver: Poisson linear diagnostics compare equivalent equilibrated solve",
          "[newton][diagnostics][linear_equilibration]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1}, {"cathode", 0.0}};

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.warmStart = true;

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto diagnostics =
        solver.evaluatePoissonLinearDiagnostics(state, 4);

    REQUIRE(diagnostics.rows.size() == static_cast<std::size_t>(N));
    REQUIRE(diagnostics.focusNode == 4);
    REQUIRE(std::find(
        diagnostics.focusPatchNodes.begin(),
        diagnostics.focusPatchNodes.end(), 4) !=
        diagnostics.focusPatchNodes.end());
    REQUIRE(diagnostics.focusPatchRawCondition.numericalRank > 0);
    REQUIRE(diagnostics.focusPatchEquilibratedCondition.numericalRank > 0);
    REQUIRE(diagnostics.rawStepNorm > 0.0);
    REQUIRE(diagnostics.equilibratedStepNorm > 0.0);
    REQUIRE(diagnostics.equilibratedRelativeLinearClosure <=
            diagnostics.rawRelativeLinearClosure * 1.01 + 1.0e-12);
    REQUIRE(diagnostics.rows[4].poissonRowL2Norm > 0.0);
    REQUIRE(diagnostics.rows[4].poissonColumnL2Norm > 0.0);
}


TEST_CASE("NewtonSolver: carrier block decomposition separates scale and coupling",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"srh"};
    cfg.warmStart = true;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonCarrierBlockDecompositionEvaluation decomposition =
        solver.evaluateCarrierBlockDecomposition(state);

    const Index freeUnknowns =
        decomposition.freeElectronUnknowns + decomposition.freeHoleUnknowns;
    REQUIRE(freeUnknowns > 0);
    REQUIRE(decomposition.columns.size() ==
            static_cast<std::size_t>(freeUnknowns));
    REQUIRE(decomposition.singularModes.size() ==
            static_cast<std::size_t>(freeUnknowns));
    REQUIRE(decomposition.rawCondition.rows == freeUnknowns);
    REQUIRE(decomposition.rawCondition.columns == freeUnknowns);
    REQUIRE(decomposition.rawCondition.largestSingularValue > 0.0);
    REQUIRE(decomposition.freeColumnNormSpread >= 1.0);
    REQUIRE(decomposition.freeRowNormSpread >= 1.0);
    REQUIRE(decomposition.solveVariants.size() == 6);
    REQUIRE(decomposition.solveVariants[0].name == "full");
    REQUIRE(decomposition.solveVariants[1].name == "row_scaled");
    REQUIRE(decomposition.solveVariants[1].relativeDifferenceFromFull ==
            Catch::Approx(0.0).margin(1.0e-9));
    REQUIRE(decomposition.solveVariants[1].cosineWithFull ==
            Catch::Approx(1.0).margin(1.0e-9));
    Real stepEnergySum = 0.0;
    Real rhsEnergySum = 0.0;
    for (const auto& mode : decomposition.singularModes) {
        stepEnergySum += mode.stepEnergyFraction;
        rhsEnergySum += mode.rhsEnergyFraction;
        REQUIRE(std::abs(mode.jacobianProjectionClosure) <=
                std::max(1.0e-12, std::abs(mode.singularValue) * 1.0e-10));
        REQUIRE(std::abs(mode.rhsProjectionClosure) <=
                std::max(1.0e-12, std::abs(mode.rhsProjection) * 1.0e-10));
    }
    REQUIRE(stepEnergySum == Catch::Approx(1.0).margin(1.0e-10));
    REQUIRE(rhsEnergySum == Catch::Approx(1.0).margin(1.0e-10));
    REQUIRE(decomposition.transportCrossNorm == Catch::Approx(0.0).margin(1.0e-18));
}


TEST_CASE("NewtonSolver: evaluateCarrierTermDiagnostics decomposes continuity residual",
          "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    std::unordered_map<std::string, Real> biases = {
        {"anode", -0.1},
        {"cathode", 0.0},
    };

    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"srh"};
    cfg.warmStart = true;

    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);

    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const NewtonCarrierTermDiagnosticsEvaluation terms =
        solver.evaluateCarrierTermDiagnostics(state);

    REQUIRE(terms.rows.size() == static_cast<std::size_t>(N));
    const auto& center = terms.rows[4];
    REQUIRE(center.nodeId == 4);
    REQUIRE(center.electronBoundary == Catch::Approx(0.0));
    const Real electronSum = center.electronFlux
        + center.electronRecombination
        + center.electronImpact
        + center.electronGauge
        + center.electronBoundary;
    const Real holeSum = center.holeFlux
        + center.holeRecombination
        + center.holeImpact
        + center.holeGauge
        + center.holeBoundary;
    REQUIRE(electronSum == Catch::Approx(center.electronResidual).margin(1.0e-18));
    REQUIRE(holeSum == Catch::Approx(center.holeResidual).margin(1.0e-18));

    const NewtonCarrierTermDiagnosticsEvaluation solvedTerms =
        solver.evaluateCarrierTermDiagnostics(state, true);
    REQUIRE(solvedTerms.rows.size() == static_cast<std::size_t>(N));
    for (int node = 0; node < N; ++node) {
        REQUIRE(solvedTerms.rows[static_cast<std::size_t>(node)].electronResidual ==
                Catch::Approx(solvedTerms.residual.raw(N + node)).margin(1.0e-18));
        REQUIRE(solvedTerms.rows[static_cast<std::size_t>(node)].holeResidual ==
                Catch::Approx(solvedTerms.residual.raw(2 * N + node)).margin(1.0e-18));
    }
}


TEST_CASE("NewtonSolver: defaults to analytic Jacobian", "[newton]")
{
    const NewtonConfig cfg;
    REQUIRE(cfg.jacobian == "analytic");
    REQUIRE(cfg.quasiFermiReference == "none");
    REQUIRE_FALSE(cfg.warmStart);
    REQUIRE(cfg.quasiFermiUpdateLimit_V == Catch::Approx(0.0));
    REQUIRE(cfg.quasiFermiUpdateLimitMinority_V == Catch::Approx(0.0));
    REQUIRE(cfg.quasiFermiUpdateLimitMode == "componentwise_poisson_recorrect");
    REQUIRE(cfg.quasiFermiTrustRegionGrowthFactor == Catch::Approx(1.0));
    REQUIRE(cfg.quasiFermiTrustRegionMaxMultiplier == Catch::Approx(1.0));
    REQUIRE(cfg.quasiFermiTrustRegionExpansionThreshold == Catch::Approx(0.75));
    REQUIRE(cfg.quasiFermiTrustRegionShrinkFactor == Catch::Approx(1.0));
    REQUIRE(cfg.quasiFermiTrustRegionMinMultiplier == Catch::Approx(1.0));
    REQUIRE(cfg.carrierRegularizationScale == Catch::Approx(0.0));
    REQUIRE_FALSE(cfg.carrierDiagonalFloor.enabled);
    REQUIRE(cfg.contactBoundaryReconstruction == "dominant_signed_contact_mean");
        REQUIRE(cfg.contactBoundaryMinorityElectronRelaxation);
        REQUIRE(cfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V ==
            Catch::Approx(0.1));
        REQUIRE(cfg.contactBoundaryMinorityElectronRelaxationTwoTerminalOnly);
            REQUIRE(cfg.contactBoundaryMinorityElectronRelaxationContactSide == "p_contact_only");

    const NewtonConfig debugCfg = newtonConfigFromJson(nlohmann::json{
        {"jacobian", "finite_difference"},
        {"quasi_fermi_reference", "contact_majority"},
        {"warm_start", true},
        {"quasi_fermi_update_limit_V", 0.0259},
        {"quasi_fermi_update_limit_minority_V", 0.01},
        {"quasi_fermi_update_limit_mode", "uniform_trust_region"},
        {"quasi_fermi_trust_region_growth_factor", 2.0},
        {"quasi_fermi_trust_region_max_multiplier", 8.0},
        {"quasi_fermi_trust_region_expansion_threshold", 0.8},
        {"quasi_fermi_trust_region_shrink_factor", 0.5},
        {"quasi_fermi_trust_region_min_multiplier", 1.0},
        {"carrier_regularization_scale", 3.0},
        {"carrier_diagonal_floor", nlohmann::json{{"enabled", true}, {"scale", 2.0}, {"minority_density_ratio", 0.25}}},
        {"local_update_diagnostics", nlohmann::json{
            {"enabled", true}, {"csv_file", "local_updates.csv"},
            {"nodes", nlohmann::json::array({1, 3})},
            {"first_iterations", 4}, {"every_iterations", 7}}},
        {"contact_boundary_reconstruction", "legacy_node_local"},
    });
    REQUIRE(debugCfg.jacobian == "finite_difference");
    REQUIRE(debugCfg.quasiFermiReference == "contact_majority");
    REQUIRE(debugCfg.warmStart);
    REQUIRE(debugCfg.quasiFermiUpdateLimit_V == Catch::Approx(0.0259));
    REQUIRE(debugCfg.quasiFermiUpdateLimitMinority_V == Catch::Approx(0.01));
    REQUIRE(debugCfg.quasiFermiUpdateLimitMode == "uniform_trust_region");
    REQUIRE(debugCfg.quasiFermiTrustRegionGrowthFactor == Catch::Approx(2.0));
    REQUIRE(debugCfg.quasiFermiTrustRegionMaxMultiplier == Catch::Approx(8.0));
    REQUIRE(debugCfg.quasiFermiTrustRegionExpansionThreshold == Catch::Approx(0.8));
    REQUIRE(debugCfg.quasiFermiTrustRegionShrinkFactor == Catch::Approx(0.5));
    REQUIRE(debugCfg.quasiFermiTrustRegionMinMultiplier == Catch::Approx(1.0));
    REQUIRE(debugCfg.carrierRegularizationScale == Catch::Approx(3.0));
    REQUIRE(debugCfg.carrierDiagonalFloor.enabled);
    REQUIRE(debugCfg.carrierDiagonalFloor.scale == Catch::Approx(2.0));
    REQUIRE(debugCfg.carrierDiagonalFloor.minorityDensityRatio == Catch::Approx(0.25));
    REQUIRE(debugCfg.localUpdateDiagnostics.enabled);
    REQUIRE(debugCfg.localUpdateDiagnostics.csvFile == "local_updates.csv");
    REQUIRE(debugCfg.localUpdateDiagnostics.nodes == std::vector<Index>{1, 3});
    REQUIRE(debugCfg.localUpdateDiagnostics.firstIterations == 4);
    REQUIRE(debugCfg.localUpdateDiagnostics.everyIterations == 7);
    REQUIRE(debugCfg.contactBoundaryReconstruction == "legacy_node_local");

    const NewtonConfig basinCfg = newtonConfigFromJson(
        nlohmann::json{{"quasi_fermi_reference", "contact_basin"}});
    REQUIRE(basinCfg.quasiFermiReference == "contact_basin");

    const NewtonConfig preserveCfg = newtonConfigFromJson(nlohmann::json{
        {"poisson_only_quasi_fermi_initialization", "preserve_initial"}});
    REQUIRE(
        preserveCfg.poissonOnlyQuasiFermiInitialization == "preserve_initial");
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"poisson_only_quasi_fermi_initialization", "unknown"}}),
        std::invalid_argument);
}


TEST_CASE("NewtonSolver: unit_scaling config records scaled mode and preserves analytic Jacobian",
          "[newton][scaling][config]")
{
    const NewtonConfig cfg = newtonConfigFromJson(
        nlohmann::json{{"jacobian", "analytic"}},
        UnitScalingConfig{UnitScalingMode::UnitScaling});

    REQUIRE(cfg.inputScaling.isUnitScaling());
    REQUIRE(cfg.jacobian == "analytic");
}


TEST_CASE("NewtonSolver: parses Fermi-Dirac carrier statistics", "[newton][config][fermi_dirac]")
{
    const NewtonConfig stringConfig = newtonConfigFromJson(
        nlohmann::json{{"carrier_statistics", "fermi_dirac"}});
    REQUIRE(stringConfig.carrierStatistics.model == "fermi_dirac");

    const NewtonConfig objectConfig = newtonConfigFromJson(nlohmann::json{
        {"carrier_statistics", {{"model", "fermi_dirac"}}}
    });
    REQUIRE(objectConfig.carrierStatistics.model == "fermi_dirac");
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"carrier_statistics", "unknown"}}),
        std::invalid_argument);
}


TEST_CASE("NewtonSolver: warm start preserves supplied quasi-Fermi guess", "[newton][warm_start]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(N);
    initial.phin = VectorXd::Zero(N);
    initial.phip = VectorXd::Zero(N);
    const int interiorNode = 4;
    initial.phin(interiorNode) = 0.02;
    initial.phip(interiorNode) = -0.015;

    NewtonConfig coldCfg = newtonConfig();
    coldCfg.maxIter = 0;
    coldCfg.reltol = 0.0;
    coldCfg.abstol = 0.0;
    coldCfg.warmStart = false;

    NewtonConfig warmCfg = coldCfg;
    warmCfg.warmStart = true;

    const NewtonResult cold = runNewton(mesh, matdb, doping, zeroBias(), initial, coldCfg);
    const NewtonResult warm = runNewton(mesh, matdb, doping, zeroBias(), initial, warmCfg);

    REQUIRE_FALSE(warm.converged);

    REQUIRE(cold.solution.phin(interiorNode) == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(cold.solution.phip(interiorNode) == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(warm.solution.phin(interiorNode) ==
            Catch::Approx(initial.phin(interiorNode)).margin(1.0e-14));
    REQUIRE(warm.solution.phip(interiorNode) ==
            Catch::Approx(initial.phip(interiorNode)).margin(1.0e-14));
    REQUIRE(warm.initialResidualNorm != Catch::Approx(cold.initialResidualNorm));
}


TEST_CASE("NewtonSolver: warm start projects contact nodes to the current bias",
          "[newton][warm_start][contacts]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution stale;
    stale.psi = VectorXd::Zero(N);
    stale.phin = VectorXd::Zero(N);
    stale.phip = VectorXd::Zero(N);
    stale.n = VectorXd::Ones(N);
    stale.p = VectorXd::Ones(N);

    const int interiorNode = 4;
    stale.phin(interiorNode) = 0.02;
    stale.phip(interiorNode) = -0.015;

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.warmStart = true;

    const Real anodeBias = -0.25;
    const NewtonResult result = runNewton(
        mesh,
        matdb,
        doping,
        {{"anode", anodeBias}, {"cathode", 0.0}},
        stale,
        cfg);

    REQUIRE_FALSE(result.converged);
    REQUIRE(result.solution.phin(interiorNode) ==
            Catch::Approx(stale.phin(interiorNode)).margin(1.0e-14));
    REQUIRE(result.solution.phip(interiorNode) ==
            Catch::Approx(stale.phip(interiorNode)).margin(1.0e-14));
    for (Index nid : mesh.getContact(1).node_ids) {
        const int ii = static_cast<int>(nid);
        REQUIRE(result.solution.phip(ii) == Catch::Approx(anodeBias).margin(1.0e-14));
    }
}




TEST_CASE("NewtonSolver: block residual norm balances mixed equation blocks", "[newton][residual]")
{
    const int N = 2;
    VectorXd initial(3 * N);
    initial << 1.0e-18, -1.0e-18,
               10.0, -10.0,
               5.0, -5.0;
    VectorXd current(3 * N);
    current << 1.0e-18, 0.0,
               1.0, -1.0,
               0.5, -0.5;

    const ResidualBlockNormValue initialBlocks = ResidualNorm::computeBlocks(initial, N);
    const ResidualBlockNormValue currentBlocks = ResidualNorm::computeBlocks(current, N);

    REQUIRE(initialBlocks.psi == Catch::Approx(std::sqrt(2.0) * 1.0e-18));
    REQUIRE(initialBlocks.phin == Catch::Approx(std::sqrt(200.0)));
    REQUIRE(initialBlocks.phip == Catch::Approx(std::sqrt(50.0)));

    const Real balanced = ResidualNorm::normalizedBlockL2(currentBlocks, initialBlocks);
    REQUIRE(balanced == Catch::Approx(std::sqrt(0.5 + 0.01 + 0.01)));

    ResidualBlockWeights continuityOnly;
    continuityOnly.psi = 0.0;
    continuityOnly.phin = 1.0;
    continuityOnly.phip = 4.0;
    const Real weighted = ResidualNorm::normalizedBlockL2(
        currentBlocks, initialBlocks, continuityOnly);
    REQUIRE(weighted == Catch::Approx(std::sqrt(0.01 + 4.0 * 0.01)));
}


TEST_CASE("NewtonSolver: evaluates residual for an externally supplied state",
          "[newton][residual]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::LinSpaced(n, -0.02, 0.03);
    state.phin = VectorXd::Constant(n, 0.004);
    state.phip = VectorXd::Constant(n, -0.003);
    state.n = VectorXd::Zero(n);
    state.p = VectorXd::Zero(n);

    const NewtonResidualEvaluation residual = solver.evaluateResidual(state);

    REQUIRE(residual.raw.size() == 3 * n);
    REQUIRE(residual.blockNorms.psi > 0.0);
    REQUIRE(residual.blockNorms.phin > 0.0);
    REQUIRE(residual.blockNorms.phip > 0.0);
    REQUIRE(residual.blockNorms.combined == Catch::Approx(residual.raw.norm()));
    REQUIRE(residual.intrinsicDensity.size() == static_cast<std::size_t>(n));
    REQUIRE(residual.potentialScale > 0.0);
}


TEST_CASE("NewtonSolver: diagnostic probes preserve referenced sub-ULP increments",
          "[newton][diagnostics][qf-reference][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.quasiFermiReference = "contact_majority";
    cfg.warmStart = true;
    cfg.bandgapNarrowing.model = "none";
    cfg.bandgapNarrowing.equalNiFluxEvaluation =
        "compensated_log_expm1";
    cfg.recombination = {"none"};
    const std::unordered_map<std::string, Real> biases = {
        {"anode", 0.0}, {"cathode", 1.1}};
    NewtonSolver solver(mesh, matdb, doping, biases, cfg);

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution zero;
    zero.psi = VectorXd::Constant(n, 1.1);
    zero.phin = VectorXd::Constant(n, 1.1);
    zero.phip = VectorXd::Zero(n);
    zero.phinIncrement = VectorXd::Zero(n);
    zero.phipIncrement = VectorXd::Zero(n);
    zero.electronQfReference = VectorXd::Constant(n, 1.1);
    zero.holeQfReference = VectorXd::Zero(n);
    zero.electronQfReference_V = 1.1;
    zero.holeQfReference_V = 0.0;
    zero.n = VectorXd::Zero(n);
    zero.p = VectorXd::Zero(n);

    DDSolution perturbed = zero;
    // This is below the ULP of both double and the platform long-double value
    // at 1.1 V.  It survives only if references are subtracted before the
    // increment is added.
    const Real subUlpIncrement = 6.0e-25;
    REQUIRE(1.1 + subUlpIncrement == 1.1);
    perturbed.phinIncrement(4) = subUlpIncrement;

    const VectorXd packedZero = solver.packArclengthState(zero);
    const VectorXd packedPerturbed = solver.packArclengthState(perturbed);
    REQUIRE(packedPerturbed(n + 4) == subUlpIncrement);
    REQUIRE(packedPerturbed(n + 4) > packedZero(n + 4));

    const NewtonResidualEvaluation zeroResidual = solver.evaluateResidual(zero);
    const NewtonResidualEvaluation perturbedResidual =
        solver.evaluateResidual(perturbed);
    REQUIRE((perturbedResidual.raw - zeroResidual.raw).norm() > 0.0);

    // The same preservation rule applies at Dirichlet contact nodes when a
    // frozen state is replayed through edge diagnostics.  Falling back to the
    // rounded absolute phin field would erase this perturbation completely.
    DDSolution contactPerturbed = zero;
    contactPerturbed.phinIncrement(1) = subUlpIncrement;
    const auto zeroEdges = solver.evaluateSgEdgeFluxDiagnostics(zero);
    const auto contactPerturbedEdges =
        solver.evaluateSgEdgeFluxDiagnostics(contactPerturbed);
    REQUIRE(zeroEdges.size() == contactPerturbedEdges.size());
    bool contactFluxChanged = false;
    for (std::size_t edge = 0; edge < zeroEdges.size(); ++edge) {
        if (zeroEdges[edge].electronFlux !=
            contactPerturbedEdges[edge].electronFlux) {
            contactFluxChanged = true;
            break;
        }
    }
    REQUIRE(contactFluxChanged);
}


TEST_CASE("NewtonSolver: restart retains increments below the reference long-double ULP",
          "[newton][warm_start][qf-reference][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.quasiFermiReference = "contact_majority";
    cfg.warmStart = true;
    cfg.maxIter = 0;
    cfg.abstol = 0.0;
    cfg.reltol = 0.0;
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.7}, {"cathode", 1.1}};
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(n);
    initial.phin = VectorXd::Constant(n, 1.1);
    initial.phip = VectorXd::Constant(n, -0.7);
    initial.phinIncrement = VectorXd::Zero(n);
    initial.phipIncrement = VectorXd::Zero(n);
    initial.electronQfReference = VectorXd::Constant(n, 1.1);
    initial.holeQfReference = VectorXd::Constant(n, -0.7);
    initial.electronQfReference_V = 1.1;
    initial.holeQfReference_V = -0.7;
    initial.phinIncrement(4) = 1.0e-22;
    initial.phipIncrement(4) = -2.0e-22;

    const NewtonResult result = runNewton(mesh, matdb, doping, biases, initial, cfg);
    REQUIRE(result.iters == 0);
    REQUIRE(result.solution.hasReferencedElectronQuasiFermi());
    REQUIRE(result.solution.hasReferencedHoleQuasiFermi());
    REQUIRE(result.solution.phinIncrement(4) == initial.phinIncrement(4));
    REQUIRE(result.solution.phipIncrement(4) == initial.phipIncrement(4));
    const NewtonResult restarted = runNewton(
        mesh, matdb, doping, biases, result.solution, cfg);
    REQUIRE(restarted.solution.phinIncrement(4) == initial.phinIncrement(4));
    REQUIRE(restarted.solution.phipIncrement(4) == initial.phipIncrement(4));
}


TEST_CASE("NewtonSolver: arclength restart retains sub-ULP QF increments",
          "[newton][arclength][qf-reference][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.quasiFermiReference = "contact_majority";
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.7}, {"cathode", 1.1}};
    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(n);
    initial.phin = VectorXd::Constant(n, 1.1);
    initial.phip = VectorXd::Constant(n, -0.7);
    initial.phinIncrement = VectorXd::Zero(n);
    initial.phipIncrement = VectorXd::Zero(n);
    initial.electronQfReference = VectorXd::Constant(n, 1.1);
    initial.holeQfReference = VectorXd::Constant(n, -0.7);
    initial.electronQfReference_V = 1.1;
    initial.holeQfReference_V = -0.7;
    initial.phinIncrement(4) = 1.0e-22;
    initial.phipIncrement(4) = -2.0e-22;
    REQUIRE(1.1 + initial.phinIncrement(4) == 1.1);
    REQUIRE(-0.7 + initial.phipIncrement(4) == -0.7);

    const VectorXd packed = solver.packArclengthState(initial);
    const DDSolution restored = solver.unpackArclengthState(packed);
    CHECK(restored.phinIncrement(4) == initial.phinIncrement(4));
    CHECK(restored.phipIncrement(4) == initial.phipIncrement(4));
}


TEST_CASE("NewtonSolver: seed-aware arclength callbacks preserve the QF signal",
          "[newton][arclength][qf-reference][precision][scaling]")
{
    const auto mode = GENERATE(UnitScalingMode::LegacySI, UnitScalingMode::UnitScaling);
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{mode};
    cfg.quasiFermiReference = "contact_nearest_state";
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.7}, {"cathode", 1.1}};
    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution zero;
    zero.psi = VectorXd::Constant(n, 1.1);
    zero.phin = VectorXd::Constant(n, 1.1);
    zero.phip = VectorXd::Constant(n, 1.1);
    zero.phinIncrement = VectorXd::Zero(n);
    zero.phipIncrement = VectorXd::Zero(n);
    zero.electronQfReference = VectorXd::Constant(n, 1.1);
    zero.holeQfReference = VectorXd::Constant(n, 1.1);
    zero.electronQfReference_V = 1.1;
    zero.holeQfReference_V = 1.1;
    DDSolution perturbed = zero;
    perturbed.phinIncrement(4) = 1.0e-22;
    perturbed.phipIncrement(4) = -2.0e-22;
    REQUIRE(perturbed.phin(4) == zero.phin(4));
    REQUIRE(perturbed.phip(4) == zero.phip(4));

    // Hole geometry points to the anode, but this seed is near the cathode.
    // All factories must agree on the seed-aware reference, including callers
    // using positive-density trial updates and a cached unpacker.
    DDSolution referenceSeed = zero;
    const auto system = solver.makeArclengthSystem("cathode", 1.0e-4, true, &referenceSeed);
    const auto unpack = solver.makeArclengthStateUnpacker(&referenceSeed);
    const auto current = solver.makeArclengthContactCurrentFunctional("cathode", 1.0, &referenceSeed);
    const VectorXd packedZero = solver.packArclengthState(zero, &referenceSeed);
    const VectorXd packed = solver.packArclengthState(perturbed, &referenceSeed);
    const auto direct = solver.unpackArclengthState(packed, &referenceSeed);
    // Factories must own the configured references, not capture this pointer.
    referenceSeed = DDSolution{};
    const auto restored = unpack(packed);
    CHECK(restored.electronQuasiFermiReferenceAt(4) == 1.1);
    CHECK(restored.holeQuasiFermiReferenceAt(4) == 1.1);
    CHECK(restored.phinIncrement(4) / perturbed.phinIncrement(4) == Catch::Approx(1.0));
    CHECK(restored.phipIncrement(4) / perturbed.phipIncrement(4) == Catch::Approx(1.0));
    CHECK((direct.phinIncrement - restored.phinIncrement).norm() == 0.0);
    CHECK((direct.phipIncrement - restored.phipIncrement).norm() == 0.0);

    const VectorXd raw = system.residual(packed, 1.1);
    const VectorXd rawZero = system.residual(packedZero, 1.1);
    const auto ordinary = solver.evaluateResidual(perturbed);
    CHECK((raw - ordinary.raw).norm() == 0.0);
    // An actual continuity/current signal must survive below the physical QF ULP.
    CHECK(std::abs(raw(n + 4) - rawZero(n + 4)) > 0.0);
    CHECK(std::abs(raw(2 * n + 4) - rawZero(2 * n + 4)) > 0.0);
    const Real currentSignal = current.value(packed, 1.1) - current.value(packedZero, 1.1);
    REQUIRE(std::abs(currentSignal) > 0.0);
    const auto linearization = current.linearize(packedZero, 1.1);
    CHECK(linearization.value == current.value(packedZero, 1.1));
    CHECK(linearization.stateDerivative.dot(packed - packedZero) / currentSignal ==
          Catch::Approx(1.0).epsilon(1.0e-10));
    CHECK(linearization.parameterDerivative == 0.0);
    const VectorXd delta = packed - packedZero;
    const VectorXd linearSignal = system.jacobian(packedZero, 1.1) * delta;
    CHECK(linearSignal(n + 4) / (raw(n + 4) - rawZero(n + 4)) ==
          Catch::Approx(1.0).epsilon(1.0e-10));
    CHECK(linearSignal(2 * n + 4) / (raw(2 * n + 4) - rawZero(2 * n + 4)) ==
          Catch::Approx(1.0).epsilon(1.0e-10));
}


TEST_CASE("NewtonSolver: reports maximum contact majority quasi-Fermi drop", "[newton][contact][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, 1.0e21, 0.0);

    NewtonSolver solver(mesh, matdb, doping, zeroBias(), newtonConfig());

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::Zero(n);
    state.phin = VectorXd::Zero(n);
    state.phip = VectorXd::Zero(n);
    state.n = VectorXd::Constant(n, 1.0e21);
    state.p = VectorXd::Constant(n, 1.0e21);

    state.phin(1) = 1.2e-10;
    state.phip(1) = 1.0e-5;
    REQUIRE(solver.maxContactMajorityQuasiFermiDrop(state) == Catch::Approx(1.2e-10));
    REQUIRE(solver.maxContactMajorityQuasiFermiDrop(state, {"cathode"}) ==
            Catch::Approx(1.2e-10));
    REQUIRE(solver.maxContactMajorityQuasiFermiDrop(state, {"anode"}) ==
            Catch::Approx(0.0));

    // A contact may share mesh nodes/edges with an insulator.  A quasi-Fermi
    // value on a zero-density edge is not a transport contact drop and must not
    // block numerical-floor convergence.
    state.n(1) = 0.0;
    state.phin(1) = 2.0;
    REQUIRE(solver.maxContactMajorityQuasiFermiDrop(state) == Catch::Approx(0.0));
}

TEST_CASE("NewtonSolver: mixed contacts guard the local majority species",
          "[newton][contact][diagnostics][mixed-contact]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    // The named cathode consists of nodes 1 and 2, both adjacent to interior
    // node 4. Vary the contact average through positive, zero and negative:
    // a remote segment's doping must not change the species on either edge.
    const Real acceptors = GENERATE(0.5e21, 1.0e21, 2.0e21);
    doping.setNodeDoping(1, 1.0e21, 0.0);
    doping.setNodeDoping(2, 0.0, acceptors);
    doping.setNodeDoping(4, 0.0, 1.0e21);
    const bool referenced = GENERATE(false, true);
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), newtonConfig());
    DDSolution state;
    const int n = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::Zero(n);
    state.phin = state.phip = VectorXd::Zero(n);
    state.n = state.p = VectorXd::Constant(n, 1e21);
    // Include signals below the ULP of the referenced physical potential.
    const Real scale = referenced ? 1e-22 : 1e-12;
    if (referenced) {
        state.electronQfReference = state.holeQfReference = VectorXd::Constant(n, 10.0);
        state.phinIncrement = state.phipIncrement = VectorXd::Zero(n);
        state.phin = state.phip = VectorXd::Constant(n, 10.0);
    }
    auto& electron = referenced ? state.phinIncrement : state.phin;
    auto& hole = referenced ? state.phipIncrement : state.phip;
    electron(1) = 2.0 * scale;
    hole(2) = 3.0 * scale;
    hole(1) = 0.2;     // Minority on the n+ contact segment.
    electron(2) = 0.3; // Minority on the p+ contact segment.
    const auto drop = [&]() { return solver.maxContactMajorityQuasiFermiDrop(state, {"cathode"}); };
    CHECK(drop() / scale == Catch::Approx(3.0));
    // A real majority drop on either segment still blocks acceptance.
    electron(1) = 7.0 * scale;
    CHECK(drop() / scale == Catch::Approx(7.0));
    hole(2) = 9.0 * scale;
    CHECK(drop() / scale == Catch::Approx(9.0));
    // Missing transport density still excludes that species on the edge.
    state.p(2) = 0.0;
    CHECK(drop() / scale == Catch::Approx(7.0));
    state.p(2) = 1e21;

    // With zero net doping at an endpoint both species must be guarded,
    // irrespective of the other segment's positive mean contact doping.
    doping.setNodeDoping(2, 1e21, 1e21);
    NewtonSolver compensated(mesh, matdb, doping, zeroBias(), newtonConfig());
    CHECK(compensated.maxContactMajorityQuasiFermiDrop(state, {"cathode"}) == Catch::Approx(0.3));
}

TEST_CASE("NewtonSolver: parses block residual norm controls", "[newton][config]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"residual_norm", "block"},
        {"line_search_mode", "block_filter"},
        {"residual_filter_gamma", 2.0e-4},
        {"residual_filter_envelope_factor", 1.75},
        {"max_update", 0.25},
        {"stall_residual_floor", 2.0e-8},
        {"poisson_line_search_stall_residual_floor", 3.0e-7},
        {"poisson_line_search_stall_relative_increase", 2.0e-5},
        {"poisson_line_search_stall_carrier_residual_floor", 4.0e-8},
        {"poisson_line_search_stall_contact_majority_qf_drop_limit_V", 7.0e-11},
        {"block_absolute_convergence", {
            {"mode", "enforce"},
            {"psi_residual_ceiling", 8.0e-8},
            {"electron_residual_ceiling", 9.0e-9},
            {"hole_residual_ceiling", 1.0e-9}
        }},
        {"contact_majority_qf_branch_drop_limit_V", 6.0e-10},
        {"contact_majority_qf_branch_guard_contacts", {"anode"}},
        {"linear_equilibration", {{"mode", "l2_row_column"}}},
        {"carrier_row_qualified_stall_acceptance", true},
        {"auger_cn_m6_per_s", 4.0e-43},
        {"auger_cp_m6_per_s", 2.0e-43},
        {"auger_excess_product", "classical_np"},
        {"residual_weights", {{"psi", 0.25}, {"phin", 2.0}, {"phip", 3.0}}},
        {"residual_scales", {{"psi", 1.0e-18}, {"phin", 2.0e4}, {"phip", 3.0e4}}}
    });

    REQUIRE(cfg.residualNorm == "block");
    REQUIRE(cfg.lineSearchMode == "block_filter");
    REQUIRE(cfg.residualFilterGamma == Catch::Approx(2.0e-4));
    REQUIRE(cfg.residualFilterEnvelopeFactor == Catch::Approx(1.75));
    REQUIRE(cfg.maxUpdate == Catch::Approx(0.25));
    REQUIRE(cfg.stallResidualFloor == Catch::Approx(2.0e-8));
    REQUIRE(cfg.poissonLineSearchStallResidualFloor == Catch::Approx(3.0e-7));
    REQUIRE(cfg.poissonLineSearchStallRelativeIncrease == Catch::Approx(2.0e-5));
    REQUIRE(cfg.poissonLineSearchStallCarrierResidualFloor == Catch::Approx(4.0e-8));
    REQUIRE(cfg.poissonLineSearchStallContactMajorityQfDropLimit_V == Catch::Approx(7.0e-11));
    REQUIRE(cfg.blockAbsoluteConvergence.mode == "enforce");
    REQUIRE(cfg.blockAbsoluteConvergence.psiResidualCeiling == Catch::Approx(8.0e-8));
    REQUIRE(cfg.blockAbsoluteConvergence.electronResidualCeiling == Catch::Approx(9.0e-9));
    REQUIRE(cfg.blockAbsoluteConvergence.holeResidualCeiling == Catch::Approx(1.0e-9));
    REQUIRE(cfg.contactMajorityQfBranchDropLimit_V == Catch::Approx(6.0e-10));
    REQUIRE(cfg.contactMajorityQfBranchGuardContacts ==
            std::vector<std::string>{"anode"});
    REQUIRE(cfg.linearEquilibration.mode == "l2_row_column");
    REQUIRE(cfg.carrierRowQualifiedStallAcceptance);
    REQUIRE(cfg.residualWeightPsi == Catch::Approx(0.25));
    REQUIRE(cfg.residualWeightPhin == Catch::Approx(2.0));
    REQUIRE(cfg.residualWeightPhip == Catch::Approx(3.0));
    REQUIRE(cfg.residualScalePsi == Catch::Approx(1.0e-18));
    REQUIRE(cfg.residualScalePhin == Catch::Approx(2.0e4));
    REQUIRE(cfg.residualScalePhip == Catch::Approx(3.0e4));
    REQUIRE(cfg.augerCn == Catch::Approx(4.0e-43));
    REQUIRE(cfg.augerCp == Catch::Approx(2.0e-43));
    REQUIRE(cfg.augerExcessProduct == "classical_np");

    const NewtonConfig closureFilterCfg = newtonConfigFromJson(
        nlohmann::json{
            {"line_search_mode", "block_closure_filter"},
            {"return_best_feasible_on_failure", true}});
    REQUIRE(closureFilterCfg.lineSearchMode == "block_closure_filter");
    REQUIRE(closureFilterCfg.returnBestFeasibleOnFailure);

    const NewtonConfig boundaryCfg = newtonConfigFromJson(nlohmann::json{
        {"contact_boundary_minority_electron_relaxation", false},
        {"contact_boundary_minority_electron_relaxation_bias_threshold_V", 0.2},
        {"contact_boundary_minority_electron_relaxation_two_terminal_only", false},
        {"contact_boundary_minority_electron_relaxation_contact_side", "both_contacts"},
        {"contact_boundary_minority_electron_relaxation_strength", 0.5},
    });
    REQUIRE_FALSE(boundaryCfg.contactBoundaryMinorityElectronRelaxation);
    REQUIRE(boundaryCfg.contactBoundaryMinorityElectronRelaxationBiasThreshold_V ==
            Catch::Approx(0.2));
    REQUIRE_FALSE(boundaryCfg.contactBoundaryMinorityElectronRelaxationTwoTerminalOnly);
    REQUIRE(boundaryCfg.contactBoundaryMinorityElectronRelaxationContactSide ==
            "both_contacts");
    REQUIRE(boundaryCfg.contactBoundaryMinorityElectronRelaxationStrength ==
            Catch::Approx(0.5));

    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"residual_norm", "unknown"}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"line_search_mode", "unknown"}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"linear_equilibration", "unknown"}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"residual_filter_gamma", 0.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"residual_filter_envelope_factor", 0.5}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"max_update", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "electron_quantum_potential",
            {{"outer_absolute_tolerance_V", -1.0}}
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_update_limit_V", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_update_limit_minority_V", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_update_limit_mode", "unknown"}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_trust_region_growth_factor", 0.5}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_trust_region_max_multiplier", 0.5}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_trust_region_expansion_threshold", 0.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_trust_region_shrink_factor", 0.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"quasi_fermi_trust_region_max_multiplier", 2.0},
            {"quasi_fermi_trust_region_min_multiplier", 3.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"quasi_fermi_trust_region_min_multiplier", 0.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"carrier_regularization_scale", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"poisson_line_search_stall_residual_floor", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "block_absolute_convergence", {{"mode", "unknown"}}
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "block_absolute_convergence", {
                {"mode", "enforce"},
                {"psi_residual_ceiling", 1.0e-8},
                {"electron_residual_ceiling", 0.0},
                {"hole_residual_ceiling", 1.0e-9}
            }
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "contact_majority_qf_branch_drop_limit_V", -1.0
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"poisson_line_search_stall_relative_increase", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"poisson_line_search_stall_carrier_residual_floor", -1.0}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"carrier_diagonal_floor", nlohmann::json{{"enabled", true}, {"scale", -1.0}}}
        }),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "quasi_fermi_update_limit_V",
            std::numeric_limits<Real>::infinity()
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"contact_boundary_minority_electron_relaxation_bias_threshold_V", -1.0}
        }),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{"contact_boundary_reconstruction", "unexpected_mode"}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "contact_boundary_minority_electron_relaxation_contact_side",
            "unexpected_side"
        }}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "contact_boundary_minority_electron_relaxation_strength",
            1.5
        }}),
        std::invalid_argument);
}


TEST_CASE("NewtonSolver: rejects disabled residual weights", "[newton][config]")
{
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"residual_weights", {{"psi", 0.0}, {"phin", 0.0}, {"phip", 0.0}}}
        }),
        std::invalid_argument);

    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"residual_weights", {{"psi", -1.0}, {"phin", 0.0}, {"phip", 1.0}}}
        }),
        std::invalid_argument);

    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"residual_weights", {{"psi", 0.0}, {"phin", 0.0}, {"phip", 1.0}}}
    });
    REQUIRE(cfg.residualWeightPsi == Catch::Approx(0.0));
    REQUIRE(cfg.residualWeightPhin == Catch::Approx(0.0));
    REQUIRE(cfg.residualWeightPhip == Catch::Approx(1.0));
}


TEST_CASE("NewtonSolver: verbose false suppresses failure diagnostics", "[newton]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::LinSpaced(N, -0.03, 0.04);
    initial.phin = VectorXd::Constant(N, 0.01);
    initial.phip = VectorXd::Constant(N, -0.01);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.warmStart = true;
    cfg.verbose = false;

    std::ostringstream capturedStderr;
    std::streambuf* previousStderr = std::cerr.rdbuf(capturedStderr.rdbuf());
    const NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), initial, cfg);
    std::cerr.rdbuf(previousStderr);

    REQUIRE_FALSE(result.converged);
    REQUIRE(capturedStderr.str().empty());
}


TEST_CASE("NewtonSolver: pure-insulator zero carriers are valid during line search",
          "[newton][line_search][oxide]")
{
    DeviceMesh mesh = makePartiallyContactedOxideMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(N);
    initial.phin = VectorXd::Constant(N, 0.1);
    initial.phip = VectorXd::Constant(N, -0.1);
    initial.phin(0) = 0.0;
    initial.phip(0) = 0.0;

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 3;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.verbose = false;
    cfg.lineSearch = true;
    cfg.warmStart = true;

    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"gate", 0.0}}, initial, cfg);

    REQUIRE(result.converged);
    REQUIRE(result.iters >= 1);
    REQUIRE_FALSE(result.history.empty());
    REQUIRE(result.trace.size() >= 2);
    REQUIRE(result.trace.front().event == "initial");
    REQUIRE(result.trace.back().event == "accepted_iteration");
    REQUIRE(result.trace.back().lineSearchAccepted);
    REQUIRE_FALSE(
        result.trace.back().sourceJacobianActiveBranchFingerprint.empty());
    REQUIRE(result.finalResidualNorm < result.initialResidualNorm);
    REQUIRE((result.solution.psi - initial.psi).norm() == Catch::Approx(0.0));
    REQUIRE(result.solution.phin.norm() == Catch::Approx(0.0).margin(1.0e-14));
    REQUIRE(result.solution.phip.norm() == Catch::Approx(0.0).margin(1.0e-14));
}


TEST_CASE("NewtonSolver: metal gate constrains only electrostatic potential",
          "[newton][contact_bc][metal_gate][oxide]")
{
    DeviceMesh mesh = makePartiallyContactedOxideMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());

    const int N = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Constant(N, 0.55);
    initial.phin = VectorXd::Constant(N, 0.12);
    initial.phip = VectorXd::Constant(N, -0.08);

    ContactBoundarySpec gateSpec;
    gateSpec.name = "gate";
    gateSpec.type = ContactType::MetalGate;
    gateSpec.bias = 0.0;
    gateSpec.flatbandVoltage = -0.55;
    ContactSpecsMap specs{{"gate", gateSpec}};

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 4;
    cfg.reltol = 0.0;
    cfg.abstol = 1.0e-14;
    cfg.verbose = false;
    cfg.warmStart = true;

    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"gate", 0.55}}, initial, cfg, {}, {}, specs);

    REQUIRE(result.converged);
    for (int i = 0; i < N; ++i) {
        REQUIRE(result.solution.psi(i) == Catch::Approx(0.55).margin(1.0e-12));
        REQUIRE(result.solution.phin(i) == Catch::Approx(0.0).margin(1.0e-12));
        REQUIRE(result.solution.phip(i) == Catch::Approx(0.0).margin(1.0e-12));
    }
}


TEST_CASE("NewtonSolver: carrier regularization damps coupled Newton carrier mode",
          "[newton][line_search][regularization]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.05},
        {"cathode", 0.0},
    };

    NewtonConfig seedCfg = newtonConfig();
    seedCfg.maxIter = 0;
    seedCfg.reltol = 0.0;
    seedCfg.abstol = 0.0;
    seedCfg.warmStart = true;
    DDSolution initial = runNewton(mesh, matdb, doping, biases, seedCfg).solution;
    const int interiorNode = 4;
    initial.phin(interiorNode) = 0.18;
    initial.phip(interiorNode) = -0.16;

    NewtonConfig baselineCfg = newtonConfig();
    baselineCfg.maxIter = 1;
    baselineCfg.reltol = 0.0;
    baselineCfg.abstol = 0.0;
    baselineCfg.lineSearch = false;
    baselineCfg.warmStart = true;

    NewtonConfig regularizedCfg = baselineCfg;
    regularizedCfg.carrierRegularizationScale = 10.0;

    const NewtonResult baseline = runNewton(
        mesh, matdb, doping, biases, initial, baselineCfg);
    const NewtonResult regularized = runNewton(
        mesh, matdb, doping, biases, initial, regularizedCfg);

    REQUIRE(baseline.iters == 1);
    REQUIRE(regularized.iters == 1);
    REQUIRE_FALSE(baseline.history.empty());
    REQUIRE_FALSE(regularized.history.empty());

    REQUIRE(regularized.history.front().rawStepNorm < baseline.history.front().rawStepNorm);
    REQUIRE((regularized.solution.psi - initial.psi).norm() > 0.0);
    REQUIRE((regularized.solution.phin - initial.phin).norm() <
            (baseline.solution.phin - initial.phin).norm());
}


TEST_CASE("NewtonSolver: max_update limits a large Newton step before line search",
          "[newton][line_search]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 1;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.verbose = false;
    cfg.lineSearch = false;
    cfg.maxUpdate = 0.05;
    cfg.quasiFermiUpdateLimit_V = 0.01;
    cfg.quasiFermiUpdateLimitMode = "componentwise_poisson_recorrect";

    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"anode", 0.05}, {"cathode", 0.0}}, cfg);

    REQUIRE(result.iters > 0);
    REQUIRE_FALSE(result.history.empty());
    REQUIRE(result.history.front().rawStepNorm == Catch::Approx(result.history.front().stepNorm));
    REQUIRE(result.history.front().stepNorm <=
            std::sqrt(static_cast<Real>(3 * mesh.numNodes())) * cfg.maxUpdate);
}


TEST_CASE("NewtonSolver: quasi-Fermi update limit caps updates in unit_scaling",
          "[newton][line_search][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.05},
        {"cathode", 0.0},
    };

    NewtonConfig seedCfg = newtonConfig();
    seedCfg.maxIter = 0;
    seedCfg.reltol = 0.0;
    seedCfg.abstol = 0.0;
    seedCfg.warmStart = true;
    seedCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    DDSolution initial = runNewton(mesh, matdb, doping, biases, seedCfg).solution;
    const int interiorNode = 4;
    initial.phin(interiorNode) = 0.18;
    initial.phip(interiorNode) = -0.16;

    NewtonConfig unclampedCfg = newtonConfig();
    unclampedCfg.maxIter = 1;
    unclampedCfg.reltol = 0.0;
    unclampedCfg.abstol = 0.0;
    unclampedCfg.dampingFactor = 1.0;
    unclampedCfg.lineSearch = false;
    unclampedCfg.warmStart = true;
    unclampedCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};

    NewtonConfig clampedCfg = unclampedCfg;
    clampedCfg.quasiFermiUpdateLimit_V = 0.01;

    const NewtonResult unclamped = runNewton(
        mesh, matdb, doping, biases, initial, unclampedCfg);
    const NewtonResult clamped = runNewton(
        mesh, matdb, doping, biases, initial, clampedCfg);

    REQUIRE(unclamped.iters == 1);
    REQUIRE(clamped.iters == 1);

    const VectorXd unclampedPhinDelta = unclamped.solution.phin - initial.phin;
    const VectorXd unclampedPhipDelta = unclamped.solution.phip - initial.phip;
    const VectorXd clampedPhinDelta = clamped.solution.phin - initial.phin;
    const VectorXd clampedPhipDelta = clamped.solution.phip - initial.phip;

    const Real limit = clampedCfg.quasiFermiUpdateLimit_V;
    const Real maxUnclampedQfDelta = std::max(
        unclampedPhinDelta.cwiseAbs().maxCoeff(),
        unclampedPhipDelta.cwiseAbs().maxCoeff());

    REQUIRE(maxUnclampedQfDelta > limit);
    REQUIRE(clampedPhinDelta.cwiseAbs().maxCoeff() <= limit + 1.0e-12);
    REQUIRE(clampedPhipDelta.cwiseAbs().maxCoeff() <= limit + 1.0e-12);
    REQUIRE(clampedPhinDelta(interiorNode) ==
            Catch::Approx((unclampedPhinDelta(interiorNode) > 0.0 ? 1.0 : -1.0) * limit)
                .margin(1.0e-12));
    REQUIRE(clampedPhipDelta(interiorNode) ==
            Catch::Approx((unclampedPhipDelta(interiorNode) > 0.0 ? 1.0 : -1.0) * limit)
                .margin(1.0e-12));
}


TEST_CASE("NewtonSolver: minority quasi-Fermi update limit caps only the minority carrier per node",
          "[newton][line_search][scaling]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    // Force the single interior node to be strongly p-type so that electrons are
    // its minority carrier (phin minority) and holes are its majority carrier.
    const int interiorNode = 4;
    doping.setNodeDoping(interiorNode, 0.0, 1.0e21);

    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.05},
        {"cathode", 0.0},
    };

    NewtonConfig seedCfg = newtonConfig();
    seedCfg.maxIter = 0;
    seedCfg.reltol = 0.0;
    seedCfg.abstol = 0.0;
    seedCfg.warmStart = true;
    seedCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    DDSolution initial = runNewton(mesh, matdb, doping, biases, seedCfg).solution;
    // Inject a large quasi-Fermi perturbation on both carriers at the interior node
    // so a single Newton step drives both updates well past the global cap.
    initial.phin(interiorNode) = 0.30;
    initial.phip(interiorNode) = -0.30;

    NewtonConfig globalCfg = newtonConfig();
    globalCfg.maxIter = 1;
    globalCfg.reltol = 0.0;
    globalCfg.abstol = 0.0;
    globalCfg.dampingFactor = 1.0;
    globalCfg.lineSearch = false;
    globalCfg.warmStart = true;
    globalCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    globalCfg.quasiFermiUpdateLimit_V = 0.05;

    NewtonConfig minorityCfg = globalCfg;
    minorityCfg.quasiFermiUpdateLimitMinority_V = 0.01;

    const NewtonResult globalResult = runNewton(
        mesh, matdb, doping, biases, initial, globalCfg);
    const NewtonResult minorityResult = runNewton(
        mesh, matdb, doping, biases, initial, minorityCfg);

    REQUIRE(globalResult.iters == 1);
    REQUIRE(minorityResult.iters == 1);

    const Real globalLimit = globalCfg.quasiFermiUpdateLimit_V;
    const Real minorityLimit = minorityCfg.quasiFermiUpdateLimitMinority_V;

    const Real globalPhinDelta =
        globalResult.solution.phin(interiorNode) - initial.phin(interiorNode);
    const Real globalPhipDelta =
        globalResult.solution.phip(interiorNode) - initial.phip(interiorNode);
    const Real minorityPhinDelta =
        minorityResult.solution.phin(interiorNode) - initial.phin(interiorNode);
    const Real minorityPhipDelta =
        minorityResult.solution.phip(interiorNode) - initial.phip(interiorNode);

    // Global cap clips both carriers identically at the p-type interior node.
    REQUIRE(std::abs(globalPhinDelta) == Catch::Approx(globalLimit).margin(1.0e-12));
    REQUIRE(std::abs(globalPhipDelta) == Catch::Approx(globalLimit).margin(1.0e-12));

    // Minority cap tightens only the minority electron quasi-Fermi update; the
    // majority hole quasi-Fermi update keeps the looser global cap.
    REQUIRE(std::abs(minorityPhinDelta) == Catch::Approx(minorityLimit).margin(1.0e-12));
    REQUIRE(std::abs(minorityPhipDelta) == Catch::Approx(globalLimit).margin(1.0e-12));
    REQUIRE(std::abs(minorityPhinDelta) < std::abs(globalPhinDelta));
}


TEST_CASE("NewtonSolver: uniform quasi-Fermi trust region preserves the complete Newton direction",
          "[newton][line_search][scaling][trust-region]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.05},
        {"cathode", 0.0},
    };

    NewtonConfig seedCfg = newtonConfig();
    seedCfg.maxIter = 0;
    seedCfg.reltol = 0.0;
    seedCfg.abstol = 0.0;
    seedCfg.warmStart = true;
    seedCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    DDSolution initial = runNewton(mesh, matdb, doping, biases, seedCfg).solution;
    initial.phin(4) = 0.18;
    initial.phip(4) = -0.16;

    NewtonConfig rawCfg = newtonConfig();
    rawCfg.warmStart = true;
    rawCfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    const NewtonStepEvaluation raw =
        NewtonSolver(mesh, matdb, doping, biases, rawCfg).evaluateStep(initial);

    NewtonConfig trustCfg = rawCfg;
    trustCfg.quasiFermiUpdateLimit_V = 0.01;
    trustCfg.quasiFermiUpdateLimitMode = "uniform_trust_region";
    const NewtonStepEvaluation trust =
        NewtonSolver(mesh, matdb, doping, biases, trustCfg).evaluateStep(initial);

    const Real maxRawQf = std::max(
        raw.deltaPhin.cwiseAbs().maxCoeff(),
        raw.deltaPhip.cwiseAbs().maxCoeff());
    REQUIRE(maxRawQf > trustCfg.quasiFermiUpdateLimit_V);
    const Real expectedScale = trustCfg.quasiFermiUpdateLimit_V / maxRawQf;

    REQUIRE(trust.deltaPhin.cwiseAbs().maxCoeff() <=
            trustCfg.quasiFermiUpdateLimit_V + 1.0e-12);
    REQUIRE(trust.deltaPhip.cwiseAbs().maxCoeff() <=
            trustCfg.quasiFermiUpdateLimit_V + 1.0e-12);
    REQUIRE((trust.deltaPsi - expectedScale * raw.deltaPsi).norm() < 1.0e-11);
    REQUIRE((trust.deltaPhin - expectedScale * raw.deltaPhin).norm() < 1.0e-11);
    REQUIRE((trust.deltaPhip - expectedScale * raw.deltaPhip).norm() < 1.0e-11);
    REQUIRE(trust.stepNorm == Catch::Approx(expectedScale * raw.stepNorm).epsilon(1.0e-10));
}


TEST_CASE("NewtonSolver: max-iteration exit honors stall residual floor", "[newton][line_search]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.stallResidualFloor = 1.0e9;

    const NewtonResult guarded = runNewton(
        mesh, matdb, doping, {{"anode", 0.05}, {"cathode", 0.0}}, cfg);

    REQUIRE_FALSE(guarded.converged);

    // The floor remains explicitly available for diagnostic workflows that
    // opt out of the contact-majority QF safety guard.
    cfg.poissonLineSearchStallContactMajorityQfDropLimit_V = 0.0;
    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"anode", 0.05}, {"cathode", 0.0}}, cfg);

    REQUIRE(result.converged);
    REQUIRE(result.finalResidualNorm <= cfg.stallResidualFloor);
}



TEST_CASE("NewtonSolver: optionally records line-search diagnostics in history", "[newton][diagnostics]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.diagnostics = true;

    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"anode", 0.05}, {"cathode", 0.0}}, cfg);

    REQUIRE(result.converged);
    REQUIRE_FALSE(result.history.empty());
    REQUIRE(result.trace.size() == result.history.size() + 1);
    REQUIRE(result.trace.front().iter == 0);
    REQUIRE(result.trace.front().event == "initial");
    REQUIRE_FALSE(
        result.trace.front().sourceJacobianActiveBranchFingerprint.empty());
    const NewtonIterationInfo& first = result.history.front();
    REQUIRE(first.iter == 1);
    REQUIRE(first.rawStepNorm >= first.stepNorm);
    REQUIRE(first.stepNorm == Catch::Approx(first.dampingFactor * first.rawStepNorm));
    REQUIRE(first.relativeResidualNorm == Catch::Approx(
        ResidualNorm::relative(first.residualNorm, result.initialResidualNorm)));
    REQUIRE(first.lineSearchAccepted);
    REQUIRE(first.lineSearchAttempts >= 1);
    REQUIRE(first.lineSearchHistory.size() == static_cast<std::size_t>(first.lineSearchAttempts));
    REQUIRE(first.lineSearchHistory.back().accepted);
    REQUIRE(first.lineSearchHistory.back().damping == Catch::Approx(first.dampingFactor));
    REQUIRE(first.lineSearchHistory.back().residualNorm == Catch::Approx(first.residualNorm));
    REQUIRE(first.rowScaledBlockResiduals.psi >= 0.0);
    REQUIRE(first.rowScaledBlockResiduals.phin >= 0.0);
    REQUIRE(first.rowScaledBlockResiduals.phip >= 0.0);
    REQUIRE(first.topPoissonResidual.nodeId >= 0);
    REQUIRE(first.topElectronResidual.nodeId >= 0);
    REQUIRE(first.topHoleResidual.nodeId >= 0);
    REQUIRE(first.topPoissonResidual.absoluteResidual ==
            Catch::Approx(std::abs(first.topPoissonResidual.signedResidual)));
    REQUIRE_FALSE(first.sourceJacobianActiveBranchFingerprint.empty());
    REQUIRE(first.event == "accepted_iteration");

    const NewtonConfig parsed = newtonConfigFromJson(nlohmann::json{{"diagnostic_history", true}});
    REQUIRE(parsed.diagnostics);
}


TEST_CASE("NewtonSolver: configured temperature is parsed and passed to initial Gummel guess", "[newton][temperature]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg300 = newtonConfig();
    cfg300.maxIter = 0;
    cfg300.temperature_K = 300.0;
    const NewtonResult result300 = runNewton(mesh, matdb, doping, zeroBias(), cfg300);

    NewtonConfig cfg600 = cfg300;
    cfg600.temperature_K = 600.0;
    const NewtonResult result600 = runNewton(mesh, matdb, doping, zeroBias(), cfg600);

    const Real builtIn300 = result300.solution.psi(1) - result300.solution.psi(0);
    const Real builtIn600 = result600.solution.psi(1) - result600.solution.psi(0);
    REQUIRE(builtIn600 > 0.0);
    REQUIRE(builtIn600 < builtIn300);

    const NewtonConfig parsed = newtonConfigFromJson(nlohmann::json{{"temperature_K", 325.0}});
    REQUIRE(parsed.temperature_K == Catch::Approx(325.0));
    REQUIRE_THROWS_AS(newtonConfigFromJson(nlohmann::json{{"temperature_K", -1.0}}),
                      std::invalid_argument);
}


TEST_CASE("Newton solver parses Sentaurus E2 band-to-band parameters",
          "[newton][btbt][json]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"band_to_band", {
            {"model", "e2"},
            {"A_cm_inv_s_inv_V_inv2", 3.4e21},
            {"B_V_per_cm", 22.6e6},
            {"source_integration", "transport_node_lumped"},
            {"jacobian", "frozen_field"},
        }},
    });
    REQUIRE(cfg.bandToBand.model == "e2");
    REQUIRE(cfg.bandToBand.prefactorA_SI == Catch::Approx(3.4e23));
    REQUIRE(cfg.bandToBand.exponentialB_V_per_m == Catch::Approx(2.26e9));
    REQUIRE(cfg.bandToBand.sourceIntegration == "transport_node_lumped");
    REQUIRE(cfg.bandToBand.jacobian == "frozen_field");
}

static void requireFiniteNewtonSolution(const NewtonResult& result, Index nodeCount)
{
    REQUIRE(std::isfinite(result.initialResidualNorm));
    REQUIRE(std::isfinite(result.finalResidualNorm));
    for (Index i = 0; i < nodeCount; ++i) {
        const int ii = static_cast<int>(i);
        REQUIRE(std::isfinite(result.solution.psi(ii)));
        REQUIRE(std::isfinite(result.solution.phin(ii)));
        REQUIRE(std::isfinite(result.solution.phip(ii)));
        REQUIRE(std::isfinite(result.solution.n(ii)));
        REQUIRE(std::isfinite(result.solution.p(ii)));
        REQUIRE(result.solution.n(ii) >= 0.0);
        REQUIRE(result.solution.p(ii) >= 0.0);
    }
}


TEST_CASE("NewtonSolver: high doping gradient reverse bias does not diverge", "[newton][stability]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    std::vector<RegionDopingSpec> specs = {
        {"n_region", 5.0e22, 0.0},
        {"p_region", 0.0, 1.0e21},
    };
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, specs);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 8;
    cfg.reltol = 1.0e-6;
    cfg.abstol = 1.0e-18;
    cfg.lineSearch = true;
    cfg.verbose = false;

    const NewtonResult result = runNewton(
        mesh, matdb, doping, {{"anode", -0.10}, {"cathode", 0.0}}, cfg);

    REQUIRE(result.iters <= cfg.maxIter);
    requireFiniteNewtonSolution(result, mesh.numNodes());
    REQUIRE(result.finalResidualNorm <= result.initialResidualNorm * 1.0e6);
}


TEST_CASE("NewtonSolver: multi-terminal contacted mesh accepts distinct biases", "[newton][contacts]")
{
    DeviceMesh mesh;
    const double L = 1.0e-6;
    Node n0; n0.id = 0; n0.x = 0.0; n0.y = 0.0; mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = L;   n1.y = 0.0; mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = L;   n2.y = L;   mesh.addNode(n2);
    Node n3; n3.id = 3; n3.x = 0.0; n3.y = L;   mesh.addNode(n3);
    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 2}; mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 0; c1.node_ids = {0, 2, 3}; mesh.addCell(c1);
    Region r0; r0.id = 0; r0.name = "p_region"; r0.material = "Si"; r0.cell_ids = {0, 1}; mesh.addRegion(r0);
    Contact body; body.id = 0; body.name = "body"; body.region_id = 0; body.node_ids = {0}; mesh.addContact(body);
    Contact source; source.id = 1; source.name = "source"; source.region_id = 0; source.node_ids = {1}; mesh.addContact(source);
    Contact gate; gate.id = 2; gate.name = "gate"; gate.region_id = 0; gate.node_ids = {2}; mesh.addContact(gate);
    Contact drain; drain.id = 3; drain.name = "drain"; drain.region_id = 0; drain.node_ids = {3}; mesh.addContact(drain);
    mesh.buildEdges();

    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(
        mesh, std::vector<RegionDopingSpec>{{"p_region", 0.0, 1.0e21}});

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.warmStart = true;

    const NewtonResult result = runNewton(
        mesh,
        matdb,
        doping,
        {{"body", 0.0}, {"source", 0.02}, {"gate", 0.04}, {"drain", 0.06}},
        cfg);

    REQUIRE(result.iters == 0);
    requireFiniteNewtonSolution(result, mesh.numNodes());
    REQUIRE(result.solution.phin(0) == Catch::Approx(0.0));
    REQUIRE(result.solution.phip(0) == Catch::Approx(0.0));
    REQUIRE(result.solution.phin(1) == Catch::Approx(0.02));
    REQUIRE(result.solution.phip(1) == Catch::Approx(0.02));
    REQUIRE(result.solution.phin(2) == Catch::Approx(0.04));
    REQUIRE(result.solution.phip(2) == Catch::Approx(0.04));
    REQUIRE(result.solution.phin(3) == Catch::Approx(0.06));
    REQUIRE(result.solution.phip(3) == Catch::Approx(0.06));
}


TEST_CASE("NewtonSolver: high-bias ohmic contacts keep quasi-Fermi boundary targets when relaxation is disabled",
          "[newton][contacts]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.maxIter = 0;
    cfg.reltol = 0.0;
    cfg.abstol = 0.0;
    cfg.warmStart = true;
    cfg.contactBoundaryMinorityElectronRelaxation = false;

    const Real anodeBias = 0.828125;
    const NewtonResult result = runNewton(
        mesh,
        matdb,
        doping,
        {{"anode", anodeBias}, {"cathode", 0.0}},
        cfg);

    REQUIRE(result.iters == 0);
    requireFiniteNewtonSolution(result, mesh.numNodes());
    for (Index nid : mesh.getContact(1).node_ids) {
        const int ii = static_cast<int>(nid);
        REQUIRE(result.solution.phin(ii) == Catch::Approx(anodeBias).margin(1.0e-10));
        REQUIRE(result.solution.phip(ii) == Catch::Approx(anodeBias).margin(1.0e-10));
    }
    for (Index nid : mesh.getContact(0).node_ids) {
        const int ii = static_cast<int>(nid);
        REQUIRE(result.solution.phin(ii) == Catch::Approx(0.0).margin(1.0e-10));
        REQUIRE(result.solution.phip(ii) == Catch::Approx(0.0).margin(1.0e-10));
    }
}


TEST_CASE("NewtonSolver: floor scale diagnostics preserve carrier row qualification", "[newton][carrier_row_convergence]")
{
    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1e-3;
    cfg.scaleFloor = 1e-30;
    cfg.minCarrierDensity_m3 = 1.0;
    CoupledDDCarrierTermDiagnostic weak;
    weak.nodeId = 13293;
    weak.electronContinuityActive = true;
    weak.holeContinuityActive = false;
    weak.electronDensity_m3 = 2.0;
    weak.electronFluxAbsSum = 5e-33;
    weak.electronResidual = 2.08e-33;
    auto strong = weak;
    strong.nodeId = 1;
    strong.electronFluxAbsSum = 1e-20;
    strong.electronResidual = 2e-23;
    auto equal = weak;
    equal.nodeId = 2;
    equal.electronFluxAbsSum = 1e-30;
    equal.electronResidual = 0;
    auto excluded = weak;
    excluded.electronContinuityActive = false;
    const auto result = evaluateCarrierRowConvergence({weak, strong, equal, excluded}, cfg);
    REQUIRE_FALSE(result.satisfied);
    REQUIRE(result.violations.size() == 2);
    CHECK(result.qualifiedRowCount == 3);
    CHECK(result.floorLimited.rowCount == 2);
    CHECK(result.floorLimited.violationCount == 1);
    CHECK(result.nonFloorLimited.rowCount == 1);
    CHECK(result.nonFloorLimited.violationCount == 1);
    CHECK(result.floorLimited.maxRatio == Catch::Approx(0.00208));
    CHECK(result.floorLimited.maxAbsoluteResidual / 1e-33 == Catch::Approx(2.08));
    CHECK(result.violations[0].floorLimited);
    CHECK(result.violations[0].physicalScale / 1e-33 == Catch::Approx(5.0));
    CHECK_FALSE(result.violations[1].floorLimited);
    cfg.floorLimitedAction = "report";
    const auto weakOnly = evaluateCarrierRowConvergence({weak}, cfg);
    REQUIRE(weakOnly.satisfied);
    REQUIRE(weakOnly.violations.size() == 1);
    CHECK_FALSE(weakOnly.violations[0].blocksAcceptance);
    CHECK(weakOnly.blockingViolationCount == 0);
    const auto mixed = evaluateCarrierRowConvergence({weak, strong}, cfg);
    CHECK_FALSE(mixed.satisfied);
    CHECK(mixed.violations.size() == 2);
    CHECK(mixed.blockingViolationCount == 1);
    cfg.floorLimitedAction = "invalid";
    CHECK_THROWS_AS(evaluateCarrierRowConvergence({weak}, cfg), std::invalid_argument);
    cfg.floorLimitedAction = "enforce";
    cfg.mode = "report";
    const auto report = evaluateCarrierRowConvergence({weak, strong, equal}, cfg);
    CHECK_FALSE(report.enforced);
    CHECK_FALSE(report.satisfied);
    CHECK(report.floorLimited.violationCount == result.floorLimited.violationCount);
    cfg.scaleFloor = 0;
    const auto noFloor = evaluateCarrierRowConvergence({weak}, cfg);
    CHECK(noFloor.floorLimited.rowCount == 0);
    CHECK(noFloor.nonFloorLimited.rowCount == 1);
}

TEST_CASE("NewtonSolver: carrier row convergence reports unbalanced generation rows", "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic row;
    row.nodeId = 7;
    row.electronFlux = 0.0;
    row.electronRecombination = -1.0;
    row.electronImpact = 0.0;
    row.electronResidual = -1.0;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "report";
    cfg.epsRow = 1.0e-3;
    cfg.scaleFloor = 1.0e-30;

    const NewtonCarrierRowConvergenceEvaluation evaluation =
        evaluateCarrierRowConvergence({row}, cfg);

    REQUIRE(evaluation.enabled);
    REQUIRE_FALSE(evaluation.enforced);
    REQUIRE_FALSE(evaluation.satisfied);
    REQUIRE(evaluation.violations.size() == 1);
    CHECK(evaluation.violations.front().nodeId == 7);
    CHECK(evaluation.violations.front().carrier == "electron");
    CHECK(evaluation.violations.front().ratio == Catch::Approx(1.0));
}


TEST_CASE("NewtonSolver: carrier row convergence ignores balanced local rows", "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic row;
    row.nodeId = 3;
    row.electronFlux = 1.0;
    row.electronRecombination = -1.0;
    row.electronResidual = 0.0;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1.0e-3;
    cfg.scaleFloor = 1.0e-30;

    const NewtonCarrierRowConvergenceEvaluation evaluation =
        evaluateCarrierRowConvergence({row}, cfg);

    REQUIRE(evaluation.enabled);
    REQUIRE(evaluation.enforced);
    REQUIRE(evaluation.satisfied);
    CHECK(evaluation.violations.empty());
}


TEST_CASE("NewtonSolver: carrier row convergence ignores flux-only rows",
          "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic row;
    row.nodeId = 4;
    row.holeFlux = 5.0e-2;
    row.holeFluxAbsSum = 1.0;
    row.holeRecombination = -1.0e-8;
    row.holeImpact = 0.0;
    row.holeResidual = 5.0e-2;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1.0e-3;
    cfg.scaleFloor = 1.0e-30;
    cfg.minSourceScaleFraction = 1.0e-3;

    const NewtonCarrierRowConvergenceEvaluation evaluation =
        evaluateCarrierRowConvergence({row}, cfg);

    REQUIRE(evaluation.enabled);
    REQUIRE(evaluation.enforced);
    REQUIRE(evaluation.satisfied);
    CHECK(evaluation.violations.empty());
}


TEST_CASE("NewtonSolver: carrier row convergence ignores sources below absolute floor",
          "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic row;
    row.nodeId = 5;
    row.electronRecombination = -1.0e-13;
    row.electronResidual = -1.0e-13;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1.0e-3;
    cfg.scaleFloor = 1.0e-30;
    cfg.minSourceScaleFraction = 0.0;
    cfg.minSourceScale = 1.0e-12;

    const NewtonCarrierRowConvergenceEvaluation ignored =
        evaluateCarrierRowConvergence({row}, cfg);
    REQUIRE(ignored.satisfied);
    CHECK(ignored.violations.empty());

    row.electronRecombination = -1.0e-11;
    row.electronResidual = -1.0e-11;
    const NewtonCarrierRowConvergenceEvaluation enforced =
        evaluateCarrierRowConvergence({row}, cfg);
    REQUIRE_FALSE(enforced.satisfied);
    REQUIRE(enforced.violations.size() == 1);
}


TEST_CASE("NewtonSolver: carrier row convergence qualifies active density and flux rows",
          "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic activeDensity;
    activeDensity.nodeId = 10;
    activeDensity.holeDensity_m3 = 1.0e16;
    activeDensity.holeResidual = 2.0e-29;

    CoupledDDCarrierTermDiagnostic activeFlux;
    activeFlux.nodeId = 11;
    activeFlux.holeDensity_m3 = 1.0;
    activeFlux.holeFluxAbsSum = 1.0e-3;
    activeFlux.holeResidual = 2.0e-5;

    CoupledDDCarrierTermDiagnostic inactive;
    inactive.nodeId = 12;
    inactive.holeDensity_m3 = 1.0;
    inactive.holeFluxAbsSum = 1.0e-9;
    inactive.holeResidual = 1.0e-9;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1.0e-3;
    cfg.minSourceScale = 1.0;
    cfg.minCarrierDensity_m3 = 1.0e16;
    cfg.minFluxScaleFraction = 1.0e-4;

    const auto evaluation = evaluateCarrierRowConvergence(
        {activeDensity, activeFlux, inactive}, cfg);

    REQUIRE_FALSE(evaluation.satisfied);
    REQUIRE(evaluation.violations.size() == 2);
    CHECK(evaluation.qualifiedRowCount == 2);
    CHECK(evaluation.ignoredRowCount == 4);
    CHECK(evaluation.violations[0].densityQualified);
    CHECK_FALSE(evaluation.violations[0].fluxQualified);
    CHECK_FALSE(evaluation.violations[1].densityQualified);
    CHECK(evaluation.violations[1].fluxQualified);
}


TEST_CASE("NewtonSolver: parses carrier row physical qualification controls",
          "[newton][carrier_row_convergence][config]")
{
    const NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"carrier_row_convergence", {
            {"mode", "report"},
            {"min_source_global_fraction", 1.0e-5},
            {"min_carrier_density_m3", 1.0e16},
            {"min_flux_scale_fraction", 1.0e-6},
            {"min_flux_scale", 1.0e-20},
        }}
    });
    CHECK(cfg.carrierRowConvergence.minSourceGlobalFraction == Catch::Approx(1.0e-5));
    CHECK(cfg.carrierRowConvergence.minCarrierDensity_m3 == Catch::Approx(1.0e16));
    CHECK(cfg.carrierRowConvergence.minFluxScaleFraction == Catch::Approx(1.0e-6));
    CHECK(cfg.carrierRowConvergence.minFluxScale == Catch::Approx(1.0e-20));

    REQUIRE_THROWS_AS(newtonConfigFromJson(nlohmann::json{
        {"carrier_row_convergence", {{"min_carrier_density_m3", -1.0}}}
    }), std::invalid_argument);
}


TEST_CASE("NewtonSolver: carrier row convergence ignores globally negligible sources",
          "[newton][carrier_row_convergence]")
{
    CoupledDDCarrierTermDiagnostic dominant;
    dominant.nodeId = 20;
    dominant.holeRecombination = 1.0;
    dominant.holeResidual = 0.0;

    CoupledDDCarrierTermDiagnostic negligible;
    negligible.nodeId = 21;
    negligible.holeRecombination = 1.0e-9;
    negligible.holeResidual = 1.0e-9;

    NewtonCarrierRowConvergenceConfig cfg;
    cfg.mode = "enforce";
    cfg.epsRow = 1.0e-3;
    cfg.minSourceScaleFraction = 0.0;
    cfg.minSourceGlobalFraction = 1.0e-6;

    const auto evaluation = evaluateCarrierRowConvergence({dominant, negligible}, cfg);
    REQUIRE(evaluation.satisfied);
    CHECK(evaluation.qualifiedRowCount == 1);
    CHECK(evaluation.ignoredRowCount == 3);
}


TEST_CASE("NewtonSolver: global continuity closure compares contact flux with free-node source",
          "[newton][global_continuity_closure]")
{
    std::vector<CoupledDDCarrierTermDiagnostic> rows(3);
    rows[0].nodeId = 0;
    rows[0].electronFlux = -2.0;
    rows[0].holeFlux = -3.0;
    rows[1].nodeId = 1;
    rows[1].electronRecombination = -2.0;
    rows[1].holeRecombination = -3.0;
    rows[2].nodeId = 2;

    NewtonGlobalContinuityClosureConfig cfg;
    cfg.mode = "enforce";
    cfg.tolerance = 1.0e-3;
    cfg.sourceFloor = 1.0e-12;

    const auto balanced =
        evaluateGlobalContinuityClosure(rows, {0, 2}, {0, 2}, cfg);
    REQUIRE(balanced.enabled);
    REQUIRE(balanced.enforced);
    REQUIRE(balanced.satisfied);
    CHECK(balanced.electron.ratio == Catch::Approx(0.0));
    CHECK(balanced.hole.ratio == Catch::Approx(0.0));

    rows[0].holeFlux = -1.0;
    const auto unbalanced =
        evaluateGlobalContinuityClosure(rows, {0, 2}, {0, 2}, cfg);
    REQUIRE_FALSE(unbalanced.satisfied);
    CHECK(unbalanced.electron.ratio == Catch::Approx(0.0));
    CHECK(unbalanced.hole.ratio == Catch::Approx(2.0 / 3.0));

    rows[0].holeFlux = -1.0;
    rows[1].holeRecombination = 0.0;
    cfg.sourceFloor = 0.5;
    const auto contactOnlyMismatch =
        evaluateGlobalContinuityClosure(rows, {0, 2}, {0, 2}, cfg);
    REQUIRE_FALSE(contactOnlyMismatch.satisfied);
    REQUIRE(contactOnlyMismatch.hole.qualified);
    CHECK(contactOnlyMismatch.hole.ratio == Catch::Approx(1.0));

    rows[0].holeFlux = 0.4;
    rows[1].holeRecombination = 0.0;
    cfg.sourceFloor = 1.0;
    cfg.absoluteTolerance = 0.2;
    const auto absoluteRejected =
        evaluateGlobalContinuityClosure(rows, {0, 2}, {0, 2}, cfg);
    REQUIRE_FALSE(absoluteRejected.satisfied);
    REQUIRE_FALSE(absoluteRejected.hole.qualified);
    REQUIRE_FALSE(absoluteRejected.hole.satisfied);
    CHECK(absoluteRejected.hole.mismatch == Catch::Approx(0.4));

    cfg.absoluteTolerance = 0.5;
    const auto absoluteAccepted =
        evaluateGlobalContinuityClosure(rows, {0, 2}, {0, 2}, cfg);
    REQUIRE(absoluteAccepted.satisfied);
    REQUIRE_FALSE(absoluteAccepted.hole.qualified);
    REQUIRE(absoluteAccepted.hole.satisfied);
}


TEST_CASE("NewtonSolver: global continuity closure survives strongly cancelling sums",
          "[newton][global_continuity_closure][precision]")
{
    std::vector<CoupledDDCarrierTermDiagnostic> rows(5);
    rows[0].electronFlux = 1.0e16;
    rows[1].electronFlux = 1.0;
    rows[2].electronFlux = -1.0e16;
    rows[3].electronRecombination = 1.0;

    NewtonGlobalContinuityClosureConfig cfg;
    cfg.mode = "enforce";
    cfg.tolerance = 1.0e-12;
    cfg.sourceFloor = 0.0;

    const auto evaluation = evaluateGlobalContinuityClosure(
        rows, {0, 1, 2}, {}, cfg);
    REQUIRE(evaluation.satisfied);
    CHECK(evaluation.electron.contactFlux == Catch::Approx(1.0));
    CHECK(evaluation.electron.integratedSource == Catch::Approx(1.0));
    CHECK(evaluation.electron.ratio == Catch::Approx(0.0));
}


TEST_CASE("NewtonSolver: closure reporting and final enforcement do not change merit trajectory",
          "[newton][global_continuity_closure][line_search]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.05}, {"cathode", 0.0}};

    NewtonConfig baseCfg = newtonConfig();
    baseCfg.lineSearchMode = "merit";
    baseCfg.diagnostics = true;
    baseCfg.globalContinuityClosure.mode = "off";
    const NewtonResult baseline = runNewton(
        mesh, matdb, doping, biases, baseCfg);
    REQUIRE(baseline.converged);
    REQUIRE_FALSE(baseline.history.empty());

    auto requireSameTrajectory = [&](const NewtonResult& candidate) {
        REQUIRE(candidate.converged);
        REQUIRE(candidate.history.size() == baseline.history.size());
        CHECK(candidate.initialResidualNorm ==
              Catch::Approx(baseline.initialResidualNorm).margin(1.0e-18));
        for (std::size_t i = 0; i < baseline.history.size(); ++i) {
            CHECK(candidate.history[i].dampingFactor ==
                  Catch::Approx(baseline.history[i].dampingFactor).margin(1.0e-18));
            CHECK(candidate.history[i].residualNorm ==
                  Catch::Approx(baseline.history[i].residualNorm).margin(1.0e-18));
            CHECK(candidate.history[i].lineSearchAttempts ==
                  baseline.history[i].lineSearchAttempts);
        }
        CHECK((candidate.solution.psi - baseline.solution.psi).norm() ==
              Catch::Approx(0.0).margin(1.0e-15));
        CHECK((candidate.solution.phin - baseline.solution.phin).norm() ==
              Catch::Approx(0.0).margin(1.0e-15));
        CHECK((candidate.solution.phip - baseline.solution.phip).norm() ==
              Catch::Approx(0.0).margin(1.0e-15));
    };

    NewtonConfig reportCfg = baseCfg;
    reportCfg.globalContinuityClosure.mode = "report";
    const NewtonResult reported = runNewton(
        mesh, matdb, doping, biases, reportCfg);
    requireSameTrajectory(reported);
    REQUIRE(reported.finalGlobalContinuityClosure.enabled);
    REQUIRE_FALSE(reported.finalGlobalContinuityClosure.enforced);

    if (compiledArithmeticPrecision == ArithmeticPrecision::Double &&
        !std::getenv("VELA_NEWTON_SHARE_CONTINUITY_TERMS")) {
        auto both = reportCfg;
        both.carrierRowConvergence.mode = "report";
        PerformanceProfiler profiler({true, "unused.json"});
        ActivePerformanceProfilerScope active(&profiler);
        requireSameTrajectory(runNewton(mesh, matdb, doping, biases, both));
        const auto counters = profiler.toJson().at("counters");
        CHECK(counters.value("newton.continuity_shared_natural_hits", 0) > 0);
    }

    NewtonConfig enforceCfg = baseCfg;
    enforceCfg.globalContinuityClosure.mode = "enforce";
    // Make the final gate deliberately permissive here: this test isolates
    // the Newton path, while the evaluator tests above cover gate rejection.
    enforceCfg.globalContinuityClosure.sourceFloor = 1.0e30;
    enforceCfg.globalContinuityClosure.absoluteTolerance = 1.0e30;
    const NewtonResult enforced = runNewton(
        mesh, matdb, doping, biases, enforceCfg);
    requireSameTrajectory(enforced);
    REQUIRE(enforced.finalGlobalContinuityClosure.enabled);
    REQUIRE(enforced.finalGlobalContinuityClosure.enforced);
    REQUIRE(enforced.finalGlobalContinuityClosure.satisfied);
}


TEST_CASE("NewtonSolver: global continuity row stabilization preserves the exact solution",
          "[newton][global_continuity_closure][linear_stabilization]")
{
    constexpr int nodeCount = 3;
    constexpr int systemSize = 3 * nodeCount;
    std::vector<Eigen::Triplet<double>> triplets;
    for (int row = 0; row < systemSize; ++row) {
        triplets.emplace_back(row, row, 2.0 + row);
        if (row + 1 < systemSize)
            triplets.emplace_back(row, row + 1, 0.125);
    }
    SparseMatrixd original(systemSize, systemSize);
    original.setFromTriplets(triplets.begin(), triplets.end());
    original.makeCompressed();
    VectorXd rhs(systemSize);
    for (int row = 0; row < systemSize; ++row)
        rhs(row) = 0.25 + row;

    SparseMatrixd stabilized = original;
    VectorXd stabilizedRhs = rhs;
    REQUIRE(stabilizeGlobalContinuityLinearSystem(
        stabilized, stabilizedRhs, nodeCount, {0}, {0}));

    const int electronReplacementRow = nodeCount + 1;
    const int holeReplacementRow = 2 * nodeCount + 1;
    for (int col = 0; col < systemSize; ++col) {
        CHECK(stabilized.coeff(electronReplacementRow, col) ==
              Catch::Approx(original.coeff(nodeCount + 1, col) +
                            original.coeff(nodeCount + 2, col)));
        CHECK(stabilized.coeff(holeReplacementRow, col) ==
              Catch::Approx(original.coeff(2 * nodeCount + 1, col) +
                            original.coeff(2 * nodeCount + 2, col)));
    }
    CHECK(stabilizedRhs(electronReplacementRow) ==
          Catch::Approx(rhs(nodeCount + 1) + rhs(nodeCount + 2)));
    CHECK(stabilizedRhs(holeReplacementRow) ==
          Catch::Approx(rhs(2 * nodeCount + 1) + rhs(2 * nodeCount + 2)));

    Eigen::SparseLU<SparseMatrixd> originalSolver;
    originalSolver.compute(original);
    REQUIRE(originalSolver.info() == Eigen::Success);
    const VectorXd originalSolution = originalSolver.solve(rhs);
    Eigen::SparseLU<SparseMatrixd> stabilizedSolver;
    stabilizedSolver.compute(stabilized);
    REQUIRE(stabilizedSolver.info() == Eigen::Success);
    const VectorXd stabilizedSolution = stabilizedSolver.solve(stabilizedRhs);
    CHECK((stabilizedSolution - originalSolution).norm() ==
          Catch::Approx(0.0).margin(1.0e-12));

    LinearSolver woodburySolver;
    const VectorXd woodburySolution = solveGlobalContinuityStabilizedSystem(
        woodburySolver, original, rhs, nodeCount, {0}, {0});
    CHECK((woodburySolution - stabilizedSolution).norm() ==
          Catch::Approx(0.0).margin(1.0e-12));

    const NewtonConfig parsed = newtonConfigFromJson(nlohmann::json{{
        "global_continuity_closure",
        {{"mode", "enforce"},
         {"absolute_tolerance", 1.0e-13},
         {"linear_system_stabilization", "replace_free_row_sum"},
         {"feasibility_restoration", "linear_qf_projection"},
         {"feasibility_restoration_factor", 0.05}}}});
    CHECK(parsed.globalContinuityClosure.linearSystemStabilization ==
          "replace_free_row_sum");
    CHECK(parsed.globalContinuityClosure.feasibilityRestoration ==
          "linear_qf_projection");
    CHECK(parsed.globalContinuityClosure.feasibilityRestorationFactor ==
          Catch::Approx(0.05));
    const NewtonConfig finalRestorationParsed = newtonConfigFromJson(
        nlohmann::json{{
            "global_continuity_closure",
            {{"feasibility_restoration", "final_linear_qf_projection"}}}});
    CHECK(finalRestorationParsed.globalContinuityClosure.feasibilityRestoration ==
          "final_linear_qf_projection");
    CHECK(parsed.globalContinuityClosure.absoluteTolerance ==
          Catch::Approx(1.0e-13));
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "global_continuity_closure",
            {{"linear_system_stabilization", "unknown"}}}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "global_continuity_closure",
            {{"feasibility_restoration", "unknown"}}}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "global_continuity_closure",
            {{"feasibility_restoration_factor", 0.0}}}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{{
            "global_continuity_closure",
            {{"absolute_tolerance", -1.0}}}}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"continuity_row_scaling", true},
            {"global_continuity_closure",
             {{"linear_system_stabilization", "replace_free_row_sum"}}}}),
        std::invalid_argument);
}


TEST_CASE("NewtonSolver: accepts a feasible restart already below the configured stall floor",
          "[newton][restart][stall_residual_floor]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig seedCfg = newtonConfig();
    seedCfg.verbose = false;
    const auto biases = zeroBias();
    NewtonResult seed = runNewton(mesh, matdb, doping, biases, seedCfg);
    REQUIRE(seed.converged);

    DDSolution restart = seed.solution;
    restart.psi(4) += 1.0e-8;
    NewtonConfig restartCfg = seedCfg;
    restartCfg.warmStart = true;
    restartCfg.abstol = 1.0e-30;
    restartCfg.reltol = 1.0e-30;
    restartCfg.stallResidualFloor = 1.0e12;
    NewtonResult result = runNewton(
        mesh, matdb, doping, biases, restart, restartCfg);
    REQUIRE(result.converged);
    CHECK(result.iters == 0);
    CHECK(result.convergenceReason == "initial_stall_residual_floor");
}


TEST_CASE("NewtonSolver: linear QF projection restores both global continuity rows",
          "[newton][global_continuity_closure][feasibility_restoration]")
{
    constexpr int nodeCount = 3;
    constexpr int systemSize = 3 * nodeCount;
    std::vector<Eigen::Triplet<double>> triplets;
    for (int row = 0; row < systemSize; ++row)
        triplets.emplace_back(row, row, 1.0);
    // Free electron rows are 4 and 5; free hole rows are 7 and 8. Add
    // cross-carrier sensitivity so the projection must solve a 2x2 border.
    triplets.emplace_back(4, 4, 2.0);
    triplets.emplace_back(5, 5, 3.0);
    triplets.emplace_back(4, 7, 0.5);
    triplets.emplace_back(7, 4, 0.25);
    triplets.emplace_back(7, 7, 5.0);
    triplets.emplace_back(8, 8, 7.0);
    SparseMatrixd matrix(systemSize, systemSize);
    matrix.setFromTriplets(triplets.begin(), triplets.end());
    matrix.makeCompressed();

    VectorXd residual = VectorXd::Zero(systemSize);
    residual(4) = 1.25;
    residual(5) = -0.5;
    residual(7) = -2.0;
    residual(8) = 0.75;
    VectorXd step = VectorXd::Zero(systemSize);
    step(4) = 0.1;
    step(5) = -0.2;
    step(7) = 0.3;
    step(8) = -0.1;
    const VectorXd originalStep = step;

    REQUIRE(restoreGlobalContinuityLinearizedStep(
        step, matrix, residual, nodeCount, {0}, {0}));
    const VectorXd projectedResidual = residual + matrix * step;
    CHECK(projectedResidual(4) + projectedResidual(5) ==
          Catch::Approx(0.0).margin(1.0e-12));
    CHECK(projectedResidual(7) + projectedResidual(8) ==
          Catch::Approx(0.0).margin(1.0e-12));
    for (int i = 0; i < nodeCount; ++i)
        CHECK(step(i) == Catch::Approx(originalStep(i)));
    CHECK(step(nodeCount) == Catch::Approx(originalStep(nodeCount)));
    CHECK(step(2 * nodeCount) == Catch::Approx(originalStep(2 * nodeCount)));
}


TEST_CASE("NewtonSolver: Gummel density recovery jumps a dead carrier row",
          "[newton][carrier_row_recovery]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution dead;
    dead.psi = VectorXd::Zero(n);
    dead.phin = VectorXd::Zero(n);
    dead.phip = VectorXd::Zero(n);
    dead.n = VectorXd::Constant(n, 1.0e4);
    dead.p = VectorXd::Constant(n, 1.0e4);
    dead.phin(4) = 8.0;
    dead.n(4) = 1.0e-120;

    NewtonCarrierRowConvergenceViolation violation;
    violation.nodeId = 4;
    violation.carrier = "electron";
    violation.residual = -1.0;
    violation.scale = 1.0;
    violation.ratio = 1.0;

    NewtonCarrierRowRecoveryConfig recovery;
    recovery.mode = "gummel_density";

    const NewtonCarrierRowRecoveryResult recovered =
        recoverCarrierRowsWithGummelDensity(
            mesh, matdb, doping, zeroBias(), cfg, dead, {violation}, recovery);

    REQUIRE(recovered.attempted);
    CHECK(recovered.electronRowsUpdated >= 1);
    CHECK(recovered.solution.n(4) > 1.0e8);
    CHECK(recovered.solution.phin(4) < 1.0);
    CHECK(recovered.maxPsiDelta_V == Catch::Approx(0.0));
}


TEST_CASE("NewtonSolver: Fermi-Dirac Gummel density recovery is available",
          "[newton][carrier_row_recovery][fermi_dirac]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";
    cfg.carrierStatistics.model = "fermi_dirac";

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution dead;
    dead.psi = VectorXd::Zero(n);
    dead.phin = VectorXd::Zero(n);
    dead.phip = VectorXd::Zero(n);
    dead.n = VectorXd::Constant(n, 1.0e4);
    dead.p = VectorXd::Constant(n, 1.0e4);
    dead.phin(4) = 8.0;
    dead.n(4) = 1.0e-120;

    NewtonCarrierRowConvergenceViolation violation;
    violation.nodeId = 4;
    violation.carrier = "electron";
    violation.residual = -1.0;
    violation.scale = 1.0;
    violation.ratio = 1.0;

    NewtonCarrierRowRecoveryConfig recovery;
    recovery.mode = "gummel_density";

    const NewtonCarrierRowRecoveryResult recovered =
        recoverCarrierRowsWithGummelDensity(
            mesh, matdb, doping, zeroBias(), cfg, dead, {violation}, recovery);

    REQUIRE(recovered.attempted);
    CHECK(recovered.electronRowsUpdated >= 1);
    CHECK(std::isfinite(recovered.solution.n(4)));
    CHECK(std::isfinite(recovered.solution.phin(4)));
    CHECK(recovered.solution.n(4) > 1.0e8);
    CHECK(recovered.solution.phin(4) < 1.0);
    CHECK(recovered.maxPsiDelta_V == Catch::Approx(0.0));
}


TEST_CASE("NewtonSolver: density recovery updates the authoritative referenced QF state",
          "[newton][carrier_row_recovery][qf_reference]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution dead;
    dead.psi = VectorXd::Zero(n);
    dead.phin = VectorXd::Zero(n);
    dead.phip = VectorXd::Zero(n);
    dead.n = VectorXd::Constant(n, 1e4);
    dead.p = VectorXd::Constant(n, 1e4);
    dead.phin(4) = 8.0;
    dead.phip(4) = -8.0;
    dead.n(4) = dead.p(4) = 1e-120;
    NewtonCarrierRowConvergenceViolation electron;
    electron.nodeId = 4;
    electron.carrier = "electron";
    auto hole = electron;
    hole.carrier = "hole";
    NewtonCarrierRowRecoveryConfig recovery;
    recovery.mode = "gummel_density";
    const auto plain = recoverCarrierRowsWithGummelDensity(
        mesh, matdb, doping, zeroBias(), cfg, dead, {electron, hole}, recovery);
    dead.electronQfReference = VectorXd::Constant(n, 2.0);
    dead.holeQfReference = VectorXd::Constant(n, -1.0);
    dead.phinIncrement = dead.phin - dead.electronQfReference;
    dead.phipIncrement = dead.phip - dead.holeQfReference;
    const auto referenced = recoverCarrierRowsWithGummelDensity(
        mesh, matdb, doping, zeroBias(), cfg, dead, {electron, hole}, recovery);
    REQUIRE(referenced.attempted);
    CHECK(referenced.solution.n(4) > 1e8);
    CHECK(referenced.solution.p(4) > 1e8);
    CHECK(referenced.solution.electronQuasiFermiAt(4)
          == Catch::Approx(plain.solution.phin(4)).margin(1e-14));
    CHECK(referenced.solution.holeQuasiFermiAt(4)
          == Catch::Approx(plain.solution.phip(4)).margin(1e-14));
    CHECK(referenced.solution.electronQfReference(4) == 2.0);
    CHECK(referenced.solution.holeQfReference(4) == -1.0);
}


TEST_CASE("NewtonSolver: initial abstol cannot accept an unbalanced carrier row",
          "[newton][carrier_row_convergence][carrier_row_recovery][initial_abstol]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";
    cfg.warmStart = true;
    cfg.abstol = 1.0e100;
    cfg.reltol = 0.0;
    cfg.maxIter = 0;
    cfg.verbose = false;
    cfg.carrierRowConvergence.mode = "enforce";
    cfg.carrierRowConvergence.epsRow = 1.0e-3;
    cfg.carrierRowConvergence.minSourceScaleFraction = 0.0;
    cfg.carrierRowConvergence.minSourceScale = 1.0e-30;
    cfg.carrierRowRecovery.mode = "gummel_density";
    cfg.carrierRowRecovery.maxAttempts = 1;
    cfg.carrierRowRecovery.maxCycles = 1;

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution dead;
    dead.psi = VectorXd::Zero(n);
    dead.phin = VectorXd::Zero(n);
    dead.phip = VectorXd::Zero(n);
    dead.phin(4) = 8.0;
    dead.n = VectorXd::Zero(n);
    dead.p = VectorXd::Zero(n);

    const NewtonResult result = runNewton(
        mesh, matdb, doping, zeroBias(), dead, cfg);

    REQUIRE(result.carrierRowRecovery.attempted);
    CHECK(result.carrierRowRecovery.cyclesAttempted >= 1);
    CHECK(result.convergenceReason != "initial_abstol");
}


TEST_CASE("NewtonSolver: recovery retains accepted updates before retry",
          "[newton][carrier_row_recovery][iteration_accounting]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";
    cfg.warmStart = true;
    cfg.abstol = 0.0;
    cfg.reltol = 0.0;
    cfg.maxIter = 1;
    cfg.verbose = false;
    cfg.carrierRowConvergence.mode = "enforce";
    cfg.carrierRowConvergence.epsRow = 1.0e-8;
    cfg.carrierRowConvergence.minSourceScaleFraction = 0.0;
    cfg.carrierRowConvergence.minSourceScale = 1.0e-30;
    cfg.carrierRowRecovery.mode = "gummel_density";
    cfg.carrierRowRecovery.maxAttempts = 1;
    cfg.carrierRowRecovery.maxCycles = GENERATE(1, 2);

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution initial;
    initial.psi = VectorXd::Zero(n);
    initial.phin = VectorXd::Zero(n);
    initial.phip = VectorXd::Zero(n);
    initial.n = VectorXd::Zero(n);
    initial.p = VectorXd::Zero(n);
    initial.phin(4) = 0.1;
    const NewtonResult result = runNewton(mesh, matdb, doping, zeroBias(), initial, cfg);

    REQUIRE(result.carrierRowRecovery.attempted);
    const auto retryStart = std::find_if(result.trace.begin() + 1, result.trace.end(),
        [](const auto& row) { return row.iter == 0; });
    REQUIRE(retryStart != result.trace.end());
    REQUIRE(std::any_of(result.trace.begin(), retryStart,
        [](const auto& row) { return row.iter > 0 && row.lineSearchAccepted; }));
    const int accepted = static_cast<int>(std::count_if(result.trace.begin(), result.trace.end(),
        [](const auto& row) { return row.iter > 0 && row.lineSearchAccepted; }));
    CHECK(result.iters == accepted);
    CHECK(result.solution.iters == accepted);
}


TEST_CASE("NewtonSolver: Gummel density recovery uses Ohmic contact densities",
          "[newton][carrier_row_recovery][contact_bc]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.recombination = {"srh"};
    cfg.mobility.model = "constant";

    const int n = static_cast<int>(mesh.numNodes());
    DDSolution clean;
    clean.psi = VectorXd::Zero(n);
    clean.phin = VectorXd::Zero(n);
    clean.phip = VectorXd::Zero(n);
    clean.n = VectorXd::Constant(n, 1.0e4);
    clean.p = VectorXd::Constant(n, 1.0e4);
    clean.phin(4) = 8.0;
    clean.n(4) = 1.0e-120;

    DDSolution polluted = clean;
    polluted.n(0) = 1.0e60;
    polluted.p(0) = 1.0e-60;
    polluted.n(1) = 1.0e-60;
    polluted.p(1) = 1.0e60;
    polluted.n(2) = 1.0e-60;
    polluted.p(2) = 1.0e60;
    polluted.n(3) = 1.0e60;
    polluted.p(3) = 1.0e-60;

    NewtonCarrierRowConvergenceViolation violation;
    violation.nodeId = 4;
    violation.carrier = "electron";
    violation.residual = -1.0;
    violation.scale = 1.0;
    violation.ratio = 1.0;

    NewtonCarrierRowRecoveryConfig recovery;
    recovery.mode = "gummel_density";

    const NewtonCarrierRowRecoveryResult fromClean =
        recoverCarrierRowsWithGummelDensity(
            mesh, matdb, doping, zeroBias(), cfg, clean, {violation}, recovery);
    const NewtonCarrierRowRecoveryResult fromPolluted =
        recoverCarrierRowsWithGummelDensity(
            mesh, matdb, doping, zeroBias(), cfg, polluted, {violation}, recovery);

    REQUIRE(fromClean.attempted);
    REQUIRE(fromPolluted.attempted);
    CHECK(fromPolluted.solution.n(4) == Catch::Approx(fromClean.solution.n(4)).epsilon(1.0e-12));
}


TEST_CASE("NewtonConfig unit_scaling default Auger coefficients are TCAD internal",
          "[newton][recombination][auger][scaling]")
{
    const nlohmann::json json = {
        {"recombination", {"srh", "auger"}}
    };

    const NewtonConfig legacy = newtonConfigFromJson(json);
    REQUIRE(legacy.augerCn == Catch::Approx(2.90e-43));
    REQUIRE(legacy.augerCp == Catch::Approx(1.028e-43));

    const NewtonConfig scaled = newtonConfigFromJson(
        json, UnitScalingConfig{UnitScalingMode::UnitScaling});
    REQUIRE(scaled.augerCn == Catch::Approx(2.90e-31));
    REQUIRE(scaled.augerCp == Catch::Approx(1.028e-31));
}



TEST_CASE("NewtonSolver: restoration audit measures conditioning and capped prediction",
          "[newton][global_continuity_closure][restoration_audit]")
{
    SparseMatrixd matrix(3, 3);
    std::vector<Eigen::Triplet<double>> entries{{0, 0, 1}, {1, 1, 1}, {2, 2, 2}};
    matrix.setFromTriplets(entries.begin(), entries.end());
    VectorXd residual(3); residual << 0, 2, -4;
    VectorXd step = VectorXd::Zero(3);
    nlohmann::json audit;
    REQUIRE(restoreGlobalContinuityLinearizedStep(step, matrix, residual, 1, {}, {}, &audit));
    CHECK(audit.at("status") == "projected");
    CHECK(audit.at("normalized_condition_number").get<double>() == Catch::Approx(1));
    auto predicted = globalContinuityLinearizedSums(matrix, residual, step, 1, {}, {});
    CHECK(predicted[0] == Catch::Approx(0).margin(1e-14));
    CHECK(predicted[1] == Catch::Approx(0).margin(1e-14));
    step(1) = -0.5; step(2) = 0.5;
    predicted = globalContinuityLinearizedSums(matrix, residual, step, 1, {}, {});
    CHECK(predicted[0] == Catch::Approx(1.5));
    CHECK(predicted[1] == Catch::Approx(-3));

    entries = {{0, 0, 1}, {1, 1, 1}, {2, 1, 1}, {2, 2, 1e-6}};
    matrix.setFromTriplets(entries.begin(), entries.end());
    step.setZero();
    REQUIRE(restoreGlobalContinuityLinearizedStep(step, matrix, residual, 1, {}, {}, &audit));
    CHECK(audit.at("normalized_condition_number").get<double>() > 1e6);
    CHECK(audit.at("normalized_singular_values")[1].get<double>() < 1e-6);
    CHECK(std::abs(audit.at("multipliers")[0].get<double>()) > 1e10);

    entries = {{0, 0, 1}, {1, 1, 1}, {2, 1, 1}};
    matrix.setFromTriplets(entries.begin(), entries.end());
    step.setZero();
    CHECK_FALSE(restoreGlobalContinuityLinearizedStep(step, matrix, residual, 1, {}, {}, &audit));
    CHECK(audit.at("status") == "degenerate_gram");
    CHECK(step.norm() == 0);
}


TEST_CASE("NewtonSolver: restoration ideal alpha bound and Jacobian modes are explicit",
          "[newton][global_continuity_closure][restoration_audit]")
{
    NewtonGlobalContinuityClosureConfig config;
    config.absoluteTolerance = 1e-12;
    NewtonGlobalContinuityClosureEvaluation evaluation;
    evaluation.electron.mismatch = 1.84654e-12;
    evaluation.hole.mismatch = 3.42869e-12;
    const auto lower = globalContinuityIdealAlphaLowerBound(evaluation, config);
    CHECK(lower == Catch::Approx(1 - 1e-12 / 3.42869e-12));
    CHECK(0.5 < lower);
    CHECK(0.75 >= lower);
    evaluation.hole.mismatch = 0;
    evaluation.electron.mismatch = 0;
    CHECK(globalContinuityIdealAlphaLowerBound(evaluation, config) == 0);
    evaluation.electron.qualified = true;
    evaluation.electron.contactFlux = 1e-6;
    evaluation.electron.mismatch = 1e-7;
    CHECK(globalContinuityIdealAlphaLowerBound(evaluation, config) == Catch::Approx(0.9));
    const auto parsed = newtonConfigFromJson({{"global_continuity_closure", {
        {"audit_jsonl_file", "audit.jsonl"}, {"restoration_jacobian", "physical"}}}});
    CHECK(parsed.globalContinuityClosure.restorationJacobian == "physical");
    CHECK(parsed.globalContinuityClosure.auditJsonlFile == "audit.jsonl");
    CHECK(NewtonConfig{}.globalContinuityClosure.restorationJacobian == "stabilized");
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"global_continuity_closure", {
        {"restoration_jacobian", "unknown"}}}}), std::invalid_argument);
}



TEST_CASE("NewtonSolver: closure audit preserves the Newton trajectory and records replaced rows",
          "[newton][global_continuity_closure][restoration_audit]")
{
    const auto mesh = makePNMesh();
    MaterialDatabase matdb;
    const auto doping = makePNDoping(mesh);
    auto cfg = newtonConfig();
    cfg.verbose = false;
    cfg.globalContinuityClosure.mode = "report";
    cfg.globalContinuityClosure.linearSystemStabilization = "replace_free_row_sum";
    const auto plain = runNewton(mesh, matdb, doping, std::unordered_map<std::string, Real>{{"anode", 0.1}, {"cathode", 0.0}}, cfg);
    const std::filesystem::path path = "newton_closure_audit_test.jsonl";
    std::filesystem::remove(path);
    cfg.globalContinuityClosure.auditJsonlFile = path.string();
    const auto audited = runNewton(mesh, matdb, doping, std::unordered_map<std::string, Real>{{"anode", 0.1}, {"cathode", 0.0}}, cfg);
    CHECK(audited.converged == plain.converged);
    CHECK(audited.iters == plain.iters);
    CHECK(audited.finalResidualNorm == plain.finalResidualNorm);
    CHECK((audited.solution.psi - plain.solution.psi).norm() == 0);
    CHECK((audited.solution.phin - plain.solution.phin).norm() == 0);
    CHECK((audited.solution.phip - plain.solution.phip).norm() == 0);
    std::ifstream input(path);
    std::string line;
    int count = 0;
    while (std::getline(input, line)) {
        const auto record = nlohmann::json::parse(line);
        if (record.at("event") != "replacement_row") continue;
        ++count;
        CHECK(record.at("row_index").get<int>() >= static_cast<int>(mesh.numNodes()));
        CHECK(record.at("node_id").get<int>() >= 0);
        CHECK(record.at("rank_after").get<int>() >= 1);
        CHECK(record.contains("residual_before"));
        CHECK(record.contains("residual_after"));
    }
    CHECK(count == 2 * (audited.iters + 1));
    input.close();
    std::filesystem::remove(path);
}



TEST_CASE("NewtonSolver: final restoration audit includes rejected nonlinear candidates",
          "[newton][global_continuity_closure][restoration_audit]")
{
    const auto mesh = makePNMesh();
    MaterialDatabase matdb;
    const auto doping = makePNDoping(mesh);
    auto cfg = newtonConfig();
    const auto seed = runNewton(mesh, matdb, doping, zeroBias(), cfg);
    REQUIRE(seed.converged);
    auto initial = seed.solution;
    initial.phin(4) += 1e-4;
    cfg.maxIter = 0;
    cfg.warmStart = true;
    cfg.stallResidualFloor = 1e10;
    cfg.globalContinuityClosure.mode = "enforce";
    cfg.globalContinuityClosure.absoluteTolerance = 1e-100;
    cfg.globalContinuityClosure.tolerance = 1e-100;
    cfg.globalContinuityClosure.feasibilityRestoration = "final_linear_qf_projection";
    cfg.globalContinuityClosure.restorationJacobian = "physical";
    const std::filesystem::path path = "newton_final_restoration_audit_test.jsonl";
    std::filesystem::remove(path);
    cfg.globalContinuityClosure.auditJsonlFile = path.string();
    runNewton(mesh, matdb, doping, zeroBias(), initial, cfg);
    std::ifstream input(path);
    std::string line;
    int triggers = 0, trials = 0;
    while (std::getline(input, line)) {
        const auto record = nlohmann::json::parse(line);
        CHECK(record.at("restoration_jacobian") == "physical");
        if (record.at("event") == "final_restoration_trigger") {
            ++triggers;
            CHECK(record.at("projection").at("status") == "projected");
        } else if (record.at("event") == "final_restoration_trial") {
            ++trials;
            CHECK(record.contains("rejection_reason"));
            CHECK(record.contains("free_sum_inferred_mismatch"));
            CHECK(record.contains("actual_closure"));
            CHECK(record.contains("carrier_rows_satisfied"));
            CHECK(record.at("poisson_recorrect_applied") == false);
            CHECK(record.at("ideal_linear_infeasible").get<bool>() ==
                (record.at("alpha").get<double>() < record.at("ideal_alpha_lower_bound").get<double>()));
        }
    }
    CHECK(triggers == 1);
    CHECK(trials > 0);
    input.close();
    std::filesystem::remove(path);
}



TEST_CASE("NewtonSolver: roundoff audit separates reduction and real assembly permutations",
          "[newton][global_continuity_closure][roundoff_audit]")
{
    const auto reduction = globalContinuityReductionAudit({1e16, 1, -1e16});
    CHECK(reduction["sums"]["double"] == 0);
    CHECK(reduction["sums"]["neumaier"] == 1);
    CHECK(reduction["sums"]["quad"] == 1);
    CHECK(reduction["max_error_vs_quad"].get<double>() >= 1);
    const auto mesh = makePNMesh();
    MaterialDatabase matdb;
    const auto doping = makePNDoping(mesh);
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300, 1e-7, 1e-7);
    const int N = static_cast<int>(mesh.numNodes());
    VectorXd state = VectorXd::LinSpaced(3 * N, -0.001, 0.002);
    CoupledDDBoundaryConditions bcs;
    bcs.phin[0] = 0; bcs.phip[0] = 0;
    const auto base = assembler.residual(state, bcs);
    CoupledDDAssemblyAuditOptions options;
    CHECK((assembler.auditAssemblyResidual(state, bcs, options) - base).norm() == 0);
    options.edgeOrder.assign(mesh.numEdges(), 0);
    CHECK_THROWS_AS(assembler.auditAssemblyResidual(state, bcs, options), std::invalid_argument);
    NewtonGlobalContinuityClosureConfig cfg; cfg.mode = "report";
    const auto audit = auditGlobalContinuityRoundoff(assembler, state, bcs, cfg, mesh.numEdges());
    REQUIRE(audit["variants"].size() == 6);
    for (const auto& variant : audit["variants"]) {
        CHECK(variant["repeat_bitwise_changed_entries"] == 0);
        CHECK(variant["residual_linf_delta"].get<double>() <= 1e-8 * base.lpNorm<Eigen::Infinity>());
    }
    CHECK((assembler.residual(state, bcs) - base).norm() == 0);
}



TEST_CASE("NewtonSolver: physical restoration cannot close continuity through gauge rows",
          "[newton][global_continuity_closure][physical_restoration]")
{
    constexpr int N = 3;
    SparseMatrixd matrix(3 * N, 3 * N); matrix.setIdentity();
    VectorXd residual = VectorXd::Zero(3 * N);
    residual(N + 1) = 2; residual(2 * N + 1) = -4;
    residual(N + 2) = 0.25; residual(2 * N + 2) = 0.5;
    std::vector<CoupledDDCarrierTermDiagnostic> terms(N);
    terms[2].electronContinuityActive = false;
    terms[2].holeContinuityActive = false;
    VectorXd step = VectorXd::Zero(3 * N);
    nlohmann::json audit;
    REQUIRE(restoreGlobalContinuityLinearizedStep(step, matrix, residual, N, {0}, {0}, &audit, &terms));
    CHECK(step(N + 1) == -2); CHECK(step(2 * N + 1) == 4);
    CHECK(step(N + 2) == 0); CHECK(step(2 * N + 2) == 0);
    CHECK(audit["physical_rows_only"] == true);
    const VectorXd remaining = residual + matrix * step;
    CHECK(remaining(N + 1) == 0); CHECK(remaining(2 * N + 1) == 0);
    CHECK(remaining(N + 2) == 0.25); CHECK(remaining(2 * N + 2) == 0.5);
    const auto cfg = newtonConfigFromJson({{"global_continuity_closure", {
        {"restoration_physical_rows_only", true}, {"roundoff_audit", true}}}});
    CHECK(cfg.globalContinuityClosure.restorationPhysicalRowsOnly);
    CHECK(cfg.globalContinuityClosure.roundoffAudit);
}

TEST_CASE("CoupledDDAssembler: vector HFS continuity includes adjacent vertex feedback",
          "[newton][coupled][mobility][vector-hfs]")
{
    bool contactFallback = false;
    SECTION("bulk vector gradient") {}
    SECTION("contact electric field replaces vector gradient") { contactFallback = true; }
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.contactElectricFieldFallback = contactFallback;
    mobility.electronField.saturationVelocity = 1.0e4;
    mobility.holeField.saturationVelocity = 1.0e4;
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}));
    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state;
    state.psi.resize(N);
    state.phin.resize(N);
    state.phip.resize(N);
    state.psi << -0.02, 0.03, 0.01, -0.01, 0.005;
    state.phin << -0.07, 0.04, 0.08, -0.03, 0.02;
    state.phip << 0.06, -0.03, -0.05, 0.04, -0.01;
    const VectorXd x = assembler.pack(state);
    const Eigen::MatrixXd analytic = assembler.assembleJacobian(x, {});
    const Eigen::MatrixXd fd = assembler.finiteDifferenceJacobian(x, {}, 1.0e-7);
    // Normalize each continuity column without a unit floor: Poisson and the
    // other carrier must not conceal missing transverse-gradient feedback.
    for (int block : {1, 2}) {
        for (int column = 0; column < 3 * N; ++column) {
            const VectorXd a = analytic.block(block * N, column, N, 1);
            const VectorXd f = fd.block(block * N, column, N, 1);
            const Real scale = std::max(a.norm(), f.norm());
            CAPTURE(contactFallback, block, column, scale);
            if (scale > 0.0)
                CHECK((a - f).norm() / scale < 2.0e-5);
        }
    }

    // Remove only edge (0,4). Node 1 is a third vertex of its adjacent
    // triangle: changing its QF cannot affect the edge's frozen SG flux.
    DeviceMesh removed = mesh;
    bool found = false;
    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const auto& edge = mesh.getEdge(e);
        if ((edge.n0 == 0 && edge.n1 == 4) ||
            (edge.n0 == 4 && edge.n1 == 0)) {
            removed.setTransportCouple(e, 0.0);
            found = true;
        }
    }
    REQUIRE(found);
    CoupledDDAssembler withoutEdge(removed, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}));
    const Eigen::MatrixXd edgeAnalytic = analytic -
        Eigen::MatrixXd(withoutEdge.assembleJacobian(x, {}));
    const Eigen::MatrixXd edgeFd = fd -
        Eigen::MatrixXd(withoutEdge.finiteDifferenceJacobian(x, {}, 1.0e-7));
    for (int block : {1, 2}) {
        const Real a = edgeAnalytic(block * N, block * N + 1);
        const Real f = edgeFd(block * N, block * N + 1);
        CAPTURE(contactFallback, block, a, f);
        if (!contactFallback) {
            REQUIRE(std::abs(f) > 0.0);
            CHECK(std::abs(a - f) / std::abs(f) < 2.0e-5);
        } else {
            CHECK(a == Catch::Approx(0.0).margin(1.0e-10));
        }
    }
}


TEST_CASE("Fermi vector HFS Jacobian follows changing states on bulk and contact edges",
          "[newton][coupled][mobility][vector-hfs][precision]")
{
    // Only one corner is a contact: the same assembly exercises both the
    // contact electric-field stencil and bulk QF mobility with fallback on.
    const DeviceMesh original = makePNMesh();
    DeviceMesh mesh;
    for (Index i = 0; i < original.numNodes(); ++i)
        mesh.addNode(original.getNode(i));
    for (Index i = 0; i < original.numCells(); ++i)
        mesh.addCell(original.getCell(i));
    for (const auto& region : original.regions())
        mesh.addRegion(region);
    Contact contact;
    contact.id = 0; contact.name = "corner"; contact.region_id = 1;
    contact.node_ids = {0};
    mesh.addContact(contact);
    mesh.buildEdges();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.electronField.saturationVelocity = 1.0e4;
    mobility.holeField.saturationVelocity = 1.0e4;
    SECTION("bulk QF throughout") { mobility.contactElectricFieldFallback = false; }
    SECTION("mixed contact and bulk") { mobility.contactElectricFieldFallback = true; }
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler reused(mesh, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), {}, {}, {}, {}, {}, {}, statistics);
    const int N = static_cast<int>(mesh.numNodes());
    VectorXd x(3 * N);
    x << -0.02, 0.03, 0.01, -0.01, 0.005,
         -0.07, 0.04, 0.08, -0.03, 0.02,
          0.06, -0.03, -0.05, 0.04, -0.01;
    const VectorXd initial = x;
    for (int state = 0; state < 3; ++state) {
        if (state == 1) {
            x(4) += 0.017;
            x(N + 2) -= 0.026;
            x(2 * N + 1) += 0.031;
        } else if (state == 2) {
            x = initial;
        }
        CoupledDDAssembler fresh(mesh, materials, doping, constants::Vt_300,
            mobility, recombinationModelConfig({"none"}), {}, {}, {}, {}, {}, {}, statistics);
        // Changing constrained rows forces pattern/scatter reconstruction.
        // Vector-HFS transverse derivatives must survive with avalanche off.
        CoupledDDBoundaryConditions boundaries;
        if (state == 1) {
            boundaries.psi[0] = x(0);
            boundaries.phin[0] = x(N);
            boundaries.phip[0] = x(2 * N);
        }
        const Eigen::MatrixXd analytic = reused.assembleJacobian(x, boundaries);
        const Eigen::MatrixXd independent = fresh.assembleJacobian(x, boundaries);
        CHECK((analytic - independent).norm() == 0.0);
        const Eigen::MatrixXd fd = reused.finiteDifferenceJacobian(x, boundaries, 1.0e-7);
        for (int block : {1, 2}) {
            for (int column = 0; column < 3 * N; ++column) {
                const VectorXd a = analytic.block(block * N, column, N, 1);
                const VectorXd f = fd.block(block * N, column, N, 1);
                const Real scale = std::max(a.norm(), f.norm());
                CAPTURE(state, block, column, mobility.contactElectricFieldFallback);
                if (scale > 0.0)
                    CHECK((a - f).norm() / scale < 2.0e-5);
            }
        }
    }
}


TEST_CASE("Cached residual edge physics follows independent fluxes as the state changes",
          "[newton][coupled][residual][edge-cache][fermi]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("masetti_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.contactElectricFieldFallback = true;
    SECTION("cached bulk mobility") {}
    SECTION("generic surface mobility fallback") {
        mobility = mobilityModelConfig("masetti_surface");
        mobility.surface.thetaElectron = 0.3;
        mobility.surface.thetaHole = 0.2;
    }
    BandgapNarrowingConfig bgn;
    bgn.model = "old_slotboom";
    const int N = static_cast<int>(mesh.numNodes());
    for (const std::string statisticsModel : {"boltzmann", "fermi_dirac"}) {
        const CarrierStatisticsConfig statistics{statisticsModel};
        CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
            mobility, recombinationModelConfig({"none"}), bgn,
            {}, {}, {}, {}, {}, statistics);
        assembler.setQuasiFermiReferences(0.1, -0.1);
        assembler.setElectronQuantumPotential(VectorXd::LinSpaced(N, 0.0, 0.015));
        VectorXd x(3 * N);
        x << -0.02, 0.03, 0.01, -0.01, 0.005,
             -0.07, 0.04, 0.08, -0.03, 0.02,
              0.06, -0.03, -0.05, 0.04, -0.01;
        const VectorXd initial = x;
        for (int state = 0; state < 3; ++state) {
            if (state == 1) {
                x(4) += 0.017;
                x(N + 2) -= 0.026;
                x(2 * N + 1) += 0.031;
            } else if (state == 2) {
                x = initial;
            }
            const VectorXd residual = assembler.residual(x, {});
            const auto terms = assembler.carrierContinuityEquationTermDiagnostics(x, {});
            VectorXd electron = VectorXd::Zero(N), hole = VectorXd::Zero(N);
            VectorXd electronAbs = VectorXd::Zero(N), holeAbs = VectorXd::Zero(N);
            // This public reference deliberately retains generic edgeMobility
            // and recomputes the material logarithms independently of the cache.
            for (const auto& edge : assembler.sgEdgeFluxDiagnostics(x, {})) {
                electron(edge.node0) += edge.electronFlux;
                electron(edge.node1) -= edge.electronFlux;
                hole(edge.node0) += edge.holeFlux;
                hole(edge.node1) -= edge.holeFlux;
                electronAbs(edge.node0) += std::abs(edge.electronFlux);
                electronAbs(edge.node1) += std::abs(edge.electronFlux);
                holeAbs(edge.node0) += std::abs(edge.holeFlux);
                holeAbs(edge.node1) += std::abs(edge.holeFlux);
            }
            for (int i = 0; i < N; ++i) {
                CAPTURE(statisticsModel, mobility.model, state, i);
                const Real nTolerance = 2.0e-12 * std::max(electronAbs(i), 1.0e-30);
                const Real pTolerance = 2.0e-12 * std::max(holeAbs(i), 1.0e-30);
                CHECK(std::abs(residual(N + i) - electron(i)) <= nTolerance);
                CHECK(std::abs(residual(2 * N + i) - hole(i)) <= pTolerance);
                CHECK(std::abs(terms[i].electronFlux - electron(i)) <= nTolerance);
                CHECK(std::abs(terms[i].holeFlux - hole(i)) <= pTolerance);
                CHECK(std::abs(terms[i].electronFluxAbsSum - electronAbs(i)) <= nTolerance);
                CHECK(std::abs(terms[i].holeFluxAbsSum - holeAbs(i)) <= pTolerance);
            }
        }
    }
}


TEST_CASE("Newton continuity cache preserves physical rows across trial and solve contexts",
          "[newton][coupled][vector-hfs][precision][continuity-cache]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    MobilityModelConfig mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.contactElectricFieldFallback = true;
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"srh", "auger"}), {}, {}, {}, {}, {}, {},
        CarrierStatisticsConfig{"fermi_dirac"});
    const int N = static_cast<int>(mesh.numNodes());
    VectorXd initial(3 * N);
    initial.head(N) = VectorXd::LinSpaced(N, 27.98, 28.02);
    initial.segment(N, N) = VectorXd::LinSpaced(N, -0.01, 0.01);
    initial.tail(N) = -initial.segment(N, N);
    // A physically referenced sub-ULP increment must remain part of the key.
    initial(N + 2) = 1.0e-20;
    PerformanceProfiler profiler({true, "unused.json"});
    ActivePerformanceProfilerScope active(&profiler);
    for (int context = 0; context < 3; ++context) {
        CAPTURE(context);
        if (context == 0) {
            assembler.setQuasiFermiReferences(28.0, 28.0);
        } else {
            assembler.setQuasiFermiReferenceFields(
                VectorXd::LinSpaced(N, 28.0, 28.004),
                VectorXd::LinSpaced(N, 28.0, 27.996));
        }
        CoupledDDBoundaryConditions boundaries;
        boundaries.phin[0] = 28.0;
        boundaries.phip[0] = 28.0;
        if (context == 2) {
            boundaries.phin[2] = 28.003;
            boundaries.phip[3] = 27.998;
        }
        // Each new solve owns a fresh cache after all reference/boundary setup.
        detail::ContinuityTermCache cache(assembler, boundaries);
        for (int trial = 0; trial < 3; ++trial) {
            CAPTURE(trial);
            VectorXd state = initial;
            if (trial == 1) state(N + 2) = 2.0e-20;
            const auto fresh = assembler.carrierContinuityEquationTermDiagnostics(state, boundaries);
            const auto& cached = cache.evaluate(state);
            const auto& repeated = cache.evaluate(state);
            const VectorXd residual = assembler.residual(state, boundaries);
            REQUIRE(cached.size() == fresh.size());
            for (int node = 0; node < N; ++node) {
                const auto& row = cached[static_cast<std::size_t>(node)];
                const auto& expected = fresh[static_cast<std::size_t>(node)];
                CHECK(row.electronResidual == expected.electronResidual);
                CHECK(row.holeResidual == expected.holeResidual);
                CHECK(row.electronFluxAbsSum == expected.electronFluxAbsSum);
                CHECK(row.holeFluxAbsSum == expected.holeFluxAbsSum);
                CHECK(row.electronRecombination == expected.electronRecombination);
                CHECK(row.holeRecombination == expected.holeRecombination);
                CHECK(row.electronImpact == expected.electronImpact);
                CHECK(row.holeImpact == expected.holeImpact);
                CHECK(row.electronResidual == repeated[static_cast<std::size_t>(node)].electronResidual);
                CHECK(row.electronResidual == Catch::Approx(residual(N + node)).margin(1.0e-18));
                CHECK(row.holeResidual == Catch::Approx(residual(2 * N + node)).margin(1.0e-18));
            }
        }
        REQUIRE_THROWS_AS(cache.evaluate(VectorXd::Zero(1)), std::invalid_argument);
        const auto recovered = cache.evaluate(initial);
        const auto fresh = assembler.carrierContinuityEquationTermDiagnostics(initial, boundaries);
        CHECK(recovered[2].electronResidual == fresh[2].electronResidual);
    }
    // A change smaller than one ULP of the physical QF must miss, as must a
    // restored state after a different trial or an exception.
    const auto counters = profiler.toJson().at("counters");
    CHECK(counters.at("newton.continuity_terms_cache_hits") == 9);
    CHECK(counters.at("newton.continuity_terms_cache_misses") == 15);
}


TEST_CASE("Vector HFS preserves sub-ULP fields across reference frames",
          "[newton][contact_current][qf-reference][vector-hfs][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    // Match the LDMOS Fermi-Dirac transport model, including its explicit
    // quasi-Fermi drop flux evaluation at arbitrarily small increments.
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    MobilityModelConfig mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    // Move the HFS transition into this tiny-drop experiment; a vanished
    // gradient must produce a measurable change instead of an inert limiter.
    mobility.electronField.saturationVelocity = 1.0e-12;
    mobility.holeField.saturationVelocity = 1.0e-12;
    const int N = static_cast<int>(mesh.numNodes());
    std::vector<VectorXd> residuals;
    std::vector<Eigen::MatrixXd> jacobians;
    std::vector<ContactCurrentResult> currents;
    for (Real reference : {0.0, -28.0}) {
        CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
            mobility, recombinationModelConfig({"none"}), {}, {}, {}, {}, {}, {}, statistics);
        assembler.setQuasiFermiReferences(reference, reference);
        VectorXd x = VectorXd::Zero(3 * N);
        x.head(N).setConstant(reference);
        x.segment(N, N) << 0.0, 2e-17, 3e-17, -1e-17, 0.7e-17;
        x.segment(2*N, N) << 0.0, -1e-17, -2e-17, 3e-17, 0.4e-17;
        const auto physical = assembler.unpack(x);
        if (reference != 0.0)
            REQUIRE(physical.phin.minCoeff() == physical.phin.maxCoeff());
        DDSolution state;
        state.psi = physical.psi; state.phin = physical.phin; state.phip = physical.phip;
        state.phinIncrement = x.segment(N, N); state.phipIncrement = x.segment(2*N, N);
        state.electronQfReference_V = reference; state.holeQfReference_V = reference;
        state.n = assembler.electronDensity(x); state.p = assembler.holeDensity(x);
        ContactCurrent current(mesh, materials, doping, mobility, constants::T0, {}, {}, statistics);
        const auto port = current.compute(state, "anode");
        const auto assembled = current.computeFromResidual(assembler, x, "anode");
        REQUIRE(std::abs(port.electronCurrent) > 0.0);
        REQUIRE(std::abs(port.holeCurrent) > 0.0);
        CHECK(port.electronCurrent == Catch::Approx(assembled.electronCurrent).epsilon(1e-12));
        CHECK(port.holeCurrent == Catch::Approx(assembled.holeCurrent).epsilon(1e-12));
        currents.push_back(port);
        residuals.push_back(assembler.residual(x, {}));
        jacobians.emplace_back(assembler.assembleJacobian(x, {}));
    }
    for (int block : {1, 2}) {
        const auto a = residuals[0].segment(block*N, N);
        const auto b = residuals[1].segment(block*N, N);
        REQUIRE(a.norm() > 0.0);
        CHECK((a-b).norm()/a.norm() < 1e-12);
        const auto ja = jacobians[0].block(block*N, block*N, N, N);
        const auto jb = jacobians[1].block(block*N, block*N, N, N);
        REQUIRE(ja.norm() > 0.0);
        CHECK((ja-jb).norm()/ja.norm() < 1e-12);
    }
    CHECK(currents[0].electronCurrent == Catch::Approx(currents[1].electronCurrent).epsilon(1e-12));
    CHECK(currents[0].holeCurrent == Catch::Approx(currents[1].holeCurrent).epsilon(1e-12));
}


TEST_CASE("NewtonSolver: vector HFS live and matched frozen continuity JVP agree",
          "[newton][diagnostics][mobility][vector-hfs]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg;
    cfg.recombination = {"none"};
    cfg.warmStart = true;
    cfg.carrierStatistics.model = "fermi_dirac";
    cfg.mobility.model = "constant_field";
    cfg.mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    cfg.mobility.highFieldGradientDiscretization = "transport_cell_vector";
    cfg.mobility.electronField.saturationVelocity = 1.0e4;
    cfg.mobility.holeField.saturationVelocity = 1.0e4;
    SECTION("bulk") { cfg.mobility.contactElectricFieldFallback = false; }
    SECTION("contact fallback") { cfg.mobility.contactElectricFieldFallback = true; }
    const int N = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.03);
    state.phin = VectorXd::LinSpaced(N, -0.03, 0.02);
    state.phip = VectorXd::LinSpaced(N, 0.025, -0.015);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -0.01}, {"cathode", 0.0}};
    NewtonSolver live(mesh, materials, doping, biases, cfg);
    cfg.mobility.jacobianFieldDerivatives = false;
    NewtonSolver frozen(mesh, materials, doping, biases, cfg);
    for (int variable = 0; variable < 3; ++variable) {
        DDSolution direction;
        direction.psi = VectorXd::Zero(N);
        direction.phin = VectorXd::Zero(N);
        direction.phip = VectorXd::Zero(N);
        (variable == 0 ? direction.psi :
         variable == 1 ? direction.phin : direction.phip)(4) = 1.0e-7;
        const auto liveJvp = live.evaluateDirectionalDerivative(state, direction);
        const auto frozenJvp = frozen.evaluateDirectionalDerivative(state, direction, true);
        for (const auto* jvp : {&liveJvp, &frozenJvp}) {
            for (int block : {1, 2}) {
                const VectorXd a = jvp->analyticJv.segment(block * N, N);
                const VectorXd f = jvp->finiteDifferenceJv.segment(block * N, N);
                const Real scale = std::max(a.norm(), f.norm());
                CAPTURE(variable, block, scale, cfg.mobility.contactElectricFieldFallback);
                if (scale > 0.0)
                    CHECK((a - f).norm() / scale < 2.0e-5);
            }
        }
    }
}


TEST_CASE("NewtonSolver: Poisson-only accepts a qualified numerical-floor stall",
          "[newton][poisson_only][stall_floor]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig equilibriumCfg = newtonConfig();
    equilibriumCfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    equilibriumCfg.recombination = {"none"};
    const NewtonResult equilibrium =
        runNewton(mesh, matdb, doping, zeroBias(), equilibriumCfg);
    REQUIRE(equilibrium.converged);

    DDSolution restart = equilibrium.solution;
    restart.psi(4) += 1.0e-5;

    NewtonConfig cfg = equilibriumCfg;
    cfg.warmStart = true;
    cfg.maxIter = 20;
    cfg.reltol = 1.0e-30;
    cfg.abstol = 1.0e-30;
    cfg.poissonLineSearchStallResidualFloor = 1.0e-6;
    cfg.poissonLineSearchStallCarrierResidualFloor = 1.0e-6;

    const NewtonResult result =
        runNewtonPoissonOnly(mesh, matdb, doping, zeroBias(), restart, cfg);
    REQUIRE(result.converged);
    REQUIRE(result.finalBlockNorms.psi <=
            cfg.poissonLineSearchStallResidualFloor);
    REQUIRE(result.finalBlockNorms.phin <=
            cfg.poissonLineSearchStallCarrierResidualFloor);
    REQUIRE(result.finalBlockNorms.phip <=
            cfg.poissonLineSearchStallCarrierResidualFloor);
    REQUIRE(result.convergenceReason == "poisson_only_line_search_stall_floor");
}


TEST_CASE("Newton restart packing retains increments below extended precision ULP",
          "[newton][diagnostics][qf-reference][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg = newtonConfig();
    cfg.quasiFermiReference = "contact_majority";
    cfg.warmStart = true;
    cfg.recombination = {"none"};
    cfg.carrierStatistics.model = "fermi_dirac";
    // A zero iteration budget exposes the packed restart without advancing it.
    cfg.maxIter = 0;
    cfg.quasiFermiRecenterOnInitialState = true;
    const int N = static_cast<int>(mesh.numNodes());
    for (Real reference : {0.0, -28.0}) {
        NewtonSolver solver(mesh, materials, doping,
            {{"anode", reference}, {"cathode", reference}}, cfg);
        DDSolution state;
        state.psi = state.phin = state.phip = VectorXd::Constant(N, reference);
        state.n = state.p = VectorXd::Zero(N);
        state.phinIncrement = state.phipIncrement = VectorXd::Zero(N);
        state.electronQfReference_V = state.holeQfReference_V = reference;
        state.phinIncrement(4) = 6e-29;
        state.phipIncrement(4) = -4e-29;
        REQUIRE(-28.0L + static_cast<long double>(state.phinIncrement(4)) == -28.0L);
        const auto restart = solver.solve(state);
        REQUIRE(restart.iters == 0);
        CHECK(restart.solution.phinIncrement(4) == state.phinIncrement(4));
        CHECK(restart.solution.phipIncrement(4) == state.phipIncrement(4));
    }
}

TEST_CASE("Charge-only signed volume leaves SRH and continuity Jacobian unchanged", "[newton][production_geometry]")
{
    const DeviceMesh mesh=makePNMesh();MaterialDatabase matdb;const auto doping=makePNDoping(mesh);
    const auto mobility=mobilityModelConfig("constant");const auto srh=recombinationModelConfig({"srh"});
    DDScalingSpec scaling;scaling.regionResolvedInterfaceAssembly.poissonChargeNodeVolume="signed_transport";
    CoupledDDAssembler baseline(mesh,matdb,doping,constants::Vt_300,mobility,srh);
    CoupledDDAssembler charge(mesh,matdb,doping,constants::Vt_300,mobility,srh,{}, {}, {}, {}, scaling);
    const int N=static_cast<int>(mesh.numNodes());
    CoupledDDState state{VectorXd::LinSpaced(N,-.02,.03),VectorXd::Constant(N,-.01),VectorXd::Constant(N,.01)};
    const auto x=baseline.pack(state);
    const auto r0=baseline.residual(x,{}),r1=charge.residual(x,{});
    REQUIRE((r0.tail(2*N)-r1.tail(2*N)).norm()==0.);
    const Eigen::MatrixXd j0=baseline.assembleJacobian(x,{}),j1=charge.assembleJacobian(x,{});
    REQUIRE((j0.bottomRows(2*N)-j1.bottomRows(2*N)).norm()==0.);
    REQUIRE((r0.head(N)-r1.head(N)).norm()>0.);
}

TEST_CASE("Production numerical policies reject ambiguous configuration", "[newton][production_geometry]")
{
    const auto defaults = newtonConfigFromJson(nlohmann::json::object());
    CHECK(defaults.legacyTransportJacobianStep == 1e-6);
    CHECK(defaults.legacyAvalancheJacobianStep == 1e-7);
    const auto small = newtonConfigFromJson({{"legacy_edge_jacobian_steps", {
        {"transport",1e-9},{"avalanche",1e-11}}}});
    CHECK(small.legacyTransportJacobianStep == 1e-9);
    CHECK(small.legacyAvalancheJacobianStep == 1e-11);
    CHECK_THROWS_AS(newtonConfigFromJson({{"legacy_edge_jacobian_steps", {
        {"transport",0}}}}),std::invalid_argument);
    CHECK_THROWS_AS(newtonConfigFromJson({{"legacy_edge_jacobian_steps", {
        {"avalanche",-1e-11}}}}),std::invalid_argument);
    REQUIRE(newtonConfigFromJson(nlohmann::json::object()).linearRefinementIterations==0);
    REQUIRE(newtonConfigFromJson({{"linear_refinement_iterations",4}}).linearRefinementIterations==4);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"linear_refinement_iterations",-1}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"region_resolved_interface_assembly",{
        {"poisson_charge_node_volume","signed_transport"},{"poisson_electron_transport_node_volume",true}}}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"region_resolved_interface_assembly",{
        {"transport_edge_coupling_ratios",{-1.}}}}}),std::invalid_argument);
}

TEST_CASE("NewtonSolver: free-carrier regularization preserves exact contact corrections",
          "[newton][regularization][exact_dirichlet]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases = {
        {"anode", -.05}, {"cathode", 0.0}};
    NewtonConfig cfg = newtonConfigFromJson(nlohmann::json{
        {"exact_dirichlet_updates", true}, {"carrier_regularization_scale", 10.0},
        {"max_update", 0.0}, {"warm_start", true}});
    DDSolution state;
    const int n = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(n, -.02, .02);
    state.phin = VectorXd::Constant(n, -.01);
    state.phip = VectorXd::Constant(n, .01);
    NewtonSolver solver(mesh, matdb, doping, biases, cfg);
    const auto evaluated = solver.evaluateStep(state);
    int contactRows = 0;
    for (int i = 0; i < n; ++i) {
        if (!evaluated.freeElectronRows(i)) {
            REQUIRE(evaluated.rawDeltaPhin(i) / evaluated.residual.potentialScale +
                    evaluated.residual.raw(n + i) == Catch::Approx(0.0).margin(1e-14));
            ++contactRows;
        }
        if (!evaluated.freeHoleRows(i)) {
            REQUIRE(evaluated.rawDeltaPhip(i) / evaluated.residual.potentialScale +
                    evaluated.residual.raw(2 * n + i) == Catch::Approx(0.0).margin(1e-14));
            ++contactRows;
        }
    }
    REQUIRE(contactRows > 0);
    // The carrier-only diagnostic must honor the same boundary invariant.
    const auto carrierOnly = solver.evaluateRegularizedCarrierStep(state, 10.0);
    for (int i = 0; i < n; ++i) {
        if (!evaluated.freeElectronRows(i))
            REQUIRE(carrierOnly.deltaPhin(i) == Catch::Approx(evaluated.rawDeltaPhin(i)).margin(1e-12));
        if (!evaluated.freeHoleRows(i))
            REQUIRE(carrierOnly.deltaPhip(i) == Catch::Approx(evaluated.rawDeltaPhip(i)).margin(1e-12));
    }
}

TEST_CASE("Legacy edge column scales preserve Fermi residual and conservative transport",
          "[newton][legacy-column-steps]")
{
    const auto mesh = makePNMesh();
    MaterialDatabase materials;
    const auto doping = makePNDoping(mesh);
    CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobilityModelConfig("constant"), recombinationModelConfig({"none"}),
        {}, {}, {}, {}, {}, {}, statistics);
    const int N = static_cast<int>(mesh.numNodes());
    VectorXd x(3*N);
    x.head(N) = VectorXd::LinSpaced(N,-.02,.02);
    x.segment(N,N) = VectorXd::LinSpaced(N,-.003,.001);
    x.tail(N) = VectorXd::LinSpaced(N,.001,.003);
    const CoupledDDBoundaryConditions bcs;
    const auto baseline = assembler.residual(x,bcs);
    const auto legacy = assembler.assembleJacobian(x,bcs);
    assembler.setLegacyEdgeJacobianSteps(1e-6,1e-7);
    CHECK((assembler.assembleJacobian(x,bcs)-legacy).norm()==0.0);
    assembler.setLegacyEdgeJacobianSteps(1e-9,1e-11);
    CHECK((assembler.residual(x,bcs)-baseline).norm()==0.0);
    const auto J = assembler.assembleJacobian(x,bcs);
    VectorXd direction = VectorXd::Zero(3*N);
    direction.segment(N,N) = VectorXd::LinSpaced(N,-1e-7,1e-7);
    const VectorXd analytic = J*direction;
    const VectorXd difference = .5*(assembler.residual((x+direction).eval(),bcs)-
                                      assembler.residual((x-direction).eval(),bcs));
    CHECK((analytic.segment(N,N)-difference.segment(N,N)).norm()/
        difference.segment(N,N).norm() < 1e-5);
    CHECK(std::abs(analytic.segment(N,N).sum()) <
        1e-13*analytic.segment(N,N).cwiseAbs().sum());
    CHECK_THROWS_AS(assembler.setLegacyEdgeJacobianSteps(0,1e-7),std::invalid_argument);
    CHECK_THROWS_AS(assembler.setLegacyEdgeJacobianSteps(1e-6,
        std::numeric_limits<Real>::infinity()),std::invalid_argument);
}

TEST_CASE("Six-column state packs like an exactly equivalent referenced state", "[newton][production_geometry][precision]")
{
    const auto mesh=makePNMesh();MaterialDatabase matdb;const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    cfg.quasiFermiReference="contact_basin";
    NewtonSolver solver(mesh,matdb,doping,{{"anode",.9},{"cathode",.9}},cfg);
    const int N=static_cast<int>(mesh.numNodes());
    DDSolution raw;raw.psi=VectorXd::Zero(N);
    raw.phin=VectorXd::Constant(N,std::nextafter(.9,1.));raw.phip=raw.phin;
    DDSolution referenced=raw;referenced.electronQfReference_V=.9;referenced.holeQfReference_V=.9;
    referenced.phinIncrement=VectorXd::Constant(N,static_cast<double>(
        static_cast<long double>(raw.phin(0))-static_cast<long double>(.9)));
    referenced.phipIncrement=referenced.phinIncrement;
    const auto a=solver.packArclengthState(raw),b=solver.packArclengthState(referenced);
    REQUIRE(a.tail(2*N).norm()>0.);
    REQUIRE((a-b).norm()==0.);
}

TEST_CASE("QF repartition preserves carriers flux residual and Jacobian",
          "[newton][qf-recenter][precision]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    for (bool scaled : {false, true}) {
        DDScalingSpec scaling;
        scaling.enabled = scaled;
        scaling.V0 = scaled ? constants::Vt_300 : 1.0;
        auto mobility = mobilityModelConfig("constant_field");
        mobility.highFieldDrivingForce = "quasi_fermi_gradient";
        mobility.highFieldGradientDiscretization = "transport_cell_vector";
        CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
            mobility, recombinationModelConfig({"srh", "auger"}), {}, {}, {}, {},
            scaling, {}, CarrierStatisticsConfig{"fermi_dirac"});
        const int N = static_cast<int>(mesh.numNodes());
        assembler.setQuasiFermiReferences(1.1, -0.2);
        VectorXd x(3*N);
        x.head(N) = VectorXd::LinSpaced(N, 0.98, 1.04) / scaling.V0;
        x.segment(N,N) = VectorXd::LinSpaced(N, .031, .032) / scaling.V0;
        x.tail(N) = VectorXd::LinSpaced(N, .23, .24) / scaling.V0;
        x(N+2) = 1e-20 / scaling.V0;
        CoupledDDBoundaryConditions bcs;
        bcs.psi[0] = x(0);
        bcs.phin[0] = (1.1 + x(N)*scaling.V0) / scaling.V0;
        bcs.phip[0] = (-.2 + x(2*N)*scaling.V0) / scaling.V0;
        const VectorXd oldX = x;
        const auto n = assembler.electronDensity(x);
        const auto p = assembler.holeDensity(x);
        const auto r = assembler.residual(x,bcs);
        const auto j = assembler.assembleJacobian(x,bcs);
        const auto terms = assembler.carrierContinuityEquationTermDiagnostics(x,bcs);
        assembler.recenterQuasiFermiState(x);
        CHECK((x.head(N)-oldX.head(N)).norm()==0.0);
        CHECK(x(N+2)*scaling.V0 == Catch::Approx(1e-20).epsilon(1e-14));
        CHECK(std::abs(x(N+1)*scaling.V0)<1e-15);
        CHECK((assembler.electronDensity(x)-n).norm()<=2e-12*std::max(1.0,n.norm()));
        CHECK((assembler.holeDensity(x)-p).norm()<=2e-12*std::max(1.0,p.norm()));
        CHECK((assembler.residual(x,bcs)-r).norm()<=2e-11*std::max(1.0,r.norm()));
        CHECK((assembler.assembleJacobian(x,bcs)-j).norm()<=2e-9*std::max(1.0,j.norm()));
        const auto after = assembler.carrierContinuityEquationTermDiagnostics(x,bcs);
        REQUIRE(after.size()==terms.size());
        for (std::size_t i=0;i<terms.size();++i) {
            CHECK(std::abs(after[i].electronFlux-terms[i].electronFlux)<=
                  2e-11*std::max(1.0,std::abs(terms[i].electronFlux)));
            CHECK(std::abs(after[i].holeFlux-terms[i].holeFlux)<=
                  2e-11*std::max(1.0,std::abs(terms[i].holeFlux)));
        }
        // A correction previously rounded away is representable in the new origin.
        const Real delta = 1e-19 / scaling.V0;
        CHECK(oldX(N+1)+delta==oldX(N+1));
        CHECK(x(N+1)+delta!=x(N+1));
    }
}

TEST_CASE("Fermi endpoint node reuse preserves derivatives across references quantum and trial states", "[newton][fermi_node_cache]")
{
    const bool localReferences = GENERATE(false, true);
    const bool quantum = GENERATE(false, true);
    const auto formulation = GENERATE(FermiSgFormulation::GeneralizedEinstein,
                                      FermiSgFormulation::EffectivePotential);
    const Real thermalVoltage = GENERATE(constants::Vt_300, 1.5 * constants::Vt_300);
    const auto mesh = makePNMesh();
    const auto doping = makePNDoping(mesh);
    MaterialDatabase materials;
    MobilityModelConfig mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    const int n = static_cast<int>(mesh.numNodes());
    const auto recombination = recombinationModelConfig({"srh", "auger"});
    BandgapNarrowingConfig bgn; bgn.model = "old_slotboom";
    CarrierStatisticsConfig statistics{"fermi_dirac"};
    statistics.sgFormulation = formulation;
    CoupledDDAssembler off(mesh, materials, doping, thermalVoltage, mobility,
        recombination, bgn, {}, {}, {}, {}, {}, statistics);
    CoupledDDAssembler on(mesh, materials, doping, thermalVoltage, mobility,
        recombination, bgn, {}, {}, {}, {}, {}, statistics);
    on.setFermiNodeCache(true);
    for (auto* assembler : {&off, &on}) {
        if (localReferences)
            assembler->setQuasiFermiReferenceFields(VectorXd::LinSpaced(n,28.,28.004),
                                                   VectorXd::LinSpaced(n,28.,27.996));
        else assembler->setQuasiFermiReferences(28.,28.);
        if (quantum) assembler->setElectronQuantumPotential(VectorXd::LinSpaced(n,0.,.015));
    }
    VectorXd x(3*n);
    x.head(n) = VectorXd::LinSpaced(n,27.98,28.02);
    x.segment(n,n) = VectorXd::LinSpaced(n,-.01,.01);
    x.tail(n) = -x.segment(n,n);
    x(n+2) = 1e-20;
    CoupledDDBoundaryConditions bc;
    bc.phin[0] = 28.; bc.phip[0] = 28.;
    for (int trial=0; trial<3; ++trial) {
        x(1) += .001; x(n+2) *= 2.;
        const auto expected = off.assembleJacobian(x,bc);
        const auto actual = on.assembleJacobian(x,bc);
        REQUIRE(expected.nonZeros() == actual.nonZeros());
        REQUIRE(std::equal(expected.valuePtr(),expected.valuePtr()+expected.nonZeros(),actual.valuePtr()));
        REQUIRE((off.residual(x,bc)-on.residual(x,bc)).norm() == 0.);
    }
    if (!localReferences) {
        const auto measured = [&](CoupledDDAssembler& assembler) {
            PerformanceProfiler profiler({true,"unused.json"});
            ActivePerformanceProfilerScope active(&profiler);
            assembler.assembleJacobian(x,bc);
            return profiler.toJson().at("counters");
        };
        const auto original = measured(off), candidate = measured(on);
        REQUIRE(candidate.at("jacobian.fermi_node_cache_assemblies").get<int>() == 1);
        REQUIRE(candidate.at("jacobian.endpoint_cache_misses").get<int>() <
                original.at("jacobian.endpoint_cache_misses").get<int>());
    }
}

TEST_CASE("Jacobian structure cache shares only immutable structure across states", "[newton][structure_cache]")
{
    const auto mesh = makePNMesh();
    MaterialDatabase materials;
    const auto doping = makePNDoping(mesh);
    auto cache = std::make_shared<CoupledDDAssembler::StructureCache>();
    PerformanceProfiler profiler({true, "unused.json"});
    ActivePerformanceProfilerScope active(&profiler);
    CoupledDDAssembler first(mesh, materials, doping, constants::Vt_300, 1e-6, 1e-6);
    first.setStructureCache(cache);
    const int n = static_cast<int>(mesh.numNodes());
    const CoupledDDState state{VectorXd::Zero(n), VectorXd::Zero(n), VectorXd::Zero(n)};
    auto x = first.pack(state);
    CoupledDDBoundaryConditions bc;
    bc.psi[0] = 0.; bc.phin[0] = 0.; bc.phip[0] = 0.;
    const auto original = first.assembleJacobian(x, bc);
    x(1) = .001;
    CoupledDDAssembler second(mesh, materials, doping, constants::Vt_300, 1e-6, 1e-6);
    second.setStructureCache(cache);
    const auto candidate = second.assembleJacobian(x, bc);
    CoupledDDAssembler fresh(mesh, materials, doping, constants::Vt_300, 1e-6, 1e-6);
    const auto expected = fresh.assembleJacobian(x, bc);
    REQUIRE(candidate.nonZeros() == expected.nonZeros());
    REQUIRE(std::equal(candidate.outerIndexPtr(), candidate.outerIndexPtr()+candidate.outerSize()+1, expected.outerIndexPtr()));
    REQUIRE(std::equal(candidate.innerIndexPtr(), candidate.innerIndexPtr()+candidate.nonZeros(), expected.innerIndexPtr()));
    REQUIRE(std::equal(candidate.valuePtr(), candidate.valuePtr()+candidate.nonZeros(), expected.valuePtr()));
    REQUIRE((candidate-original).norm() > 0.);
    REQUIRE((second.residual(x, bc)-fresh.residual(x, bc)).norm() == 0.);
    // Publishing a new constraint pattern must not mutate the first reader.
    bc.psi[1] = 0.;
    second.assembleJacobian(x, bc);
    bc.psi.erase(1);
    REQUIRE((first.assembleJacobian(first.pack(state), bc)-original).norm() == 0.);
    const auto counters = profiler.toJson().at("counters");
    REQUIRE(counters.at("jacobian.structure_cache_hits").get<int>() == 1);
    REQUIRE(counters.at("jacobian.structure_cache_misses").get<int>() == 2);
}

TEST_CASE("Jacobian structure cache invalidates incompatible geometry temperature and stencils", "[newton][structure_cache]")
{
    const int change = GENERATE(0,1,2,3);
    const auto mesh = makePNMesh();
    DeviceMesh changed;
    for (auto node : mesh.nodes()) { if (change==0) node.x *= 1.1; changed.addNode(node); }
    for (auto cell : mesh.cells()) { if (change==1) std::rotate(cell.node_ids.begin(),cell.node_ids.begin()+1,cell.node_ids.end()); changed.addCell(cell); }
    for (const auto& region : mesh.regions()) changed.addRegion(region);
    for (const auto& contact : mesh.contacts()) changed.addContact(contact);
    changed.buildEdges();
    MaterialDatabase materials;
    const auto doping = makePNDoping(mesh);
    auto cache = std::make_shared<CoupledDDAssembler::StructureCache>();
    MobilityModelConfig mobility;
    auto recombination = recombinationModelConfig({"none"});
    CoupledDDAssembler first(mesh, materials, doping, constants::Vt_300, mobility, recombination);
    first.setStructureCache(cache);
    const int n = static_cast<int>(mesh.numNodes());
    const CoupledDDState state{VectorXd::Zero(n),VectorXd::Zero(n),VectorXd::Zero(n)};
    const auto x=first.pack(state);
    CoupledDDBoundaryConditions bc;
    first.assembleJacobian(x,bc);
    if (change==3) mobility.carrierCurrentDiscretization="element_qf_gradient";
    const auto vt=constants::Vt_300*(change==2?1.1:1.);
    PerformanceProfiler profiler({true,"unused.json"});
    ActivePerformanceProfilerScope active(&profiler);
    CoupledDDAssembler candidate(changed,materials,doping,vt,mobility,recombination);
    candidate.setStructureCache(cache);
    CoupledDDAssembler fresh(changed,materials,doping,vt,mobility,recombination);
    const auto actual=candidate.assembleJacobian(x,bc);
    const auto expected=fresh.assembleJacobian(x,bc);
    REQUIRE(actual.nonZeros()==expected.nonZeros());
    REQUIRE(std::equal(actual.valuePtr(),actual.valuePtr()+actual.nonZeros(),expected.valuePtr()));
    REQUIRE((actual-expected).norm()==0.);
    const auto counters=profiler.toJson().at("counters");
    REQUIRE(counters.at("jacobian.structure_cache_misses").get<int>()==1);
    REQUIRE_FALSE(counters.contains("jacobian.structure_cache_hits"));
}

TEST_CASE("SLOT merge variant: NewtonSolver: terminal-current adjoint closes the transpose system",
          "[newton][adjoint][terminal-current]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);

    NewtonConfig cfg = newtonConfig();
    cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
    NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
    const NewtonResult equilibrium = solver.solve();
    REQUIRE(equilibrium.converged);

    const auto evaluation = solver.evaluateTerminalCurrentAdjoint(
        equilibrium.solution, "anode", 1.0e-6);
    REQUIRE(evaluation.nodeCount == static_cast<int>(mesh.numNodes()));
    REQUIRE(evaluation.stateDerivative.size() ==
            3 * static_cast<int>(mesh.numNodes()));
    REQUIRE(evaluation.adjoint.size() == evaluation.stateDerivative.size());
    REQUIRE(evaluation.stateDerivative.allFinite());
    REQUIRE(evaluation.adjoint.allFinite());
    REQUIRE(evaluation.adjointRelativeResidual < 1.0e-9);

    const VectorXd x = solver.packArclengthState(equilibrium.solution);
    const SparseMatrixd jacobian =
        solver.makeArclengthSystem("anode").jacobian(x, 0.0);
    VectorXd direction = VectorXd::LinSpaced(x.size(), -0.3, 0.4);
    const Real direct = evaluation.stateDerivative.dot(direction);
    const Real adjoint = evaluation.adjoint.dot(jacobian * direction);
    REQUIRE(adjoint == Catch::Approx(direct).epsilon(1.0e-9).margin(1.0e-20));

    const ArclengthScalarFunctional current =
        solver.makeArclengthContactCurrentFunctional("anode", 1.0e-6);
    const VectorXd shifted=x+1e-7*direction;
    const auto ports=solver.evaluatePackedContactCurrents(shifted,1e-6);
    for(const auto& c:mesh.contacts()){
        const auto single=solver.makeArclengthContactCurrentFunctional(c.name,1e-6);
        CHECK(ports.at(c.name)==single.value(shifted,0.));
    }
    constexpr Real h = 1.0e-7;
    const Real finiteDifference =
        (current.value(x + h * direction, 0.0) -
         current.value(x - h * direction, 0.0)) / (2.0 * h);
    REQUIRE(finiteDifference ==
            Catch::Approx(direct).epsilon(2.0e-5).margin(1.0e-20));
}




TEST_CASE("Continuity row diagnostic units reproduce physical SG flux across normalization",
          "[newton][diagnostics][continuity_units]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    const DopingModel doping = makePNDoping(mesh);
    DDSolution state;
    const int n = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(n, -0.02, 0.02);
    state.phin = VectorXd::LinSpaced(n, 0., 0.003);
    state.phip = VectorXd::LinSpaced(n, 0.002, 0.);
    VectorXd previousFlux;
    for (int pass = 0; pass < 2; ++pass) {
        NewtonConfig cfg = newtonConfig();
        cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
        cfg.recombination = {"none"};
        if (pass) cfg.unitScalingRefs.referenceConcentration_m3 = 1e22;
        NewtonSolver solver(mesh, matdb, doping, zeroBias(), cfg);
        const auto terms = solver.evaluateCarrierTermDiagnostics(state, false);
        REQUIRE(terms.continuityResidualToAPerUm > 0.);
        VectorXd physical = VectorXd::Zero(n);
        for (const auto& edge : solver.evaluateSgEdgeFluxDiagnostics(state)) {
            const Real current = edge.electronParticleLineFlux_per_m_s
                * constants::q * 1e-6;
            physical(edge.node0) += current;
            physical(edge.node1) -= current;
        }
        int checked = 0;
        for (int node = 0; node < n; ++node) {
            // The term diagnostic replaces contact rows with their boundary
            // equations; compare physical flux only on active free rows.
            const auto& row = terms.rows[node];
            if (!row.electronContinuityActive || std::abs(physical(node)) <= 1e-25) continue;
            CHECK(row.electronFlux * terms.continuityResidualToAPerUm
                == Catch::Approx(physical(node)).epsilon(1e-11));
            if (pass) CHECK(physical(node) == Catch::Approx(previousFlux(node)).epsilon(1e-11));
            ++checked;
        }
        REQUIRE(checked > 0);
        previousFlux = physical;
    }
}





TEST_CASE("NewtonSolver: parses signed AverageBox transport node volume",
          "[newton][config][interface_geometry]")
{
    const NewtonConfig signedAverage = newtonConfigFromJson(nlohmann::json{
        {"region_resolved_interface_assembly", {
            {"enabled", false},
            {"poisson_edge_coupling", true},
            {"transport_edge_coupling", true},
            {"transport_signed_average_box_node_volume", true},
            {"transport_signed_average_box_node_volume_scope",
             "external_boundary_contact_support"}
        }}
    });
    REQUIRE(signedAverage.regionResolvedInterfaceAssembly.poissonEdgeCoupling);
    REQUIRE(signedAverage.regionResolvedInterfaceAssembly.transportEdgeCoupling);
    REQUIRE_FALSE(
        signedAverage.regionResolvedInterfaceAssembly.transportNodeVolume);
    REQUIRE(signedAverage.regionResolvedInterfaceAssembly
                .transportSignedAverageBoxNodeVolume);
    REQUIRE(signedAverage.regionResolvedInterfaceAssembly
                .transportSignedAverageBoxNodeVolumeScope ==
            "external_boundary_contact_support");
    REQUIRE_FALSE(signedAverage.regionResolvedInterfaceAssembly
                      .poissonElectronTransportNodeVolume);

    const NewtonConfig electronPoissonVolume = newtonConfigFromJson(
        nlohmann::json{{"region_resolved_interface_assembly", {
            {"enabled", false},
            {"poisson_electron_transport_node_volume", true},
            {"poisson_hole_transport_node_volume", true},
            {"poisson_dopant_transport_node_volume", true}
        }}});
    REQUIRE(electronPoissonVolume.regionResolvedInterfaceAssembly
                .poissonElectronTransportNodeVolume);
    REQUIRE(electronPoissonVolume.regionResolvedInterfaceAssembly
                .poissonHoleTransportNodeVolume);
    REQUIRE(electronPoissonVolume.regionResolvedInterfaceAssembly
                .poissonDopantTransportNodeVolume);
    REQUIRE_FALSE(electronPoissonVolume.regionResolvedInterfaceAssembly
                      .poissonEdgeCoupling);
    REQUIRE_FALSE(electronPoissonVolume.regionResolvedInterfaceAssembly
                      .transportEdgeCoupling);
    REQUIRE_FALSE(electronPoissonVolume.regionResolvedInterfaceAssembly
                      .transportNodeVolume);

    const NewtonConfig legacyBoolean = newtonConfigFromJson(nlohmann::json{
        {"region_resolved_interface_assembly", true}
    });
    REQUIRE(legacyBoolean.regionResolvedInterfaceAssembly.transportNodeVolume);
    REQUIRE_FALSE(legacyBoolean.regionResolvedInterfaceAssembly
                      .transportSignedAverageBoxNodeVolume);
    REQUIRE_FALSE(legacyBoolean.regionResolvedInterfaceAssembly
                      .poissonElectronTransportNodeVolume);
    REQUIRE_FALSE(legacyBoolean.regionResolvedInterfaceAssembly
                      .poissonHoleTransportNodeVolume);
    REQUIRE_FALSE(legacyBoolean.regionResolvedInterfaceAssembly
                      .poissonDopantTransportNodeVolume);

    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"region_resolved_interface_assembly", {
                {"transport_node_volume", true},
                {"transport_signed_average_box_node_volume", true}
            }}
        }),
        std::invalid_argument);

    REQUIRE_THROWS_AS(
        newtonConfigFromJson(nlohmann::json{
            {"region_resolved_interface_assembly", {
                {"transport_signed_average_box_node_volume", true},
                {"transport_signed_average_box_node_volume_scope", "unsupported"}
            }}
        }),
        std::invalid_argument);
}


TEST_CASE("Effective transport geometry reaches contact integration", "[newton][production_geometry]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    const auto mobility = mobilityModelConfig("constant");
    const auto recombination = recombinationModelConfig({"none"});
    DDScalingSpec scaling;
    scaling.regionResolvedInterfaceAssembly.transportEdgeCouplingRatios.assign(mesh.edges().size(), 0.37);
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombination, {}, {}, {}, {}, scaling);
    CoupledDDAssembler baseline(mesh, matdb, doping, constants::Vt_300, mobility, recombination);
    const int N = static_cast<int>(mesh.numNodes());
    CoupledDDState state{VectorXd::LinSpaced(N,-.02,.03),
        VectorXd::LinSpaced(N,-.04,.01),VectorXd::LinSpaced(N,.02,-.03)};
    const auto x = assembler.pack(state);
    DDSolution solution;
    solution.psi=state.psi;solution.phin=state.phin;solution.phip=state.phip;
    solution.n=assembler.electronDensity(x);solution.p=assembler.holeDensity(x);
    ContactCurrent current(mesh,matdb,doping,mobility,constants::T0,scaling);
    ContactCurrent legacy(mesh,matdb,doping,mobility,constants::T0);
    const auto port=current.compute(solution,"anode");
    const auto residual=current.computeFromResidual(assembler,x,"anode");
    REQUIRE(port.totalCurrent == Catch::Approx(.37*legacy.compute(solution,"anode").totalCurrent).epsilon(1e-12));
    REQUIRE(port.totalCurrent == Catch::Approx(residual.totalCurrent).epsilon(1e-12));
    const auto rb=baseline.residual(x,{}), rc=assembler.residual(x,{});
    REQUIRE((rb.head(N)-rc.head(N)).norm()==0.);
    REQUIRE((rc.tail(2*N)-.37*rb.tail(2*N)).norm() < 1e-12*rb.tail(2*N).norm());
    scaling.regionResolvedInterfaceAssembly.transportEdgeCouplingRatios.pop_back();
    REQUIRE_THROWS_AS(ContactCurrent(mesh,matdb,doping,mobility,constants::T0,scaling),std::invalid_argument);
}





TEST_CASE("SLOT merge variant: Production numerical policies reject ambiguous configuration", "[newton][production_geometry]")
{
    REQUIRE(newtonConfigFromJson(nlohmann::json::object()).linearRefinementIterations==0);
    REQUIRE(newtonConfigFromJson({{"linear_refinement_iterations",4}}).linearRefinementIterations==4);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"linear_refinement_iterations",-1}}),std::invalid_argument);
    REQUIRE(newtonConfigFromJson({{"linear_factor_refinement_steps",3}}).linearFactorRefinementSteps==3);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"linear_factor_refinement_steps",4}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"linear_factor_refinement_steps",1},{"linear_refinement_iterations",1}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"region_resolved_interface_assembly",{
        {"poisson_charge_node_volume","signed_transport"},{"poisson_electron_transport_node_volume",true}}}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"region_resolved_interface_assembly",{
        {"transport_edge_coupling_ratios",{-1.}}}}}),std::invalid_argument);
}

TEST_CASE("Guarded factor refinement recovers perturbed PN equilibrium with closure replacement", "[newton][guarded_factor]")
{
    const auto mesh=makePNMesh(); MaterialDatabase db;const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();cfg.inputScaling.mode=UnitScalingMode::UnitScaling;
    cfg.abstol=1e-10;cfg.maxIter=40;
    auto seed=runNewton(mesh,db,doping,zeroBias(),cfg).solution;
    seed.phin(4)+=1e-4;seed.phinIncrement(4)+=1e-4;
    cfg.warmStart=true;
    for(const std::string stabilization:{"off","replace_free_row_sum"}) {
        cfg.globalContinuityClosure.linearSystemStabilization=stabilization;
        cfg.globalContinuityClosure.mode="enforce";
        cfg.linearFactorRefinementSteps=0;
        const auto base=runNewton(mesh,db,doping,zeroBias(),seed,cfg);
        cfg.linearFactorRefinementSteps=3;
        const auto refined=runNewton(mesh,db,doping,zeroBias(),seed,cfg);
        REQUIRE(base.converged);REQUIRE(refined.converged);
        REQUIRE(base.iters>0);REQUIRE(refined.iters>0);
        CHECK((base.solution.psi-refined.solution.psi).lpNorm<Eigen::Infinity>()<1e-8);
        CHECK((base.solution.n-refined.solution.n).norm()/base.solution.n.norm()<1e-6);
        CHECK((base.solution.p-refined.solution.p).norm()/base.solution.p.norm()<1e-6);
    }
}




TEST_CASE("Frozen candidate closure retains contact QF low parts", "[newton][candidate_conservation]")
{
    auto mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    auto cfg = newtonConfig();
    cfg.mobility.model = "constant";
    cfg.recombination = {"none"};
    cfg.globalContinuityClosure.mode = "enforce";
    cfg.globalContinuityClosure.sourceFloor = 1e-100;
    cfg.globalContinuityClosure.absoluteTolerance = 1e-100;
    NewtonSolver solver(mesh, materials, doping, {{"anode", 1.1}, {"cathode", 1.1}}, cfg);
    const int n = static_cast<int>(mesh.numNodes());
    DDSolution state;
    state.psi = VectorXd::Constant(n, 1.1);
    state.phin = state.psi; state.phip = state.psi;
    state.electronQfReference_V = 1.1; state.holeQfReference_V = 1.1;
    state.phinIncrement = VectorXd::Zero(n); state.phipIncrement = VectorXd::Zero(n);
    const auto zero = solver.evaluateFrozenGlobalContinuityClosure(state);
    CHECK(zero.satisfied);
    const bool electron = GENERATE(true, false);
    if (electron) state.phinIncrement(0) = 1e-18;
    else state.phipIncrement(0) = 1e-18;
    // Both absolute fields are unchanged; the saved low part carries the flux.
    REQUIRE(state.electronQuasiFermiAt(0) == 1.1);
    REQUIRE(state.holeQuasiFermiAt(0) == 1.1);
    const auto audit = solver.evaluateFrozenGlobalContinuityClosure(state);
    const auto& carrier = electron ? audit.electron : audit.hole;
    CHECK(carrier.contactFlux != 0.);
    CHECK(carrier.integratedSource == 0.);
    CHECK(carrier.ratio == Catch::Approx(1.));
    CHECK_FALSE(audit.satisfied);
    CHECK((electron ? state.phinIncrement(0) : state.phipIncrement(0)) == 1e-18);
}

TEST_CASE("Cooperative Newton time budget never qualifies an unfinished state", "[newton][progress_budget]")
{
    REQUIRE(newtonConfigFromJson(nlohmann::json::object()).diagnosticStopPolicy=="off");
    REQUIRE(newtonConfigFromJson({{"diagnostic_stop_policy","row_trend_v1"},
        {"max_iter",40}}).maxIter==40);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"diagnostic_stop_policy","unknown"}}),std::invalid_argument);
    REQUIRE_THROWS_AS(newtonConfigFromJson({{"soft_time_limit_seconds",-1.}}),std::invalid_argument);
    const auto mesh=makePNMesh(); MaterialDatabase matdb; const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig(); cfg.softTimeLimitSeconds=1e-12;
    auto result=NewtonSolver(mesh,matdb,doping,{{"anode",.3},{"cathode",0.}},cfg).solve();
    REQUIRE_FALSE(result.converged);
    REQUIRE(result.failureDiagnostics.failureReason=="soft_time_limit");
    REQUIRE(result.iters==0);
    REQUIRE(result.solution.psi.allFinite());
    cfg.diagnosticStopPolicy="row_trend_v1";
    REQUIRE_THROWS_AS(NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve(),std::invalid_argument);
}

TEST_CASE("In-memory Newton capture preserves the accepted trajectory", "[newton][linear-capture]")
{
    REQUIRE_FALSE(newtonConfigFromJson(nlohmann::json::object()).captureLinearSystem);
    REQUIRE(newtonConfigFromJson({{"capture_linear_system",true}}).captureLinearSystem);
    const auto mesh=makePNMesh(); MaterialDatabase matdb; const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig(); cfg.captureLinearSystem=true;
    REQUIRE_THROWS_AS(NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve(),std::invalid_argument);
#ifdef VELA_ENABLE_HDF5_STATE
    DDStateArchiveScope archiveScope({{"mode","dd"},{"mesh_sha256",std::string(64,'a')},{"potential_origin_V",0.}});
    const auto root=std::filesystem::current_path()/
        ("vela_newton_capture_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    cfg.captureLinearSystem=false;cfg.maxIter=2;
    cfg.progressDirectory=(root/"off").string();
    auto off=NewtonSolver(mesh,matdb,doping,{{"anode",.05},{"cathode",0.}},cfg).solve();
    cfg.captureLinearSystem=true;cfg.progressDirectory=(root/"on").string();
    auto on=NewtonSolver(mesh,matdb,doping,{{"anode",.05},{"cathode",0.}},cfg).solve();
    REQUIRE(on.iters>0); REQUIRE(on.iters==off.iters);
    CHECK(on.converged==off.converged);
    CHECK(on.finalResidualNorm==off.finalResidualNorm);
    CHECK((on.solution.psi.array()==off.solution.psi.array()).all());
    CHECK((on.solution.phin.array()==off.solution.phin.array()).all());
    CHECK((on.solution.phip.array()==off.solution.phip.array()).all());
    const auto folder=root/"on"/"linear_1";
    std::ifstream id(folder/"identity.json"); nlohmann::json identity; id>>identity;
    CHECK(identity["iteration"]==1); CHECK(identity["qualified"]==false);
    std::ifstream matrix(folder/"physical.bin",std::ios::binary);
    char magic[8];matrix.read(magic,8);CHECK(std::string(magic,8)=="VELANJ01");
    std::uint64_t dims[3];matrix.read(reinterpret_cast<char*>(dims),sizeof(dims));
    CHECK(dims[0]==3*mesh.numNodes());CHECK(dims[1]==dims[0]);CHECK(dims[2]>0);
    auto readVectors=[&](const char* name) {
        std::ifstream file(folder/name);std::string line;std::getline(file,line);
        Eigen::MatrixXd values(dims[0],4);std::size_t count=0;
        while(std::getline(file,line)) {
            std::istringstream row(line);std::string v;std::getline(row,v,',');
            const int index=std::stoi(v);REQUIRE(index==count);
            for(int col=0;col<4;++col){std::getline(row,v,',');values(index,col)=std::stod(v);}++count;
        }
        REQUIRE(count==dims[0]);return values;
    };
    auto assembled=readVectors("assembled.csv"),raw=readVectors("raw.csv"),processed=readVectors("processed.csv"),selected=readVectors("selected.csv");
    CHECK((assembled.col(0).array()==raw.col(0).array()).all());
    CHECK((assembled.col(1).array()==raw.col(1).array()).all());
    CHECK((raw.col(0).array()==processed.col(0).array()).all());
    CHECK((selected.col(2)-(selected.col(0)-raw.col(0))).norm()==0.);
    CHECK((assembled.col(2)+assembled.col(1)).norm()==0.);
    // Reusing output evidence must fail rather than silently overwriting it.
    REQUIRE_THROWS(NewtonSolver(mesh,matdb,doping,zeroBias(),cfg).solve());
    matrix.close();id.close();std::filesystem::remove_all(root);
#endif
}

TEST_CASE("NewtonSolver: linear audit preserves state and solves stabilized equations", "[newton][linear-audit]")
{
    DeviceMesh mesh = makePNMesh();
    MaterialDatabase matdb;
    DopingModel doping = makePNDoping(mesh);
    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.carrierRegularizationScale = 1e-8;
    cfg.globalContinuityClosure.linearSystemStabilization = "replace_free_row_sum";
    DDSolution state;
    const int N = static_cast<int>(mesh.numNodes());
    state.psi = VectorXd::LinSpaced(N, -0.02, 0.02);
    state.phin = VectorXd::Constant(N, -0.01);
    state.phip = VectorXd::Constant(N, 0.01);
    const auto before = state;
    const auto audit = NewtonSolver(mesh, matdb, doping, zeroBias(), cfg).evaluateLinearSystem(state);
    REQUIRE((state.psi-before.psi).norm() == 0);
    REQUIRE((state.phin-before.phin).norm() == 0);
    REQUIRE((state.phip-before.phip).norm() == 0);
    REQUIRE(audit.direction.allFinite());
    REQUIRE(audit.replacementRows.size() == 2);
    REQUIRE((audit.regularizedJacobian-audit.physicalJacobian).norm() > 0);
    const VectorXd defect = audit.solveMatrix*audit.direction-audit.solveRhs;
    const Real denominator = audit.solveMatrix.norm()*audit.direction.norm()+audit.solveRhs.norm();
    REQUIRE(defect.norm()/denominator < 1e-12);
    // Step caps must not alter this raw linear diagnostic.
    cfg.quasiFermiUpdateLimit_V = 1e-8;
    const auto cappedConfigAudit = NewtonSolver(mesh, matdb, doping, zeroBias(), cfg).evaluateLinearSystem(state);
    REQUIRE((cappedConfigAudit.direction-audit.direction).norm() == 0);
    cfg.linearRefinementIterations = 1;
    REQUIRE_THROWS_AS(NewtonSolver(mesh, matdb, doping, zeroBias(), cfg).evaluateLinearSystem(state), std::invalid_argument);
}
TEST_CASE("Actual scatter audit reconstructs J and preserves Newton state", "[newton][assembly_cache_audit]") {
    using namespace vela::experimental;
    const auto mesh=makePNMesh();MaterialDatabase materials;const auto doping=makePNDoping(mesh);
    auto cfg=newtonConfig();cfg.diagnostics=true;
    cfg.inputScaling=UnitScalingConfig{UnitScalingMode::UnitScaling};
    auto initial=NewtonSolver(mesh,materials,doping,zeroBias(),cfg).solve().solution;
    initial.psi(4)+=.01;initial.packedState.resize(0);cfg.warmStart=true;
    auto run=[&](){return NewtonSolver(mesh,materials,doping,zeroBias(),cfg).solve(initial);};
    const auto baseline=exactValueBits(run());REQUIRE(exactValueBits(run())==baseline);
    std::string expectedContributions,expectedCaches;
    for(int trial=0;trial<3;++trial){
        AssemblyAudit audit;CacheAudit cache;
        if(trial==2){audit.limit=0;cache.limit=0;}
        NewtonResult result;
        {AssemblyAuditScope a(&audit);CacheAuditScope c(&cache);result=run();}
        REQUIRE(exactValueBits(result)==baseline);
        REQUIRE_FALSE(audit.failed);REQUIRE_FALSE(cache.failed);
        if(trial==2){REQUIRE(audit.truncated);REQUIRE(cache.truncated);continue;}
        REQUIRE(audit.finished);REQUIRE_FALSE(audit.truncated);
        REQUIRE_FALSE(audit.contributions.empty());REQUIRE_FALSE(cache.events.empty());
        SparseMatrixd rebuilt=audit.initial;
        for(const auto& item:audit.contributions)rebuilt.coeffRef(item.row,item.col)+=item.value;
        REQUIRE(exactValueBits(rebuilt)==exactValueBits(audit.final));
        const auto contributions=exactValueBits(audit.contributions),caches=exactValueBits(cache.events);
        if(trial==0){expectedContributions=contributions;expectedCaches=caches;}
        REQUIRE(contributions==expectedContributions);REQUIRE(caches==expectedCaches);
    }
}

TEST_CASE("Classical Newton resolves the Fermi SG default and explicit rollback",
          "[newton][carrier_statistics]")
{
    const auto automatic = newtonConfigFromJson({{"carrier_statistics", "fermi_dirac"}});
    REQUIRE(automatic.carrierStatistics.sgFormulation == FermiSgFormulation::EffectivePotential);
    const auto legacy = newtonConfigFromJson({
        {"carrier_statistics", {{"model", "fermi_dirac"}, {"sg_formulation", "generalized_einstein"}}}});
    REQUIRE(legacy.carrierStatistics.sgFormulation == FermiSgFormulation::GeneralizedEinstein);
    const auto boltzmann = newtonConfigFromJson(nlohmann::json::object());
    REQUIRE(boltzmann.carrierStatistics.sgFormulation == FermiSgFormulation::GeneralizedEinstein);
}

TEST_CASE("Assembly thread budget uses powers of two within the physical-core budget",
          "[newton][jacobian_parallel]")
{
    using detail::selectAssemblyThreads;
    CHECK(selectAssemblyThreads({}, 6) == 4);
    CHECK(selectAssemblyThreads("auto", 48) == 32);
    CHECK(selectAssemblyThreads("auto", 0) == 1);
    CHECK(selectAssemblyThreads("1", 4) == 1);
    CHECK(selectAssemblyThreads("16", 24) == 16);
    CHECK(selectAssemblyThreads("32", 48) == 32);
    CHECK(selectAssemblyThreads("64", 80) == 64);
    CHECK_THROWS_AS(selectAssemblyThreads("0", 4), std::invalid_argument);
    CHECK_THROWS_AS(selectAssemblyThreads("3", 8), std::invalid_argument);
    CHECK_THROWS_AS(selectAssemblyThreads("8", 6), std::invalid_argument);
    CHECK_THROWS_AS(selectAssemblyThreads("4extra", 8), std::invalid_argument);
}

TEST_CASE("Parallel edge assembly retains the Fermi transport Jacobian",
          "[newton][jacobian_parallel]")
{
    if (compiledArithmeticPrecision != ArithmeticPrecision::Double)
        SKIP("Parallel edge assembly experiment is binary64 only");
    struct ExperimentEnvironment {
        const char* name;
        const std::optional<std::string> original;
        explicit ExperimentEnvironment(const char* key)
            : name(key), original(std::getenv(key)
                ? std::optional<std::string>{std::getenv(key)} : std::nullopt) {}
        void set(const char* value) const {
#ifdef _WIN32
            _putenv_s(name, value ? value : "");
#else
            if (value) setenv(name, value, 1); else unsetenv(name);
#endif
        }
        ~ExperimentEnvironment() { set(original ? original->c_str() : nullptr); }
    };
    ExperimentEnvironment mode("VELA_JACOBIAN_EDGE_ASSEMBLY");
    ExperimentEnvironment threads("VELA_JACOBIAN_ASSEMBLY_THREADS");
    ExperimentEnvironment gradientMode("VELA_JACOBIAN_SERIAL_QF_GRADIENTS");
    ExperimentEnvironment dispatcherMode("VELA_JACOBIAN_EDGE_DISPATCHER");
#ifdef VELA_TEST_JACOBIAN_DISPATCH
    const char* dispatcher = GENERATE("jthread", "openmp", "tbb");
#else
    const char* dispatcher = "jthread";
#endif
    CAPTURE(dispatcher);
    dispatcherMode.set(dispatcher);
    const bool serialGradients = GENERATE(false, true);
    CAPTURE(serialGradients);
    gradientMode.set(serialGradients ? "1" : nullptr);
    mode.set(nullptr);
    threads.set(nullptr);
    const auto physicalCores = detail::availableAssemblyPhysicalCores();
    DeviceMesh mesh = makePNMesh();
    const auto workers = detail::selectAssemblyThreads("auto", physicalCores);
    const auto expectedEdgeWorkers = detail::selectAssemblyThreads(
        "auto", std::min(workers, mesh.numEdges()));
    if (expectedEdgeWorkers == 1)
        SKIP("Only one physical core is available to the assembly test");
    BoxGeometryBuilder::Options box;
    box.poissonPermittivityPolicy = BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial;
    box.cellBoxPolicy = BoxGeometryBuilder::CellBoxPolicy::DelaunayTransfer;
    mesh.buildBoxGeometry(box);
    DDScalingSpec discretization;
    discretization.regionResolvedInterfaceAssembly.transportEdgeGeometry = "element_box";
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    auto mobility = mobilityModelConfig("masetti_field_lombardi");
    mobility.edgeAveraging = "element_box_masetti";
    mobility.dopingConcentrationBasis = "total_impurity";
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    mobility.jacobianFieldDerivatives = false;
    const CarrierStatisticsConfig statistics{"fermi_dirac", FermiSgFormulation::GeneralizedEinstein};
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), {}, {}, {}, {}, discretization, {}, statistics);
    const int nodes = static_cast<int>(mesh.numNodes());
    VectorXd x(3 * nodes);
    x << -0.02, 0.03, 0.01, -0.01, 0.005,
         -0.07, 0.04, 0.08, -0.03, 0.02,
          0.06, -0.03, -0.05, 0.04, -0.01;
    CoupledDDBoundaryConditions boundaries;
    boundaries.psi[0] = x(0);
    boundaries.phin[0] = x(nodes);
    boundaries.phip[0] = x(2 * nodes);
    const SparseMatrixd serial = assembler.assembleJacobian(x, boundaries);
    const VectorXd serialAction = serial * VectorXd::LinSpaced(3 * nodes, -1.0, 1.0);
    {
        threads.set("1");
        mode.set("buffered");
        PerformanceProfiler profiler({true, "unused.json"});
        ActivePerformanceProfilerScope active(&profiler);
        const SparseMatrixd single = assembler.assembleJacobian(x, boundaries);
        CHECK((single - serial).norm() == 0.0);
        const auto data = profiler.toJson();
        CHECK(data.at("counters").value("jacobian.parallel_buffered", 0) == 0);
        CHECK(data.at("observations").at("jacobian.requested_assembly_threads").at("max") == 1);
        threads.set(nullptr);
    }

    for (const char* scheme : {"buffered", "atomic"}) {
        CAPTURE(scheme);
        mode.set(scheme);
        PerformanceProfiler profiler({true, "unused.json"});
        ActivePerformanceProfilerScope active(&profiler);
        const SparseMatrixd candidate = assembler.assembleJacobian(x, boundaries);
        const auto counters = profiler.toJson().at("counters");
        REQUIRE(counters.value(std::string("jacobian.parallel_") + scheme, 0) == 1);
        REQUIRE(counters.value("jacobian.parallel_worker_ranges", std::size_t{0}) == expectedEdgeWorkers);
        REQUIRE(counters.value(std::string("jacobian.dispatch_") + dispatcher, 0) == 1);
        const auto observations = profiler.toJson().at("observations");
        const auto seen = observations.at("jacobian.dispatch_threads_observed").at("max").get<int>();
        CHECK(seen >= 1);
        CHECK(static_cast<std::size_t>(seen) <= expectedEdgeWorkers);
        REQUIRE(counters.value("jacobian.qf_gradient_parallel_batches", 0) ==
                (serialGradients ? 0 : 2));
        REQUIRE(candidate.nonZeros() == serial.nonZeros());
        for (int col = 0; col < serial.outerSize(); ++col) {
            SparseMatrixd::InnerIterator a(serial, col), b(candidate, col);
            for (; a && b; ++a, ++b) {
                REQUIRE(a.row() == b.row());
                const Real scale = std::max(std::abs(a.value()), std::abs(b.value()));
                if (scale > 0.0)
                    CHECK(std::abs(a.value() - b.value()) <= 2.0e-14 * scale);
            }
            REQUIRE_FALSE(a);
            REQUIRE_FALSE(b);
        }
        const VectorXd candidateAction = candidate * VectorXd::LinSpaced(3 * nodes, -1.0, 1.0);
        for (int block = 0; block < 3; ++block) {
            const auto expected = serialAction.segment(block * nodes, nodes);
            const auto actual = candidateAction.segment(block * nodes, nodes);
            CHECK((expected - actual).norm() <= 2.0e-14 * expected.norm());
        }
    }
}

TEST_CASE("Newton shares natural continuity transport before replacing prescribed rows",
          "[newton][continuity-cache]")
{
    const DeviceMesh mesh = makePNMesh();
    MaterialDatabase materials;
    DopingModel doping = makePNDoping(mesh);
    auto mobility = mobilityModelConfig("constant_field");
    mobility.highFieldDrivingForce = "quasi_fermi_gradient";
    mobility.highFieldGradientDiscretization = "transport_cell_vector";
    CoupledDDAssembler assembler(mesh, materials, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"srh", "auger"}), {}, {}, {}, {}, {}, {},
        CarrierStatisticsConfig{"fermi_dirac"});
    assembler.setQuasiFermiReferences(0.02, -0.03);

    CoupledDDBoundaryConditions constrained;
    constrained.psi[0] = 0.09;
    constrained.phin[0] = 0.045;
    constrained.phip[3] = -0.04;
    constrained.thermionic[4] = {2.0, 3.0, 5.0e19, 3.0e19, 1.0e-8};
    CoupledDDBoundaryConditions natural;
    natural.thermionic = constrained.thermionic;
    detail::ContinuityTermCache cache(assembler, constrained, true);

    const int n = static_cast<int>(mesh.numNodes());
    VectorXd state(3 * n);
    state.head(n) = VectorXd::LinSpaced(n, -0.06, 0.08);
    state.segment(n, n) = VectorXd::LinSpaced(n, -0.015, 0.02);
    state.tail(n) = VectorXd::LinSpaced(n, 0.015, -0.005);
    const auto values = [](const CoupledDDCarrierTermDiagnostic& term) {
        return std::array{term.electronDensity_m3, term.holeDensity_m3,
            term.electronFlux, term.holeFlux, term.electronFluxAbsSum, term.holeFluxAbsSum,
            term.electronRecombination, term.holeRecombination, term.electronImpact,
            term.holeImpact, term.impactElectronSource, term.impactHoleSource,
            term.impactCombinedSource, term.electronGauge, term.holeGauge,
            term.electronBoundary, term.holeBoundary, term.electronResidual, term.holeResidual};
    };
    const auto compare = [&](const auto& actual, const auto& expected) {
        REQUIRE(actual.size() == expected.size());
        for (std::size_t node = 0; node < expected.size(); ++node) {
            CAPTURE(node);
            CHECK(actual[node].nodeId == expected[node].nodeId);
            CHECK(actual[node].electronContinuityActive == expected[node].electronContinuityActive);
            CHECK(actual[node].holeContinuityActive == expected[node].holeContinuityActive);
            CHECK(values(actual[node]) == values(expected[node]));
        }
    };
    for (int trial = 0; trial < 3; ++trial) {
        CAPTURE(trial);
        if (trial == 1)
            state[n + 4] += 0.009;
        if (trial == 2) {
            assembler.setQuasiFermiReferences(0.024, -0.027);
            cache.clear();
        }
        const auto expectedNatural = assembler.carrierContinuityEquationTermDiagnostics(state, natural);
        const auto expectedConstrained = assembler.carrierContinuityEquationTermDiagnostics(state, constrained);
        CHECK(expectedNatural[0].electronContinuityActive);
        CHECK_FALSE(expectedConstrained[0].electronContinuityActive);
        CHECK(expectedNatural[4].electronBoundary != 0.0);
        CHECK(expectedConstrained[4].electronBoundary == expectedNatural[4].electronBoundary);

        PerformanceProfiler profiler({true, "unused.json"});
        ActivePerformanceProfilerScope active(&profiler);
        // Cover both request orders. The changed state and reference epoch
        // must each assemble fresh terms, once for both consumers.
        if (trial == 0)
            compare(cache.evaluateNatural(state), expectedNatural);
        compare(cache.evaluate(state), expectedConstrained);
        compare(cache.evaluateNatural(state), expectedNatural);
        const auto counters = profiler.toJson().at("counters");
        CHECK(counters.value("dd.continuity_diagnostics_calls", 0) == 1);
        CHECK(counters.value("newton.continuity_shared_assemblies", 0) == 1);
        CHECK(counters.value("newton.continuity_shared_natural_hits", 0) == 1);
    }
}

TEST_CASE("Newton conditioning retains the production and diagnostic correction policies",
          "[newton][linear_equilibration][refinement]")
{
    const auto mesh = makePNMesh();
    MaterialDatabase materials;
    const auto doping = makePNDoping(mesh);
    const std::unordered_map<std::string, Real> biases{{"anode", -0.1}, {"cathode", 0.0}};
    NewtonConfig cfg;
    cfg.inputScaling.mode = UnitScalingMode::UnitScaling;
    cfg.recombination = {"none"};
    cfg.maxIter = 1;
    cfg.verbose = false;
    cfg.warmStart = true;
    cfg.continuityRowScaling.enabled = true;
    cfg.linearEquilibration.mode = "l2_row_column";
    cfg.linearRefinementIterations = 2;
    const NewtonSolver solver(mesh, materials, doping, biases, cfg);
    DDSolution state;
    const auto n = mesh.numNodes();
    state.psi = VectorXd::LinSpaced(n, -0.02, 0.02);
    state.phin = VectorXd::Constant(n, -0.01);
    state.phip = VectorXd::Constant(n, 0.01);

    for (bool diagnostic : {false, true}) {
        CAPTURE(diagnostic);
        PerformanceProfiler profiler({true, "unused.json"});
        {
            ActivePerformanceProfilerScope active(&profiler);
            if (diagnostic) {
                const auto step = solver.evaluateStep(state);
                REQUIRE(step.rawLinearBackwardErrors.maxCoeff() < 1.0e-12);
            } else {
                const auto result = solver.solve(state);
                REQUIRE(result.solution.psi.allFinite());
                REQUIRE(solver.evaluateResidual(result.solution).blockNorms.combined <
                        solver.evaluateResidual(state).blockNorms.combined);
            }
        }
        const auto report = profiler.toJson();
        std::unordered_map<std::string, int> calls;
        for (const auto& stage : report.at("stages"))
            calls[stage.at("name").get<std::string>()] = stage.at("calls").get<int>();
        REQUIRE(calls.at("newton.linear_row_scaling") == 1);
        REQUIRE(calls.at("newton.linear_refinement") == 1);
        // Production corrects the row-scaled system. The step probe also
        // applies column equilibration to each correction.
        REQUIRE(calls.at("newton.linear_l2_row_column") ==
                (diagnostic ? 1 + cfg.linearRefinementIterations : 1));
    }
}

TEST_CASE("Population RHS controls require an explicit compatible method", "[newton]") {
    nlohmann::json deck={{"coupled_operator","bvmethods_tri3_qf"},
        {"carrier_statistics",{{"model","fermi_dirac_joyce_dixon"}}},
        {"population_physical_acceptance_mode","enforce"},
        {"population_rhs_convergence",{{"rhs_min",1e-20},{"rhs_and_update_convergence",true}}}};
    const auto c=vela::newtonConfigFromJson(deck);
    CHECK(c.populationRhs.enabled);
    CHECK(c.populationRhs.minimum==1e-20);
    CHECK(c.populationRhs.requireBoth);
    CHECK(c.populationPhysicalAcceptanceMode=="enforce");
    for(auto key:{"rhs_min","rhs_max_q","rhs_min_factor","rhs_factor","update_increase","update_max","typo"}) {
        auto bad=deck;
        bad["population_rhs_convergence"][key]=-1.;
        REQUIRE_THROWS_AS(vela::newtonConfigFromJson(bad),std::invalid_argument);
    }
    deck["population_stopping_rule"]="legacy";
    REQUIRE_THROWS_AS(vela::newtonConfigFromJson(deck),std::invalid_argument);
}
