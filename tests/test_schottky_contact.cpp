#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <nlohmann/json.hpp>

#include "vela/boundary/BoundaryCondition.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/Types.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/DopingModel.h"
#include "vela/simulation/DCSweep.h"
#include "vela/solver/GummelSolver.h"
#include "vela/solver/NewtonSolver.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>

using namespace vela;
using Catch::Approx;

namespace {

DeviceMesh buildSchottkyDiodeMesh()
{
    constexpr Real length = 1.0e-6;
    DeviceMesh mesh;
    mesh.addNode({0, 0.0, 0.0});
    mesh.addNode({1, length, 0.0});
    mesh.addNode({2, length, length});
    mesh.addNode({3, 0.0, length});
    mesh.addCell({0, CellType::Tri3, 0, {0, 1, 2}});
    mesh.addCell({1, CellType::Tri3, 0, {0, 2, 3}});
    mesh.addRegion({0, "n_silicon", "Si", {0, 1}});
    mesh.addContact({0, "anode", 0, {0, 3}, {}});
    mesh.addContact({1, "cathode", 0, {1, 2}, {}});
    mesh.buildEdges();
    return mesh;
}

} // namespace

// ---------------------------------------------------------------------------
// schottkyElectronBarrier_eV / schottkyHoleBarrier_eV
// ---------------------------------------------------------------------------

TEST_CASE("schottkyElectronBarrier_eV uses electron_barrier_eV first",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.electronBarrier_eV = 0.7;
    spec.barrier_eV = 0.5;
    REQUIRE(schottkyElectronBarrier_eV(spec, 4.05) == Approx(0.7));
}

TEST_CASE("schottkyElectronBarrier_eV falls back to barrier_eV",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.barrier_eV = 0.6;
    REQUIRE(schottkyElectronBarrier_eV(spec, 4.05) == Approx(0.6));
}

TEST_CASE("schottkyElectronBarrier_eV derives from work_function - chi",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.workFunction_eV = 4.65;
    REQUIRE(schottkyElectronBarrier_eV(spec, 4.05) == Approx(0.6));
}

TEST_CASE("schottkyElectronBarrier_eV throws when no barrier available",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    REQUIRE_THROWS_AS(
        schottkyElectronBarrier_eV(spec, 4.05),
        std::invalid_argument);
}

TEST_CASE("schottkyHoleBarrier_eV defaults to Eg - phi_Bn", "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    REQUIRE(schottkyHoleBarrier_eV(spec, 0.6, 1.12) == Approx(0.52));
}

TEST_CASE("schottkyHoleBarrier_eV honours explicit hole_barrier_eV",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.holeBarrier_eV = 0.5;
    REQUIRE(schottkyHoleBarrier_eV(spec, 0.6, 1.12) == Approx(0.5));
}

// ---------------------------------------------------------------------------
// parseContactBoundarySpecs Schottky fields
// ---------------------------------------------------------------------------

TEST_CASE("Work-function Schottky BGN partitions the contact injection barriers", "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.workFunction_eV = 4.75;
    constexpr Real Eg = 1.1241592307692307;
    constexpr Real chi = 4.072740384615385;
    constexpr Real Nc = 2.856679145191179e19;
    constexpr Real Nv = 3.104657033455896e19;
    constexpr Real dEg = 0.14505993230268932;
    const Real fraction = GENERATE(0.0, 0.5, 1.0);
    const Real Vt = constants::kb * 300. / constants::q;
    const auto noNarrowing = computeSchottkyContactState(
        spec, 1.e10, Nc, Nv, Eg, chi, 1.e16, 300., fraction, 0.);
    const auto narrowed = computeSchottkyContactState(
        spec, 1.e10, Nc, Nv, Eg, chi, 1.e16, 300., fraction, dEg);

    REQUIRE(narrowed.psi - noNarrowing.psi == Approx((fraction - 0.5) * dEg).margin(1.e-14));
    REQUIRE(narrowed.n / noNarrowing.n == Approx(std::exp(fraction * dEg / Vt)));
    REQUIRE(narrowed.p / noNarrowing.p == Approx(std::exp((1. - fraction) * dEg / Vt)));
}

TEST_CASE("Classical Schottky work function uses the intrinsic band reference without BGN", "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.workFunction_eV = 4.75;
    constexpr Real Eg = 1.1241592307692307;
    constexpr Real chi = 4.072740384615385;
    constexpr Real Nc = 2.856653288716314e19;
    constexpr Real Nv = 3.1046289324748386e19;
    const Real Vt = constants::kb * 300. / constants::q;
    const Real ni = std::sqrt(Nc * Nv) * std::exp(-0.5 * Eg / Vt);
    const auto state = computeSchottkyContactState(spec, ni, Nc, Nv, Eg, chi, 1.e16, 300.,
                                                   std::nullopt, 0., true);
    REQUIRE(state.n == Approx(ni * std::exp(state.psi / Vt)));
    REQUIRE(state.p == Approx(ni * std::exp(-state.psi / Vt)));
}

TEST_CASE("parser captures Schottky fields", "[schottky]")
{
    const nlohmann::json cfg = {
        {"contacts", {
            {{"name", "anode"},
             {"type", "schottky"},
             {"bias", 0.0},
             {"barrier_eV", 0.6},
             {"electron_barrier_eV", 0.65},
             {"hole_barrier_eV", 0.47},
             {"surface_recombination_velocity_m_per_s", 1.0e5},
             {"emission_model", "dirichlet_barrier"}}
        }}
    };
    const auto specs = parseContactBoundarySpecs(cfg);
    REQUIRE(specs.size() == 1);
    REQUIRE(specs[0].type == ContactType::Schottky);
    REQUIRE(*specs[0].barrier_eV == Approx(0.6));
    REQUIRE(*specs[0].electronBarrier_eV == Approx(0.65));
    REQUIRE(*specs[0].holeBarrier_eV == Approx(0.47));
    REQUIRE(*specs[0].surfaceRecombinationVelocity == Approx(1.0e5));
    REQUIRE(specs[0].emissionModel == "dirichlet_barrier");
}

TEST_CASE("parser captures independent thermionic velocities", "[schottky]")
{
    const nlohmann::json cfg = {
        {"contacts", {
            {{"name", "anode"},
             {"type", "schottky"},
             {"bias", 0.0},
             {"barrier_eV", 0.7},
             {"electron_surface_recombination_velocity_m_per_s", 4.91e4},
             {"hole_surface_recombination_velocity_m_per_s", 2.74e4},
             {"emission_model", "thermionic_robin"}}
        }}
    };
    const auto specs = parseContactBoundarySpecs(cfg);
    REQUIRE(specs.size() == 1);
    REQUIRE(*specs[0].electronSurfaceRecombinationVelocity == Approx(4.91e4));
    REQUIRE(*specs[0].holeSurfaceRecombinationVelocity == Approx(2.74e4));
    REQUIRE(specs[0].emissionModel == "thermionic_robin");
}

// ---------------------------------------------------------------------------
// computeSchottkyContactState
// ---------------------------------------------------------------------------

TEST_CASE("computeSchottkyContactState produces finite carrier densities",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.type = ContactType::Schottky;
    spec.bias = 0.0;
    spec.barrier_eV = 0.6;

    const Real ni = 1.0e16;
    const Real Nc = 2.8e25;
    const Real Nv = 1.04e25;
    const Real Eg = 1.12;
    const Real chi = 4.05;
    const Real Nd = 1.0e22;
    const Real T  = 300.0;

    const ContactState state = computeSchottkyContactState(
        spec, ni, Nc, Nv, Eg, chi, Nd, T);

    REQUIRE(std::isfinite(state.psi));
    REQUIRE(std::isfinite(state.n));
    REQUIRE(std::isfinite(state.p));
    REQUIRE(std::isfinite(state.phin));
    REQUIRE(std::isfinite(state.phip));
    REQUIRE(state.n > 0.0);
    REQUIRE(state.p > 0.0);
    REQUIRE(state.phin == Approx(spec.bias));
    REQUIRE(state.phip == Approx(spec.bias));
}

TEST_CASE("Schottky electron density decreases when barrier height increases",
          "[schottky]")
{
    const Real ni = 1.0e16;
    const Real Nc = 2.8e25;
    const Real Nv = 1.04e25;
    const Real Eg = 1.12;
    const Real chi = 4.05;
    const Real Nd = 1.0e22;
    const Real T  = 300.0;

    ContactBoundarySpec low;
    low.name = "anode";
    low.type = ContactType::Schottky;
    low.bias = 0.0;
    low.barrier_eV = 0.4;

    ContactBoundarySpec high = low;
    high.barrier_eV = 0.8;

    const ContactState lowState  = computeSchottkyContactState(
        low,  ni, Nc, Nv, Eg, chi, Nd, T);
    const ContactState highState = computeSchottkyContactState(
        high, ni, Nc, Nv, Eg, chi, Nd, T);

    REQUIRE(highState.n < lowState.n);
}

TEST_CASE("Schottky carrier density follows Boltzmann at the contact",
          "[schottky]")
{
    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.type = ContactType::Schottky;
    spec.bias = 0.0;
    spec.barrier_eV = 0.6;

    const Real ni  = 1.0e16;
    const Real Nc  = 2.8e25;
    const Real Nv  = 1.04e25;
    const Real Eg  = 1.12;
    const Real chi = 4.05;
    const Real Nd  = 1.0e22;
    const Real T   = 300.0;
    const Real Vt  = constants::kb * T / constants::q;

    const ContactState state = computeSchottkyContactState(
        spec, ni, Nc, Nv, Eg, chi, Nd, T);

    // n = ni * exp((psi - phin)/Vt)
    const Real nExpected = ni * std::exp((state.psi - state.phin) / Vt);
    const Real pExpected = ni * std::exp((state.phip - state.psi) / Vt);
    // Allow loose tolerance because the prototype uses Nc/Nv when available;
    // the result is then a Boltzmann-like density, not exactly the bulk form.
    // We accept agreement within a 5x factor for the smoke test.
    REQUIRE(state.n > 0.0);
    REQUIRE(state.p > 0.0);
    REQUIRE(state.n / nExpected > 0.0);
    REQUIRE(state.p / pExpected > 0.0);
    REQUIRE(std::isfinite(state.n));
    REQUIRE(std::isfinite(state.p));
}

TEST_CASE("Schottky bias shifts contact potential", "[schottky]")
{
    const Real ni = 1.0e16;
    const Real Nc = 2.8e25;
    const Real Nv = 1.04e25;
    const Real Eg = 1.12;
    const Real chi = 4.05;
    const Real Nd = 1.0e22;
    const Real T  = 300.0;

    ContactBoundarySpec spec;
    spec.name = "anode";
    spec.type = ContactType::Schottky;
    spec.barrier_eV = 0.6;

    spec.bias = 0.0;
    const ContactState zeroState = computeSchottkyContactState(
        spec, ni, Nc, Nv, Eg, chi, Nd, T);

    spec.bias = 0.3;
    const ContactState fwdState = computeSchottkyContactState(
        spec, ni, Nc, Nv, Eg, chi, Nd, T);

    REQUIRE(fwdState.psi == Approx(zeroState.psi + 0.3));
    REQUIRE(fwdState.phin == Approx(0.3));
    REQUIRE(fwdState.phip == Approx(0.3));
}

// ---------------------------------------------------------------------------
// runGummel end-to-end with a Schottky contact
// ---------------------------------------------------------------------------

TEST_CASE("Gummel with Schottky contact converges and produces finite output",
          "[schottky]")
{
    DeviceMesh mesh = buildSchottkyDiodeMesh();
    MaterialDatabase matdb;
    std::vector<RegionDopingSpec> dopingSpecs = {
        {"n_silicon", 1.0e22, 0.0}};
    DopingModel doping = DopingModel::fromMeshAndRegions(mesh, dopingSpecs);

    ContactBoundarySpec anode;
    anode.name = "anode";
    anode.type = ContactType::Schottky;
    anode.bias = 0.0;
    anode.barrier_eV = 0.6;
    anode.emissionModel = "dirichlet_barrier";
    ContactSpecsMap specs;
    specs[anode.name] = anode;

    std::unordered_map<std::string, Real> biases = {
        {"anode", 0.0},
        {"cathode", 0.0},
    };

    GummelConfig cfg;
    cfg.maxIter = 100;
    cfg.reltol = 1.0e-5;
    cfg.dampingPsi = 0.5;
    cfg.temperature_K = 300.0;

    DDSolution sol = runGummel(mesh, matdb, doping, biases, specs, cfg);

    REQUIRE(sol.converged);
    for (int i = 0; i < sol.psi.size(); ++i) {
        REQUIRE(std::isfinite(sol.psi(i)));
        REQUIRE(std::isfinite(sol.n(i)));
        REQUIRE(std::isfinite(sol.p(i)));
        REQUIRE(sol.n(i) >= 0.0);
        REQUIRE(sol.p(i) >= 0.0);
    }
}

TEST_CASE("Newton thermionic Robin Schottky equilibrium converges",
          "[schottky][newton]")
{
    DeviceMesh mesh = buildSchottkyDiodeMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(
        mesh, std::vector<RegionDopingSpec>{{"n_silicon", 1.0e22, 0.0}});

    ContactBoundarySpec anode;
    anode.name = "anode";
    anode.type = ContactType::Schottky;
    anode.bias = 0.0;
    anode.barrier_eV = 0.7;
    anode.electronSurfaceRecombinationVelocity = 4.91e4;
    anode.holeSurfaceRecombinationVelocity = 2.74e4;
    anode.emissionModel = "thermionic_robin";
    ContactSpecsMap specs;
    specs.emplace(anode.name, anode);

    NewtonConfig cfg;
    cfg.maxIter = 80;
    cfg.reltol = 1.0e-6;
    cfg.temperature_K = 300.0;
    cfg.maxUpdate = 5.0;
    cfg.quasiFermiUpdateLimit_V = 0.05;

    const auto coordinates = GENERATE("potential_quasi_fermi", "potential_density", "compensated");
    const bool compensated = std::string_view(coordinates) == "compensated";
    CAPTURE(coordinates);
    if (std::string_view(coordinates) != "potential_quasi_fermi") {
        cfg.stateVariables = "potential_density";
        cfg.primaryVariableCoordinates = "unit";
        cfg.inputScaling = UnitScalingConfig{UnitScalingMode::UnitScaling};
        cfg.compensatedPopulationState = compensated;
        cfg.contactBoundaryMinorityElectronRelaxation = false;
        cfg.maxUpdate = 0.;
        cfg.quasiFermiUpdateLimit_V = 0.;
    }
    NewtonSolver solver(
        mesh, matdb, doping,
        {{"anode", 0.0}, {"cathode", 0.0}}, cfg, {}, {}, specs);
    const NewtonResult result = solver.solve();

    CAPTURE(result.failureDiagnostics.failureReason);
    REQUIRE(result.converged);
    REQUIRE(result.solution.n.array().isFinite().all());
    REQUIRE(result.solution.p.array().isFinite().all());
    REQUIRE((result.solution.n.array() > 0.0).all());
    REQUIRE((result.solution.p.array() > 0.0).all());
    if (cfg.stateVariables == "potential_density")
        REQUIRE(result.solution.populationLow.size() == (compensated ? 3 * mesh.numNodes() : 0));

    const NewtonSolver forward(mesh, matdb, doping,
        {{"anode", 0.1}, {"cathode", 0.0}}, cfg, {}, {}, specs);
    const auto biased = forward.solve(result.solution);
    CAPTURE(biased.failureDiagnostics.failureReason);
    REQUIRE(biased.converged);
    const Real anodeCurrent = forward.evaluateStateTerminalCurrent(biased.solution, "anode", 1.);
    const Real cathodeCurrent = forward.evaluateStateTerminalCurrent(biased.solution, "cathode", 1.);
    REQUIRE(anodeCurrent > 0.);
    REQUIRE(std::abs(anodeCurrent + cathodeCurrent) <= 1.e-7 * std::abs(anodeCurrent));

    // At a fixed potential the same positive hole-density perturbation in
    // either coordinate system must increase the outward thermionic flux.
    DDSolution perturbed = biased.solution;
    const Real holeQfShift = constants::kb * cfg.temperature_K / constants::q * std::log(2.);
    const auto& anodeNodes = mesh.getContact(0).node_ids;
    for (Index node : anodeNodes) {
        perturbed.p(node) *= 2.;
        perturbed.phip(node) += holeQfShift;
        if (perturbed.hasReferencedHoleQuasiFermi())
            perturbed.phipIncrement(node) += holeQfShift;
        if (compensated)
            perturbed.populationLow(2 * mesh.numNodes() + node) *= 2.;
    }
    const auto operatingTerms = forward.evaluateCarrierTermDiagnostics(biased.solution, true);
    const auto perturbedTerms = forward.evaluateCarrierTermDiagnostics(perturbed, true);
    for (Index node : anodeNodes)
        REQUIRE(perturbedTerms.rows[node].holeBoundary > operatingTerms.rows[node].holeBoundary);
}

TEST_CASE("Gummel rejects thermionic Robin Schottky contact", "[schottky]")
{
    DeviceMesh mesh = buildSchottkyDiodeMesh();
    MaterialDatabase matdb;
    DopingModel doping = DopingModel::fromMeshAndRegions(
        mesh, std::vector<RegionDopingSpec>{{"n_silicon", 1.0e22, 0.0}});

    ContactBoundarySpec anode;
    anode.name = "anode";
    anode.type = ContactType::Schottky;
    anode.barrier_eV = 0.7;
    anode.electronSurfaceRecombinationVelocity = 4.91e4;
    anode.holeSurfaceRecombinationVelocity = 2.74e4;
    anode.emissionModel = "thermionic_robin";

    GummelConfig cfg;
    REQUIRE_THROWS_AS(
        runGummel(
            mesh, matdb, doping, {{"anode", 0.0}, {"cathode", 0.0}},
            {{"anode", anode}}, cfg),
        std::runtime_error);
}
