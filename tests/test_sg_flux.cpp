#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include "vela/discretization/SGEdgeFlux.h"
#include "vela/discretization/Bernoulli.h"
#include "vela/discretization/ElementQfGradient.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/AssemblerUtils.h"
#include "vela/equation/NodeBandData.h"
#include "vela/equation/CoupledDDAssembler.h"
#include "vela/equation/DDAssembler.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/RecombinationModel.h"
#include "vela/post/ContactCurrent.h"
#include "vela/solver/GummelSolver.h"
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

using namespace vela;
using Catch::Approx;

TEST_CASE("Population log ratio retains its small cancellation term in binary64", "[sg][population]") {
    using Reference = boost::multiprecision::cpp_dec_float_100;
    const std::array ratios{
        std::pair{1., std::nextafter(1., 2.)},
        std::pair{std::nextafter(std::sqrt(2.), 1.), 1.},
        std::pair{std::nextafter(std::sqrt(2.), 2.), 1.},
        std::pair{1.037e19, 6.421e18},
        std::pair{std::numeric_limits<double>::min(),
                  std::nextafter(std::numeric_limits<double>::min(), 0.)},
        std::pair{std::numeric_limits<double>::max(), std::numeric_limits<double>::denorm_min()},
    };
    for (const auto& [a, b] : ratios) {
        const auto forward = sgPopulationLogRatioCompensated(a, b);
        const auto reverse = sgPopulationLogRatioCompensated(b, a);
        const Reference expected = log(Reference(a) / Reference(b));
        const Reference found = Reference(forward.hi) + Reference(forward.lo);
        REQUIRE(abs(found - expected) < Reference("5e-21"));
        REQUIRE(abs(found + Reference(reverse.hi) + Reference(reverse.lo)) < Reference("5e-21"));
    }
}

TEST_CASE("Homogeneous SG preserves sub-femtovolt conductive response", "[sg][pn2d]")
{
    // An ohmic quasi-neutral region carries current through increments far
    // smaller than a thermal voltage. Its linear response must not disappear
    // when two separately evaluated exponentials both round to one.
    const double vt = 0.02585;
    const double ni = 1.075e10;
    const double psi = 0.415;
    const double coef = 0.73;
    const double density = ni * std::exp(psi / vt);
    for (const double drop : {1e-12, 1e-16, 1e-20, -1e-20}) {
        const double expected = coef * density * drop / vt;
        const double electron = sgElectronContinuityFluxFromQuasiFermiStable(
            ni, psi, psi, 0.0, drop, vt, coef);
        const double hole = sgHoleContinuityFluxFromQuasiFermiStable(
            ni, -psi, -psi, 0.0, drop, vt, coef);
        REQUIRE(electron == Approx(expected).epsilon(1e-9));
        REQUIRE(hole == Approx(-expected).epsilon(1e-9));
        REQUIRE(sgElectronContinuityFluxFromQuasiFermiStable(
            ni, psi, psi, drop, 0.0, vt, coef) == Approx(-electron).epsilon(1e-9));
    }
    REQUIRE(sgElectronContinuityFluxFromQuasiFermiStable(
        ni, psi, psi, 0.0, 0.0, vt, coef) == 0.0);
}

TEST_CASE("Population SG resolves small fluxes from endpoint densities", "[sg][pn2d_population]")
{
    const Real vt = 0.02585;
    const Real density = 1.0e15;
    const Real coef = 0.73;
    const Real dpsi = 1.0e-21;
    const Real linearResponse = coef * density * dpsi / vt;

    for (const Real signedDpsi : {dpsi, -dpsi}) {
        const Real flux = sgBoltzmannPopulationContinuityFlux(
            density, density, 1.0, 1.0, signedDpsi, vt, coef, false);
        REQUIRE(flux / linearResponse == Approx(std::copysign(1.0, signedDpsi)).epsilon(1e-12));
    }

    // With zero potential drop and ni1/ni0 = 2, the Bernoulli weights
    // are 2*log(2) and log(2). Reversing the edge reverses the flux.
    const Real withNiDrift = sgBoltzmannPopulationContinuityFlux(
        3.0, 5.0, 4.0, 8.0, 0.0, vt, coef, true);
    REQUIRE(withNiDrift == Approx(coef * std::log(2.0)).epsilon(1e-12));
    REQUIRE(sgBoltzmannPopulationContinuityFluxFromDrift(
        3.0, 5.0, std::log(2.0L), vt, coef, 0.0, 0.0, 0.0L) ==
            Approx(coef * std::log(2.0)).epsilon(1e-12));
    REQUIRE(sgBoltzmannPopulationContinuityFlux(
        5.0, 3.0, 8.0, 4.0, 0.0, vt, coef, true) == Approx(-withNiDrift));
    REQUIRE(sgBoltzmannPopulationContinuityFlux(
        3.0, 5.0, 4.0, 8.0, 0.0, vt, coef, false) == Approx(-2.0 * coef));
    REQUIRE(sgBoltzmannPopulationContinuityFlux(
        0.0, 5.0, 4.0, 8.0, 0.0, vt, coef, true) == Approx(-5.0 * coef * std::log(2.0)));
}

// ---------------------------------------------------------------------------
// Pure diffusion (psi_j = psi_i -> dpsi = 0, u = 0, B(0) = 1)
// ---------------------------------------------------------------------------

TEST_CASE("SG electron flux: pure diffusion (dpsi=0)", "[sg]")
{
    const double Vt = 0.02585; // ~300 K thermal voltage
    const double mu = 0.135;   // Si electron mobility
    const double h  = 1.0e-6;  // 1 um edge

    const double n0 = 1.0e23;  // high concentration (n-side)
    const double n1 = 1.0e16;  // low concentration (p-side)

    // With dpsi = 0: Jn = mu*Vt/h * (n1 - n0)
    const double Jn = sgElectronFlux(n0, n1, 0.0, Vt, mu, h);
    const double expected = mu * Vt / h * (n1 - n0);
    REQUIRE(Jn == Approx(expected).epsilon(1.0e-10));

    // Direction: electrons diffuse from high n0 to low n1 (i->j direction
    // has conventional current flowing j->i) -> Jn < 0
    REQUIRE(Jn < 0.0);
}

TEST_CASE("SG hole flux: pure diffusion (dpsi=0)", "[sg]")
{
    const double Vt = 0.02585;
    const double mu = 0.048;
    const double h  = 1.0e-6;

    const double p0 = 1.0e16;  // low (n-side)
    const double p1 = 1.0e23;  // high (p-side)

    // With dpsi = 0: Jp = mup*Vt/h * (p1 - p0)  (same as diffusion)
    const double Jp = sgHoleFlux(p0, p1, 0.0, Vt, mu, h);
    const double expected = mu * Vt / h * (p1 - p0);
    REQUIRE(Jp == Approx(expected).epsilon(1.0e-10));
    REQUIRE(Jp > 0.0); // holes diffuse from p1->p0 -> conventional current i->j positive
}

// ---------------------------------------------------------------------------
// Equilibrium: with Boltzmann distribution and built-in field, Jn = 0
// ---------------------------------------------------------------------------

TEST_CASE("SG electron flux: zero at equilibrium", "[sg]")
{
    // At thermal equilibrium: n = ni * exp(psi/Vt)
    // So B(u)*n1 - B(-u)*n0 should be zero when psi_j = Vt*ln(n1/ni)
    // and psi_i = Vt*ln(n0/ni).
    const double Vt  = 0.02585;
    const double mu  = 0.135;
    const double h   = 1.0e-6;
    const double ni  = 1.0e16;
    const double n0  = 1.0e23;  // n-side
    const double n1  = 1.0e10;  // p-side (minority)

    const double psi0 = Vt * std::log(n0 / ni);
    const double psi1 = Vt * std::log(n1 / ni);
    const double dpsi = psi1 - psi0;
    const double u    = dpsi / Vt;

    // Jn = mu*Vt/h * (B(u)*n1 - B(-u)*n0)
    //    = mu*Vt/h * (B(u)*ni*exp(psi1/Vt) - B(-u)*ni*exp(psi0/Vt))
    // At equilibrium this equals zero.
    const double Jn = sgElectronFlux(n0, n1, dpsi, Vt, mu, h);
    REQUIRE(std::abs(Jn) < 1.0e8); // should be essentially zero (relative to large n)
    // Normalised check: |Jn| << |diffusion flux|
    const double diffFlux = mu * Vt / h * (n1 + n0); // magnitude scale
    REQUIRE(std::abs(Jn) / diffFlux < 1.0e-10);
}

// ---------------------------------------------------------------------------
// Antisymmetry: swapping i and j should negate the flux
// ---------------------------------------------------------------------------

TEST_CASE("SG fluxes: antisymmetry J_ji = -J_ij", "[sg]")
{
    const double Vt   = 0.02585;
    const double mu   = 0.135;
    const double h    = 1.0e-6;
    const double n0   = 2.0e20;
    const double n1   = 5.0e18;
    const double dpsi = 0.3;   // psi_j - psi_i

    const double Jn_ij = sgElectronFlux(n0, n1,  dpsi, Vt, mu, h);
    const double Jn_ji = sgElectronFlux(n1, n0, -dpsi, Vt, mu, h);

    REQUIRE(Jn_ij + Jn_ji == Approx(0.0).margin(std::abs(Jn_ij) * 1.0e-12));

    const double mup  = 0.048;
    const double p0   = 1.0e21;
    const double p1   = 1.0e18;
    const double Jp_ij = sgHoleFlux(p0, p1,  dpsi, Vt, mup, h);
    const double Jp_ji = sgHoleFlux(p1, p0, -dpsi, Vt, mup, h);

    REQUIRE(Jp_ij + Jp_ji == Approx(0.0).margin(std::abs(Jp_ij) * 1.0e-12));
}

// ---------------------------------------------------------------------------
// No NaN / Inf for extreme inputs
// ---------------------------------------------------------------------------

TEST_CASE("SG fluxes: finite for large dpsi", "[sg]")
{
    const double Vt = 0.02585;
    const double mu = 0.135;
    const double h  = 1.0e-6;

    for (double dpsi : {-50.0, -20.0, 20.0, 50.0}) {
        const double Jn = sgElectronFlux(1.0e16, 1.0e16, dpsi, Vt, mu, h);
        REQUIRE(std::isfinite(Jn));
        const double Jp = sgHoleFlux   (1.0e16, 1.0e16, dpsi, Vt, 0.048, h);
        REQUIRE(std::isfinite(Jp));
    }
}

TEST_CASE("SG quasi-Fermi fluxes stay finite for large potentials", "[sg][coupled]")
{
    const double Vt = constants::Vt_300;
    const double ni = 1.0e16;
    const double coef = 1.0;

    const double electronFlux = sgElectronContinuityFluxFromQuasiFermi(
        ni,
        50.0,
        0.0,
        0.0,
        0.0,
        Vt,
        coef);
    REQUIRE(std::isfinite(electronFlux));
    REQUIRE(electronFlux == Approx(0.0));

    const double holeFlux = sgHoleContinuityFluxFromQuasiFermi(
        ni,
        -50.0,
        0.0,
        0.0,
        0.0,
        Vt,
        coef);
    REQUIRE(std::isfinite(holeFlux));
    REQUIRE(holeFlux == Approx(0.0));
}

TEST_CASE("SG quasi-Fermi fluxes cancel flat QF at large absolute bias with electric field",
          "[sg][coupled]")
{
    const double Vt = constants::Vt_300;
    const double ni = 1.0e16;
    const double coef = 1.0;
    const double dpsi = 1.0;
    const double psi0 = -20.0;
    const double psi1 = psi0 + dpsi;
    const double phin = -12.8;
    const double phip = -12.8;

    const double electronFlux = sgElectronContinuityFluxFromQuasiFermi(
        ni,
        psi1,
        phin,
        phin,
        dpsi,
        Vt,
        coef);
    const double holeFlux = sgHoleContinuityFluxFromQuasiFermi(
        ni,
        psi0,
        phip,
        phip,
        dpsi,
        Vt,
        coef);

    REQUIRE(std::isfinite(electronFlux));
    REQUIRE(std::isfinite(holeFlux));
    REQUIRE(electronFlux == Approx(0.0).margin(1.0e-30));
    REQUIRE(holeFlux == Approx(0.0).margin(1.0e-30));
}

TEST_CASE("SG quasi-Fermi fluxes cancel flat QF with variable intrinsic density", "[sg][coupled][bgn]")
{
    const double Vt = constants::Vt_300;
    const double coef = 1.0;
    const double ni0 = 1.0e16;
    const double ni1 = 1.5e16;
    const double psi0 = 0.013;
    const double psi1 = -0.021;
    const double dpsi = psi1 - psi0;
    const double phin = 0.004;
    const double phip = -0.003;

    const double electronFlux = sgElectronContinuityFluxFromQuasiFermiVariableNi(
        ni0,
        ni1,
        psi0,
        psi1,
        phin,
        phin,
        Vt,
        coef);
    const double holeFlux = sgHoleContinuityFluxFromQuasiFermiVariableNi(
        ni0,
        ni1,
        psi0,
        psi1,
        phip,
        phip,
        Vt,
        coef);

    REQUIRE(electronFlux == Approx(0.0).margin(1.0e-30));
    REQUIRE(holeFlux == Approx(0.0).margin(1.0e-30));
}

TEST_CASE("SG variable-ni quasi-Fermi flux matches density form at large absolute bias",
          "[sg][coupled][bgn]")
{
    const double Vt = constants::Vt_300;
    const double coef = 1.0;
    const double ni = 1.65563e16;

    const double psi0 = -13.203650871693659;
    const double psi1 = -13.203650871693661;
    const double phin0 = -12.79890541782345;
    const double phin1 = -12.800000000000001;
    const double phip0 = -12.799999999999999;
    const double phip1 = -12.800000000000001;

    const double n0 = ni * std::exp((psi0 - phin0) / Vt);
    const double n1 = ni * std::exp((psi1 - phin1) / Vt);
    const double p0 = ni * std::exp((phip0 - psi0) / Vt);
    const double p1 = ni * std::exp((phip1 - psi1) / Vt);

    const double electronDensityFlux =
        sgElectronContinuityFlux(n0, n1, psi1 - psi0, Vt, coef);
    const double electronPlainQfFlux = sgElectronContinuityFluxFromQuasiFermi(
        ni,
        psi1,
        phin0,
        phin1,
        psi1 - psi0,
        Vt,
        coef);
    const double electronQfFlux = sgElectronContinuityFluxFromQuasiFermiVariableNi(
        ni,
        ni,
        psi0,
        psi1,
        phin0,
        phin1,
        Vt,
        coef);
    const double holeDensityFlux =
        sgHoleContinuityFlux(p0, p1, psi1 - psi0, Vt, coef);
    const double holePlainQfFlux = sgHoleContinuityFluxFromQuasiFermi(
        ni,
        psi0,
        phip0,
        phip1,
        psi1 - psi0,
        Vt,
        coef);
    const double holeQfFlux = sgHoleContinuityFluxFromQuasiFermiVariableNi(
        ni,
        ni,
        psi0,
        psi1,
        phip0,
        phip1,
        Vt,
        coef);

    REQUIRE(std::isfinite(electronQfFlux));
    REQUIRE(std::isfinite(holeQfFlux));
    REQUIRE(electronPlainQfFlux == Approx(electronDensityFlux).epsilon(1.0e-12));
    REQUIRE(electronQfFlux == Approx(electronDensityFlux).epsilon(1.0e-12));
    REQUIRE(holePlainQfFlux == Approx(holeDensityFlux).epsilon(1.0e-12));
    const long double holeEta =
        (static_cast<long double>(psi1) - static_cast<long double>(psi0))
        / static_cast<long double>(Vt);
    const long double holeRight =
        static_cast<long double>(bernoulli(static_cast<Real>(-holeEta)))
        * static_cast<long double>(ni)
        * std::exp(
            (static_cast<long double>(phip1) - static_cast<long double>(psi1))
            / static_cast<long double>(Vt));
    const long double holeExpected =
        static_cast<long double>(coef) * holeRight
        * std::expm1(
            (static_cast<long double>(phip0) - static_cast<long double>(phip1))
            / static_cast<long double>(Vt));
    REQUIRE(holeQfFlux ==
            Approx(static_cast<Real>(holeExpected)).epsilon(1.0e-12));
}

TEST_CASE("SG variable-ni electron flux decomposition reconstructs the production flux",
          "[sg][diagnostics][bgn]")
{
    const Real Vt = constants::Vt_300;
    const Real ni0 = 1.0e16;
    const Real ni1 = 1.7e16;
    const Real psi0 = -0.14;
    const Real psi1 = 0.23;
    const Real phin0 = -0.031;
    const Real phin1 = 0.047;
    const Real coef = 3.25e-4;

    for (const bool includeNiGradientDrift : {false, true}) {
        const SgElectronVariableNiFluxDecomposition decomposition =
            sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
                ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef,
                includeNiGradientDrift);
        const Real production = sgElectronContinuityFluxFromQuasiFermiVariableNi(
            ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef,
            includeNiGradientDrift);

        REQUIRE(decomposition.ni0 == ni0);
        REQUIRE(decomposition.ni1 == ni1);
        REQUIRE(decomposition.psi0 == psi0);
        REQUIRE(decomposition.psi1 == psi1);
        REQUIRE(decomposition.phin0 == phin0);
        REQUIRE(decomposition.phin1 == phin1);
        REQUIRE(decomposition.coef == coef);
        REQUIRE(decomposition.includeNiGradientDrift == includeNiGradientDrift);
        REQUIRE(decomposition.eta == Approx(
            (psi1 - psi0) / Vt
            + (includeNiGradientDrift ? std::log(ni1 / ni0) : 0.0)));
        REQUIRE(decomposition.leftTerm ==
                Approx(decomposition.bernoulliMinusEta * decomposition.n0));
        REQUIRE(decomposition.rightTerm ==
                Approx(decomposition.bernoulliEta * decomposition.n1));
        REQUIRE(decomposition.signedDifference ==
                Approx(decomposition.leftTerm - decomposition.rightTerm));
        REQUIRE(decomposition.stableFactorizedFlux == production);
        REQUIRE(std::isfinite(decomposition.stableFactorizedFlux));
        REQUIRE(std::isfinite(decomposition.highPrecisionReferenceFlux));
        REQUIRE(std::isfinite(decomposition.highPrecisionReferenceTermScale));
        const Real referenceScale = std::max({
            std::abs(production),
            decomposition.highPrecisionReferenceTermScale,
            Real{1.0e-300}});
        REQUIRE(std::abs(production - decomposition.highPrecisionReferenceFlux)
                / referenceScale <= 1.0e-6);
        REQUIRE(std::isfinite(decomposition.cancellationCondition));
        REQUIRE_FALSE(decomposition.node0ExponentClampedLow);
        REQUIRE_FALSE(decomposition.node0ExponentClampedHigh);
        REQUIRE_FALSE(decomposition.node1ExponentClampedLow);
        REQUIRE_FALSE(decomposition.node1ExponentClampedHigh);
    }
}

TEST_CASE("SG equal-ni entry points resolve tiny quasi-Fermi differences",
          "[sg][equal_ni][cancellation]")
{
    const Real Vt = constants::Vt_300;
    const Real ni = 1.4638914958767616e16;
    const Real psi0 = 0.22;
    const Real psi1 = 0.27;
    const Real phin0 = 0.10;
    const Real phin1 = phin0 + 1.0e-15;
    const Real phip0 = 0.12;
    const Real phip1 = phip0 + 1.0e-15;
    const Real coef = 3.0e-7;

    const Real legacyElectron =
        sgElectronContinuityFluxFromQuasiFermiStable(
            ni, psi0, psi1, phin0, phin1, Vt, coef);
    const Real compensatedElectron =
        sgElectronContinuityFluxFromQuasiFermiVariableNi(
            ni, ni, psi0, psi1, phin0, phin1, Vt, coef);
    const long double electronEta =
        (static_cast<long double>(psi1) - static_cast<long double>(psi0)) /
        static_cast<long double>(Vt);
    const long double electronRight =
        static_cast<long double>(bernoulli(static_cast<Real>(electronEta))) *
        static_cast<long double>(ni) *
        std::exp((static_cast<long double>(psi1) -
                  static_cast<long double>(phin1)) /
                 static_cast<long double>(Vt));
    const long double electronExpected =
        static_cast<long double>(coef) * electronRight *
        std::expm1((static_cast<long double>(phin1) -
                    static_cast<long double>(phin0)) /
                   static_cast<long double>(Vt));

    const Real legacyHole = sgHoleContinuityFluxFromQuasiFermiStable(
        ni, psi0, psi1, phip0, phip1, Vt, coef);
    const Real compensatedHole = sgHoleContinuityFluxFromQuasiFermiVariableNi(
        ni, ni, psi0, psi1, phip0, phip1, Vt, coef);
    const long double holeEta = electronEta;
    const long double holeRight =
        static_cast<long double>(bernoulli(static_cast<Real>(-holeEta))) *
        static_cast<long double>(ni) *
        std::exp((static_cast<long double>(phip1) -
                  static_cast<long double>(psi1)) /
                 static_cast<long double>(Vt));
    const long double holeExpected =
        static_cast<long double>(coef) * holeRight *
        std::expm1((static_cast<long double>(phip0) -
                    static_cast<long double>(phip1)) /
                   static_cast<long double>(Vt));

    const Real electronReference = static_cast<Real>(electronExpected);
    const Real holeReference = static_cast<Real>(holeExpected);
    const Real legacyElectronRelativeError =
        std::abs(legacyElectron - electronReference) /
        std::abs(electronReference);
    const Real compensatedElectronRelativeError =
        std::abs(compensatedElectron - electronReference) /
        std::abs(electronReference);
    const Real legacyHoleRelativeError =
        std::abs(legacyHole - holeReference) / std::abs(holeReference);
    const Real compensatedHoleRelativeError =
        std::abs(compensatedHole - holeReference) /
        std::abs(holeReference);

    // The homogeneous entry points now use the same cancellation-safe law
    // introduced on main. Both public paths must meet the physical reference.
    REQUIRE(legacyElectronRelativeError < 1.0e-12);
    REQUIRE(legacyHoleRelativeError < 1.0e-12);
    REQUIRE(compensatedElectronRelativeError < 1.0e-12);
    REQUIRE(compensatedHoleRelativeError < 1.0e-12);
}

TEST_CASE("SG variable-ni electron flux decomposition is oriented and handles large eta",
          "[sg][diagnostics][bgn]")
{
    const Real Vt = constants::Vt_300;
    const Real ni0 = 8.0e15;
    const Real ni1 = 2.0e16;
    const Real psi0 = 0.0;
    const Real psi1 = 2.5;
    const Real phin0 = 0.10;
    const Real phin1 = 2.40;
    const Real coef = 1.0e-6;

    const auto forward = sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
        ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef, true);
    const auto reverse = sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
        ni1, ni0, psi1, psi0, phin1, phin0, Vt, coef, true);

    REQUIRE(forward.eta > 50.0);
    REQUIRE(reverse.eta < -50.0);
    REQUIRE(forward.stableFactorizedFlux ==
            sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef, true));
    REQUIRE(reverse.stableFactorizedFlux ==
            sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni1, ni0, psi1, psi0, phin1, phin0, Vt, coef, true));
    REQUIRE(reverse.reconstructedFlux ==
            Approx(-forward.reconstructedFlux).epsilon(1.0e-12));
    REQUIRE(reverse.stableFactorizedFlux ==
            Approx(-forward.stableFactorizedFlux).epsilon(1.0e-12));
}

TEST_CASE("SG variable-ni electron flux decomposition reports finite exact-cancellation policy",
          "[sg][diagnostics][bgn]")
{
    const Real Vt = constants::Vt_300;
    const Real phin = 0.004;
    const auto decomposition =
        sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
            1.0e16, 1.5e16, 0.013, -0.021, phin, phin,
            Vt, 1.0, true);

    REQUIRE(decomposition.flatQuasiFermiShortCircuit);
    REQUIRE(decomposition.reconstructedFlux == 0.0);
    REQUIRE(decomposition.stableFactorizedFlux == 0.0);
    REQUIRE(decomposition.highPrecisionReferenceFlux == 0.0);
    REQUIRE(std::isfinite(decomposition.highPrecisionReferenceTermScale));
    REQUIRE(std::isfinite(decomposition.cancellationCondition));
    REQUIRE(decomposition.cancellationCondition == std::numeric_limits<Real>::max());
}

TEST_CASE("SG variable-ni electron flux decomposition remains stable under severe cancellation",
          "[sg][diagnostics][bgn]")
{
    const Real Vt = constants::Vt_300;
    const Real ni0 = 1.0e16;
    const Real ni1 = 1.4e16;
    const Real psi0 = 9.99;
    const Real psi1 = 10.0;
    const Real phin0 = 0.0;
    const Real phin1 = 1.0e-12;
    const Real coef = 1.0e-170;
    const auto decomposition =
        sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
            ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef, true);

    const long double eta =
        (static_cast<long double>(psi1) - static_cast<long double>(psi0))
            / static_cast<long double>(Vt)
        + std::log(static_cast<long double>(ni1) / static_cast<long double>(ni0));
    const long double bernoulliEta = eta / std::expm1(eta);
    const long double expected = static_cast<long double>(coef) * bernoulliEta
        * static_cast<long double>(ni1)
        * std::exp(static_cast<long double>(psi1) / static_cast<long double>(Vt))
        * (std::exp(-static_cast<long double>(phin0) / static_cast<long double>(Vt))
           - std::exp(-static_cast<long double>(phin1) / static_cast<long double>(Vt)));

    REQUIRE(decomposition.cancellationCondition > 1.0e9);
    REQUIRE(std::isfinite(decomposition.stableFactorizedFlux));
    REQUIRE(std::isfinite(decomposition.highPrecisionReferenceFlux));
    REQUIRE(decomposition.highPrecisionReferenceFlux ==
            Approx(static_cast<Real>(expected)).epsilon(1.0e-8));
    const Real productionError = std::abs(
        decomposition.reconstructedFlux - decomposition.highPrecisionReferenceFlux);
    const Real stableError = std::abs(
        decomposition.stableFactorizedFlux - decomposition.highPrecisionReferenceFlux);
    REQUIRE(stableError <= productionError);
    REQUIRE(stableError <= 0.1 * productionError);
    REQUIRE(decomposition.stableFactorizedFlux ==
            sgElectronContinuityFluxFromQuasiFermiVariableNi(
                ni0, ni1, psi0, psi1, phin0, phin1, Vt, coef, true));
}

TEST_CASE("SG variable-ni electron flux decomposition reports endpoint exponent clamps",
          "[sg][diagnostics][bgn]")
{
    const Real Vt = constants::Vt_300;
    const auto decomposition =
        sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
            1.0e16, 1.0e16, 13.0, -13.0, 0.0, 0.1,
            Vt, 1.0, true);

    REQUIRE(decomposition.node0ExponentClampedHigh);
    REQUIRE_FALSE(decomposition.node0ExponentClampedLow);
    REQUIRE(decomposition.node1ExponentClampedLow);
    REQUIRE_FALSE(decomposition.node1ExponentClampedHigh);
    REQUIRE(std::isfinite(decomposition.reconstructedFlux));
    REQUIRE(std::isfinite(decomposition.stableFactorizedFlux));
    REQUIRE(std::isfinite(decomposition.highPrecisionReferenceFlux));
    REQUIRE(std::isfinite(decomposition.highPrecisionReferenceTermScale));
    REQUIRE(decomposition.stableFactorizedFlux ==
            sgElectronContinuityFluxFromQuasiFermiVariableNi(
                1.0e16, 1.0e16, 13.0, -13.0, 0.0, 0.1,
                Vt, 1.0, true));
}


static DeviceMesh makeSingleSiliconTriangleMesh()
{
    DeviceMesh mesh;

    Node n0; n0.id = 0; n0.x = 0.0;     n0.y = 0.0;     mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = 1.0e-6;  n1.y = 0.0;     mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = 0.25e-6; n2.y = 0.8e-6;  mesh.addNode(n2);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0;
    c0.node_ids = {0, 1, 2};
    mesh.addCell(c0);

    Region r0; r0.id = 0; r0.name = "silicon"; r0.material = "Si"; r0.cell_ids = {0};
    mesh.addRegion(r0);

    mesh.buildEdges();
    return mesh;
}

TEST_CASE("element quasi-Fermi-gradient cell current is conservative and affine exact",
          "[element-current][sg]")
{
    DeviceMesh mesh;
    Node n0; n0.id = 0; n0.x = 0.0; n0.y = 0.0; mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = 1.0; n1.y = 0.0; mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = 0.0; n2.y = 1.0; mesh.addNode(n2);
    Cell cell; cell.id = 0; cell.type = CellType::Tri3;
    cell.node_ids = {0, 1, 2}; mesh.addCell(cell);

    const auto current = elementQfGradientCellCurrent(
        mesh, mesh.getCell(0),
        [&](Index node) {
            const Node& point = mesh.getNode(node);
            return point.x + 2.0 * point.y;
        },
        [&](Index node) {
            const Node& point = mesh.getNode(node);
            return point.x + 2.0 * point.y;
        },
        [](Index) { return 4.0; },
        [](Index) { return 5.0; },
        2.0, 3.0, 1.0);

    REQUIRE(current.valid);
    REQUIRE(current.area == Approx(0.5));
    REQUIRE(current.electronParticleCurrent.x() == Approx(8.0));
    REQUIRE(current.electronParticleCurrent.y() == Approx(16.0));
    REQUIRE(current.holeParticleCurrent.x() == Approx(15.0));
    REQUIRE(current.holeParticleCurrent.y() == Approx(30.0));
    REQUIRE(current.electronResidual[0] == Approx(12.0));
    REQUIRE(current.electronResidual[1] == Approx(-4.0));
    REQUIRE(current.electronResidual[2] == Approx(-8.0));
    REQUIRE(current.holeResidual[0] == Approx(-22.5));
    REQUIRE(current.holeResidual[1] == Approx(7.5));
    REQUIRE(current.holeResidual[2] == Approx(15.0));
    REQUIRE(current.electronResidual[0] + current.electronResidual[1] +
            current.electronResidual[2] == Approx(0.0).margin(1.0e-14));
    REQUIRE(current.holeResidual[0] + current.holeResidual[1] +
            current.holeResidual[2] == Approx(0.0).margin(1.0e-14));
}

TEST_CASE("element quasi-Fermi-gradient analytic Jacobian matches finite difference",
          "[element-current][coupled][jacobian]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    MobilityModelConfig mobility;
    mobility.carrierCurrentDiscretization = "element_qf_gradient";
    CoupledDDAssembler coupled(
        mesh, matdb, doping, constants::Vt_300, mobility,
        recombinationModelConfig({"none"}));

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.030;
    state.phin << 0.005, -0.002, 0.010;
    state.phip << -0.004, 0.006, -0.008;
    const VectorXd x = coupled.pack(state);
    const CoupledDDBoundaryConditions bcs;
    const SparseMatrixd analytic = coupled.assembleJacobian(x, bcs);
    const SparseMatrixd finiteDifference =
        coupled.finiteDifferenceJacobian(x, bcs, 1.0e-7);
    const Eigen::MatrixXd delta =
        Eigen::MatrixXd(analytic) - Eigen::MatrixXd(finiteDifference);
    const Real scale = std::max(
        Real{1.0}, Eigen::MatrixXd(finiteDifference).norm());
    REQUIRE(delta.norm() / scale < 2.0e-6);
}

TEST_CASE("Fermi population Jacobian preserves transport and ohmic density constraints",
          "[sg][population][fermi-dirac][jacobian]")
{
    const DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    const MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    const auto mobility = mobilityModelConfig("masetti");
    DDScalingSpec scaling;
    scaling.stateVariables = "potential_density";
    const CarrierStatisticsConfig statistics{"fermi_dirac"};
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"srh", "auger"}), {}, {}, {}, {},
        scaling, {}, statistics);

    CoupledDDState state;
    state.psi = VectorXd::Constant(3, 0.6);
    state.psi(1) += 0.015;
    state.n.resize(3);
    state.p.resize(3);
    state.n << 2e25, 4e25, 7e24;
    state.p << 1e23, 3e24, 2e25;
    const auto x = assembler.pack(state);
    CoupledDDBoundaryConditions boundary;
    const auto fields = assembler.populationPhysicalFields(x);
    boundary.psi[0] = state.psi(0);
    boundary.phin[0] = fields.phin_V(0);
    boundary.phip[0] = fields.phip_V(0);
    const auto residual = assembler.residual(x, boundary);
    REQUIRE(std::abs(residual(3)) < 1e-14);
    REQUIRE(std::abs(residual(6)) < 1e-14);

    VectorXd direction(9);
    direction.head(3) << 0.02, -0.01, 0.015;
    direction.segment(3, 3) = state.n * 0.07;
    direction.tail(3) = state.p * -0.05;
    constexpr Real h = 1e-5;
    const VectorXd finiteDifference =
        (assembler.residual(x + h * direction, boundary) -
         assembler.residual(x - h * direction, boundary)) / (2 * h);
    const VectorXd analytic = assembler.assembleJacobian(x, boundary) * direction;
    for (Eigen::Index row = 0; row < analytic.size(); ++row) {
        const Real scale = std::max(std::abs(finiteDifference(row)), Real{1e-12});
        INFO("row = " << row);
        REQUIRE(std::abs(analytic(row) - finiteDifference(row)) < 5e-6 * scale);
    }
}

TEST_CASE("mobility doping bases distinguish net, total, and cell reconstruction",
          "[sg][mobility][doping-basis]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1.0e23, 1.0e23);
    doping.setNodeDoping(1, 1.0e23, 0.0);
    doping.setNodeDoping(2, 1.0e23, 0.0);

    MobilityModelConfig netConfig;
    MobilityModelConfig totalConfig;
    totalConfig.dopingConcentrationBasis = "total_impurity";
    MobilityModelConfig cellConfig;
    cellConfig.dopingConcentrationBasis =
        "cell_reconstructed_total_impurity";

    REQUIRE(detail::nodeMobilityDopingConcentration(
                mesh, doping, 0, 0, &netConfig) == Approx(0.0));
    REQUIRE(detail::nodeMobilityDopingConcentration(
                mesh, doping, 0, 0, &totalConfig) == Approx(2.0e23));
    REQUIRE(detail::nodeMobilityDopingConcentration(
                mesh, doping, 0, 0, &cellConfig) == Approx(4.0e23 / 3.0));

    const auto edgeIt = std::find_if(
        mesh.edges().begin(), mesh.edges().end(), [](const Edge& edge) {
            return edge.n0 == 0 && edge.n1 == 1;
        });
    REQUIRE(edgeIt != mesh.edges().end());
    REQUIRE(detail::edgeMobilityDopingConcentration(
                mesh, doping, *edgeIt, 0, &netConfig) == Approx(0.5e23));
    REQUIRE(detail::edgeMobilityDopingConcentration(
                mesh, doping, *edgeIt, 0, &totalConfig) == Approx(1.5e23));
    REQUIRE(detail::edgeMobilityDopingConcentration(
                mesh, doping, *edgeIt, 0, &cellConfig) == Approx(4.0e23 / 3.0));
}
TEST_CASE("CoupledDDAssembler BGN continuity residuals vanish for flat quasi-Fermi levels",
          "[sg][coupled][bgn]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1.0e24, 0.0);
    doping.setNodeDoping(1, 0.0, 1.0e23);
    doping.setNodeDoping(2, 1.0e24, 1.0e24);

    BandgapNarrowingConfig bgn;
    bgn.model = "slotboom";
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               recombinationModelConfig({"none"}),
                               bgn);

    REQUIRE(coupled.intrinsicDensity()[0] != Approx(coupled.intrinsicDensity()[1]));

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.030;
    state.phin << 0.0, 0.0, 0.0;
    state.phip << 0.0, 0.0, 0.0;

    const VectorXd residual = coupled.residual(coupled.pack(state), CoupledDDBoundaryConditions{});
    const int N = static_cast<int>(mesh.numNodes());
    for (int i = 0; i < N; ++i) {
        REQUIRE(residual(N + i) == Approx(0.0).margin(1.0e-18));
        REQUIRE(residual(2 * N + i) == Approx(0.0).margin(1.0e-18));
    }
}

TEST_CASE("SG continuity residuals match DDAssembler and CoupledDDAssembler", "[sg][dd][coupled]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});

    DDAssembler dd(mesh,
                   matdb,
                   doping,
                   constants::Vt_300,
                   MobilityModelConfig{},
                   noRecombination);
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               noRecombination);

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.030;
    state.phin << 0.005, -0.002, 0.010;
    state.phip << -0.004, 0.006, -0.008;

    const VectorXd x = coupled.pack(state);
    const VectorXd n = coupled.electronDensity(x);
    const VectorXd p = coupled.holeDensity(x);
    const VectorXd coupledResidual = coupled.residual(x, CoupledDDBoundaryConditions{});

    dd.assembleElectronContinuity(state.psi, n, p);
    const VectorXd ddElectronResidual = dd.matrix() * n - dd.rhs();

    dd.assembleHoleContinuity(state.psi, n, p);
    const VectorXd ddHoleResidual = dd.matrix() * p - dd.rhs();

    const int N = static_cast<int>(mesh.numNodes());
    for (int i = 0; i < N; ++i) {
        const double electronScale = std::max(1.0, std::abs(ddElectronResidual(i)));
        const double holeScale = std::max(1.0, std::abs(ddHoleResidual(i)));
        REQUIRE(coupledResidual(N + i) / electronScale ==
                Approx(ddElectronResidual(i) / electronScale).epsilon(1.0e-12).margin(1.0e-12));
        REQUIRE(coupledResidual(2 * N + i) / holeScale ==
                Approx(ddHoleResidual(i) / holeScale).epsilon(1.0e-12).margin(1.0e-12));
    }
}

TEST_CASE("CoupledDDAssembler validates doping size before BGN construction", "[sg][dd][coupled][bgn]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel shortDoping(mesh.numNodes() - 1);
    BandgapNarrowingConfig bgn;
    bgn.model = "slotboom";

    REQUIRE_THROWS_AS(DDAssembler(mesh,
                                  matdb,
                                  shortDoping,
                                  constants::Vt_300,
                                  MobilityModelConfig{},
                                  recombinationModelConfig({"none"}),
                                  bgn),
                      std::invalid_argument);
    REQUIRE_THROWS_AS(CoupledDDAssembler(mesh,
                                         matdb,
                                         shortDoping,
                                         constants::Vt_300,
                                         MobilityModelConfig{},
                                         recombinationModelConfig({"none"}),
                                         bgn),
                      std::invalid_argument);
}

TEST_CASE("DDAssembler rejects incomplete unit scaling references", "[sg][dd][scaling]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0e23;
    scaling.mu0 = 0.135;
    scaling.D0 = scaling.mu0 * scaling.V0;
    scaling.L0 = 0.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;

    REQUIRE_THROWS_AS(DDAssembler(mesh,
                                  matdb,
                                  doping,
                                  constants::Vt_300,
                                  MobilityModelConfig{},
                                  recombinationModelConfig({"none"}),
                                  BandgapNarrowingConfig{},
                                  ImpactIonizationModelConfig{},
                                  {},
                                  {},
                                  scaling),
                      std::invalid_argument);

    scaling.L0 = std::numeric_limits<Real>::quiet_NaN();
    REQUIRE_THROWS_AS(DDAssembler(mesh,
                                  matdb,
                                  doping,
                                  constants::Vt_300,
                                  MobilityModelConfig{},
                                  recombinationModelConfig({"none"}),
                                  BandgapNarrowingConfig{},
                                  ImpactIonizationModelConfig{},
                                  {},
                                  {},
                                  scaling),
                      std::invalid_argument);
}

static DeviceMesh makeSingleSiliconTriangleMeshMicrometers()
{
    DeviceMesh mesh;

    Node n0; n0.id = 0; n0.x = 0.0;  n0.y = 0.0; mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = 1.0;  n1.y = 0.0; mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = 0.25; n2.y = 0.8; mesh.addNode(n2);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0;
    c0.node_ids = {0, 1, 2};
    mesh.addCell(c0);

    Region r0; r0.id = 0; r0.name = "silicon"; r0.material = "Si"; r0.cell_ids = {0};
    mesh.addRegion(r0);

    mesh.buildEdges();
    return mesh;
}

TEST_CASE("CoupledDDAssembler unit scaling Poisson residual matches DDAssembler",
          "[sg][dd][coupled][scaling]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMeshMicrometers();
    const UnitScalingConfig unitScaling{UnitScalingMode::UnitScaling};
    MaterialDatabase matdb(unitScaling);
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1.0e17, 0.0);
    doping.setNodeDoping(1, 0.0, 7.5e16);
    doping.setNodeDoping(2, 2.0e16, 0.0);

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0e17;
    scaling.mu0 = 1350.0;
    scaling.D0 = scaling.mu0 * scaling.V0;
    scaling.L0 = 1.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    scaling.unitSystem = unitScaling.unitSystem();
    scaling.chargeAreaFactor = unitScaling.unitSystem().chargeAreaFactor();
    scaling.chargeLineFactor = unitScaling.unitSystem().chargeLineFactor();
    scaling.fieldFromCoordinateDeltaFactor =
        unitScaling.unitSystem().fieldFromCoordinateDeltaFactor();

    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});
    DDAssembler dd(mesh,
                   matdb,
                   doping,
                   constants::Vt_300,
                   MobilityModelConfig{},
                   noRecombination,
                   BandgapNarrowingConfig{},
                   ImpactIonizationModelConfig{},
                   {},
                   {},
                   scaling);
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               noRecombination,
                               BandgapNarrowingConfig{},
                               ImpactIonizationModelConfig{},
                               {},
                               {},
                               scaling);

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.015;
    state.phin << 0.001, -0.002, 0.0005;
    state.phip << -0.0015, 0.0025, -0.00025;

    VectorXd x = coupled.pack(state);
    x.segment(0, 3) /= scaling.V0;
    x.segment(3, 3) /= scaling.V0;
    x.segment(6, 3) /= scaling.V0;
    const VectorXd n = coupled.electronDensity(x);
    const VectorXd p = coupled.holeDensity(x);
    const VectorXd nScaled = n / scaling.C0;
    const VectorXd pScaled = p / scaling.C0;
    const VectorXd psiScaled = state.psi / scaling.V0;

    dd.assemblePoissonWithCarriers(nScaled, pScaled, psiScaled);
    const VectorXd ddResidual = dd.matrix() * psiScaled - dd.rhs();
    const VectorXd coupledResidual = coupled.residual(x, CoupledDDBoundaryConditions{});

    for (int row = 0; row < 3; ++row)
        REQUIRE(coupledResidual(row) == Approx(ddResidual(row)).epsilon(1.0e-12).margin(1.0e-12));
}
TEST_CASE("CoupledDDAssembler unit scaling continuity residual matches DDAssembler",
          "[sg][dd][coupled][scaling]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMeshMicrometers();
    const UnitScalingConfig unitScaling{UnitScalingMode::UnitScaling};
    MaterialDatabase matdb(unitScaling);
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1.0e17, 0.0);
    doping.setNodeDoping(1, 0.0, 7.5e16);
    doping.setNodeDoping(2, 2.0e16, 0.0);

    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0e17;
    scaling.mu0 = 1350.0;
    scaling.D0 = scaling.mu0 * scaling.V0;
    scaling.L0 = 1.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    scaling.unitSystem = unitScaling.unitSystem();
    scaling.chargeAreaFactor = unitScaling.unitSystem().chargeAreaFactor();
    scaling.chargeLineFactor = unitScaling.unitSystem().chargeLineFactor();
    scaling.fieldFromCoordinateDeltaFactor =
        unitScaling.unitSystem().fieldFromCoordinateDeltaFactor();
    scaling.currentDensityLineIntegralFactor =
        unitScaling.unitSystem().currentDensityAM2PerInternal() *
        unitScaling.unitSystem().lengthMPerInternal();

    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});
    DDAssembler dd(mesh,
                   matdb,
                   doping,
                   constants::Vt_300,
                   MobilityModelConfig{},
                   noRecombination,
                   BandgapNarrowingConfig{},
                   ImpactIonizationModelConfig{},
                   {},
                   {},
                   scaling);
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               noRecombination,
                               BandgapNarrowingConfig{},
                               ImpactIonizationModelConfig{},
                               {},
                               {},
                               scaling);

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.015;
    state.phin << 0.001, -0.002, 0.0005;
    state.phip << -0.0015, 0.0025, -0.00025;

    VectorXd x = coupled.pack(state);
    x.segment(0, 3) /= scaling.V0;
    x.segment(3, 3) /= scaling.V0;
    x.segment(6, 3) /= scaling.V0;
    const VectorXd n = coupled.electronDensity(x);
    const VectorXd p = coupled.holeDensity(x);
    const VectorXd nScaled = n / scaling.C0;
    const VectorXd pScaled = p / scaling.C0;
    const VectorXd psiScaled = state.psi / scaling.V0;

    dd.assembleElectronContinuity(psiScaled, nScaled, pScaled);
    const VectorXd ddElectronResidual = dd.matrix() * nScaled - dd.rhs();
    dd.assembleHoleContinuity(psiScaled, nScaled, pScaled);
    const VectorXd ddHoleResidual = dd.matrix() * pScaled - dd.rhs();
    const VectorXd coupledResidual = coupled.residual(x, CoupledDDBoundaryConditions{});

    for (int row = 0; row < 3; ++row) {
        REQUIRE(coupledResidual(3 + row) ==
                Approx(ddElectronResidual(row)).epsilon(1.0e-12).margin(1.0e-12));
        REQUIRE(coupledResidual(6 + row) ==
                Approx(ddHoleResidual(row)).epsilon(1.0e-12).margin(1.0e-12));
    }
}

static DeviceMesh makeContactedSiliconSquareMesh(Real sideLength)
{
    DeviceMesh mesh;

    Node n0; n0.id = 0; n0.x = 0.0;        n0.y = 0.0;        mesh.addNode(n0);
    Node n1; n1.id = 1; n1.x = sideLength; n1.y = 0.0;        mesh.addNode(n1);
    Node n2; n2.id = 2; n2.x = sideLength; n2.y = sideLength; mesh.addNode(n2);
    Node n3; n3.id = 3; n3.x = 0.0;        n3.y = sideLength; mesh.addNode(n3);

    Cell c0; c0.id = 0; c0.type = CellType::Tri3; c0.region_id = 0; c0.node_ids = {0, 1, 2};
    mesh.addCell(c0);
    Cell c1; c1.id = 1; c1.type = CellType::Tri3; c1.region_id = 0; c1.node_ids = {0, 2, 3};
    mesh.addCell(c1);

    Region r0; r0.id = 0; r0.name = "silicon"; r0.material = "Si"; r0.cell_ids = {0, 1};
    mesh.addRegion(r0);

    Contact left; left.id = 0; left.name = "left"; left.region_id = 0; left.node_ids = {0, 3};
    left.edge_node_ids = {{{0, 3}}};
    mesh.addContact(left);
    Contact right; right.id = 1; right.name = "right"; right.region_id = 0; right.node_ids = {1, 2};
    right.edge_node_ids = {{{1, 2}}};
    mesh.addContact(right);

    mesh.buildEdges();
    return mesh;
}

static DDScalingSpec makeTcadCurrentScalingSpec(const UnitScalingConfig& unitScaling)
{
    DDScalingSpec scaling;
    scaling.enabled = true;
    scaling.V0 = constants::Vt_300;
    scaling.C0 = 1.0e17;
    scaling.mu0 = 1350.0;
    scaling.D0 = scaling.mu0 * scaling.V0;
    scaling.L0 = 1.0;
    scaling.permittivityReference_F_per_m = constants::eps0 * 11.7;
    scaling.unitSystem = unitScaling.unitSystem();
    scaling.chargeAreaFactor = unitScaling.unitSystem().chargeAreaFactor();
    scaling.chargeLineFactor = unitScaling.unitSystem().chargeLineFactor();
    scaling.fieldFromCoordinateDeltaFactor =
        unitScaling.unitSystem().fieldFromCoordinateDeltaFactor();
    scaling.currentDensityLineIntegralFactor =
        unitScaling.unitSystem().currentDensityAM2PerInternal() *
        unitScaling.unitSystem().lengthMPerInternal();
    return scaling;
}

TEST_CASE("ContactCurrent unit scaling terminal current matches legacy SI",
          "[sg][contact_current][scaling]")
{
    DeviceMesh legacyMesh = makeContactedSiliconSquareMesh(1.0e-6);
    DeviceMesh scaledMesh = makeContactedSiliconSquareMesh(1.0);
    const UnitScalingConfig unitScaling{UnitScalingMode::UnitScaling};
    MaterialDatabase legacyMatdb;
    MaterialDatabase scaledMatdb(unitScaling);

    DopingModel legacyDoping(legacyMesh.numNodes());
    DopingModel scaledDoping(scaledMesh.numNodes());
    for (Index node = 0; node < legacyMesh.numNodes(); ++node) {
        legacyDoping.setNodeDoping(node, 1.0e23, 5.0e21);
        scaledDoping.setNodeDoping(node, 1.0e17, 5.0e15);
    }

    DDSolution legacy;
    DDSolution scaled;
    legacy.psi.resize(4); legacy.phin.resize(4); legacy.phip.resize(4);
    scaled.psi.resize(4); scaled.phin.resize(4); scaled.phip.resize(4);
    legacy.psi << 0.000, 0.045, 0.038, -0.006;
    legacy.phin << -0.010, 0.006, 0.004, -0.012;
    legacy.phip << 0.008, -0.004, -0.006, 0.010;
    scaled.psi = legacy.psi;
    scaled.phin = legacy.phin;
    scaled.phip = legacy.phip;

    const Real legacyNi = legacyMatdb.getMaterial("Si").ni;
    const Real scaledNi = scaledMatdb.getMaterial("Si").ni;
    legacy.n.resize(4); legacy.p.resize(4); scaled.n.resize(4); scaled.p.resize(4);
    for (int i = 0; i < 4; ++i) {
        legacy.n(i) = legacyNi * std::exp((legacy.psi(i) - legacy.phin(i)) / constants::Vt_300);
        legacy.p(i) = legacyNi * std::exp((legacy.phip(i) - legacy.psi(i)) / constants::Vt_300);
        scaled.n(i) = scaledNi * std::exp((scaled.psi(i) - scaled.phin(i)) / constants::Vt_300);
        scaled.p(i) = scaledNi * std::exp((scaled.phip(i) - scaled.psi(i)) / constants::Vt_300);
    }

    const MobilityModelConfig mobility = mobilityModelConfig("constant");
    ContactCurrent legacyCurrent(legacyMesh, legacyMatdb, legacyDoping, mobility, constants::T0);
    ContactCurrent scaledCurrent(scaledMesh,
                                 scaledMatdb,
                                 scaledDoping,
                                 mobility,
                                 constants::T0,
                                 makeTcadCurrentScalingSpec(unitScaling));

    const ContactCurrentDetailedResult scaledDetailed = scaledCurrent.computeDetailed(scaled, "left");
    REQUIRE(!scaledDetailed.edges.empty());
    for (const ContactCurrentEdgeDiagnostic& edge : scaledDetailed.edges) {
        REQUIRE(edge.edgeLength_m > 0.0);
        REQUIRE(edge.edgeLength_m < 2.0e-6);
        REQUIRE(edge.edgeCouple_m > 0.0);
        REQUIRE(edge.edgeCouple_m < 2.0e-6);
    }

    const ContactCurrentResult legacyLeft = legacyCurrent.compute(legacy, "left");
    const ContactCurrentResult scaledLeft = scaledDetailed.totals;

    const Real scale = std::max(1.0, std::abs(legacyLeft.totalCurrent));
    REQUIRE(scaledLeft.electronCurrent / scale ==
            Approx(legacyLeft.electronCurrent / scale).epsilon(1.0e-12).margin(1.0e-12));
    REQUIRE(scaledLeft.holeCurrent / scale ==
            Approx(legacyLeft.holeCurrent / scale).epsilon(1.0e-12).margin(1.0e-12));
    REQUIRE(scaledLeft.totalCurrent / scale ==
            Approx(legacyLeft.totalCurrent / scale).epsilon(1.0e-12).margin(1.0e-12));
}

TEST_CASE("ContactCurrent and coupled probes share the configured Boltzmann SG kernel",
          "[sg][contact_current][operator_consistency]")
{
    DeviceMesh mesh = makeContactedSiliconSquareMesh(1.0e-6);
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    for (Index node = 0; node < mesh.numNodes(); ++node)
        doping.setNodeDoping(node, 1.0e23, 0.0);

    const MobilityModelConfig mobility = mobilityModelConfig("constant");
    const RecombinationModelConfig noRecombination =
        recombinationModelConfig({"none"});
    CoupledDDState state;
    state.psi.resize(4);
    state.phin.resize(4);
    state.phip.resize(4);
    state.psi << 0.22, 0.27, 0.26, 0.21;
    state.phin << 0.10, 0.10 + 1.0e-15,
                  0.10 + 2.0e-15, 0.10 + 1.0e-15;
    state.phip << 0.12, 0.12 + 1.0e-15,
                  0.12 + 2.0e-15, 0.12 + 1.0e-15;

    DDSolution solution;
    solution.psi = state.psi;
    solution.phin = state.phin;
    solution.phip = state.phip;
    solution.n.resize(4);
    solution.p.resize(4);
    const Real ni = matdb.getMaterial("Si").ni;
    for (int node = 0; node < 4; ++node) {
        solution.n(node) = ni * std::exp(
            (solution.psi(node) - solution.phin(node)) / constants::Vt_300);
        solution.p(node) = ni * std::exp(
            (solution.phip(node) - solution.psi(node)) / constants::Vt_300);
    }

    std::array<Real, 2> firstElectronFlux{};
    const std::array<const char*, 2> modes = {
        "legacy_factor_difference", "compensated_log_expm1"};
    for (std::size_t modeIndex = 0; modeIndex < modes.size(); ++modeIndex) {
        BandgapNarrowingConfig bgn;
        bgn.model = "none";
        bgn.equalNiFluxEvaluation = modes[modeIndex];
        CoupledDDAssembler assembler(
            mesh, matdb, doping, constants::Vt_300, mobility,
            noRecombination, bgn);
        const VectorXd x = assembler.pack(state);
        const auto productionEdges = assembler.sgEdgeFluxDiagnostics(
            x, CoupledDDBoundaryConditions{});
        ContactCurrent current(
            mesh, matdb, doping, mobility, constants::T0, {}, bgn);
        const ContactCurrentDetailedResult detailed =
            current.computeDetailed(solution, "left");

        REQUIRE(!detailed.edges.empty());
        for (const ContactCurrentEdgeDiagnostic& contactEdge : detailed.edges) {
            const auto production = std::find_if(
                productionEdges.begin(), productionEdges.end(),
                [&](const CoupledDDEdgeFluxDiagnostic& edge) {
                    return edge.edgeId == contactEdge.edgeId;
                });
            REQUIRE(production != productionEdges.end());
            const Real contactElectronLineFlux =
                contactEdge.electronContinuityFlux *
                contactEdge.edgeCouple_m;
            const Real contactHoleLineFlux =
                contactEdge.holeContinuityFlux *
                contactEdge.edgeCouple_m;
            const Real electronScale = std::max<Real>(
                1.0, std::abs(production->electronFlux));
            const Real holeScale = std::max<Real>(
                1.0, std::abs(production->holeFlux));
            REQUIRE(contactElectronLineFlux / electronScale ==
                    Approx(production->electronFlux / electronScale)
                        .epsilon(2.0e-13).margin(2.0e-13));
            REQUIRE(contactHoleLineFlux / holeScale ==
                    Approx(production->holeFlux / holeScale)
                        .epsilon(2.0e-13).margin(2.0e-13));
        }
        firstElectronFlux[modeIndex] = productionEdges.front().electronFlux;
    }

    // Equal-ni kernels share the stabilized homogeneous law after main's fix.
    REQUIRE(firstElectronFlux[0] ==
            Approx(firstElectronFlux[1]).epsilon(2.0e-13));
}

TEST_CASE("Population SG terminal current uses the same live densities as the residual",
          "[sg][pn2d_population][contact_current]")
{
    DeviceMesh mesh = makeContactedSiliconSquareMesh(1.0e-6);
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    const auto mobility = mobilityModelConfig("constant");
    DDScalingSpec scaling;
    scaling.stateVariables = "potential_density";
    CoupledDDAssembler assembler(mesh, matdb, doping, constants::Vt_300,
        mobility, recombinationModelConfig({"none"}), {}, {}, {}, {}, scaling);

    DDSolution solution;
    solution.stateVariables = scaling.stateVariables;
    solution.psi = VectorXd::Constant(4, -20.0);
    solution.phin = solution.phip = VectorXd::Constant(4, -20.0);
    solution.n.resize(4);
    solution.p.resize(4);
    solution.n << 1e15, 4e15, 4e15, 1e15;
    solution.p << 8e20, 2e20, 2e20, 8e20;
    CoupledDDState state;
    state.psi = solution.psi;
    state.n = solution.n;
    state.p = solution.p;
    const auto x = assembler.pack(state);
    const auto terms = assembler.carrierContinuityTermDiagnostics(x, {});
    const auto residual = assembler.residual(x, {});
    const auto detailed = ContactCurrent(mesh, matdb, doping, mobility, constants::T0)
        .computeDetailed(solution, "left");

    REQUIRE(!detailed.edges.empty());
    Real holeFlux = 0.0;
    Real electronFlux = 0.0;
    for (const auto& edge : detailed.edges) {
        const int i = static_cast<int>(edge.node0);
        const int j = static_cast<int>(edge.node1);
        const Real edgeFactor = constants::Vt_300 / edge.edgeLength_m;
        REQUIRE(edge.electronContinuityFlux ==
            Approx(edge.mun * edgeFactor * (solution.n(i) - solution.n(j))).epsilon(1e-12));
        REQUIRE(edge.holeContinuityFlux ==
            Approx(edge.mup * edgeFactor * (solution.p(i) - solution.p(j))).epsilon(1e-12));
        holeFlux += edge.outwardSign * edge.edgeCouple_m * edge.holeContinuityFlux;
        electronFlux += edge.outwardSign * edge.edgeCouple_m * edge.electronContinuityFlux;
    }
    REQUIRE(holeFlux != 0.0);
    REQUIRE(electronFlux != 0.0);
    Real residualElectronFlux = 0.0;
    Real residualHoleFlux = 0.0;
    const Index nodeCount = mesh.numNodes();
    for (const auto node : mesh.contacts().front().node_ids) {
        const Real electronRow = residual(nodeCount + node);
        const Real holeRow = residual(2 * nodeCount + node);
        REQUIRE(electronRow == Approx(terms.at(node).electronFlux).epsilon(1e-12));
        REQUIRE(holeRow == Approx(terms.at(node).holeFlux).epsilon(1e-12));
        residualElectronFlux += electronRow;
        residualHoleFlux += holeRow;
    }
    REQUIRE(std::abs(residualElectronFlux) == Approx(std::abs(electronFlux)).epsilon(1e-12));
    REQUIRE(std::abs(residualHoleFlux) == Approx(std::abs(holeFlux)).epsilon(1e-12));
}

TEST_CASE("Element current diagnostics reproduce both assembled continuity rows",
          "[element-current][coupled][diagnostics]")
{
    const DeviceMesh mesh = makeContactedSiliconSquareMesh(1.0e-6);
    const MaterialDatabase materials;
    const DopingModel doping(mesh.numNodes());
    auto mobility = mobilityModelConfig("constant");
    mobility.carrierCurrentDiscretization = "element_qf_gradient";
    CoupledDDAssembler dd(mesh, materials, doping, constants::Vt_300, mobility,
                          recombinationModelConfig({"none"}));
    CoupledDDState state;
    state.psi = VectorXd::LinSpaced(4, -0.03, 0.04);
    state.phin = VectorXd::LinSpaced(4, 0.01, -0.008);
    state.phip = VectorXd::LinSpaced(4, -0.009, 0.007);
    const auto x = dd.pack(state);
    const auto residual = dd.residual(x, {});
    const auto terms = dd.carrierContinuityTermDiagnostics(x, {});
    for (int carrier = 1; carrier <= 2; ++carrier) {
        const auto rows = residual.segment(4 * carrier, 4);
        REQUIRE(rows.norm() > 0.0);
        REQUIRE(std::abs(rows.sum()) <= 1e-12 * rows.norm());
        for (int i = 0; i < 4; ++i) {
            const Real flux = carrier == 1 ? terms[i].electronFlux : terms[i].holeFlux;
            const Real magnitude = carrier == 1 ? terms[i].electronFluxAbsSum : terms[i].holeFluxAbsSum;
            REQUIRE(std::abs(flux - rows(i)) <= 1e-12 * rows.norm());
            REQUIRE(magnitude >= std::abs(flux));
        }
    }
}

TEST_CASE("ContactCurrent integrates element quasi-Fermi-gradient current on exact boundary cells",
          "[element-current][contact_current]")
{
    const Real side = 1.0e-6;
    DeviceMesh mesh = makeContactedSiliconSquareMesh(side);
    MaterialDatabase materials;
    DopingModel doping(mesh.numNodes());
    MobilityModelConfig mobility = mobilityModelConfig("constant");
    mobility.carrierCurrentDiscretization = "element_qf_gradient";

    DDSolution solution;
    solution.psi = VectorXd::Zero(4);
    solution.phin.resize(4);
    solution.phip = VectorXd::Zero(4);
    solution.n = VectorXd::Constant(4, 2.0e21);
    solution.p = VectorXd::Constant(4, 1.0e10);
    for (int node = 0; node < 4; ++node)
        solution.phin(node) = mesh.getNode(static_cast<Index>(node)).x;

    const ContactCurrentDetailedResult left = ContactCurrent(
        mesh, materials, doping, mobility, constants::T0).computeDetailed(
            solution, "left");
    const Real mun = materials.getMaterial("Si").mun;
    const Real expectedElectron =
        -constants::q * mun * 2.0e21 * side;
    REQUIRE(left.edges.size() == 1);
    REQUIRE(left.totals.electronCurrent ==
            Approx(expectedElectron).epsilon(1.0e-12));
    REQUIRE(left.totals.holeCurrent == Approx(0.0).margin(1.0e-30));
    REQUIRE(left.totals.totalCurrent ==
            Approx(expectedElectron).epsilon(1.0e-12));
}
TEST_CASE("Slotboom BGN uses total impurity density for compensated nodes", "[sg][coupled][bgn]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, 1.0e24, 1.0e24);

    BandgapNarrowingConfig bgn;
    bgn.model = "slotboom";
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               recombinationModelConfig({"none"}),
                               bgn);

    const Material& si = matdb.getMaterial("Si");
    for (Real niEff : coupled.intrinsicDensity())
        REQUIRE(niEff > si.ni);
}

TEST_CASE("CoupledDDAssembler BGN residuals use variable-ni quasi-Fermi fluxes",
          "[sg][dd][coupled][bgn]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1.0e24, 0.0);
    doping.setNodeDoping(1, 0.0, 1.0e23);
    doping.setNodeDoping(2, 1.0e24, 1.0e24);

    BandgapNarrowingConfig bgn;
    bgn.model = "slotboom";
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});

    DDAssembler dd(mesh,
                   matdb,
                   doping,
                   constants::Vt_300,
                   MobilityModelConfig{},
                   noRecombination,
                   bgn);
    CoupledDDAssembler coupled(mesh,
                               matdb,
                               doping,
                               constants::Vt_300,
                               MobilityModelConfig{},
                               noRecombination,
                               bgn);

    REQUIRE(coupled.intrinsicDensity()[0] != Approx(coupled.intrinsicDensity()[1]));
    REQUIRE(coupled.intrinsicDensity()[2] > coupled.intrinsicDensity()[0]);

    CoupledDDState state;
    state.psi.resize(3);
    state.phin.resize(3);
    state.phip.resize(3);
    state.psi << 0.020, -0.010, 0.030;
    state.phin << 0.005, -0.002, 0.010;
    state.phip << -0.004, 0.006, -0.008;

    const VectorXd x = coupled.pack(state);
    const VectorXd n = coupled.electronDensity(x);
    const VectorXd p = coupled.holeDensity(x);
    const VectorXd coupledResidual = coupled.residual(x, CoupledDDBoundaryConditions{});

    dd.assembleElectronContinuity(state.psi, n, p);
    const VectorXd ddElectronResidual = dd.matrix() * n - dd.rhs();

    dd.assembleHoleContinuity(state.psi, n, p);
    const VectorXd ddHoleResidual = dd.matrix() * p - dd.rhs();

    bool sawElectronDifference = false;
    bool sawHoleDifference = false;
    const int N = static_cast<int>(mesh.numNodes());
    for (int i = 0; i < N; ++i) {
        REQUIRE(std::isfinite(coupledResidual(N + i)));
        REQUIRE(std::isfinite(coupledResidual(2 * N + i)));
        const double electronScale = std::max({1.0, std::abs(coupledResidual(N + i)),
                                               std::abs(ddElectronResidual(i))});
        const double holeScale = std::max({1.0, std::abs(coupledResidual(2 * N + i)),
                                           std::abs(ddHoleResidual(i))});
        sawElectronDifference = sawElectronDifference ||
            std::abs(coupledResidual(N + i) - ddElectronResidual(i)) / electronScale > 1.0e-6;
        sawHoleDifference = sawHoleDifference ||
            std::abs(coupledResidual(2 * N + i) - ddHoleResidual(i)) / holeScale > 1.0e-6;
    }
    REQUIRE(sawElectronDifference);
    REQUIRE(sawHoleDifference);
}

TEST_CASE("BGN assembled potential blocks preserve flat quasi-Fermi equilibrium",
          "[sg][dd][coupled][bgn][stable_sg]")
{
    const DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    doping.setNodeDoping(0, 1e24, 0.);
    doping.setNodeDoping(1, 0., 1e23);
    doping.setNodeDoping(2, 1e24, 1e24);
    auto bgn = bandgapNarrowingConfig("old_slotboom");
    // The variable-ni flux is stable independently of the equal-ni option.
    for (const std::string evaluation : {"legacy_factor_difference", "compensated_log_expm1"}) {
        bgn.equalNiFluxEvaluation = evaluation;
        CoupledDDAssembler assembler(mesh,matdb,doping,constants::Vt_300,
            MobilityModelConfig{},recombinationModelConfig({"none"}),bgn);
        for (double sign : {-1.,1.}) {
            CoupledDDState state;
            state.psi.resize(3); state.psi << sign*.43,sign*.42,sign*.44;
            state.phin = VectorXd::Zero(3);
            state.phip = VectorXd::Zero(3);
            const VectorXd x = assembler.pack(state);
            const auto residual = assembler.residual(x,{});
            const auto jacobian = assembler.assembleJacobian(x,{});
            for (int row=3; row<9; ++row) {
                REQUIRE(residual(row)==0.);
                for (int col=0; col<3; ++col) {
                    CAPTURE(evaluation,sign,row,col);
                    REQUIRE(jacobian.coeff(row,col)==0.);
                }
            }
        }
    }
}

struct AssemblySystem {
    SparseMatrixd A;
    VectorXd b;
};

static AssemblySystem assembleReferencePoissonWithFreshGeometry(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    const VectorXd& n,
    const VectorXd& p,
    const VectorXd& psi)
{
    const Index N = mesh.numNodes();
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    const auto vol = detail::computeNodeVolumes(mesh);
    const auto couple = detail::computeEdgeCouplings(mesh);

    AssemblySystem system{SparseMatrixd(static_cast<int>(N), static_cast<int>(N)),
                          VectorXd::Zero(static_cast<int>(N))};

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(mesh.numEdges() * 4 + N);

    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        const Real h = edge.length;
        if (h < 1.0e-30) continue;

        const Real eps = detail::edgeEpsilon(edgeCells, mesh, matdb, e);
        const Real G = eps * couple[e] / h;

        const auto i = static_cast<int>(edge.n0);
        const auto j = static_cast<int>(edge.n1);
        triplets.emplace_back(i, i, G);
        triplets.emplace_back(j, j, G);
        triplets.emplace_back(i, j, -G);
        triplets.emplace_back(j, i, -G);
    }

    system.A.setFromTriplets(triplets.begin(), triplets.end());

    for (Index i = 0; i < N; ++i) {
        const int ii = static_cast<int>(i);
        const Real diagCarrier = constants::q * (n(ii) + p(ii)) / Vt * vol[i];
        system.A.coeffRef(ii, ii) += diagCarrier;
        system.b(ii) = constants::q * (p(ii) - n(ii) + doping.netDoping(i)) * vol[i]
                       + diagCarrier * psi(ii);
    }

    return system;
}

static AssemblySystem assembleReferenceContinuityWithFreshGeometry(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    const DopingModel& doping,
    double Vt,
    const MobilityModelConfig& mobilityConfig,
    const RecombinationModelConfig& recombinationConfig,
    CarrierType carrier,
    const VectorXd& psi,
    const VectorXd& nOld,
    const VectorXd& pOld)
{
    const Index N = mesh.numNodes();
    const auto edgeCells = detail::buildEdgeCellMap(mesh);
    const auto vol = detail::computeNodeVolumes(mesh);
    const auto couple = detail::computeEdgeCouplings(mesh);
    const Real temperature_K = Vt * constants::q / constants::kb;
    const auto ni = detail::buildNodeNi(mesh, matdb, temperature_K);
    const auto cellMaterials = detail::buildCellMaterials(mesh, matdb, temperature_K);
    const auto mobility = makeMobilityModel(mobilityConfig);
    const RecombinationModel recombination(recombinationConfig);

    AssemblySystem system{SparseMatrixd(static_cast<int>(N), static_cast<int>(N)),
                          VectorXd::Zero(static_cast<int>(N))};

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(mesh.numEdges() * 4 + N);

    for (Index e = 0; e < mesh.numEdges(); ++e) {
        const Edge& edge = mesh.getEdge(e);
        const Real h = edge.length;
        if (h < 1.0e-30) continue;

        const auto i = static_cast<int>(edge.n0);
        const auto j = static_cast<int>(edge.n1);
        const Real electricField = std::abs((psi(j) - psi(i)) / h);
        const Real mu = detail::edgeMobility(
            edgeCells, mesh, doping, *mobility, cellMaterials, e, carrier, electricField);
        if (mu <= 0.0) continue;

        const Real coef = mu * Vt * couple[e] / h;
        const Real dpsi = psi(j) - psi(i);
        const SGEdgeWeights weights = sgEdgeWeights(dpsi, Vt);

        if (carrier == CarrierType::Electron) {
            triplets.emplace_back(i, i, coef * weights.b_minus);
            triplets.emplace_back(j, j, coef * weights.b_plus);
            triplets.emplace_back(i, j, -coef * weights.b_plus);
            triplets.emplace_back(j, i, -coef * weights.b_minus);
        } else {
            triplets.emplace_back(i, i, coef * weights.b_plus);
            triplets.emplace_back(j, j, coef * weights.b_minus);
            triplets.emplace_back(i, j, -coef * weights.b_minus);
            triplets.emplace_back(j, i, -coef * weights.b_plus);
        }
    }

    system.A.setFromTriplets(triplets.begin(), triplets.end());

    for (Index i = 0; i < N; ++i) {
        const int ii = static_cast<int>(i);
        const RecombinationLinearization linearization =
            carrier == CarrierType::Electron
                ? recombination.electronLinearization(nOld(ii), pOld(ii), ni[i])
                : recombination.holeLinearization(nOld(ii), pOld(ii), ni[i]);
        system.A.coeffRef(ii, ii) += linearization.diagonal * vol[i];
        system.b(ii) += linearization.rhs * vol[i];
    }

    for (Index i = 0; i < N; ++i) {
        const int ii = static_cast<int>(i);
        if (system.A.coeff(ii, ii) == 0.0) {
            system.A.coeffRef(ii, ii) = 1.0;
            system.b(ii) = 0.0;
        }
    }

    return system;
}

static void requireSystemsMatch(const SparseMatrixd& lhsA,
                                const VectorXd& lhsB,
                                const SparseMatrixd& rhsA,
                                const VectorXd& rhsB)
{
    REQUIRE(lhsA.rows() == rhsA.rows());
    REQUIRE(lhsA.cols() == rhsA.cols());
    REQUIRE(lhsB.size() == rhsB.size());

    for (int row = 0; row < lhsA.rows(); ++row) {
        for (int col = 0; col < lhsA.cols(); ++col) {
            const double lhs = lhsA.coeff(row, col);
            const double rhs = rhsA.coeff(row, col);
            const double scale = std::max({1.0, std::abs(lhs), std::abs(rhs)});
            REQUIRE(lhs / scale == Approx(rhs / scale).epsilon(1.0e-14).margin(1.0e-14));
        }
    }

    for (int row = 0; row < lhsB.size(); ++row) {
        const double lhs = lhsB(row);
        const double rhs = rhsB(row);
        const double scale = std::max({1.0, std::abs(lhs), std::abs(rhs)});
        REQUIRE(lhs / scale == Approx(rhs / scale).epsilon(1.0e-14).margin(1.0e-14));
    }
}

TEST_CASE("DDAssembler cached geometry matches fresh reference assembly", "[sg][dd][cache]")
{
    DeviceMesh mesh = makeSingleSiliconTriangleMesh();
    MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    const MobilityModelConfig mobilityConfig{};
    const RecombinationModelConfig noRecombination = recombinationModelConfig({"none"});

    DDAssembler cached(mesh,
                       matdb,
                       doping,
                       constants::Vt_300,
                       mobilityConfig,
                       noRecombination);

    VectorXd psi(3);
    VectorXd n(3);
    VectorXd p(3);
    psi << 0.020, -0.010, 0.030;
    n << 1.0e16, 2.0e16, 4.0e16;
    p << 3.0e15, 1.5e15, 2.5e15;

    cached.assemblePoissonWithCarriers(n, p, psi);
    const AssemblySystem referencePoisson = assembleReferencePoissonWithFreshGeometry(
        mesh, matdb, doping, constants::Vt_300, n, p, psi);
    requireSystemsMatch(cached.matrix(), cached.rhs(), referencePoisson.A, referencePoisson.b);

    cached.assembleElectronContinuity(psi, n, p);
    const AssemblySystem referenceElectrons = assembleReferenceContinuityWithFreshGeometry(
        mesh, matdb, doping, constants::Vt_300, mobilityConfig, noRecombination,
        CarrierType::Electron, psi, n, p);
    requireSystemsMatch(cached.matrix(), cached.rhs(), referenceElectrons.A, referenceElectrons.b);

    cached.assembleHoleContinuity(psi, n, p);
    const AssemblySystem referenceHoles = assembleReferenceContinuityWithFreshGeometry(
        mesh, matdb, doping, constants::Vt_300, mobilityConfig, noRecombination,
        CarrierType::Hole, psi, n, p);
    requireSystemsMatch(cached.matrix(), cached.rhs(), referenceHoles.A, referenceHoles.b);
}

TEST_CASE("Uniform SG through current obeys the drift law and reverses exactly",
          "[sg][population][operator_consistency]") {
    using vela::numerics::SplitCoordinate;
    constexpr double n = 0x1p50;
    constexpr double vt = 0.025;
    const auto flux = [](double a, double b, SplitCoordinate drift, double ca, double cb) {
        return vela::sgBoltzmannPopulationContinuityFluxFromDrift(
            a, b, drift, vt, 1., ca, cb, 0.);
    };
    // B(-u)-B(u)=u. With a power-of-two density the exact uniform
    // current is representable, including for a non-dyadic input voltage.
    for (double u : {0.01, 0.7, 1.25, 2.7, 3.875, 10.}) {
        CHECK(flux(n, n, {u, 0.}, 0., 0.) == n*u);
        CHECK(flux(n, n, {-u, 0.}, 0., 0.) == -n*u);
        // A low part carried as an endpoint correction must give the
        // same flux as its exactly representable neighboring density.
        constexpr double dn = 0x1p-28;
        const auto forward = flux(n, n*(1.+dn), {u, 0.}, 0., 0.);
        CHECK(forward == flux(n, n, {u, 0.}, 0., dn));
        CHECK(forward == -flux(n*(1.+dn), n, {-u, 0.}, 0., 0.));
        const long double exact = n*(static_cast<long double>(u) -
            (static_cast<long double>(u)/std::expm1(static_cast<long double>(u)))*dn);
        CHECK(std::abs(forward / exact - 1.) < 5e-16L);
    }
}

TEST_CASE("Population SG retains sub-ULP endpoint corrections", "[sg][population]") {
    using vela::sgBoltzmannPopulationContinuityFlux;
    constexpr double vt = 0.025;
    constexpr double population = 1e16;
    constexpr double correction = 1e-18;
    REQUIRE(sgBoltzmannPopulationContinuityFlux(population,population,1.,1.,0.,vt,1.,false) == 0.);
    const double fromPotential = sgBoltzmannPopulationContinuityFlux(
        population,population,1.,1.,0.,vt,1.,false,0.,0.,vt*correction);
    const double fromDensity = sgBoltzmannPopulationContinuityFlux(
        population,population,1.,1.,0.,vt,1.,false,correction,0.);
    REQUIRE(std::abs(fromPotential/(population*correction)-1.) < 1e-14);
    REQUIRE(sgBoltzmannPopulationContinuityFluxFromDrift(
        population, population, 0.0L, vt, 1., 0., 0., vt*correction) == fromPotential);
    REQUIRE(std::abs(fromDensity/fromPotential-1.) < 1e-14);
    const double balanced = sgBoltzmannPopulationContinuityFlux(
        population,population,1.,1.,0.,vt,1.,false,0.,correction,vt*correction);
    REQUIRE(std::abs(balanced) < 1e-16);
}

TEST_CASE("SG population drift reverses with edge orientation and carrier charge",
          "[sg][population][operator_consistency]")
{
    constexpr Real vt = 0.025;
    for (auto carrier : {CarrierType::Electron, CarrierType::Hole}) {
        const SGEdgeFlux sg{carrier, vt, {false, false}};
        const SGPair ni{2., 2.};
        const SGPair flat{3., 3.};
        const Real sign = carrier == CarrierType::Electron ? 1. : -1.;
        // At constant density, drift is linear in the potential drop.
        const Real expected = sign * 3. * 0.0125 / vt;
        REQUIRE(sg.population(flat, ni, 0.0125, 1.) == Approx(expected));
        REQUIRE(sg.packedPopulation(flat, ni, {2., 2.5}, vt, 1.) == Approx(expected));
        REQUIRE(sg.packedPopulation(flat, ni, {2.5, 2.}, vt, 1.) == Approx(-expected));
        REQUIRE(sg.boltzmann(ni, {0.1, 0.2}, {0.03, 0.03}, 1.) == 0.);
        const detail::SgBandOffset a{0., 0.}, b{0.5, 0.125};
        REQUIRE(sg.bandArgument({0., 0.}, a, b) ==
                Approx(carrier == CarrierType::Electron ? 0.5 : -0.375));
    }
}

TEST_CASE("Fermi SG edge scatter agrees with continuity rows, contacts and Jacobian",
          "[sg][fermi-dirac][operator_consistency]")
{
    const auto mesh = makeContactedSiliconSquareMesh(1.e-6);
    const MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    const auto mobility = mobilityModelConfig("constant");
    for (auto formulation : {FermiSgFormulation::GeneralizedEinstein,
                             FermiSgFormulation::EffectivePotential}) {
        CarrierStatisticsConfig statistics{"fermi_dirac"};
        statistics.sgFormulation = formulation;
        CAPTURE(static_cast<int>(formulation));
        CoupledDDAssembler dd(mesh, matdb, doping, constants::Vt_300, mobility,
            recombinationModelConfig({"none"}), {}, {}, {}, {}, {}, {}, statistics);
        CoupledDDState state;
        state.psi = (VectorXd(4) << 0.02, 0.04, 0.05, 0.01).finished();
        state.phin = (VectorXd(4) << -0.54, -0.52, -0.53, -0.55).finished();
        state.phip = (VectorXd(4) << 0.58, 0.57, 0.56, 0.59).finished();
        const auto x = dd.pack(state);
        const auto residual = dd.residual(x, {});
        const auto terms = dd.carrierContinuityTermDiagnostics(x, {});
        VectorXd scatter = VectorXd::Zero(8);
        for (const auto& edge : dd.sgEdgeFluxDiagnostics(x, {})) {
            scatter(edge.node0) += edge.electronFlux;
            scatter(edge.node1) -= edge.electronFlux;
            scatter(4 + edge.node0) += edge.holeFlux;
            scatter(4 + edge.node1) -= edge.holeFlux;
            if (edge.couple_m == 0.) {
                REQUIRE(edge.electronFlux == 0.);
                REQUIRE(edge.holeFlux == 0.);
                REQUIRE(std::isfinite(edge.electronFluxPerInternalCouple));
                REQUIRE(std::isfinite(edge.holeFluxPerInternalCouple));
                REQUIRE(edge.electronFluxPerInternalCouple != 0.);
                REQUIRE(edge.holeFluxPerInternalCouple != 0.);
            }
        }
        for (int i = 0; i < 4; ++i) {
            REQUIRE(scatter(i) == Approx(terms[i].electronFlux).epsilon(1.e-12));
            REQUIRE(scatter(i + 4) == Approx(terms[i].holeFlux).epsilon(1.e-12));
            REQUIRE(scatter(i) == Approx(residual(i + 4)).epsilon(1.e-12));
            REQUIRE(scatter(i + 4) == Approx(residual(i + 8)).epsilon(1.e-12));
        }

        DDSolution solution;
        solution.psi = state.psi;
        solution.phin = state.phin;
        solution.phip = state.phip;
        solution.n = dd.electronDensity(x);
        solution.p = dd.holeDensity(x);
        const auto terminal = ContactCurrent(mesh, matdb, doping, mobility,
            constants::T0, {}, {}, statistics).computeDetailed(solution, "left");
        Real electrons = 0., holes = 0.;
        for (const auto& edge : terminal.edges) {
            electrons += edge.outwardSign * edge.edgeCouple_m * edge.electronContinuityFlux;
            holes += edge.outwardSign * edge.edgeCouple_m * edge.holeContinuityFlux;
        }
        REQUIRE(electrons == Approx(residual(4) + residual(7)).epsilon(1.e-12));
        REQUIRE(holes == Approx(residual(8) + residual(11)).epsilon(1.e-12));

        const VectorXd direction = VectorXd::LinSpaced(12, -0.03, 0.04);
        constexpr Real h = 1.e-5;
        const VectorXd fd = (dd.residual(x + h * direction, {}) -
                             dd.residual(x - h * direction, {})) / (2. * h);
        const VectorXd tangent = dd.assembleJacobian(x, {}, false) * direction;
        for (int offset : {4, 8}) {
            const auto rows = fd.segment(offset, 4);
            REQUIRE(rows.norm() > 0.);
            REQUIRE((tangent.segment(offset, 4) - rows).norm() < 1.e-5 * rows.norm());
        }
    }
}

TEST_CASE("Frozen transport substitutions agree with the term ledger and do not leak",
          "[sg][transport][operator_consistency]")
{
    const auto mesh = makeContactedSiliconSquareMesh(1.e-6);
    const MaterialDatabase matdb;
    DopingModel doping(mesh.numNodes());
    CoupledDDAssembler dd(mesh, matdb, doping, constants::Vt_300,
        mobilityModelConfig("constant"), recombinationModelConfig({"srh", "auger"}));
    CoupledDDState state;
    state.psi = (VectorXd(4) << 0.12, 0.15, 0.16, 0.11).finished();
    state.phin = (VectorXd(4) << 0.01, 0.02, 0.03, 0.04).finished();
    state.phip = (VectorXd(4) << 0.05, 0.06, 0.07, 0.08).finished();
    const auto x = dd.pack(state);
    const auto live = dd.residual(x, {});
    CoupledDDFeedbackStateSubstitution trial;
    trial.replaceElectronDensity = true;
    trial.electronDensity = dd.electronDensity(x) * 1.5;
    trial.replaceHoleQuasiFermi = true;
    trial.holeQuasiFermi_V = state.phin;
    const auto frozen = dd.feedbackSubstitutionResidual(x, {}, trial);
    REQUIRE((live - frozen).norm() > 0.);
    const auto ledger = dd.feedbackSubstitutionCarrierContinuityTermDiagnostics(x, {}, trial);
    for (int i = 0; i < 4; ++i) {
        REQUIRE(ledger[i].electronDensity_m3 == trial.electronDensity(i));
        REQUIRE(ledger[i].electronRecombination == 0.);
        REQUIRE(ledger[i].holeRecombination == 0.);
        REQUIRE(frozen(4 + i) == Approx(ledger[i].electronResidual).epsilon(1.e-12));
        REQUIRE(frozen(8 + i) == Approx(ledger[i].holeResidual).epsilon(1.e-12));
    }
    trial.electronDensity(0) = -1.;
    REQUIRE_THROWS_AS(dd.feedbackSubstitutionResidual(x, {}, trial), std::invalid_argument);
    REQUIRE_THROWS_AS(dd.feedbackSubstitutionCarrierContinuityTermDiagnostics(x, {}, trial),
                      std::invalid_argument);
    REQUIRE((dd.residual(x, {}) - live).isZero(0.));
}

TEST_CASE("Band narrowing changes intrinsic density independently of the material reference",
          "[sg][bandgap][transport]")
{
    const auto mesh = makeContactedSiliconSquareMesh(1.0e-6);
    MaterialDatabase materials;
    auto silicon = materials.getMaterial("Si");
    silicon.intrinsic_reference_potential_V = 0.032;
    materials.addMaterial(silicon);
    DopingModel doping(mesh.numNodes());
    for (Index i = 0; i < mesh.numNodes(); ++i)
        doping.setNodeDoping(i, i == 0 ? 1.0e22 : 1.0e25, 0.0);

    const Real vt = constants::thermalVoltage(300.0);
    BandgapNarrowingConfig bgn;
    const auto evaluate = [&] {
        return detail::NodeBandData("test", mesh, materials, doping, bgn, vt, 300.0,
                                    CarrierStatisticsModel::Boltzmann);
    };
    const auto original = evaluate();
    bgn.model = "slotboom";
    const auto narrowed = evaluate();
    REQUIRE(narrowed.ni[1] > narrowed.ni[0]);
    REQUIRE(narrowed.ni[1] > original.ni[1]);
    REQUIRE(narrowed.Nc == original.Nc);
    REQUIRE(narrowed.Nv == original.Nv);
    for (Index i = 0; i < mesh.numNodes(); ++i) {
        REQUIRE(narrowed.niElectron[i] < narrowed.ni[i]);
        REQUIRE(narrowed.niHole[i] > narrowed.ni[i]);
        REQUIRE(narrowed.niElectron[i] * narrowed.niHole[i] ==
                Approx(narrowed.ni[i] * narrowed.ni[i]).epsilon(1.0e-13));
    }
}

TEST_CASE("Transport bands at an interface are independent of oxide cell order",
          "[sg][bandgap][interface]")
{
    const auto square = makeContactedSiliconSquareMesh(1.0e-6);
    MaterialDatabase materials;
    const Material silicon = materials.getMaterial("Si", 300.0);
    for (bool oxideFirst : {false, true}) {
        CAPTURE(oxideFirst);
        DeviceMesh mesh;
        for (Index i = 0; i < square.numNodes(); ++i)
            mesh.addNode(square.getNode(i));
        for (Index i = 0; i < 2; ++i) {
            const Index id = oxideFirst ? 1 - i : i;
            auto cell = square.getCell(id);
            cell.id = i;
            cell.region_id = i;
            mesh.addCell(cell);
            Region region;
            region.id = i;
            region.name = region.material = id == 0 ? "Si" : "SiO2";
            region.cell_ids = {i};
            mesh.addRegion(region);
        }
        const DopingModel doping(mesh.numNodes());
        const detail::NodeBandData bands("interface", mesh, materials, doping, {},
            constants::thermalVoltage(300.0), 300.0, CarrierStatisticsModel::Boltzmann);
        for (Index i : {0, 1, 2}) {
            REQUIRE(bands.ni[i] == Approx(silicon.ni));
            REQUIRE(bands.Nc[i] == Approx(silicon.Nc_m3.value()));
            REQUIRE(bands.Nv[i] == Approx(silicon.Nv_m3.value()));
        }
        REQUIRE(bands.ni[3] == 0.0);
    }
}
