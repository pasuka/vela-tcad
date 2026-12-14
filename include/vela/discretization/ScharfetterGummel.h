#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/Types.h"
#include "vela/numerics/SplitCoordinate.h"
#include "vela/physics/CarrierStatistics.h"
#include <array>
#include <optional>

namespace vela {

/**
 * @brief Scharfetter-Gummel Bernoulli weights for an oriented edge 0 -> 1.
 *
 * For u = (psi_1 - psi_0) / Vt, b_plus = B(+u) and b_minus = B(-u).
 */
struct SGEdgeWeights {
    Real b_plus = 0.0;
    Real b_minus = 0.0;
};

/**
 * @brief Select the Boltzmann SG algebra used on an edge.
 *
 * Variable intrinsic density is a physical drift term and always uses the
 * logarithmic VariableNi kernel.  On equal-ni edges, callers may retain the
 * historical separated-factor subtraction or opt into the cancellation-
 * robust log/expm1 evaluation.  Keeping this policy next to the numerical
 * primitive lets residual, Jacobian diagnostics, probes, and terminal-current
 * extraction share exactly the same decision tree.
 */
struct SGBoltzmannFluxPolicy {
    bool includeNiGradientDrift = false;
    bool compensatedEqualNi = false;
};

SGEdgeWeights sgEdgeWeights(Real dpsi, Real Vt);

/**
 * @brief Electron continuity flux contribution from node 0 to node 1.
 *
 * This is the sign convention used by DDAssembler and CoupledDDAssembler
 * continuity residual rows:
 *   F_n01 = coef * (B(-u) * n0 - B(+u) * n1)
 * where coef contains mobility, thermal voltage, and edge geometry.
 */
Real sgElectronContinuityFlux(Real n0, Real n1, Real dpsi, Real Vt, Real coef);

/**
 * @brief Hole continuity flux contribution from node 0 to node 1.
 *
 * Continuity residual convention:
 *   F_p01 = coef * (B(+u) * p0 - B(-u) * p1)
 * where coef contains mobility, thermal voltage, and edge geometry.
 */
Real sgHoleContinuityFlux(Real p0, Real p1, Real dpsi, Real Vt, Real coef);

/** @brief Boltzmann SG flux from the solved endpoint populations.
 *
 * Pass psi1 - psi0 for electrons and psi0 - psi1 for holes as signedDpsi.
 * The intrinsic-density gradient uses the same orientation for both carriers.
 */
Real sgBoltzmannPopulationContinuityFlux(
    Real population0, Real population1, Real ni0, Real ni1,
    vela::ArithmeticReal signedDpsi, Real Vt, Real coef, bool includeNiGradientDrift,
    Real relativeCorrection0 = 0., Real relativeCorrection1 = 0., vela::ArithmeticReal signedDpsiCorrection = VELA_ARITHMETIC_LITERAL(0.));

// Edge flux with fixed transport coefficient, including derivatives in the
// direct population coordinates. signedPotentialScale is negative for holes.
struct SGPopulationEdgeDifferential {
    ArithmeticReal flux;
    ArithmeticReal population0;
    ArithmeticReal population1;
    ArithmeticReal potential1;
    ArithmeticReal quantum0 = 0;
    ArithmeticReal quantum1 = 0;
};

SGPopulationEdgeDifferential sgBoltzmannPopulationEdge(
    ArithmeticReal psi0, ArithmeticReal psi1, ArithmeticReal population0,
    ArithmeticReal population1, ArithmeticReal ni0, ArithmeticReal ni1,
    ArithmeticReal signedPotentialScale, ArithmeticReal Vt, ArithmeticReal coefficient,
    bool includeNiGradientDrift);

/// Effective-band SG with derivatives taken at fixed values of the other
/// primary variables. The intrinsic prefactors include the material reference.
/// A quantum shift changes the carrier band edge inside the Fermi integral.
SGPopulationEdgeDifferential sgFermiPopulationEdge(
    ArithmeticReal psi0, ArithmeticReal psi1, ArithmeticReal population0,
    ArithmeticReal population1, ArithmeticReal intrinsic0, ArithmeticReal intrinsic1,
    ArithmeticReal dos0, ArithmeticReal dos1, ArithmeticReal signedPotentialScale,
    ArithmeticReal Vt, ArithmeticReal coefficient,
    CarrierStatisticsModel model = CarrierStatisticsModel::FermiDirac,
    const std::optional<std::array<ArithmeticReal, 2>>& quantumPotential_V = {});

/// Use precomputed dimensionless drift, including the oriented intrinsic-density
/// log ratio when enabled. The signed potential correction is still in volts.
Real sgBoltzmannPopulationContinuityFluxFromDrift(
    Real population0, Real population1, vela::ArithmeticReal eta, Real Vt, Real coef,
    Real relativeCorrection0, Real relativeCorrection1, vela::ArithmeticReal signedDpsiCorrection);

Real sgBoltzmannPopulationContinuityFluxFromDrift(
    Real population0, Real population1, numerics::SplitCoordinate eta, Real Vt, Real coef,
    Real relativeCorrection0, Real relativeCorrection1, Real signedDpsiCorrection);

// Stable logarithm of a positive ratio, including neighboring populations.
vela::ArithmeticReal sgPopulationLogRatio(Real numerator, Real denominator);
ArithmeticReal arithmeticPopulationLogRatio(ArithmeticReal numerator, ArithmeticReal denominator);

numerics::SplitCoordinate sgPopulationLogRatioCompensated(Real numerator, Real denominator);

/// Form the dimensionless Boltzmann drift from packed potentials. Pass a
/// negative potential scale for holes. Keep the multiplication tail until the
/// statistical edge imbalance is assembled.
numerics::SplitCoordinate sgPopulationEdgeDrift(
    Real psi0, Real psi1, Real signedPotentialScale, Real Vt,
    Real ni0, Real ni1, bool includeNiGradientDrift);

/**
 * @brief Balanced electron continuity flux for Boltzmann quasi-Fermi variables.
 *
 * Algebraically equivalent to sgElectronContinuityFlux when both edge nodes use
 * the same intrinsic density, but it evaluates equilibrium edges without the
 * subtractive cancellation in B(-u)*n0 - B(+u)*n1.
 */
Real sgElectronContinuityFluxFromQuasiFermi(Real ni0,
                                            Real psi1,
                                            Real phin0,
                                            Real phin1,
                                            Real dpsi,
                                            Real Vt,
                                            Real coef);

/**
 * @brief Cancellation-robust balanced electron continuity flux.
 *
 * Uses the equal-ni limit of the factorized variable-ni law, retaining
 * expm1(delta quasi-Fermi/Vt) even for sub-femtovolt conductive increments.
 * Endpoint carrier exponents use the production clamp; separated potential
 * exponentials are never materialized. Both edge potentials are explicit.
 */
Real sgElectronContinuityFluxFromQuasiFermiStable(Real ni0,
                                                  Real psi0,
                                                  Real psi1,
                                                  Real phin0,
                                                  Real phin1,
                                                  Real Vt,
                                                  Real coef);

/**
 * @brief Balanced electron continuity flux with precomputed Boltzmann factors.
 *
 * Uses expPsi1 = exp(psi1/Vt) and expNegPhin0/1 = exp(-phin0/1 / Vt), allowing
 * callers to cache the per-node exponentials across all incident edges.
 */
Real sgElectronContinuityFluxFromQuasiFermiFactors(Real ni0,
                                                   Real expPsi1,
                                                   Real expNegPhin0,
                                                   Real expNegPhin1,
                                                   Real dpsi,
                                                   Real Vt,
                                                   Real coef);

/**
 * @brief Balanced electron continuity flux for edge-varying intrinsic density.
 *
 * This generalizes the quasi-Fermi form to BGN/effective-ni edges. Production
 * evaluation uses a factorized expm1(delta quasi-Fermi/Vt) form, avoiding
 * cancellation of two nearly equal density flux terms. It cancels exactly for
 * flat electron quasi-Fermi potential even when ni0 != ni1.
 *
 * When includeNiGradientDrift is false the intrinsic-density gradient term
 * log(ni1/ni0) is dropped from the Scharfetter-Gummel argument, reducing the
 * flux to the plain density-based form. This is appropriate when the per-node
 * ni variation is a material discontinuity rather than a smooth bandgap-
 * narrowing gradient.
 */
Real sgElectronContinuityFluxFromQuasiFermiVariableNi(Real ni0,
                                                      Real ni1,
                                                      Real psi0,
                                                      Real psi1,
                                                      Real phin0,
                                                      Real phin1,
                                                      Real Vt,
                                                      Real coef,
                                                      bool includeNiGradientDrift = true);

/**
 * @brief Production Boltzmann electron SG dispatcher.
 *
 * This is the single policy-aware entry point for solver and reporting paths.
 * It preserves the historical equal-ni result unless compensatedEqualNi is
 * requested, while variable-ni drift always uses the stable logarithmic form.
 */
Real sgElectronBoltzmannContinuityFlux(Real ni0,
                                       Real ni1,
                                       Real psi0,
                                       Real psi1,
                                       Real phin0,
                                       Real phin1,
                                       Real Vt,
                                       Real coef,
                                       SGBoltzmannFluxPolicy policy = {});

/**
 * @brief Read-only term decomposition of the production variable-ni electron SG flux.
 *
 * All values retain the caller's native solver units. The reconstructed flux
 * records the legacy subtractive form; stableFactorizedFlux mirrors the
 * production endpoint exponent clamp [-500, 500] and exact flat-quasi-Fermi
 * short circuit.
 *
 * cancellationCondition is (abs(leftTerm) + abs(rightTerm)) /
 * abs(signedDifference). Exact cancellation with nonzero terms is represented
 * by max<Real>, a finite saturation sentinel; two zero terms report 0.
 */
struct SgElectronVariableNiFluxDecomposition {
    Real ni0 = 0.0;
    Real ni1 = 0.0;
    Real n0 = 0.0;
    Real n1 = 0.0;
    Real psi0 = 0.0;
    Real psi1 = 0.0;
    Real phin0 = 0.0;
    Real phin1 = 0.0;
    Real eta = 0.0;
    Real bernoulliMinusEta = 0.0;
    Real bernoulliEta = 0.0;
    Real coef = 0.0;
    Real leftTerm = 0.0;
    Real rightTerm = 0.0;
    Real signedDifference = 0.0;
    Real reconstructedFlux = 0.0;
    Real stableFactorizedFlux = 0.0;
    Real highPrecisionReferenceFlux = 0.0;
    Real highPrecisionReferenceTermScale = 0.0;
    Real logLeftOverRight = 0.0;

    Real cancellationCondition = 0.0;
    bool node0ExponentClampedLow = false;
    bool node0ExponentClampedHigh = false;
    bool node1ExponentClampedLow = false;
    bool node1ExponentClampedHigh = false;
    bool includeNiGradientDrift = true;
    bool flatQuasiFermiShortCircuit = false;
};

SgElectronVariableNiFluxDecomposition
sgElectronContinuityFluxFromQuasiFermiVariableNiDecomposition(
    Real ni0,
    Real ni1,
    Real psi0,
    Real psi1,
    Real phin0,
    Real phin1,
    Real Vt,
    Real coef,
    bool includeNiGradientDrift = true);


/**
 * @brief Balanced hole continuity flux for Boltzmann quasi-Fermi variables.
 *
 * Algebraically equivalent to sgHoleContinuityFlux when both edge nodes use the
 * same intrinsic density, but it evaluates equilibrium edges without the
 * subtractive cancellation in B(+u)*p0 - B(-u)*p1.
 */
Real sgHoleContinuityFluxFromQuasiFermi(Real ni0,
                                        Real psi0,
                                        Real phip0,
                                        Real phip1,
                                        Real dpsi,
                                        Real Vt,
                                        Real coef);

/**
 * @brief Cancellation-robust balanced hole continuity flux.
 *
 * See sgElectronContinuityFluxFromQuasiFermiStable for the numerical rationale.
 * Both edge potentials are passed explicitly.
 */
Real sgHoleContinuityFluxFromQuasiFermiStable(Real ni0,
                                              Real psi0,
                                              Real psi1,
                                              Real phip0,
                                              Real phip1,
                                              Real Vt,
                                              Real coef);

/**
 * @brief Balanced hole continuity flux with precomputed Boltzmann factors.
 *
 * Uses expNegPsi0 = exp(-psi0/Vt) and expPhip0/1 = exp(phip0/1 / Vt), allowing
 * callers to cache the per-node exponentials across all incident edges.
 */
Real sgHoleContinuityFluxFromQuasiFermiFactors(Real ni0,
                                               Real expNegPsi0,
                                               Real expPhip0,
                                               Real expPhip1,
                                               Real dpsi,
                                               Real Vt,
                                               Real coef);

/**
 * @brief Balanced hole continuity flux for edge-varying intrinsic density.
 *
 * This generalizes the quasi-Fermi form to BGN/effective-ni edges. Production
 * evaluation uses a factorized expm1(delta quasi-Fermi/Vt) form, avoiding
 * cancellation of two nearly equal density flux terms. It cancels exactly for
 * flat hole quasi-Fermi potential even when ni0 != ni1.
 *
 * When includeNiGradientDrift is false the intrinsic-density gradient term
 * log(ni0/ni1) is dropped from the Scharfetter-Gummel argument, reducing the
 * flux to the plain density-based form. This is appropriate when the per-node
 * ni variation is a material discontinuity rather than a smooth bandgap-
 * narrowing gradient.
 */
Real sgHoleContinuityFluxFromQuasiFermiVariableNi(Real ni0,
                                                  Real ni1,
                                                  Real psi0,
                                                  Real psi1,
                                                  Real phip0,
                                                  Real phip1,
                                                  Real Vt,
                                                  Real coef,
                                                  bool includeNiGradientDrift = true);

/** @brief Hole counterpart of sgElectronBoltzmannContinuityFlux. */
Real sgHoleBoltzmannContinuityFlux(Real ni0,
                                   Real ni1,
                                   Real psi0,
                                   Real psi1,
                                   Real phip0,
                                   Real phip1,
                                   Real Vt,
                                   Real coef,
                                   SGBoltzmannFluxPolicy policy = {});

/**
 * @brief Generalized SG flux for Fermi-Dirac electrons.
 *
 * Uses the Bessemoulin-Chatard modified thermal voltage
 *   Vt* = Vt * (eta1-eta0) / (log(n1)-log(n0)).
 * The driftPotential includes electrostatic, band-edge, and effective-ni/DOS
 * changes.  The construction reduces to classical SG in the Boltzmann limit
 * and preserves a flat quasi-Fermi level exactly.
 */
Real sgGeneralizedEinsteinFactor(
    Real density0, Real density1, Real eta0, Real eta1);

/// Effective-band argument log(c1/c0) + signed QF drop / Vt.
/// New transport keeps Fermi populations; effectiveBand=false preserves legacy weights.
/// The effective-band quantum overloads are only used with quantum correction disabled.
Real sgEffectiveBandArgument(Real density0, Real density1, Real signedQfDropOverVt);
Real sgElectronFermiDiracContinuityFlux(
    Real n0, Real n1, Real eta0, Real eta1, Real driftPotential,
    Real quasiFermi0, Real quasiFermi1, Real Vt, Real coef,
    FermiSgFormulation formulation = FermiSgFormulation::GeneralizedEinstein);

/// Fermi-Dirac electron flux when the transported density has an additional
/// multiplicative quantum factor. The generalized Einstein factor is formed
/// from the underlying Fermi densities, while qmDensity enters the flux.
Real sgElectronFermiDiracQuantumContinuityFlux(
    Real qmDensity0, Real qmDensity1,
    Real fermiDensity0, Real fermiDensity1,
    Real eta0, Real eta1, Real driftPotential,
    Real quasiFermi0, Real quasiFermi1, Real Vt, Real coef,
    FermiSgFormulation formulation = FermiSgFormulation::GeneralizedEinstein);

/// Hole counterpart of sgElectronFermiDiracContinuityFlux.
Real sgHoleFermiDiracContinuityFlux(
    Real p0, Real p1, Real eta0, Real eta1, Real driftPotential,
    Real quasiFermi0, Real quasiFermi1, Real Vt, Real coef,
    FermiSgFormulation formulation = FermiSgFormulation::GeneralizedEinstein);

/// Extended-precision references for diagnostics of sub-ULP quasi-Fermi
/// drops.  The drop is supplied directly so callers can form it from
/// increment/reference components without first reconstructing an absolute
/// quasi-Fermi potential in double precision.
vela::ArithmeticReal sgElectronFermiDiracQuantumContinuityFluxLongDouble(
    Real qmDensity0, Real qmDensity1, Real fermiDensity0, Real fermiDensity1,
    Real eta0, Real eta1, Real driftPotential,
    vela::ArithmeticReal quasiFermiDrop, Real Vt, Real coef,
    FermiSgFormulation formulation = FermiSgFormulation::GeneralizedEinstein);
vela::ArithmeticReal sgHoleFermiDiracContinuityFluxLongDouble(
    Real p0, Real p1, Real eta0, Real eta1, Real driftPotential,
    vela::ArithmeticReal quasiFermiDrop, Real Vt, Real coef,
    FermiSgFormulation formulation = FermiSgFormulation::GeneralizedEinstein);

/**
 * @brief Scharfetter-Gummel edge fluxes for drift-diffusion.
 *
 * Computes the conventional current density on a mesh edge connecting
 * nodes i (index 0) and j (index 1).  J_ij denotes current flowing
 * from node i toward node j.
 *
 * Electron flux (conventional current from i to j):
 *   Jn_ij = mu_n * Vt / h * ( B(+u) * n_j - B(-u) * n_i )
 *
 * Hole flux (conventional current from i to j):
 *   Jp_ij = mu_p * Vt / h * ( B(-u) * p_j - B(+u) * p_i )
 *
 * where  u = (psi_j - psi_i) / Vt  and  B is the Bernoulli function.
 *
 * Note: The factor q (elementary charge) is NOT included here; callers
 * multiply by q when assembling current densities in SI units [A/m^2].
 *
 * @param n0   Carrier density at node i [m^-3]
 * @param n1   Carrier density at node j [m^-3]
 * @param dpsi Potential difference psi_j - psi_i [V]
 * @param Vt   Thermal voltage [V]
 * @param mu   Carrier mobility [m^2/V/s]
 * @param h    Edge length [m]
 * @return     Current density from i to j [m^-2 s^-1] (multiply by q for A/m^2)
 */
double sgElectronFlux(double n0, double n1, double dpsi, double Vt,
                      double mu, double h);

double sgHoleFlux    (double p0, double p1, double dpsi, double Vt,
                      double mu, double h);

} // namespace vela
