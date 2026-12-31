#include "CoupledDDParallel.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "CoupledDDTransport.h"
#include "vela/numerics/ExpansionProductSum.h"
#include "vela/numerics/SplitCoordinate.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/Bernoulli.h"
#include "vela/equation/ElementAvalanche.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela {

using assembly::runJacobianRanges;
using assembly::EdgeDispatcher;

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
        poisson[i].addProduct(charge * poissonVolumes_[i].electron, state[count + i]);
        poisson[i].addProduct(-charge * poissonVolumes_[i].hole, state[2 * count + i]);
        poisson[i].addProduct(-charge * poissonVolumes_[i].dopant, doping_.netDoping(i));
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
    if (usesBvMethodsOperator()) {
        if (transportJacobian || (!includeImpactIonization && impactIonizationEnabled_))
            throw std::invalid_argument("Unsupported BVMethods compensated diagnostic projection");
        BvMethodsCoupledRuntime runtime(*this,psi,low);
        return runtime.physicalDiagnostics(packPopulation(psi,n,p),bcs);
    }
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
    const bool elementPhuMob = mobilityConfig_.edgeAveraging == "element_box_phumob" &&
        !impactIonizationEnabled_ && !electronQuantumPotentialConfig_.enabled &&
        bcs.thermionic.empty() && !bandgapNarrowingConfig_.sentaurusSgAffinity_eV &&
        (mobilityConfig_.model == "phumob" ||
         (!usesFermiDirac_ && usesElementDistanceLombardi(mobilityConfig_) &&
          (mobilityConfig_.model == "phumob_lombardi" || usesElementHighField(mobilityConfig_))));
    const bool elementDrive = elementPhuMob && usesElementHighField(mobilityConfig_);
    const bool mixedMaterials = integralFermi || elementPhuMob;
    const bool supportedMobility = elementPhuMob ||
        (integralFermi && mobilityConfig_.model == "masetti_field_lombardi") ||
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
            return (ohmic && thermionic) || (!ohmic && !thermionic && !mixedMaterials);
        }) ||
        (!bcs.thermionic.empty() && (impactIonizationEnabled_ || mobilityConfig_.model != "constant")) ||
        (mobilityConfig_.edgeAveraging != "legacy" && mobilityConfig_.edgeAveraging != "auto" &&
         !elementPhuMob && !(integralFermi && mobilityConfig_.edgeAveraging == "element_box_masetti")) ||
        mobilityConfig_.carrierCurrentDiscretization != "scharfetter_gummel_edge" ||
        !supportedMobility ||
        mobilityConfig_.contactElectricFieldFallback ||
        (recombination_.augerEnabled() && regionalSources_.empty() &&
         !(elementPhuMob && !integralFermi)) ||
        (elementPhuMob && integralFermi && !regionalSources_.empty()) ||
        recombination_.bandToBandEnabled() ||
        (!mixedMaterials && std::any_of(bands_.ni.begin(), bands_.ni.end(), [](Real v) { return v <= 0.; })) ||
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
        if (bands_.ni[node] <= 0.)
            continue;
        if (!(electrons[node] > 0. && holes[node] > 0.))
            throw std::domain_error("Compensated semiconductor populations must be positive");
        en[node] = low[count + node] / n[node];
        hp[node] = low[2 * count + node] / p[node];
    }

    if (surfaceMobilityEnabled_ && elementPhuMob) {
        // Element Lombardi evaluates the live field from compensated cell drops.
        // Only the static distances and normals are needed from the surface model.
        detail::prepareSurfaceMobilityGeometry(mobilityConfig_, mesh_, edgeCells_, &cellMaterials_);
    } else if (surfaceMobilityEnabled_) {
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
                if (bands_.ni[node] <= 0.)
                    continue;
                const Real logCorrection = std::log1p(correction[node]);
                const auto logRatio = sgPopulationLogRatioCompensated(density[node], dos[node])
                    .shifted(logCorrection);
                const auto eta = compensatedIntegralFermiEta(
                    density[node], low[offset + node], dos[node], logRatio);
                const auto logIntrinsic = sgPopulationLogRatioCompensated(bands_.ni[node], dos[node]);
                auto& stats = statistics[node];
                stats.statisticalPotential = eta.added(logIntrinsic.scaled(-1.)).scaled(Vt_);
                stats.logDensityCorrection = logCorrection;
                if (transportJacobian)
                    stats.relativeEtaSlope = density[node] /
                        (dos[node] * fermiDiracHalfDerivative(eta.hi));
            }
            return statistics;
        };
        electronFermi = prepare(n, en, bands_.Nc, count);
        holeFermi = prepare(p, hp, bands_.Nv, 2 * count);
    }

    constexpr bool binary64 = compiledArithmeticPrecision == ArithmeticPrecision::Double;
    std::vector<ArithmeticReal> electronLogCorrection, holeLogCorrection;
    if (!integralFermi && (elementDrive || vectorQfMobilityEnabled_ || qfMobilityEnabled_ ||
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
            const auto logNi = sgPopulationLogRatioCompensated(bands_.ni[i], bands_.ni[j]);
            logDensity = logDensity.added(logNi).added(
                numerics::SplitCoordinate::sum(logCorrection[j], -logCorrection[i]));
            return static_cast<ArithmeticReal>(numerics::SplitCoordinate::sum(psi[j], -psi[i])
                .added(numerics::SplitCoordinate::sum(low[j], -low[i]))
                .added(logDensity.scaled(sign * Vt_)).hi);
        }
        const vela::ArithmeticReal logDensity = sgPopulationLogRatio(density[j],density[i]);
        const vela::ArithmeticReal sign = electron ? -VELA_ARITHMETIC_LITERAL(1.) : VELA_ARITHMETIC_LITERAL(1.);
        return (highDrop(i,j)/Vt_ + sign * (logDensity - sgPopulationLogRatio(bands_.ni[j],bands_.ni[i]))) * Vt_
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
        return detail::cellHighFieldMagnitudes(gradients,fieldFactor,mobilityConfig_.projectionFor(electron));
    };
    // Freeze mobility only for the linear correction. Rebuild it for every trial
    // state, using cell-relative drops so a common voltage cannot hide the tails.
    TransportState::PhuMobCells cells;
    if (elementPhuMob && mobilityConfig_.model == "phumob") {
        // Bulk PhuMob needs live densities but no field reconstruction.
        cells.prepare(*this, electrons, holes, psi, {}, {});
    } else if (elementPhuMob) {
        VectorXd potential(count), drive(elementDrive ? count : 0);
        detail::EdgeMobilityCarrierState live;
        live.electrons = &electrons;
        live.holes = &holes;
        if (elementDrive) {
            // Only the current carrier's drive is read in each pass.
            live.phin = &drive;
            live.phip = &drive;
        }
        std::array<detail::PhuMobNodeTable, 2> samples;
        for (int k = 0; k < 2; ++k) {
            cells.values[k].resize(mesh_.numCells());
            samples[k].resize(count, mobilityConfig_, false);
        }
        for (Index id = 0; id < mesh_.numCells(); ++id) {
            if (!detail::isTransportMaterial(cellMaterials_[id]))
                continue;
            const auto& nodes = mesh_.getCell(id).node_ids;
            const Index anchor = nodes.front();
            for (const Index node : nodes)
                potential[node] = static_cast<Real>(drop(anchor, node));
            for (int k = 0; k < 2; ++k) {
                if (elementDrive) {
                    drive[anchor] = 0.;
                    for (const Index node : nodes)
                        if (node != anchor)
                            drive[node] = static_cast<Real>(qfDrop(k == 0, anchor, node));
                }
                const auto carrier = k == 0 ? CarrierType::Electron : CarrierType::Hole;
                cells.values[k][id] = detail::elementBoxCellMobility(mesh_, doping_, *mobility_,
                    cellMaterials_[id], id, carrier, &mobilityConfig_, &live, &potential, nullptr, &samples[k]);
            }
        }
    }
    const bool useVectorFields = vectorQfMobilityEnabled_ && !elementPhuMob;
    const auto enFields = useVectorFields ? vectorFields(true, electronCellDrops) : std::vector<Real>{};
    const auto hpFields = useVectorFields ? vectorFields(false, holeCellDrops) : std::vector<Real>{};

    CoupledDDPhysicalDiagnostics result;
    auto& terms = result.unconstrainedTerms;
    terms.resize(count);
    std::vector<ArithmeticReal> poisson(binary64 ? 0 : count), electronFlux(count), holeFlux(count);
    std::vector<experimental::ExpansionProductSum> poissonPair(binary64 ? count : 0);
    const Real sourceFactor = scaling_.unitSystem.continuitySourceIntegralFactor();
    const Real continuityScale = continuityResidualScale();
    const Real poissonScale = scaling_.permittivityReference_F_per_m * scaling_.V0;
    std::vector<Eigen::Triplet<Real>> jacobian;
    std::vector<unsigned char> prescribed;
    if (transportJacobian) {
        jacobian.reserve(20 * mesh_.numEdges() + 5 * count);
        prescribed.resize(3 * count);
        for (const auto& entry : bcs.psi)
            prescribed.at(entry.first) = 1;
        for (const auto& entry : bcs.ohmicPopulation)
            prescribed.at(count + entry.first) = prescribed.at(2 * count + entry.first) = 1;
    }
    const auto add = [&](int row, int column, Real value) {
        if (!prescribed[row])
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
            (mixedMaterials && (!edge.activeTransport || bands_.ni[i] <= 0. || bands_.ni[j] <= 0.)))
            return;
        const Real factor = fieldFactor / edge.length;
        const auto sg = [&](CarrierType carrier, const VectorXd& density,
                            const VectorXd& correction, const std::vector<Real>& fields) {
            const bool electron = carrier == CarrierType::Electron;
            // A prepared vector drive always uses the cell callback or the
            // contact electric field. Avoid two unused compensated log ratios.
            const Real field = elementPhuMob || !electricDriveCells_.empty() ? 0. :
                static_cast<Real>(std::abs(qfMobilityEnabled_ ? qfDrop(electron,i,j) : dpsi)) * factor;
            const std::function<Real(Index)> cellDrive = [&](Index cell) { return fields[cell]; };
            const auto* fieldSource = useVectorFields ? &cellDrive : nullptr;
            const detail::EdgeMobilityCarrierState mobilityState{
                n(i), n(j), p(i), p(j), &n, &p, nullptr, nullptr, fieldSource, false,
                electricDriveCells_.empty() ? nullptr : &electricDriveCells_};
            const Real mu = elementPhuMob ? cells.edge(*this, id, carrier) : compensatedSurfaceMobility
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
        incrementPerformanceCounter("compensated_population.avalanche_assemblies");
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
                localNi[k] = bands_.ni[i];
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
        const Real sourceVolume = elementPhuMob ? recombinationVol_[i] : srhVol_[i];
        const bool sourceNode = bands_.ni[i] > 0. && (!elementPhuMob || recombinationNodes_[i]);
        if (integralFermi && sourceNode && recombination_.srhEnabled()) {
            const Real splitting = holeFermi[i].statisticalPotential
                .added(electronFermi[i].statisticalPotential).hi;
            const auto srh = generalizedSrhCarrierState(electrons[i], holes[i], bands_.ni[i], bands_.Nc[i], bands_.Nv[i],
                splitting, Vt_, carrierStatisticsModel_);
            const Real doping = recombination_.srhDopingConcentration(doping_.donors(i), doping_.acceptors(i));
            const Real scale = sourceVolume * sourceFactor / continuityScale;
            term.electronRecombination = term.holeRecombination = scale *
                recombination_.srhRateGeneralizedFromExcessProduct(srh.excessProduct,
                    electrons[i], holes[i], bands_.ni[i], bands_.ni[i], srh.electronDegeneracy,
                    srh.holeDegeneracy, doping);
            if (transportJacobian) {
                const auto partial = recombination_.srhRateGeneralizedDerivativesFromExcessProduct(
                    srh.excessProduct, electrons[i], holes[i], bands_.ni[i], bands_.ni[i],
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
        } else if (!integralFermi && sourceNode && (recombination_.srhEnabled() ||
                   recombination_.augerEnabled() || !regionalSources_.empty())) {
            Real excess;
            if constexpr (binary64) {
                experimental::ExpansionProductSum product;
                product.addProduct({n[i], low[count+i]}, {p[i], low[2*count+i]});
                product.addProduct(-bands_.ni[i], bands_.ni[i]);
                excess = product.value();
            } else {
                const ArithmeticReal logExcess = sgPopulationLogRatio(n[i],bands_.ni[i]) +
                    sgPopulationLogRatio(p[i],bands_.ni[i]) +
                    (std::log1p(static_cast<ArithmeticReal>(en[i])) +
                     std::log1p(static_cast<ArithmeticReal>(hp[i])));
                excess = static_cast<Real>(static_cast<ArithmeticReal>(bands_.ni[i])*bands_.ni[i] * std::expm1(logExcess));
            }
            if (regionalSources_.empty() && !recombination_.augerEnabled()) {
                term.electronRecombination = term.holeRecombination =
                    recombination_.srhRateFromExcessProduct(excess,electrons[i],holes[i],bands_.ni[i],
                        recombination_.srhDopingConcentration(doping_.donors(i),doping_.acceptors(i))) *
                    sourceVolume * sourceFactor / continuityScale;
            } else {
                // Reduce the rates and their full derivatives with the same dual-volume shares.
                // Forming n*p-ni^2 again in binary64 would lose the low parts near equilibrium.
                const auto evaluateSource = [&](const RecombinationModel& model) {
                    const Real doping = model.srhDopingConcentration(doping_.donors(i), doping_.acceptors(i));
                    const Real rate = model.totalRateFromExcessProduct(
                        excess, electrons[i], holes[i], bands_.ni[i], doping);
                    if (!transportJacobian)
                        return std::array<Real, 3>{rate, 0., 0.};
                    const auto partial = model.totalRateDerivativesFromExcessProduct(
                        excess, electrons[i], holes[i], bands_.ni[i], doping);
                    return std::array<Real, 3>{rate,
                        partial.dRateDn + holes[i] * partial.dRateDExcess,
                        partial.dRateDp + electrons[i] * partial.dRateDExcess};
                };
                const auto source = regionalSources_.empty()
                    ? evaluateSource(recombination_) : regionalSources_.integrate<3>(i, evaluateSource);
                const Real scale = recombinationVol_[i] * sourceFactor / continuityScale;
                term.electronRecombination = term.holeRecombination = scale * source[0];
                if (transportJacobian) {
                    for (int row : {count+i, 2*count+i}) {
                        add(row, count+i, scale * source[1] * n[i]);
                        add(row, 2*count+i, scale * source[2] * p[i]);
                    }
                }
            }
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
            charge.addProduct(poissonVolumes_[i].electron, n[i]);
            charge.addProduct(-poissonVolumes_[i].hole, p[i]);
            charge.addProduct(-poissonVolumes_[i].dopant, doping_.netDoping(i));
            charge.addProduct(poissonVolumes_[i].electron, low[count+i]);
            charge.addProduct(-poissonVolumes_[i].hole, low[2*count+i]);
            poissonPair[i].addProduct(charge.parts(), constants::q * scaling_.chargeAreaFactor);
            poissonPair[i].add(-fixedInterfaceChargeRhs_[i]);
            result.residual[i] = poissonPair[i].value() / poissonScale;
        } else {
            const ArithmeticReal netDoping = doping_.netDopingForAssembly(i);
            const ArithmeticReal charge =
                (netDoping >= 0.
                    ? (static_cast<ArithmeticReal>(n[i])-netDoping)-p[i]
                    : n[i]-(static_cast<ArithmeticReal>(p[i])+netDoping)) * poissonVolumes_[i].dopant +
                static_cast<ArithmeticReal>(n[i]) * (poissonVolumes_[i].electron-poissonVolumes_[i].dopant) -
                static_cast<ArithmeticReal>(p[i]) * (poissonVolumes_[i].hole-poissonVolumes_[i].dopant) +
                static_cast<ArithmeticReal>(low[count+i])*poissonVolumes_[i].electron -
                static_cast<ArithmeticReal>(low[2*count+i])*poissonVolumes_[i].hole;
            result.residual[i] = static_cast<Real>((poisson[i] +
                constants::q*scaling_.chargeAreaFactor*charge-fixedInterfaceChargeRhs_[i])/poissonScale);
        }
        if (transportJacobian) {
            const Real scale = constants::q * scaling_.chargeAreaFactor / poissonScale;
            add(i,count+i,scale*poissonVolumes_[i].electron*n[i]);
            add(i,2*count+i,-scale*poissonVolumes_[i].hole*p[i]);
        }
        if (bands_.ni[i] <= 0.) {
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

} // namespace vela
