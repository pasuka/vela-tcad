#include "CoupledDDTransport.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/solver/SlotPopulationNumerics.h"
#include "vela/equation/AssemblerUtils.h"
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela {

using detail::populationDensityEtaSlope;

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
            if (bands_.ni[i]<=0.) {
                if (state.n[i]!=0. || state.p[i]!=0.)
                    throw std::domain_error("inactive population slots must be zero");
                continue;
            }
            if (!(state.n[i]>0.) || !(state.p[i]>0.))
                throw std::domain_error("positive population state required");
            const Real psi=state.psi[i]*potentialScale;
            if(usesBvMethodsOperator()) {
                state.phin[i]=electronQuasiFermiPotential(bands_.ni[i],bands_.Nc[i],psi,state.n[i],Vt_,carrierStatistics_)/potentialScale;
                state.phip[i]=holeQuasiFermiPotential(bands_.ni[i],bands_.Nv[i],psi,state.p[i],Vt_,carrierStatistics_)/potentialScale;
            } else {
                const long double electronWork=usesFermiDirac_
                    ? static_cast<long double>(slot_population::populationEtaAccurate(state.n[i],bands_.Nc[i],carrierStatisticsModel_))-std::log(static_cast<long double>(bands_.niElectron[i])/bands_.Nc[i])
                    : std::log(static_cast<long double>(state.n[i])/bands_.niElectron[i]);
                const long double holeWork=usesFermiDirac_
                    ? static_cast<long double>(slot_population::populationEtaAccurate(state.p[i],bands_.Nv[i],carrierStatisticsModel_))-std::log(static_cast<long double>(bands_.niHole[i])/bands_.Nv[i])
                    : std::log(static_cast<long double>(state.p[i])/bands_.niHole[i]);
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
        if(bands_.ni[i]<=0.) {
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
            const vela::ArithmeticReal ni = bands_.ni[i];
            s.phin_V[i] = static_cast<Real>((psi - quantum) - thermal * std::log(s.n[i] / ni));
            s.phip_V[i] = static_cast<Real>(psi + thermal * std::log(s.p[i] / ni));
            continue;
        }
        const Real electronPotential = electronQuantumPotentialConfig_.enabled
            ? electronTransportPotential(static_cast<Index>(i), s.psi_V[i]) : s.psi_V[i];
        s.phin_V[i]=electronQuasiFermiPotential(bands_.ni[i],bands_.Nc[i],electronPotential,s.n[i],Vt_,carrierStatistics_,
                                             fermiEta ? &(*fermiEta)[i] : nullptr);
        s.phip_V[i]=holeQuasiFermiPotential(bands_.ni[i],bands_.Nv[i],s.psi_V[i],s.p[i],Vt_,carrierStatistics_,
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
            return vela::electronDensity(usesBvMethodsOperator() ? bands_.ni[node] : bands_.niElectron[node],
                bands_.Nc[node], drop, 0.0, Vt_, carrierStatisticsModel_);
        return vela::holeDensity(usesBvMethodsOperator() ? bands_.ni[node] : bands_.niHole[node],
            bands_.Nv[node], drop, 0.0, Vt_, carrierStatisticsModel_);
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
    if (psi == bcs.psi.end() || !(bands_.ni[node] > 0.0))
        throw std::invalid_argument("Legacy population contacts require prescribed potential on a semiconductor");
    const Real scale = scaling_.enabled ? scaling_.V0 : 1.0;
    if (usesFermiDirac_) {
        // Use the potential relative to the imposed quasi-Fermi voltage.
        const Real potential = (psi->second - qf) * scale;
        return electron
            ? vela::electronDensity(bands_.ni[node], bands_.Nc[node], potential, 0.0, Vt_, carrierStatisticsModel_)
            : vela::holeDensity(bands_.ni[node], bands_.Nv[node], potential, 0.0, Vt_, carrierStatisticsModel_);
    }
    const Real eta = (psi->second - qf) * scale / Vt_;
    return bands_.ni[node] * std::exp(electron ? eta : -eta);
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
                                      bands_.Nc[node], carrierStatisticsModel_);
    for (const auto& [node, value] : bcs.phip)
        prescribed(2 * count + node) = vtScaled /
            populationDensityEtaSlope(legacyPopulationContactTarget(node, value, bcs, false),
                                      bands_.Nv[node], carrierStatisticsModel_);
    VectorXd fermiSlopes;
    if (usesFermiDirac_) {
        fermiSlopes.resize(2 * count);
        for (int i = 0; i < count; ++i) {
            if (bands_.ni[i] <= 0.0)
                continue;
            fermiSlopes(i) = bands_.Nc[i] * fermiDiracHalfDerivative(fermiEta(i), carrierStatisticsModel_);
            fermiSlopes(count + i) = bands_.Nv[i] * fermiDiracHalfDerivative(fermiEta(count + i), carrierStatisticsModel_);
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
            if (col < count || bands_.ni[col % count] <= 0.0) {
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

Real CoupledDDAssembler::electronTransportPotential(Index node, Real psi) const
{
    return electronTransport_.potential(psi, electronQuantumPotential_V_(node));
}

Real CoupledDDAssembler::electronDensityAt(Index node, Real psi, Real phin) const
{
    return electronTransport_.density(bands_.niElectron[node], bands_.Nc[node], psi,
                                      electronQuantumPotential_V_(node), phin, Vt_);
}

Real CoupledDDAssembler::electronDensityDerivativeEtaAt(Index node, Real psi, Real phin) const
{
    return electronTransport_.derivativeEta(bands_.niElectron[node], bands_.Nc[node], psi,
                                            electronQuantumPotential_V_(node), phin, Vt_);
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
        bands_.niElectron[node], bands_.Nc[node], psiRelative_V, phinIncrement_V, Vt_,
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
        bands_.niElectron[node], bands_.Nc[node], psiRelative_V, phinIncrement_V, Vt_,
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
    return recombination_.localRate({
        electronTransportDensity, electronSrhDensity, holeDensity, bands_.ni[node], bands_.Nc[node], bands_.Nv[node],
        quasiFermiSplitting_V, Vt_, carrierStatisticsModel_, srhElectronBandEdgeShiftAt(node),
        doping_.donors(node), doping_.acceptors(node)}, srhState, augerState);
}

VectorXd CoupledDDAssembler::electronDensity(const VectorXd& x) const
{
    if(authoritativeElectronDensity_.size())return authoritativeElectronDensity_;
    if (usesPopulationState()) {
        const int n=mesh_.numNodes();
        if(x.size()!=3*n || !x.allFinite())throw std::domain_error("invalid population state");
        VectorXd density=x.segment(n,n);
        for(int i=0;i<n;++i)if(bands_.ni[i]>0. ? !(density[i]>0.) : density[i]!=0.)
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
        for(int i=0;i<n;++i)if(bands_.ni[i]>0. ? !(density[i]>0.) : density[i]!=0.)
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
            bands_.niHole[node], bands_.Nv[node], psiRelative, phipIncrement, Vt_,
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
        dp(i) = holeDensityDerivativeEta(bands_.ni[i], bands_.Nv[i],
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
        const bool transportCarrierNode = bands_.ni[static_cast<Index>(i)] > 0.0;
        if (transportCarrierNode && (n(i) <= 0.0 || p(i) <= 0.0))
            return false;
    }
    return true;
}

} // namespace vela
