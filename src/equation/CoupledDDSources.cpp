#include "CoupledDDTransport.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/equation/LegacyPopulationRuntime.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/core/PhysicalConstants.h"
#include <boost/multiprecision/cpp_dec_float.hpp>
#include "vela/equation/ElementAvalanche.h"
#include "vela/numerics/FiniteDifference.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <bit>
#include <cmath>
#include <stdexcept>

namespace vela {

using detail::referencedDifference;
using detail::referencedValueRelativeTo;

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
    if (regionalSources_.empty())
        return localRecombinationDifferential(recombination_, i, x, nValue, pValue, populationColumns);
    const auto terms = regionalSources_.integrate<4>(i, [&](const auto& law) {
        const auto local = localRecombinationDifferential(law, i, x, nValue, pValue, populationColumns);
        return std::array{local.rate, local.derivative[0], local.derivative[1], local.derivative[2]};
    });
    NodeRecombinationDifferential total;
    total.rate = terms[0];
    for (int k = 0; k < 3; ++k) total.derivative[k] = terms[k + 1];
    return total;
}

CoupledDDAssembler::NodeRecombinationDifferential
CoupledDDAssembler::localRecombinationDifferential(
    const RecombinationModel& model, Index i, const VectorXd& x, Real nValue,
    Real pValue, bool populationColumns) const
{
    NodeRecombinationDifferential result;
    if (!recombinationNodes_[i]) return result;
    const Real ni=bands_.ni[i];
    if (ni<=0. || (!model.srhEnabled() && !model.augerEnabled())) return result;
    const Real potentialScale=scaling_.enabled?scaling_.V0:1.;
    const Real electronReference=electronQuasiFermiReferenceAt(i),holeReference=holeQuasiFermiReferenceAt(i);
    const Real electronIncrement=x(phinOffset()+i)*potentialScale,holeIncrement=x(phipOffset()+i)*potentialScale;
    const Real psiRelativeN=x(psiOffset()+i)*potentialScale-electronReference;
    const Real psiRelativeP=x(psiOffset()+i)*potentialScale-holeReference;
    const Real dnDeta=electronDensityDerivativeEtaAt(i,psiRelativeN,electronIncrement);
    const Real dpDeta=holeDensityDerivativeEta(bands_.niHole[i],bands_.Nv[i],psiRelativeP,holeIncrement,Vt_,carrierStatisticsModel_);
    const Real dni_dpsi=dnDeta/Vt_,dni_dphin=-dnDeta/Vt_,dpi_dpsi=-dpDeta/Vt_,dpi_dphip=dpDeta/Vt_;
    const Real dPhi = referencedDifference(
        electronReference, electronIncrement,
        holeReference, holeIncrement);
    const Real nSrh = electronSrhDensityAt(
        i, psiRelativeN, electronIncrement);
    const Real dnSrhDeta = electronSrhDensityDerivativeEtaAt(
        i, psiRelativeN, electronIncrement);
    const Real dopingConcentration =
        model.srhDopingConcentration(
            doping_.donors(i), doping_.acceptors(i));

    const GeneralizedSrhCarrierState srhState =
        generalizedSrhCarrierState(
            nSrh, pValue, ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_,
            carrierStatisticsModel_);
    const GeneralizedSrhCarrierState augerState =
        std::bit_cast<std::uint64_t>(nSrh) ==
            std::bit_cast<std::uint64_t>(nValue)
        ? srhState : generalizedSrhCarrierState(
            nValue, pValue, ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_,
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
        model.srhRateGeneralizedDerivativesFromExcessProduct(
            srhState.excessProduct, nSrh, pValue, ni, ni,
            srhState.electronDegeneracy,
            srhState.holeDegeneracy,
            dopingConcentration);
    const auto classicalAuger=classicalAugerProduct(nValue,pValue,ni);
    const Real augerExcessProduct =
        model.usesClassicalAugerExcessProduct()
        ? classicalAuger.value
        : augerState.excessProduct;
    const auto augerDerivatives =
        model.augerRateDerivativesFromExcessProduct(
            augerExcessProduct, nValue, pValue);
    const Real recombinationRate = model.localRate({
        nValue, nSrh, pValue, ni, bands_.Nc[i], bands_.Nv[i], dPhi, Vt_, carrierStatisticsModel_,
        srhElectronBandEdgeShiftAt(i), doping_.donors(i), doping_.acceptors(i)}, &srhState, &augerState);
    if (populationColumns) {
        // Fixed Boltzmann band parameters and no quantum correction:
        // d(np-ni^2)/dn=p and d(np-ni^2)/dp=n.
        const Real srhProductN=pValue*(nSrh/nValue);
        const Real augerProductN=model.usesClassicalAugerExcessProduct()
            ? classicalAuger.dN : pValue;
        const Real augerProductP=model.usesClassicalAugerExcessProduct()
            ? classicalAuger.dP : nValue;
        if (model.srhEnabled()) {
            result.derivative[1]=srhDerivatives.dRateDn*(nSrh/nValue)+
                srhDerivatives.dRateDExcess*srhProductN;
            result.derivative[2]=srhDerivatives.dRateDp+srhDerivatives.dRateDExcess*nSrh;
        }
        if (model.augerEnabled()) {
            result.derivative[1]+=augerDerivatives.dRateDn+augerDerivatives.dRateDExcess*augerProductN;
            result.derivative[2]+=augerDerivatives.dRateDp+augerDerivatives.dRateDExcess*augerProductP;
        }
        result.rate=recombinationRate;
        return result;
    }
    for (int k = 0; k < 3; ++k) {
        Real derivative = 0.0;
        if (model.srhEnabled()) {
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
        if (model.augerEnabled()) {
            const Real dExcess =
                model.usesClassicalAugerExcessProduct()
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
            localIntrinsicDensity[localNode] = bands_.ni[node];
            localElectronDensity[localNode] =
                detail::Tri3LocalForwardDual(bands_.niElectron[node]) * detail::localAdLimitedExp(
                    (localPsi[localNode] - localPhin[localNode]) /
                    detail::Tri3LocalForwardDual(Vt_));
            localHoleDensity[localNode] =
                detail::Tri3LocalForwardDual(bands_.niHole[node]) * detail::localAdLimitedExp(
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
            localIntrinsicDensity[localNode] = bands_.ni[node];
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
    const auto& volumes = poissonVolumes_[node];
    return (volumes.holeCharge(dpDpsi) + volumes.electronCharge(dnDpsi)) * chargeAreaFactor;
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
        const Real dpDeta = holeDensityDerivativeEta(bands_.ni[row], bands_.Nv[row],
            psi(row) - holeQuasiFermiReferenceAt(row), x(phipOffset() + row) * potentialScale,
            Vt_, carrierStatisticsModel_);
        add(row, row, poissonChargePotentialDerivative(row, dnDeta / Vt_, -(dpDeta / Vt_)));
    }
    return block;
}

} // namespace vela
