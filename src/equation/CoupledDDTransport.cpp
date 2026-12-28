#include "CoupledDDTransport.h"
#include "vela/core/PerformanceProfiler.h"
#include "vela/equation/EdgeAvalanche.h"
#include <cmath>
#include <stdexcept>

namespace vela {

using detail::referencedValueRelativeTo;
using detail::referencedDifference;

CoupledDDAssembler::AvalancheFields::AvalancheFields(
    const CoupledDDAssembler& dd, bool enabled, const VectorXd& psi, const VectorXd& phin,
    const VectorXd& phip, const VectorXd& n, const VectorXd& p, Real fieldFactor, bool needElectric)
{
    const auto& config = dd.impactIonizationConfig_;
    edgeCurrent = enabled && detail::usesEdgeCurrentAvalancheSource(config);
    triangle = edgeCurrent && detail::usesTriangleGssAvalancheSource(config);
    element = edgeCurrent && detail::usesElementLocalAvalancheSource(config);
    quasiFermi = detail::usesQuasiFermiAvalancheDrivingForce(config);
    // Edge-current sources compute their own drives. Keep the independent
    // electric field request for Jacobian terms such as band-to-band tunneling.
    const bool nodal = enabled && !edgeCurrent;
    if (nodal || needElectric)
        electric = detail::computeNodeElectricFields(psi, dd.mesh_, fieldFactor);
    if (nodal && quasiFermi) {
        electronQf = detail::computeElectronAvalancheNodeQuasiFermiDrivingFields(
            config, dd.mesh_, dd.nodeCells_, psi, phin, n, dd.bands_.ni, dd.Vt_, fieldFactor);
        holeQf = detail::computeHoleAvalancheNodeQuasiFermiDrivingFields(
            config, dd.mesh_, dd.nodeCells_, psi, phip, p, dd.bands_.ni, dd.Vt_, fieldFactor);
    }
}

CoupledDDAssembler::TransportState::TransportState(
    const CoupledDDAssembler& owner, const VectorXd& state, const VectorXd& x,
    const CoupledDDFeedbackStateSubstitution* substitution)
    : dd(owner),
      potentialScale(dd.scaling_.enabled ? dd.scaling_.V0 : 1.0),
      fieldFactor(dd.scaling_.enabled ? dd.scaling_.fieldFromCoordinateDeltaFactor : 1.0),
      n(dd.electronDensity(state)), p(dd.holeDensity(state)),
      psi(x.segment(dd.psiOffset(), n.size()) * potentialScale),
      phinIncrement(x.segment(dd.phinOffset(), n.size()) * potentialScale),
      phipIncrement(x.segment(dd.phipOffset(), n.size()) * potentialScale),
      phin(n.size()), phip(n.size()),
      electronDrive([this](Index cell) { return electronCellFields[cell]; }),
      holeDrive([this](Index cell) { return holeCellFields[cell]; })
{
    // IAL consumes the live, unmodified state, even in a frozen-density probe.
    if (&state == &x)
        dd.refreshIalMobility(x, &n, &p);
    else
        dd.refreshIalMobility(x);
    const int N = static_cast<int>(n.size());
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

    if (dd.surfaceMobilityEnabled_)
        detail::updateSurfaceMobilityCellGeometry(
            dd.mobilityConfig_, dd.mesh_, dd.edgeCells_, psi,
            dd.mobilityConfig_.surface.coordinateFieldFactor, &dd.cellMaterials_);

    for (int i = 0; i < N; ++i) {
        phin(i) = referencedValueRelativeTo(dd.electronQuasiFermiReferenceAt(i), phinIncrement(i), 0.);
        phip(i) = referencedValueRelativeTo(dd.holeQuasiFermiReferenceAt(i), phipIncrement(i), 0.);
    }
    const bool replaceN = substitution && substitution->replaceElectronQuasiFermi;
    const bool replaceP = substitution && substitution->replaceHoleQuasiFermi;
    substitutedQf = replaceN || replaceP;
    if (replaceN) {
        validateSubstitutionVector(substitution->electronQuasiFermi_V, "electron quasi-Fermi potential", false);
        phin = substitution->electronQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phinIncrement(i) = phin(i) - dd.electronQuasiFermiReferenceAt(i);
    }
    if (replaceP) {
        validateSubstitutionVector(substitution->holeQuasiFermi_V, "hole quasi-Fermi potential", false);
        phip = substitution->holeQuasiFermi_V;
        for (int i = 0; i < N; ++i)
            phipIncrement(i) = phip(i) - dd.holeQuasiFermiReferenceAt(i);
    }

    if (dd.vectorQfMobilityEnabled_) {
        const auto cellFields = [&](bool replaced, const VectorXd& physical, int offset, auto reference) {
            const auto* projectionConfig = dd.mobilityConfig_.projectionFor(offset == dd.phinOffset());
            if (replaced)
                return detail::cellHighFieldMagnitudes(detail::computeCellScalarGradientCache(
                    dd.mesh_, [&](Index i) { return physical(i); }), fieldFactor, projectionConfig);
            // Keep the packed increment in the configured arithmetic precision.
            return detail::cellReferencedHighFieldMagnitudes(dd.mesh_, reference,
                [&](Index i) { return static_cast<ArithmeticReal>(x(offset + i)) * potentialScale; },
                fieldFactor, projectionConfig);
        };
        electronCellFields = cellFields(replaceN, phin, dd.phinOffset(),
            [&](Index i) { return dd.electronQuasiFermiReferenceAt(i); });
        holeCellFields = cellFields(replaceP, phip, dd.phipOffset(),
            [&](Index i) { return dd.holeQuasiFermiReferenceAt(i); });
    }
    if (dd.mobilityConfig_.useElectricFieldAtGradQfContacts())
        contactFields = detail::contactCellElectricFieldEdgeMagnitudesForMobility(
            dd.mobilityConfig_, dd.mesh_, dd.edgeCells_, dd.cellMaterials_, psi, fieldFactor);
}

void CoupledDDAssembler::TransportState::PhuMobCells::prepare(const CoupledDDAssembler& dd,
    const VectorXd& n, const VectorXd& p, const VectorXd& psi, const VectorXd& phin, const VectorXd& phip,
    bool withDerivatives)
{
    if (dd.mobilityConfig_.edgeAveraging != "element_box_phumob")
        return;
    // The arithmetic of each vertex average is independent of the edge.
    // Finish both tables before workers read them. Perturbed Jacobian
    // evaluations and frozen mobility probes never see this storage.
    ScopedPerformanceTimer timer("dd.prepare_phumob_cells");
    detail::EdgeMobilityCarrierState state;
    state.electrons = &n;
    state.holes = &p;
    state.phin = &phin;
    state.phip = &phip;
    for (auto carrier : {CarrierType::Electron, CarrierType::Hole}) {
        const auto index = carrier == CarrierType::Electron ? 0 : 1;
        auto& table = values[index];
        table.resize(dd.mesh_.numCells());
        detail::PhuMobNodeTable scratch;
        auto& samples = withDerivatives ? tangents[index] : scratch;
        samples.samples.resize(dd.mesh_.numNodes());
        if (withDerivatives)
            samples.slopes.resize(dd.mesh_.numNodes());
        for (Index id = 0; id < dd.mesh_.numCells(); ++id) {
            const auto& mat = dd.cellMaterials_[id];
            if (mat.ni <= 0. && mat.mun <= 0. && mat.mup <= 0.)
                continue;
            table[id] = detail::elementBoxCellMobility(dd.mesh_, dd.doping_, *dd.mobility_,
                mat, id, carrier, &dd.mobilityConfig_, &state, &psi, nullptr, &samples);
        }
    }
}

Real CoupledDDAssembler::TransportState::PhuMobCells::edge(
    const CoupledDDAssembler& dd, Index id, CarrierType carrier) const
{
    const auto& table = values[carrier == CarrierType::Electron ? 0 : 1];
    return detail::elementBoxEdgeMobility(dd.edgeCells_, dd.mesh_, dd.doping_, *dd.mobility_,
        dd.cellMaterials_, id, carrier, dd.mobilityConfig_, nullptr, nullptr, &table);
}

CoupledDDAssembler::TransportState::EdgeValues
CoupledDDAssembler::TransportState::edge(Index id) const
{
    const auto& edge = dd.mesh_.getEdge(id);
    const Index i = edge.n0, j = edge.n1;
    const Real refN = dd.electronQuasiFermiReferenceAt(i);
    const Real refP = dd.holeQuasiFermiReferenceAt(i);
    const Real psiN0 = dd.electronTransportPotential(i, psi(i));
    const Real psiN1 = dd.electronTransportPotential(j, psi(j));
    const SGPair qn{phinIncrement(i), referencedValueRelativeTo(
        dd.electronQuasiFermiReferenceAt(j), phinIncrement(j), refN)};
    const SGPair qp{phipIncrement(i), referencedValueRelativeTo(
        dd.holeQuasiFermiReferenceAt(j), phipIncrement(j), refP)};
    const Real drop = psi(j) - psi(i);
    const Real field = std::abs(drop / edge.length) * fieldFactor;
    const auto drive = [&](SGPair qf) {
        return detail::mobilityHighFieldDrivingField(dd.mobilityConfig_, id,
            std::abs((qf.right - qf.left) / edge.length) * fieldFactor, field, contactFields);
    };
    return {{psi(i), psi(j)}, {psiN0 - refN, psiN1 - refN}, {psi(i) - refP, psi(j) - refP},
            qn, qp, psiN1 - psiN0, drop, field, drive(qn), drive(qp)};
}

Real CoupledDDAssembler::TransportState::mobility(Index id, CarrierType carrier,
    const EdgeValues& values, MobilityEvaluation evaluation) const
{
    const auto& edge = dd.mesh_.getEdge(id);
    const Index i = edge.n0, j = edge.n1;
    const bool electron = carrier == CarrierType::Electron;
    const Real drive = electron ? values.electronDrive : values.holeDrive;
    const auto* cell = dd.vectorQfMobilityEnabled_ ? (electron ? &electronDrive : &holeDrive) : nullptr;
    if (evaluation == MobilityEvaluation::Assembly && phuMobCells.ready())
        return phuMobCells.edge(dd, id, carrier);
    if (evaluation == MobilityEvaluation::Assembly)
        return dd.cachedEdgeMobility(id, carrier, drive, &psi, n(i), n(j), p(i), p(j),
                                     &n, &p, &phin, &phip, cell);
    // Preserve the independent full model evaluation in the edge probe.
    const detail::EdgeMobilityCarrierState input{n(i), n(j), p(i), p(j), &n, &p, &phin, &phip, cell};
    return detail::edgeMobility(dd.edgeCells_, dd.mesh_, dd.doping_, *dd.mobility_,
        dd.cellMaterials_, id, carrier, drive, &dd.mobilityConfig_, &psi, &input);
}

Real CoupledDDAssembler::TransportState::recombination(Index i) const
{
    const Real ref = dd.electronQuasiFermiReferenceAt(i);
    const Real splitting = substitutedQf ? phip(i) - phin(i)
        : referencedDifference(ref, phinIncrement(i), dd.holeQuasiFermiReferenceAt(i), phipIncrement(i));
    const Real srh = dd.usesSentaurusDefaultSrhDensityCoupling()
        ? dd.electronSrhDensityAt(i, psi(i) - ref, phinIncrement(i)) : n(i);
    return dd.nodeRecombinationRate(i, n(i), srh, p(i), splitting);
}

Real CoupledDDAssembler::TransportState::avalanche(Index i, const AvalancheFields& fields) const
{
    return detail::impactIonizationGenerationRate(
        dd.impactIonizationConfig_, *dd.impactIonization_, dd.mobilityConfig_, *dd.mobility_,
        dd.nodeCells_, dd.mesh_, dd.doping_, dd.cellMaterials_, i,
        fields.electric[i], fields.electron()[i], fields.hole()[i], n(i), p(i));
}

} // namespace vela
