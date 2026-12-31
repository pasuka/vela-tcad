#include "CoupledDDTransport.h"
#include "vela/physics/FieldMobility.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/DrivingFields.h"
#include "vela/equation/TransportMobility.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vela {

using detail::applyFieldMobilityLimit;
using detail::referencedValueRelativeTo;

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
        prepared.surfaceApplies = mobilityConfig_.surface.appliesTo(mesh_.getRegion(cell.region_id).name);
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
    if (highFieldMobilityEnabled_ && !mobilityConfig_.regionTransport.empty())
        regionalEdgeFields_.resize(mesh_.numEdges());
    prepareBoxMasettiCells();
    const bool cacheMobility = !surfaceMobilityEnabled_ &&
        !isPhuMobModel(mobilityConfig_) && mobilityConfig_.model != "ialmob";
    // Compensated Boltzmann SG consumes the intrinsic-density drift even
    // when the ordinary PhuMob residual uses the general population path.
    const bool cacheIntrinsicDrift = bgnEnabled_ && (usesLegacyPopulationState() ||
        (usesPopulationState() && !usesFermiDirac_ &&
         mobilityConfig_.model == "phumob_field_lombardi" &&
         mobilityConfig_.edgeAveraging == "element_box_phumob"));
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
        if (cacheIntrinsicDrift && bands_.ni[edge.n0] > 0. && bands_.ni[edge.n1] > 0.) {
            if constexpr (compiledArithmeticPrecision == ArithmeticPrecision::Double) {
                const auto ratio = sgPopulationLogRatioCompensated(bands_.ni[edge.n1], bands_.ni[edge.n0]);
                kernel.populationIntrinsicLogRatio = ratio.hi;
                kernel.populationIntrinsicLogRatioTail = ratio.lo;
            } else {
                kernel.populationIntrinsicLogRatio = sgPopulationLogRatio(bands_.ni[edge.n1], bands_.ni[edge.n0]);
            }
        }
        if (usesFermiDirac_) {
            kernel.electronLogNiNc0 =
                std::log(bands_.niElectron[edge.n0] / bands_.Nc[edge.n0]);
            kernel.electronLogNiNc1 =
                std::log(bands_.niElectron[edge.n1] / bands_.Nc[edge.n1]);
            kernel.electronDriftOffset = Vt_ * std::log(
                (bands_.niElectron[edge.n1] / bands_.Nc[edge.n1]) /
                (bands_.niElectron[edge.n0] / bands_.Nc[edge.n0]));
            kernel.holeLogNiNv0 =
                std::log(bands_.niHole[edge.n0] / bands_.Nv[edge.n0]);
            kernel.holeLogNiNv1 =
                std::log(bands_.niHole[edge.n1] / bands_.Nv[edge.n1]);
            kernel.holeDriftOffset = Vt_ * std::log(
                (bands_.niHole[edge.n0] / bands_.Nv[edge.n0]) /
                (bands_.niHole[edge.n1] / bands_.Nv[edge.n1]));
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
                if (mobilityConfig_.hasRegionalMobility())
                    return {detail::regionalLowField(mesh_, cell, material, mobilityConfig_, doping, true),
                            detail::regionalLowField(mesh_, cell, material, mobilityConfig_, doping, false)};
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
                for (int k = 0; k < 2; ++k) {
                    if (!(values[k] > 0.0)) continue;
                    auto& samples = k == 0 ? kernel.electronLowFieldMobilities : kernel.holeLowFieldMobilities;
                    samples.push_back(values[k]);
                    if (!regionalEdgeFields_.empty())
                        regionalEdgeFields_[edgeId][k].push_back(detail::regionalField(
                            mesh_, cell.region_id, mobilityConfig_, k == 0));
                }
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

void CoupledDDAssembler::refreshIalMobility(
    const VectorXd& x, const VectorXd* electrons, const VectorXd* holes) const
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
        dp[i]=holeDensityDerivativeEta(bands_.niHole[i],bands_.Nv[i],psi[i]-holeQuasiFermiReferenceAt(i),qp[i],Vt_,carrierStatisticsModel_)/Vt_;
        qn[i]=referencedValueRelativeTo(electronQuasiFermiReferenceAt(i),qn[i],0.);
        qp[i]=referencedValueRelativeTo(holeQuasiFermiReferenceAt(i),qp[i],0.);
    }
    if (electrons && holes)
        updateIalTransportState(mobilityConfig_, mesh_, doping_, psi, *electrons, *holes, qn, qp, dn, dp);
    else
        updateIalTransportState(mobilityConfig_, mesh_, doping_, psi, electronDensity(x), holeDensity(x), qn, qp, dn, dp);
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
        electron0, electron1, hole0, hole1, electrons, holes, phin, phip, cellHighField,
        false, electricDriveCells_.empty() ? nullptr : &electricDriveCells_};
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

    Real sum = 0.0;
    for (std::size_t k = 0; k < lowFieldMobilities.size(); ++k) {
        const Real lowField = lowFieldMobilities[k];
        const auto* field = highFieldMobilityEnabled_
            ? sampleField(edgeId, carrier == CarrierType::Electron, k) : nullptr;
        sum += field ? applyFieldMobilityLimit(lowField, drivingField, *field) : lowField;
    }
    return sum / static_cast<Real>(lowFieldMobilities.size());
}

} // namespace vela
