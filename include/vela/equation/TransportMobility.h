#pragma once

#include "vela/equation/SurfaceFields.h"
#include "vela/equation/DrivingFields.h"
#include "vela/equation/IalTransport.h"
#include "vela/physics/DopingModel.h"
#include "vela/physics/FieldMobility.h"
#include "vela/physics/ElementLombardi.h"
#include "vela/physics/PreparedElementLombardi.h"
#include <bit>
#include <cstdint>
#include <optional>

namespace vela::detail {

inline void validateElementBoxMobilityContext(const DeviceMesh& mesh,
    const MobilityModelConfig& mobility,const RegionResolvedInterfaceAssemblyConfig& assembly)
{
    if (mobility.edgeAveraging == "legacy" || mobility.edgeAveraging == "auto")
        return;
    const bool modelSupported =
        (mobility.edgeAveraging=="element_box" && (mobility.model=="constant" || mobility.model=="masetti")) ||
        (mobility.edgeAveraging=="element_box_phumob" && mobility.model=="phumob") ||
        (mobility.edgeAveraging == "element_box_masetti" && mobility.model == "masetti_field_lombardi") ||
        usesElementDistanceLombardi(mobility) || usesMasettiElementHighField(mobility);
    if(!modelSupported ||
       mobility.dopingConcentrationBasis!="total_impurity" ||
       assembly.transportEdgeGeometry!="element_box" ||
       mesh.poissonPermittivityPolicy()!=BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Box mobility requires a supported mobility profile, nodal total_impurity, element_box transport, and cell_material geometry.");
    if(usesElementDistanceLombardi(mobility) && (!mobility.surface.surfaceRegion.empty() || !mobility.surface.surfaceInterface.empty()))
        throw std::invalid_argument("Element Lombardi custom interface selectors are not qualified");
}


inline Real cellAverageTotalImpurity(const DeviceMesh& mesh,
                                     const DopingModel& doping,
                                     Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return 0.0;
    Real sum = 0.0;
    for (Index nodeId : cell.node_ids)
        sum += doping.totalImpurity(nodeId);
    return sum / static_cast<Real>(cell.node_ids.size());
}

inline Real edgeMobilityDopingConcentration(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    const Edge& edge,
    Index cellId,
    const MobilityModelConfig* config)
{
    const std::string_view basis = config != nullptr
        ? std::string_view(config->dopingConcentrationBasis)
        : "net_doping";
    if (basis == "total_impurity") {
        return 0.5 * (doping.totalImpurity(edge.n0) +
                      doping.totalImpurity(edge.n1));
    }
    if (basis == "cell_reconstructed_total_impurity")
        return cellAverageTotalImpurity(mesh, doping, cellId);
    return 0.5 * (doping.netDoping(edge.n0) + doping.netDoping(edge.n1));
}

inline Real nodeMobilityDopingConcentration(
    const DeviceMesh& mesh,
    const DopingModel& doping,
    Index nodeId,
    Index cellId,
    const MobilityModelConfig* config)
{
    const std::string_view basis = config != nullptr
        ? std::string_view(config->dopingConcentrationBasis)
        : "net_doping";
    if (basis == "total_impurity")
        return doping.totalImpurity(nodeId);
    if (basis == "cell_reconstructed_total_impurity")
        return cellAverageTotalImpurity(mesh, doping, cellId);
    return doping.netDoping(nodeId);
}

/** Endpoint carrier populations used by state-dependent edge mobility. */
struct EdgeMobilityCarrierState {
    Real electron0 = 0.0;
    Real electron1 = 0.0;
    Real hole0 = 0.0;
    Real hole1 = 0.0;
    // Full live nodal populations are required by the cell-average candidate.
    const VectorXd* electrons = nullptr;
    const VectorXd* holes = nullptr;
    const VectorXd* phin = nullptr;
    const VectorXd* phip = nullptr;
    // Explicit cell fields preserve split/compensated and perturbed operands
    // that cannot be represented by a rounded global quasi-Fermi vector.
    const std::function<Real(Index)>* cellHighField = nullptr;
    bool overrideCellHighField = false;
    const std::vector<bool>* electricDriveCells = nullptr;
};

template <class ValueAt>
inline Real localHighFieldMagnitude(const DeviceMesh& mesh, const Cell& cell,
                                    ValueAt&& valueAt, Real fieldFactor,
                                    const MobilityModelConfig* projectionConfig = nullptr)
{
    bool valid = false;
    Real area = 0.;
    const Point2 gradient = cellScalarGradient(mesh, cell, std::forward<ValueAt>(valueAt), valid, area);
    if (!valid)
        throw std::invalid_argument("Cell-local high-field mobility requires a nondegenerate triangle.");
    return mobilityGradient(gradient, cell.id, projectionConfig).norm() * fieldFactor;
}

inline bool usesHighFieldMobility(const MobilityModelConfig& config)
{
    return config.model == "constant_field" ||
           config.model == "constant_field_lombardi" ||
           config.model == "caughey_thomas_field" ||
           config.model == "masetti_field" ||
           config.model == "caughey_thomas_field_surface" ||
           config.model == "masetti_field_surface" ||
           config.model == "masetti_field_lombardi" ||
           config.model == "ialmob_field" || config.model == "phumob_field" ||
           config.model == "phumob_field_lombardi";
}

inline Real cellHighFieldDrive(const MobilityModelConfig& config,
                               const DeviceMesh& mesh, const Cell& cell,
                               CarrierType carrier, Real edgeDrive,
                               const EdgeMobilityCarrierState* state,
                               const VectorXd* psi = nullptr)
{
    if (state && state->overrideCellHighField)
        return edgeDrive;
    const auto* prepared = state ? state->electricDriveCells : nullptr;
    if (!prepared && (!config.usesCellLocalHighField() || !usesHighFieldMobility(config)))
        return edgeDrive;
    if (psi && (prepared ? (*prepared)[cell.id] :
                config.useElectricFieldAtGradQfContacts() && cellTouchesContact(mesh, cell)))
        return localHighFieldMagnitude(mesh, cell, [&](Index node) {
            return (*psi)(static_cast<Eigen::Index>(node));
        }, config.surface.coordinateFieldFactor);
    if (state && state->cellHighField)
        return (*state->cellHighField)(cell.id);
    const VectorXd* quasiFermi = state
        ? (carrier == CarrierType::Electron ? state->phin : state->phip) : nullptr;
    if (!quasiFermi || quasiFermi->size() != static_cast<Eigen::Index>(mesh.numNodes()))
        throw std::invalid_argument("Cell-local high-field mobility requires nodal quasi-Fermi potentials.");
    return localHighFieldMagnitude(mesh, cell, [&](Index node) {
        return (*quasiFermi)(static_cast<Eigen::Index>(node));
    }, config.surface.coordinateFieldFactor, config.projectionFor(carrier == CarrierType::Electron));
}

// Derivatives of the plain PhuMob legacy endpoint average. Geometry weights
// and field/surface limits belong to different constitutive policies.
inline PhuMobLogDensityDerivatives edgePhuMobLogDensityDerivatives(
    const std::vector<std::vector<Index>>& edgeCells, const DeviceMesh& mesh,
    const DopingModel& doping, const std::vector<Material>& cellMaterials,
    Index edgeId, CarrierType carrier, const MobilityModelConfig& config,
    const EdgeMobilityCarrierState& populations)
{
    const auto& edge = mesh.getEdge(edgeId);
    PhuMobScalarState state{
        0.5 * (doping.donors(edge.n0) + doping.donors(edge.n1)),
        0.5 * (doping.acceptors(edge.n0) + doping.acceptors(edge.n1)),
        0.5 * (populations.electron0 + populations.electron1),
        0.5 * (populations.hole0 + populations.hole1), 300.0};
    PhuMobLogDensityDerivatives result;
    std::size_t count = 0;
    for (Index cell : edgeCells[edgeId]) {
        const auto& material = cellMaterials.at(cell);
        if ((carrier == CarrierType::Electron ? material.mun : material.mup) <= 0.0)
            continue;
        state.temperature_K = material.temperature_K.value_or(300.0);
        const auto value = evaluatePhuMobLogDensityDerivatives(carrier, state, config.phuMob);
        result.electrons += value.electrons;
        result.holes += value.holes;
        ++count;
    }
    if (count) { result.electrons /= count; result.holes /= count; }
    return result;
}

// Scratch owned by a single assembly, one table per carrier. The same node
// may belong to cells at different temperatures. Never reuse its field limit.
struct PhuMobNodeSample {
    Real temperature = std::numeric_limits<Real>::quiet_NaN();
    Real mobility = 0.;
};

struct PhuMobNodeTable {
    std::vector<PhuMobNodeSample> samples;
    std::vector<PhuMobLogDensityDerivatives> slopes;
    std::vector<PreparedElementLombardi> lombardi;

    void resize(Index count, const MobilityModelConfig& config, bool derivatives = false) {
        samples.resize(count);
        if (derivatives) slopes.resize(count);
        if (usesElementDistanceLombardi(config)) lombardi.resize(count);
    }
};

/// Return vertex-weighted mobility in one transport triangle.
inline Real elementBoxCellMobility(const DeviceMesh& mesh,const DopingModel& doping,
    const MobilityModel& mobility,const Material& material,Index cid,CarrierType carrier,
    const MobilityModelConfig* config=nullptr,const EdgeMobilityCarrierState* populations=nullptr,
    const VectorXd* psi=nullptr, Real* masettiFieldDerivative=nullptr,
    PhuMobNodeTable* nodes=nullptr)
{
    if (config && std::find(config->constantMaterials.begin(), config->constantMaterials.end(), material.name)
            != config->constantMaterials.end())
        return carrier == CarrierType::Electron ? material.mun : material.mup;
    const bool phumob=config && config->edgeAveraging=="element_box_phumob";
    if(phumob && (!populations || !populations->electrons || !populations->holes ||
        populations->electrons->size()!=mesh.numNodes() || populations->holes->size()!=mesh.numNodes()))
        throw std::invalid_argument("element_box_phumob requires complete live nodal electron and hole densities.");
    const auto measures=cellBoxNodeMeasures(mesh,cid);const auto& cell=mesh.getCell(cid);
    if (config && usesMasettiElementHighField(*config)) {
        if (!psi || !populations)
            throw std::invalid_argument("Element Masetti high field requires live potential and carrier quasi-Fermi fields.");
        const auto drive = elementHighFieldDrive(*config, mesh, cid, *psi,
            carrier == CarrierType::Electron ? populations->phin : populations->phip);
        const auto& params = carrier == CarrierType::Electron ? config->electronField : config->holeField;
        ArithmeticReal weightedDerivative = 0.0;
        const auto value = tri3VertexAverage<ArithmeticReal, ArithmeticReal>(measures, [&](std::size_t k) {
            const Real impurity = doping.totalImpurity(cell.node_ids[k]);
            const auto evaluate = [&](Real field) {
                return carrier == CarrierType::Electron
                    ? mobility.electronMobility(material, impurity, 0.0, 0.0, field)
                    : mobility.holeMobility(material, impurity, 0.0, 0.0, field);
            };
            const Real limited = evaluate(drive.field);
            if (masettiFieldDerivative && drive.field > 0.0 && limited > 0.0) {
                const Real power = std::pow(evaluate(0.0) * drive.field / params.saturationVelocity,
                                            params.beta);
                const Real fraction = power <= 1.0 ? power / (1.0 + power) : 1.0 / (1.0 + 1.0 / power);
                weightedDerivative -= static_cast<ArithmeticReal>(measures[k]) *
                    limited * fraction / drive.field;
            }
            return limited;
        });
        if (masettiFieldDerivative) {
            const ArithmeticReal volume = static_cast<ArithmeticReal>(measures[0]) + measures[1] + measures[2];
            *masettiFieldDerivative = volume > 0 ? static_cast<Real>(weightedDerivative / volume) : 0.0;
        }
        return static_cast<Real>(value);
    }
    const bool electron = carrier == CarrierType::Electron;
    const bool surface = config && usesElementDistanceLombardi(*config);
    const bool highField = config && usesElementHighField(*config);
    if (surface && (!psi || config->surface.nodeDistances.size() != mesh.numNodes()))
        throw std::invalid_argument("Element Lombardi requires live potential and vertex distances");
    const Real temperature = material.temperature_K.value_or(300.);
    const Real normal = surface ? liveSurfaceNormalFieldForCell(*config, mesh, *psi, cid) : 0.;
    LombardiCellPowers powers;
    // Interface interpolation can depend on the individual vertex population.
    const Real reference = highField ? config->interfaceHfsRefDensity(carrier) : 0.;
    const bool vertexDrive = reference > 0. && !config->usesInterfaceParallelHighField();
    const auto* qf = highField ? (electron ? populations->phin : populations->phip) : nullptr;
    const Real commonDrive = highField && !vertexDrive
        ? elementHighFieldDrive(*config, mesh, cid, *psi, qf).field : 0.;
    return static_cast<Real>(tri3VertexAverage<ArithmeticReal, ArithmeticReal>(measures, [&](std::size_t k) {
        const Index node=cell.node_ids[k];
        const Real impurity=doping.totalImpurity(node);
        auto* prepared = surface && nodes && !nodes->lombardi.empty() ? &nodes->lombardi[node] : nullptr;
        const auto baseMobility = [&]() -> Real {
            if (!phumob)
                return carrier == CarrierType::Electron
                    ? mobility.electronMobility(material, impurity, 0., 0.)
                    : mobility.holeMobility(material, impurity, 0., 0.);
            if ((carrier == CarrierType::Electron ? material.mun : material.mup) <= 0.)
                return 0.;
            auto* sample = nodes ? &nodes->samples[node] : nullptr;
            if (sample && sample->temperature == temperature)
                return sample->mobility;
            if (prepared)
                *prepared = prepareElementLombardi(config->surface.nodeDistances[node], impurity,
                    temperature, electron ? config->electronLombardi : config->holeLombardi, *config);
            const PhuMobScalarState state{doping.donors(node), doping.acceptors(node),
                (*populations->electrons)(node), (*populations->holes)(node), temperature};
            if (nodes && !nodes->slopes.empty()) {
                const auto value = evaluatePhuMobWithLogDensityDerivatives(carrier, state, config->phuMob);
                nodes->slopes[node] = value.slopes;
                *sample = {temperature, value.mobility};
                return value.mobility;
            }
            const Real value = evaluatePhuMobScalar(carrier, state, config->phuMob).mobility;
            if (sample)
                *sample = {temperature, value};
            return value;
        };
        Real mu = baseMobility();
        if (surface) {
            const auto& params = electron ? config->electronLombardi : config->holeLombardi;
            mu = prepared
                ? evaluatePreparedElementLombardi(mu, normal, *prepared, params, *config, &powers, electron).mobility
                : evaluateElementLombardi(mu, normal, config->surface.nodeDistances[node],
                    impurity, temperature, params, *config).mobility;
        }
        if (highField) {
            const Real drive = vertexDrive ? elementHighFieldDrive(*config, mesh, cid, *psi, qf,
                (*(electron ? populations->electrons : populations->holes))(node), reference).field : commonDrive;
            mu = static_cast<Real>(elementCanali(static_cast<ArithmeticReal>(mu),
                static_cast<ArithmeticReal>(drive), electron ? config->electronField : config->holeField,
                config->elementHighFieldCutoff()));
        }
        return mu;
    }));
}

inline Real elementBoxEdgeMobility(const std::vector<std::vector<Index>>& edgeCells,
    const DeviceMesh& mesh,const DopingModel& doping,const MobilityModel& mobility,
    const std::vector<Material>& cellMaterials,Index edgeId,CarrierType carrier,
    const MobilityModelConfig& config,const EdgeMobilityCarrierState* populations=nullptr,const VectorXd* psi=nullptr,
    const std::vector<Real>* cellValues=nullptr)
{
    const bool supported=usesElementDistanceLombardi(config) || (config.edgeAveraging=="element_box_phumob" && config.model=="phumob") ||
        (config.edgeAveraging=="element_box" && (config.model=="constant" || config.model=="masetti")) ||
        usesMasettiElementHighField(config);
    if (!supported || config.dopingConcentrationBasis!="total_impurity")
        throw std::invalid_argument("Unsupported element box mobility model or doping basis.");
    vela::ArithmeticReal weighted=0,geometry=0;
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& material=cellMaterials.at(cid);
        if(material.ni<=0 && material.mun<=0 && material.mup<=0) continue;
        const Real g=cellBoxEdgeCoefficient(mesh,cid,edgeId);
        if(g==0) continue;
        const Real value = cellValues ? (*cellValues)[cid]
            : elementBoxCellMobility(mesh,doping,mobility,material,cid,carrier,&config,populations,psi);
        weighted += static_cast<vela::ArithmeticReal>(g) * value;
        geometry += g;
    }
    return geometry>0?static_cast<Real>(weighted/geometry):0.;
}

struct ElementBoxPhuMobDerivative {
    Index node;
    Real electrons; // d(edge mobility)/d(log n_node)
    Real holes;     // d(edge mobility)/d(log p_node)
    Real potential=0.; // d(edge mobility)/d(psi_node), holding populations fixed
    Real quasiFermi=0.; // direct derivative for the selected carrier
};

inline std::vector<ElementBoxPhuMobDerivative> elementBoxMasettiFieldDerivatives(
    const std::vector<std::vector<Index>>& edgeCells, const DeviceMesh& mesh,
    const DopingModel& doping, const MobilityModel& mobility, const std::vector<Material>& materials,
    Index edgeId, CarrierType carrier, const MobilityModelConfig& config,
    const VectorXd& psi, const VectorXd& phin, const VectorXd& phip)
{
    std::vector<ElementBoxPhuMobDerivative> result;
    ArithmeticReal geometry = 0.0;
    const EdgeMobilityCarrierState state{0., 0., 0., 0., nullptr, nullptr, &phin, &phip};
    for (Index cid : edgeCells.at(edgeId)) {
        const auto& material = materials.at(cid);
        if (!isTransportMaterial(material)) continue;
        const Real coefficient = cellBoxEdgeCoefficient(mesh, cid, edgeId);
        if (coefficient == 0.0) continue;
        geometry += coefficient;
        Real response = 0.0;
        elementBoxCellMobility(mesh, doping, mobility, material, cid, carrier, &config, &state, &psi, &response);
        const auto drive = elementHighFieldDrive(config, mesh, cid, psi,
            carrier == CarrierType::Electron ? &phin : &phip);
        const auto& cell = mesh.getCell(cid);
        for (std::size_t k = 0; k < 3; ++k) {
            const Real derivative = coefficient * response * drive.derivative[k];
            result.push_back({cell.node_ids[k], 0.0, 0.0,
                drive.electric ? derivative : 0.0, drive.electric ? 0.0 : derivative});
        }
    }
    if (geometry <= 0.0) return {};
    for (auto& term : result) {
        term.potential = static_cast<Real>(term.potential / geometry);
        term.quasiFermi = static_cast<Real>(term.quasiFermi / geometry);
    }
    return result;
}

inline std::vector<ElementBoxPhuMobDerivative> elementBoxPhuMobDerivatives(
    const std::vector<std::vector<Index>>& edgeCells,const DeviceMesh& mesh,
    const DopingModel& doping,const std::vector<Material>& materials,Index edgeId,
    CarrierType carrier,const MobilityModelConfig& config,const VectorXd& n,const VectorXd& p,const VectorXd* psi=nullptr,const VectorXd* phin=nullptr,const VectorXd* phip=nullptr,
    const PhuMobNodeTable* nodes=nullptr)
{
    vela::ArithmeticReal geometry=0;
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& mat=materials.at(cid);
        if(mat.ni<=0 && mat.mun<=0 && mat.mup<=0) continue;
        geometry+=cellBoxEdgeCoefficient(mesh,cid,edgeId);
    }
    std::vector<ElementBoxPhuMobDerivative> result;
    if(!(geometry>0)) return result;
    result.reserve(edgeCells[edgeId].size() * (usesElementDistanceLombardi(config) ? 24 : 3));
    for(Index cid:edgeCells.at(edgeId)) {
        const auto& mat=materials.at(cid);
        if((carrier==CarrierType::Electron?mat.mun:mat.mup)<=0) continue;
        if (std::find(config.constantMaterials.begin(), config.constantMaterials.end(), mat.name)
                != config.constantMaterials.end()) continue;
        const Real g=cellBoxEdgeCoefficient(mesh,cid,edgeId);
        if(g==0) continue;
        const auto measures=cellBoxNodeMeasures(mesh,cid);
        const vela::ArithmeticReal volume=(vela::ArithmeticReal)measures[0]+measures[1]+measures[2];
        if(!(volume>0)) throw std::invalid_argument("PhuMob cell volume must be positive.");
        const bool surface = usesElementDistanceLombardi(config);
        if (surface && !psi) throw std::invalid_argument("Element Lombardi Jacobian requires live potential");
        const Real field = surface ? liveSurfaceNormalFieldForCell(config, mesh, *psi, cid) : 0.;
        LombardiCellPowers powers;
        for(std::size_t k=0;k<3;++k) {
            const Index node=mesh.getCell(cid).node_ids[k];
            // An interface node can see two temperatures. Re-evaluate the
            // other temperature locally without mutating any worker's inputs.
            const Real temperature = mat.temperature_K.value_or(300.);
            const bool cached = nodes && !nodes->slopes.empty() &&
                nodes->samples[node].temperature == temperature;
            const auto value = cached
                ? PhuMobEvaluation{nodes->samples[node].mobility, nodes->slopes[node]}
                : evaluatePhuMobWithLogDensityDerivatives(carrier,
                    {doping.donors(node), doping.acceptors(node), n(node), p(node), temperature}, config.phuMob);
            auto derivative = value.slopes;
            const vela::ArithmeticReal weight=(vela::ArithmeticReal)g*measures[k]/volume/geometry;
            if (surface) {
                const auto& cell = mesh.getCell(cid);
                const Real mu = value.mobility;
                const bool isElectron = carrier == CarrierType::Electron;
                const auto& params = isElectron ? config.electronLombardi : config.holeLombardi;
                const auto correction = cached && !nodes->lombardi.empty()
                    ? evaluatePreparedElementLombardi(mu, field, nodes->lombardi[node], params, config, &powers, isElectron)
                    : evaluateElementLombardi(mu, field, config.surface.nodeDistances[node],
                        doping.totalImpurity(node), temperature, params, config);
                ElementCanaliValue hfs{correction.mobility,1.,0.};
                if(usesElementHighField(config)) {
                    const bool electron = carrier == CarrierType::Electron;
                    const auto drive=elementHighFieldDrive(config,mesh,cid,*psi,electron?phin:phip,
                        electron?n(node):p(node),config.interfaceHfsRefDensity(carrier));
                    hfs=evaluateElementCanali(correction.mobility,drive.field,carrier==CarrierType::Electron?config.electronField:config.holeField,config.elementHighFieldCutoff());
                    for(int z=0;z<3;++z) {
                        const Real d=static_cast<Real>(weight*hfs.fieldDerivative*drive.derivative[z]);
                        const Real electric = static_cast<Real>(weight*hfs.fieldDerivative*drive.electricDerivative[z]);
                        result.push_back({cell.node_ids[z],0.,0.,electric+(drive.electric?d:0.),drive.electric?0.:d});
                    }
                    const Real densityTerm = static_cast<Real>(weight*hfs.fieldDerivative*drive.logDensityDerivative);
                    if (densityTerm != 0.0)
                        result.push_back({node,electron?densityTerm:0.,electron?0.:densityTerm});
                }
                derivative.electrons*=correction.bulkDerivative*hfs.lowDerivative;derivative.holes*=correction.bulkDerivative*hfs.lowDerivative;
                const auto& p0=mesh.getNode(cell.node_ids[0]);const auto& p1=mesh.getNode(cell.node_ids[1]);const auto& p2=mesh.getNode(cell.node_ids[2]);
                Real x1=p1.x-p0.x,y1=p1.y-p0.y,x2=p2.x-p0.x,y2=p2.y-p0.y,det=x1*y2-x2*y1;
                Real a=(y2*config.surface.cellNormalX[cid]-x2*config.surface.cellNormalY[cid])/det*config.surface.coordinateFieldFactor;
                Real b=(-y1*config.surface.cellNormalX[cid]+x1*config.surface.cellNormalY[cid])/det*config.surface.coordinateFieldFactor;
                Real signedField=((*psi)(cell.node_ids[1])-(*psi)(cell.node_ids[0]))*a+((*psi)(cell.node_ids[2])-(*psi)(cell.node_ids[0]))*b;
                const Real sign=signedField>0?1.:(signedField<0?-1.:0.);
                const std::array<Real,3> ds{{-a-b,a,b}};
                for(int z=0;z<3;++z)result.push_back({cell.node_ids[z],0.,0.,static_cast<Real>(weight*hfs.lowDerivative*correction.fieldDerivative*sign*ds[z])});
            }
            result.push_back({node,static_cast<Real>(weight*derivative.electrons),
                                   static_cast<Real>(weight*derivative.holes)});
        }
    }
    return result;
}

// A region overrides coefficients only. Sampling, edge orientation and
// driving forces stay identical to the uniform transport discretization.
inline const RegionMobilityParameters* regionalTransport(
    const DeviceMesh& mesh, Index region, const MobilityModelConfig& cfg)
{
    const auto it = cfg.regionTransport.find(mesh.getRegion(region).name);
    return it == cfg.regionTransport.end() ? nullptr : &it->second;
}

inline std::optional<FieldMobilityParameters> regionalField(
    const DeviceMesh& mesh, Index region, const MobilityModelConfig& cfg, bool electron)
{
    if (const auto* law = regionalTransport(mesh, region, cfg)) {
        if (!law->highField) return std::nullopt;
        return law->field[electron ? 0 : 1];
    }
    if (!cfg.model.ends_with("_field")) return std::nullopt;
    return electron ? cfg.electronField : cfg.holeField;
}

inline Real regionalLowField(const DeviceMesh& mesh, const Cell& cell, const Material& material,
                             const MobilityModelConfig& cfg, Real impurity, bool electron)
{
    const auto* law = regionalTransport(mesh, cell.region_id, cfg);
    if (law ? law->dopingDependent : cfg.model.starts_with("masetti")) {
        const auto& parameters = law ? law->masetti[electron ? 0 : 1]
            : (electron ? cfg.electronMasetti : cfg.holeMasetti);
        return DopingDependentMobility::masetti(impurity, parameters);
    }
    const auto it = cfg.regionMobility.find(mesh.getRegion(cell.region_id).name);
    if (it != cfg.regionMobility.end()) return it->second[electron ? 0 : 1];
    return electron ? material.mun : material.mup;
}

inline Real regionalMobility(const DeviceMesh& mesh, const Cell& cell, const Material& material,
                             const MobilityModelConfig& cfg, Real impurity, CarrierType carrier, Real drive)
{
    const bool electron = carrier == CarrierType::Electron;
    const Real low = regionalLowField(mesh, cell, material, cfg, impurity, electron);
    const auto field = regionalField(mesh, cell.region_id, cfg, electron);
    return field ? applyFieldMobilityLimit(low, drive, *field) : low;
}

// One worker and one Jacobian only. At fixed doping and material, a
// density-independent Tri3 Masetti average depends on these three live
// inputs. The weight of the incident edge is deliberately applied later.
class BoxMasettiTrialCache {
    using Key = std::array<std::uint64_t, 3>;
    struct Entry { Key key; Real value; };
    struct Slot {
        Index cell = std::numeric_limits<Index>::max();
        // Base, +/- drive, and +/- potential at each of three vertices.
        std::array<Entry, 9> entries;
        std::size_t size = 0;
    };
    std::vector<std::array<Slot, 2>> slots_;
public:
    std::uint64_t hits = 0, misses = 0;
    void initialize(Index cells) {
        // Bound scratch space per worker, even for very large meshes.
        slots_.resize(std::min<Index>(cells, 1024));
    }
    template<class Evaluate>
    Real sample(Index cell, CarrierType carrier, Real drive, Real normal, Real distance, Evaluate evaluate) {
        auto& slot = slots_[cell % slots_.size()][carrier == CarrierType::Electron ? 0 : 1];
        if (slot.cell != cell) {
            slot.cell = cell;
            slot.size = 0;
        }
        const Key key{std::bit_cast<std::uint64_t>(drive), std::bit_cast<std::uint64_t>(normal),
                      std::bit_cast<std::uint64_t>(distance)};
        for (std::size_t i = 0; i < slot.size; ++i) {
            if (slot.entries[i].key == key) {
                ++hits;
                return slot.entries[i].value;
            }
        }
        ++misses;
        const Real value = evaluate();
        if (slot.size < slot.entries.size())
            slot.entries[slot.size++] = {key, value};
        return value;
    }
};

inline Real edgeMobility(const std::vector<std::vector<Index>>& edgeCells,
                         const DeviceMesh&                       mesh,
                         const DopingModel&                      doping,
                         const MobilityModel&                    mobility,
                         const std::vector<Material>&            cellMaterials,
                         Index                                   edgeId,
                         CarrierType                             carrier,
                         Real                                    electricField,
                         const MobilityModelConfig*              mobilityConfig = nullptr,
                         const VectorXd*                         psi = nullptr,
                         const EdgeMobilityCarrierState*         carrierState = nullptr,
                         const VectorXd*                         psiLow = nullptr,
                         BoxMasettiTrialCache*                   trials = nullptr)
{
    if (mobilityConfig && (mobilityConfig->edgeAveraging=="element_box" || mobilityConfig->edgeAveraging=="element_box_phumob"))
        return elementBoxEdgeMobility(edgeCells,mesh,doping,mobility,cellMaterials,edgeId,carrier,*mobilityConfig,carrierState,psi);
    if (mobilityConfig != nullptr && mobilityConfig->model == "ialmob")
        return ialEdgeMobility(*mobilityConfig,edgeId,carrier,psi==nullptr);
    const auto& cells = edgeCells[edgeId];
    if (cells.empty()) return 0.0;

    const Edge& edge = mesh.getEdge(edgeId);
    const bool densityDependent = mobilityConfig && !isPhuMobModel(*mobilityConfig) && mobilityDependsOnCarrierDensity(*mobilityConfig);
    if (densityDependent && !carrierState)
        throw std::invalid_argument("density-dependent edge mobility requires electron and hole fields");

    const bool surfaceEnabled =
        mobilityConfig != nullptr && isSurfaceMobilityModel(*mobilityConfig);
    const std::string_view model = mobilityConfig != nullptr
        ? std::string_view(mobilityConfig->model) : std::string_view{};
    const bool lombardi = model == "constant_lombardi" ||
        model == "constant_field_lombardi" ||
        model == "masetti_lombardi" || model == "masetti_field_lombardi" ||
        model == "phumob_lombardi" || model == "phumob_field_lombardi";
    std::vector<std::string> adjacentRegionNames;
    if (surfaceEnabled && !lombardi) {
        adjacentRegionNames.reserve(cells.size());
        for (Index c : cells)
            adjacentRegionNames.push_back(mesh.getRegion(mesh.getCell(c).region_id).name);
    }

    const bool vertexMasetti = mobilityConfig && usesVertexSampledMasetti(*mobilityConfig);
    const bool boxMasetti = vertexMasetti && mobilityConfig->edgeAveraging == "element_box_masetti";
    const bool carrierBox = mobilityConfig && mobilityConfig->projectsCarrier(carrier == CarrierType::Electron);
    Real boxSum = 0.;
    Real sum = 0.0;
    Real boxWeight = 0.0;
    Index contributingCells = 0;
    for (Index c : cells) {
        const Material& material = cellMaterials.at(static_cast<std::size_t>(c));
        const Real baseMobility = (carrier == CarrierType::Electron) ? material.mun : material.mup;
        if (baseMobility <= 0.0)
            continue;

        // Average only transport-capable cells.  This keeps oxide-only
        // edges pinned while preserving lateral semiconductor transport on
        // edges that lie along a semiconductor/oxide interface. Surface
        // mobility is enabled only on configured regions/interfaces; when no
        // normal-field estimate is available the NaN field disables the surface
        // factor while preserving any high-field velocity saturation.
        const Region& region = mesh.getRegion(mesh.getCell(c).region_id);
        const bool surfaceApplies = surfaceEnabled &&
            (lombardi
                ? mobilityConfig->surface.appliesTo(region.name)
                : surfaceMobilityAppliesToRegionPair(
                    *mobilityConfig, region.name, adjacentRegionNames));
        Real surfaceNormalField = std::numeric_limits<Real>::quiet_NaN();
        if (surfaceApplies && psi != nullptr) {
            // Re-evaluate the projected field from the live potential.  The
            // cached normal/distance are geometric; caching the field itself
            // would omit Enormal derivatives from the Newton Jacobian.
            surfaceNormalField = liveSurfaceNormalFieldForCell(
                *mobilityConfig, mesh, *psi, c, psiLow);
            if (!std::isfinite(surfaceNormalField)) {
                surfaceNormalField = estimateSurfaceNormalField(
                    cells, mesh, *psi, edgeId, c) *
                    mobilityConfig->surface.coordinateFieldFactor;
            }
        }
        const Real surfaceDistance = surfaceApplies
            ? (c < mobilityConfig->surface.cellDistances.size()
                ? mobilityConfig->surface.cellDistances[c]
                : estimateSurfaceDistance(mesh, edgeId, c))
            : std::numeric_limits<Real>::quiet_NaN();
        const auto& cell = mesh.getCell(c);
        const Real cellDrive = mobilityConfig
            ? cellHighFieldDrive(*mobilityConfig, mesh, cell, carrier, electricField, carrierState, psi)
            : electricField;
        if (vertexMasetti && cell.type == CellType::Tri3) {
            const Real edgeWeight = boxMasetti ? cellBoxEdgeCoefficient(mesh, c, edgeId) : 1.0;
            if (edgeWeight == 0.0)
                continue;
            const auto measures = boxMasetti ? cellBoxNodeMeasures(mesh, c) : std::array<Real, 3>{1.0, 1.0, 1.0};
            if (cell.node_ids.size() != measures.size())
                throw std::invalid_argument("Vertex Masetti requires a Tri3 cell with three vertices.");
            const auto evaluateVertex = [&](std::size_t k) {
                const Real impurity = nodeMobilityDopingConcentration(mesh, doping, cell.node_ids[k], c, mobilityConfig);
                if (mobilityConfig->hasRegionalMobility())
                    return regionalMobility(mesh, cell, material, *mobilityConfig, impurity, carrier, cellDrive);
                return carrier == CarrierType::Electron
                    ? mobility.electronMobility(material, impurity, 0.0, 0.0,
                        cellDrive, surfaceNormalField, surfaceDistance)
                    : mobility.holeMobility(material, impurity, 0.0, 0.0,
                        cellDrive, surfaceNormalField, surfaceDistance);
            };
            if (boxMasetti) {
                const auto average = [&] { return tri3VertexAverage<Real>(measures, evaluateVertex); };
                sum += edgeWeight * (trials ? trials->sample(c, carrier, cellDrive,
                    surfaceNormalField, surfaceDistance, average) : average());
                boxWeight += edgeWeight;
            } else {
                for (std::size_t k = 0; k < measures.size(); ++k) {
                    const Real vertexMobility = evaluateVertex(k);
                    if (vertexMobility > 0.0) {
                        // Same order as the cached scalar kernel and field derivative.
                        sum += vertexMobility;
                        ++contributingCells;
                    }
                }
            }
            continue;
        }
        const Real mobilityDoping = edgeMobilityDopingConcentration(
            mesh, doping, edge, c, mobilityConfig);
        const Real donors = 0.5 * (
            doping.donors(edge.n0) + doping.donors(edge.n1));
        const Real acceptors = 0.5 * (
            doping.acceptors(edge.n0) + doping.acceptors(edge.n1));
        const Real electronDensity = carrierState != nullptr
            ? 0.5 * (carrierState->electron0 + carrierState->electron1)
            : 0.0;
        const Real holeDensity = carrierState != nullptr
            ? 0.5 * (carrierState->hole0 + carrierState->hole1)
            : 0.0;
        const bool phuMob = mobilityConfig != nullptr &&
            isPhuMobModel(*mobilityConfig);
        const Real modelMobility = mobilityConfig && mobilityConfig->hasRegionalMobility()
            ? regionalMobility(mesh, cell, material, *mobilityConfig, mobilityDoping, carrier, cellDrive)
            : densityDependent ? 0.0 : (carrier == CarrierType::Electron)
            ? (phuMob
                ? mobility.electronMobilityWithIonizedImpurities(
                    material, donors, acceptors, electronDensity, holeDensity,
                    cellDrive, surfaceNormalField, surfaceDistance)
                : mobility.electronMobility(
                    material, mobilityDoping, 0.0, 0.0,
                    cellDrive, surfaceNormalField, surfaceDistance))
            : (phuMob
                ? mobility.holeMobilityWithIonizedImpurities(
                    material, donors, acceptors, electronDensity, holeDensity,
                    cellDrive, surfaceNormalField, surfaceDistance)
                : mobility.holeMobility(
                    material, mobilityDoping, 0.0, 0.0,
                    cellDrive, surfaceNormalField, surfaceDistance));
        const auto evaluate = [&](Real electrons, Real holes, Index node) {
            const MobilityDopants dopants{doping.donors(node), doping.acceptors(node)};
            return carrier == CarrierType::Electron
                ? mobility.electronMobility(material, mobilityDoping, electrons, holes,
                    cellDrive, surfaceNormalField, surfaceDistance, dopants)
                : mobility.holeMobility(material, mobilityDoping, electrons, holes,
                    cellDrive, surfaceNormalField, surfaceDistance, dopants);
        };
        // Use endpoint mobility averaging, as in the cell source kernels.
        // Retain the established edge doping and normal-field reconstruction.
        const Real endpointMobility = densityDependent
            ? 0.5 * (evaluate(carrierState->electron0, carrierState->hole0, edge.n0) +
                     evaluate(carrierState->electron1, carrierState->hole1, edge.n1))
            : 0.0;
        const Real selectedMobility = densityDependent ? endpointMobility : modelMobility;
        if (selectedMobility <= 0.0)
            continue;

        sum += selectedMobility;
        ++contributingCells;
        if (carrierBox) {
            const Real weight = cellBoxEdgeCoefficient(mesh, c, edgeId);
            boxWeight += weight;
            boxSum += weight * selectedMobility;
        }
    }
    // Zero-measure edges can still have an external transport couple.
    if (carrierBox && boxWeight > 0.)
        return boxSum / boxWeight;
    if (boxMasetti)
        return boxWeight > 0.0 ? sum / boxWeight : 0.0;
    if (contributingCells == 0)
        return 0.0;
    return sum / static_cast<Real>(contributingCells);
}

// Compatibility adapter for SLOT diagnostics supplying complete carrier fields.
inline Real edgeMobilityFromCarrierFields(const std::vector<std::vector<Index>>& edgeCells,
                         const DeviceMesh& mesh, const DopingModel& doping,
                         const MobilityModel& mobility, const std::vector<Material>& materials,
                         Index edgeId, CarrierType carrier, Real electricField,
                         const MobilityModelConfig* config, const VectorXd* psi,
                         const VectorXd* n, const VectorXd* p, const VectorXd* phin = nullptr,
                         const VectorXd* phip = nullptr)
{
    if (!n || !p || n->size() != static_cast<int>(mesh.numNodes()) ||
        p->size() != static_cast<int>(mesh.numNodes()))
        throw std::invalid_argument("edge mobility requires complete carrier fields");
    const auto& edge = mesh.getEdge(edgeId);
    const EdgeMobilityCarrierState state{(*n)(edge.n0), (*n)(edge.n1),
        (*p)(edge.n0), (*p)(edge.n1), n, p, phin, phip,
        nullptr, phin == nullptr && phip == nullptr};
    return edgeMobility(edgeCells, mesh, doping, mobility, materials, edgeId,
                        carrier, electricField, config, psi, &state);
}

/// Return average model mobility [m^2/V/s] over semiconductor cells adjacent to a node.
inline Real nodeMobility(const std::vector<std::vector<Index>>& nodeCells,
                         const DeviceMesh&                     mesh,
                         const DopingModel&                    doping,
                         const MobilityModel&                  mobility,
                         const std::vector<Material>&          cellMaterials,
                         Index                                 nodeId,
                         CarrierType                           carrier,
                         Real                                  drivingField,
                         const MobilityModelConfig*            mobilityConfig = nullptr,
                         Real electronDensity = 0.0,
                         Real holeDensity = 0.0)
{
    const auto& cells = nodeCells[nodeId];
    if (cells.empty())
        return 0.0;

    Real sum = 0.0;
    Index contributingCells = 0;
    for (Index c : cells) {
        const Material& material = cellMaterials.at(static_cast<std::size_t>(c));
        const Real baseMobility = (carrier == CarrierType::Electron) ? material.mun : material.mup;
        if (baseMobility <= 0.0)
            continue;
        const bool hasSurfaceGeometry =
            mobilityConfig != nullptr &&
            c < mobilityConfig->surface.cellNormalFields.size() &&
            c < mobilityConfig->surface.cellDistances.size() &&
            std::isfinite(mobilityConfig->surface.cellNormalFields[c]) &&
            std::isfinite(mobilityConfig->surface.cellDistances[c]);
        const Real surfaceNormalField = hasSurfaceGeometry
            ? mobilityConfig->surface.cellNormalFields[c]
            : std::numeric_limits<Real>::quiet_NaN();
        const Real surfaceDistance = hasSurfaceGeometry
            ? mobilityConfig->surface.cellDistances[c]
            : std::numeric_limits<Real>::quiet_NaN();
        const Real mobilityDoping = nodeMobilityDopingConcentration(
            mesh, doping, nodeId, c, mobilityConfig);
        const MobilityDopants dopants{doping.donors(nodeId), doping.acceptors(nodeId)};
        const Real modelMobility = mobilityConfig && mobilityConfig->hasRegionalMobility()
            ? regionalMobility(mesh, mesh.getCell(c), material, *mobilityConfig, mobilityDoping, carrier, drivingField)
            : (carrier == CarrierType::Electron)
            ? mobility.electronMobility(
                material, mobilityDoping, electronDensity, holeDensity, drivingField,
                surfaceNormalField, surfaceDistance, dopants)
            : mobility.holeMobility(
                material, mobilityDoping, electronDensity, holeDensity, drivingField,
                surfaceNormalField, surfaceDistance, dopants);
        if (modelMobility <= 0.0)
            continue;
        sum += modelMobility;
        ++contributingCells;
    }
    if (contributingCells == 0)
        return 0.0;
    return sum / static_cast<Real>(contributingCells);
}

} // namespace vela::detail
