#include "vela/equation/PhuMobSgSourceCurrent.inl"

// Included inside detail after the Tri3 local AD helpers. This explicit
// Si-only profile uses live Fermi or Boltzmann populations supplied by assembly.
struct PhuMobElementAvalancheDiagnostics {
    std::array<Real,3> electronMobility{},holeMobility{};
    std::array<Real,3> electronLowFieldMobility{},holeLowFieldMobility{};
    Real electronAlpha=0.,holeAlpha=0.,electronDrive=0.,holeDrive=0.;
    std::array<Real,3> electronHighFieldDrive{},holeHighFieldDrive{};
    std::array<Real,2> electronSgCurrent{},holeSgCurrent{};
    std::size_t sourceVertex=0;
};

inline std::size_t phumobFirstMaximumAngleVertex(const DeviceMesh& mesh, const Cell& cell,
                                                 Real internalLengthToUm, Real referenceLengthUm)
{
    std::array<std::array<Real, 2>, 3> point{};
    for (std::size_t k = 0; k < point.size(); ++k) {
        const auto& node = mesh.getNode(cell.node_ids[k]);
        point[k] = {node.x * internalLengthToUm / referenceLengthUm,
                    node.y * internalLengthToUm / referenceLengthUm};
    }

    // Compute cyclic unit edges from rounded normalized coordinates.
    std::array<std::array<Real, 2>, 3> direction{};
    for (std::size_t k = 0; k < direction.size(); ++k) {
        const auto& next = point[(k + 1) % 3];
        const Real dx = next[0] - point[k][0];
        const Real dy = next[1] - point[k][1];
        const Real length = std::sqrt(dx * dx + dy * dy);
        if (!(length > 0.) || !std::isfinite(length))
            throw std::invalid_argument("Invalid triangle edge after SG vertex length normalization");
        const Real inverseLength = 1. / length;
        direction[k] = {dx * inverseLength, dy * inverseLength};
    }

    // The largest interior angle has the largest absolute unit-edge determinant.
    // Strict comparison preserves the first local vertex for a floating-point tie.
    std::size_t best = 0;
    Real bestScore = -1.;
    for (std::size_t k = 0; k < direction.size(); ++k) {
        const auto& a = direction[(k + 2) % 3];
        const auto& b = direction[k];
        const Real score = std::abs(a[0] * b[1] - a[1] * b[0]);
        if (score > bestScore) {
            bestScore = score;
            best = k;
        }
    }
    return best;
}

inline Real phumobSgReferenceDensity(const ImpactIonizationModelConfig& impact,
                                   const MobilityModelConfig& mobility, const Material& material)
{
    if (impact.sgBernoulliUseMaterialNi) {
        if (!(material.ni > 0.) || !std::isfinite(material.ni))
            throw std::invalid_argument("PhuMob SG material_ni requires a positive finite base intrinsic density");
        return material.ni;
    }
    return impact.sgBernoulliReferenceDensityCm3
        ? *impact.sgBernoulliReferenceDensityCm3 * (1e6 / mobility.internalConcentrationToM3)
        : 0.;
}

template<class S>
inline ElementEdgeGssLauxLocalSourceIntegrals<S> phumobElementAvalancheSourceIntegralsLocal(
    const ImpactIonizationModelConfig& impact,const MobilityModelConfig& mobility,
    const DeviceMesh& mesh,const DopingModel& doping,const std::vector<Material>& materials,
    Index cid,const std::array<S,3>& psi,const std::array<S,3>& fn,const std::array<S,3>& fp,
    const std::array<S,3>& n,const std::array<S,3>& p,
    PhuMobElementAvalancheDiagnostics* diagnostics=nullptr,
    bool diagnosticFreezeMobilityQfChain=false,
    const std::array<S,3>* normalizedElectronDensity=nullptr,
    const std::array<S,3>* normalizedHoleDensity=nullptr)
{
    ElementEdgeGssLauxLocalSourceIntegrals<S> out;
    if constexpr (!std::is_same_v<S,Real> && !std::is_same_v<S,Tri3LocalForwardDual>) {
        throw std::invalid_argument("PhuMob element source has no multiprecision audit implementation");
    } else {
    const auto& cell=mesh.getCell(cid);
    if(mesh.getRegion(cell.region_id).material!="Si") return out;
    if(mobility.edgeAveraging!="element_box_phumob" || !usesElementHighField(mobility))
        throw std::invalid_argument("PhuMob element avalanche requires full element Lombardi/GradQF transport");
    const bool sg=impact.currentApproximation=="phumob_element_sg_best_vertex";
    const auto gp=localAdTri3Gradient(mesh,cell,psi);
    const auto gn=localAdTri3Gradient(mesh,cell,fn);
    const auto gh=localAdTri3Gradient(mesh,cell,fp);
    const Real toField=1./mobility.internalLengthToM/mobility.internalFieldToVPerM;
    const auto norm=[&](const auto& g){return localAdNorm2(g[0],g[1])*S(toField);};
    const S en=norm(gn),eh=norm(gh),electric=norm(gp);
    const bool contact=mobility.highFieldCells.at(cid).contact;
    const auto& geometry = mobility.highFieldCells.at(cid);
    const bool interfaceParallel = mobility.usesInterfaceParallelHighField();
    const bool highFieldUsesElectric = interfaceParallel ||
        (contact && mobility.useElectricFieldAtGradQfContacts(true));
    const auto highField=[&](const std::array<S,3>& qf,const S& density,Real reference) {
        const auto gradient = reference>0. && geometry.touchesInsulator && !highFieldUsesElectric
            ? blendInterfaceHfsGradient(tri3Gradient(qf,geometry.fullStencil),
                tri3Gradient(psi,geometry.insulatorTangentStencil),density,reference)
            : tri3Gradient(highFieldUsesElectric ? psi : qf,
                interfaceParallel ? geometry.interfaceStencil : geometry.stencil);
        return localAdNorm2(gradient[0],gradient[1]);
    };
    const auto projected=[&](const std::array<S,3>& z) {
        const auto& st=mobility.highFieldCells.at(cid).stencil;
        return localAdNorm2((z[1]-z[0])*S(st[0])+(z[2]-z[0])*S(st[2]),
                            (z[1]-z[0])*S(st[1])+(z[2]-z[0])*S(st[3]));
    };
    const S forceN=impact.useElectricFieldAtGradQfContacts()&&contact?electric:(sg?projected(fn):en);
    const S forceP=impact.useElectricFieldAtGradQfContacts()&&contact?electric:(sg?projected(fp):eh);
    const S alphaN=localAdImpactCoefficient(impact,CarrierType::Electron,
        forceN);
    const S alphaP=localAdImpactCoefficient(impact,CarrierType::Hole,
        forceP);
    if(diagnostics) {
        diagnostics->electronAlpha=localAdValue(alphaN);diagnostics->holeAlpha=localAdValue(alphaP);
        diagnostics->electronDrive=localAdValue(forceN);
        diagnostics->holeDrive=localAdValue(forceP);
    }
    S normal(0.);
    if(std::isfinite(mobility.surface.cellNormalX.at(cid)) && std::isfinite(mobility.surface.cellNormalY.at(cid)))
        normal=localAdAbs(gp[0]*S(mobility.surface.cellNormalX[cid])+gp[1]*S(mobility.surface.cellNormalY[cid]))*S(toField);
    const auto measures=cellBoxNodeMeasures(mesh,cid);
    const auto sourceMeasures = impact.sourceVolumePolicy == "clipped_element_voronoi"
        ? BoxGeometryBuilder::clippedVoronoiVertexVolumes(mesh, cell) : measures;
    const auto& material=materials.at(cid);
    std::size_t best=0;
    if (sg && impact.sgVertexReferenceLengthUm) {
        best = phumobFirstMaximumAngleVertex(
            mesh, cell, mobility.internalLengthToM * 1e6, *impact.sgVertexReferenceLengthUm);
    } else if (sg) {
        for(std::size_t k=1;k<3;++k)
            if(measures[k]>measures[best] ||
               (measures[k]==measures[best] && cell.node_ids[k]<cell.node_ids[best])) best=k;
    }
    const Real vt=constants::kb*material.temperature_K.value_or(300.)/constants::q;
    const Real configuredReference = phumobSgReferenceDensity(impact, mobility, material);
    const Real referenceDensity = impact.sgBandOffsets && configuredReference == 0.0
        ? material.ni : configuredReference;
    auto jn=sg?phumobSourceSgVector(mesh,cell,best,n,fn,vt,true,referenceDensity,
                                  normalizedElectronDensity,&psi,impact.sgBandOffsets.get()):std::array<S,2>{};
    auto jp=sg?phumobSourceSgVector(mesh,cell,best,p,fp,vt,false,referenceDensity,
                                  normalizedHoleDensity,&psi,impact.sgBandOffsets.get()):std::array<S,2>{};
    if(sg && !contact) {
        // Native partial-layer source projects the SG vector as well as alpha's
        // force. Apply the same geometric map to an affine scalar with gradient J.
        const auto projectCurrent=[&](const std::array<S,2>& j) {
            const auto& a=mesh.getNode(cell.node_ids[0]);
            const auto& b=mesh.getNode(cell.node_ids[1]);
            const auto& c=mesh.getNode(cell.node_ids[2]);
            const S v1=j[0]*S(b.x-a.x)+j[1]*S(b.y-a.y);
            const S v2=j[0]*S(c.x-a.x)+j[1]*S(c.y-a.y);
            const auto& st=mobility.highFieldCells.at(cid).stencil;
            return std::array<S,2>{(v1*S(st[0])+v2*S(st[2]))/S(toField),
                                   (v1*S(st[1])+v2*S(st[3]))/S(toField)};
        };
        jn=projectCurrent(jn);jp=projectCurrent(jp);
    }
    const Real toSource=mobility.internalMobilityToM2PerVS*mobility.internalFieldToVPerM*
        impact.unitSystem.internalInverseLengthToMInv(1.);
    for(std::size_t k=0;k<3;++k) {
        const std::size_t v=sg?best:k;
        const Index node=cell.node_ids[v];
        auto mu=[&](CarrierType carrier,const S& field) {
            const Real nv=localAdValue(n[v]),pv=localAdValue(p[v]);
            PhuMobScalarState state{doping.donors(node),doping.acceptors(node),nv,pv,material.temperature_K.value_or(300.)};
            const Real value=evaluatePhuMobScalar(carrier,state,mobility.phuMob).mobility;
            const auto d=evaluatePhuMobLogDensityDerivatives(carrier,state,mobility.phuMob);
            S bulk(value);
            if(nv>0.) bulk=bulk+S(d.electrons/nv)*(n[v]-S(nv));
            if(pv>0.) bulk=bulk+S(d.holes/pv)*(p[v]-S(pv));
            const auto surface=evaluateElementLombardi(value,localAdValue(normal),mobility.surface.nodeDistances.at(node),
                doping.totalImpurity(node),state.temperature_K,carrier==CarrierType::Electron?mobility.electronLombardi:mobility.holeLombardi,mobility);
            if(diagnostics) (carrier==CarrierType::Electron?diagnostics->electronLowFieldMobility:diagnostics->holeLowFieldMobility)[k]=surface.mobility;
            S low=S(surface.mobility)+S(surface.bulkDerivative)*(bulk-S(value))+
                S(surface.fieldDerivative)*(normal-S(localAdValue(normal)));
            const auto high=evaluateElementCanali(surface.mobility,localAdValue(field),
                carrier==CarrierType::Electron?mobility.electronField:mobility.holeField,100./mobility.internalFieldToVPerM);
            // Contact HFS is driven by psi, so retain that chain. Also retain
            // population, low-field and normal-field derivatives everywhere.
            const Real fieldDerivative = diagnosticFreezeMobilityQfChain && !contact && !interfaceParallel
                ? 0. : high.fieldDerivative;
            return S(high.mobility)+S(high.lowDerivative)*(low-S(surface.mobility))+
                S(fieldDerivative)*(field-S(localAdValue(field)));
        };
        // mu*n*|grad phi| is particle current. Multiplication by alpha and
        // the cell vertex measure yields particle generation per width/time.
        const S driveN=highField(fn,n[v],mobility.electronInterfaceHfsRefDensity);
        const S driveP=highField(fp,p[v],mobility.holeInterfaceHfsRefDensity);
        const S mun=mu(CarrierType::Electron,driveN),mup=mu(CarrierType::Hole,driveP);
        if(diagnostics) {
            diagnostics->electronMobility[k]=localAdValue(mun);
            diagnostics->holeMobility[k]=localAdValue(mup);
            diagnostics->electronHighFieldDrive[k]=localAdValue(driveN);
            diagnostics->holeHighFieldDrive[k]=localAdValue(driveP);
        }
        if(sg) {
            out.electron[k]=alphaN*mun*norm(jn)*S(sourceMeasures[k]*toSource);
            out.hole[k]=alphaP*mup*norm(jp)*S(sourceMeasures[k]*toSource);
        } else {
            out.electron[k]=alphaN*mun*n[k]*en*S(sourceMeasures[k]*toSource);
            out.hole[k]=alphaP*mup*p[k]*eh*S(sourceMeasures[k]*toSource);
        }
        out.combined[k]=out.electron[k]+out.hole[k];
        if(sg && diagnostics) {
            diagnostics->sourceVertex=best;
            for(int d=0;d<2;++d) {
                diagnostics->electronSgCurrent[d]=localAdValue(mun*jn[d])*toField;
                diagnostics->holeSgCurrent[d]=localAdValue(mup*jp[d])*toField;
            }
        }
    }
    return out;
    }
}
