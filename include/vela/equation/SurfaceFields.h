#pragma once

#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/discretization/CellScalarGradient.h"
#include "vela/mesh/ContactCell.h"
#include "vela/numerics/SplitCoordinate.h"
#include "vela/physics/ElementHighField.h"
#include "vela/physics/ElementLombardi.h"
#include "vela/discretization/Tri3Operators.h"
#include <limits>
#include <utility>

namespace vela::detail {

inline Real cellCentroidPotential(const DeviceMesh& mesh, const VectorXd& psi, Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return std::numeric_limits<Real>::quiet_NaN();

    Real sum = 0.0;
    for (Index nodeId : cell.node_ids)
        sum += psi(static_cast<int>(nodeId));
    return sum / static_cast<Real>(cell.node_ids.size());
}

inline std::pair<Real, Real> cellCentroid(const DeviceMesh& mesh, Index cellId)
{
    const Cell& cell = mesh.getCell(cellId);
    if (cell.node_ids.empty())
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};

    Real x = 0.0;
    Real y = 0.0;
    for (Index nodeId : cell.node_ids) {
        const Node& node = mesh.getNode(nodeId);
        x += node.x;
        y += node.y;
    }
    const Real invCount = 1.0 / static_cast<Real>(cell.node_ids.size());
    return {x * invCount, y * invCount};
}

inline Real estimateSurfaceNormalField(const std::vector<Index>& cells,
                                       const DeviceMesh& mesh,
                                       const VectorXd& psi,
                                       Index edgeId,
                                       Index cellId)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (edge.length <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();

    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    const Real normalX = -(n1.y - n0.y) / edge.length;
    const Real normalY =  (n1.x - n0.x) / edge.length;

    const auto [cx, cy] = cellCentroid(mesh, cellId);
    const Real cellPhi = cellCentroidPotential(mesh, psi, cellId);
    if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cellPhi))
        return std::numeric_limits<Real>::quiet_NaN();

    Real maxField = std::numeric_limits<Real>::quiet_NaN();
    for (Index otherCellId : cells) {
        if (otherCellId == cellId)
            continue;
        const auto [ox, oy] = cellCentroid(mesh, otherCellId);
        const Real otherPhi = cellCentroidPotential(mesh, psi, otherCellId);
        if (!std::isfinite(ox) || !std::isfinite(oy) || !std::isfinite(otherPhi))
            continue;
        const Real normalDistance = std::abs((ox - cx) * normalX + (oy - cy) * normalY);
        if (normalDistance <= 1.0e-30)
            continue;
        const Real field = std::abs((otherPhi - cellPhi) / normalDistance);
        if (!std::isfinite(maxField) || field > maxField)
            maxField = field;
    }
    if (std::isfinite(maxField))
        return maxField;

    const Real edgePhi = 0.5 * (psi(static_cast<int>(edge.n0)) + psi(static_cast<int>(edge.n1)));
    const Real mx = 0.5 * (n0.x + n1.x);
    const Real my = 0.5 * (n0.y + n1.y);
    const Real normalDistance = std::abs((cx - mx) * normalX + (cy - my) * normalY);
    if (normalDistance <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();
    return std::abs((cellPhi - edgePhi) / normalDistance);
}

inline Real estimateSurfaceDistance(const DeviceMesh& mesh,
                                    Index edgeId,
                                    Index cellId)
{
    const Edge& edge = mesh.getEdge(edgeId);
    if (edge.length <= 1.0e-30)
        return std::numeric_limits<Real>::quiet_NaN();
    const Node& n0 = mesh.getNode(edge.n0);
    const Node& n1 = mesh.getNode(edge.n1);
    const Real normalX = -(n1.y - n0.y) / edge.length;
    const Real normalY =  (n1.x - n0.x) / edge.length;
    const auto [cx, cy] = cellCentroid(mesh, cellId);
    const Real mx = 0.5 * (n0.x + n1.x);
    const Real my = 0.5 * (n0.y + n1.y);
    return std::abs((cx - mx) * normalX + (cy - my) * normalY);
}

inline std::pair<Real, Real> nearestSurfaceFieldAndDistanceForCell(
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const VectorXd& psi,
    Index cellId,
    const MobilityModelConfig& mobilityConfig,
    Real fieldFactor)
{
    const Cell& cell = mesh.getCell(cellId);
    const Region& region = mesh.getRegion(cell.region_id);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};
    const Node& p0 = mesh.getNode(cell.node_ids[0]);
    const Node& p1 = mesh.getNode(cell.node_ids[1]);
    const Node& p2 = mesh.getNode(cell.node_ids[2]);
    const Real dx10 = p1.x - p0.x;
    const Real dy10 = p1.y - p0.y;
    const Real dx20 = p2.x - p0.x;
    const Real dy20 = p2.y - p0.y;
    const Real det = dx10 * dy20 - dy10 * dx20;
    if (std::abs(det) <= 1.0e-300)
        return {std::numeric_limits<Real>::quiet_NaN(),
                std::numeric_limits<Real>::quiet_NaN()};
    const Real dv10 = psi(static_cast<int>(cell.node_ids[1])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real dv20 = psi(static_cast<int>(cell.node_ids[2])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Point2 gradient{
        (dv10 * dy20 - dv20 * dy10) / det,
        (dx10 * dv20 - dx20 * dv10) / det};

    Real nearestDistance = std::numeric_limits<Real>::infinity();
    Real nearestField = std::numeric_limits<Real>::quiet_NaN();
    for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
        const Edge& edge = mesh.getEdge(edgeId);
        std::vector<std::string> adjacentRegions;
        for (Index candidateCell : edgeCells.at(edgeId))
            adjacentRegions.push_back(
                mesh.getRegion(mesh.getCell(candidateCell).region_id).name);
        if (!surfaceMobilityAppliesToRegionPair(
                mobilityConfig, region.name, adjacentRegions))
            continue;
        const Node& a = mesh.getNode(edge.n0);
        const Node& b = mesh.getNode(edge.n1);
        if (edge.length <= 1.0e-30)
            continue;
        const Point2 normal{-(b.y - a.y) / edge.length,
                             (b.x - a.x) / edge.length};
        const auto [cx, cy] = cellCentroid(mesh, cellId);
        const Real abx = b.x - a.x;
        const Real aby = b.y - a.y;
        const Real projection = std::clamp(
            ((cx - a.x) * abx + (cy - a.y) * aby) /
                (edge.length * edge.length),
            0.0, 1.0);
        const Real nearestX = a.x + projection * abx;
        const Real nearestY = a.y + projection * aby;
        const Real distance = std::hypot(cx - nearestX, cy - nearestY);
        if (distance < nearestDistance) {
            nearestDistance = distance;
            // IALMob uses the gradient of true interface distance. Beyond a
            // finite segment endpoint this is radial, not its line normal.
            const Point2 distanceGradient = isIALMobilityModel(mobilityConfig) && distance > 0.0
                ? Point2{(cx - nearestX) / distance, (cy - nearestY) / distance}
                : normal;
            nearestField = std::abs(gradient.dot(distanceGradient)) * fieldFactor;
        }
    }
    return {nearestField, nearestDistance};
}

inline void updateElementHighFieldGeometry(MobilityModelConfig& config,
    const DeviceMesh& mesh,const std::vector<std::vector<Index>>& edgeCells,
    const std::vector<Material>& materials) {
    const bool partialLayer = usesElementHighField(config);
    const bool interfaceParallel = config.usesInterfaceParallelHighField();
    if ((!partialLayer && !usesMasettiElementHighField(config)) ||
        config.highFieldCells.size() == mesh.numCells()) return;
    if (!config.jacobianFieldDerivatives ||
        (config.highFieldDrivingForce != "quasi_fermi_gradient" && !(partialLayer && interfaceParallel)))
        throw std::invalid_argument("Element HFS requires a supported driving force and full derivatives");
    if (interfaceParallel && (config.surface.cellNormalX.size() != mesh.numCells() ||
                             config.surface.cellNormalY.size() != mesh.numCells()))
        throw std::invalid_argument("Interface-parallel HFS requires initialized surface geometry");
    const auto cellEdges = partialLayer ? buildCellEdgeMap(edgeCells,mesh)
                                       : std::vector<std::vector<Index>>{};
    const auto contact = contactNodeMask(mesh);
    config.highFieldCells.resize(mesh.numCells());
    for(Index cid=0;cid<mesh.numCells();++cid) {
        if(!isTransportMaterial(materials.at(cid)))continue;
        if(partialLayer && materials.at(cid).temperature_K.value_or(300.)!=300.)
            throw std::invalid_argument("Element HFS currently qualifies 300 K only");
        const auto& cell=mesh.getCell(cid);auto& out=config.highFieldCells[cid];
        if(cell.node_ids.size()!=3)throw std::invalid_argument("Element HFS requires triangles");
        out.contact=cellTouchesContact(cell,contact);
        const auto& a=mesh.getNode(cell.node_ids[0]);const auto& b=mesh.getNode(cell.node_ids[1]);const auto& c=mesh.getNode(cell.node_ids[2]);
        Real x1=b.x-a.x,y1=b.y-a.y,x2=c.x-a.x,y2=c.y-a.y,det=x1*y2-x2*y1;
        if(det==0.)throw std::invalid_argument("Degenerate HFS cell");
        Point2 g1{y2/det,-x2/det},g2{-y1/det,x1/det};
        const Real f = config.surface.coordinateFieldFactor;
        if (interfaceParallel) {
            // Reuse the P1 gradient of the true interface distance used by
            // element Enormal. Renormalizing it changes the response at corners.
            const Point2 normal{config.surface.cellNormalX[cid], config.surface.cellNormalY[cid]};
            const Point2 h1 = g1 - normal * normal.dot(g1);
            const Point2 h2 = g2 - normal * normal.dot(g2);
            out.interfaceStencil = {h1.x()*f, h1.y()*f, h2.x()*f, h2.y()*f};
        }
        out.fullStencil={g1.x()*f,g1.y()*f,g2.x()*f,g2.y()*f};
        if (config.usesInterfaceHfsInterpolation()) {
            Point2 tangent = Point2::Zero();
            bool corner = false;
            for (Index edgeId : cellEdges[cid]) {
                const auto& attached = edgeCells[edgeId];
                if (attached.size() != 2 || std::all_of(attached.begin(), attached.end(),
                        [&](Index id) { return isTransportMaterial(materials[id]); }))
                    continue;
                const auto& edge = mesh.getEdge(edgeId);
                const auto& first = mesh.getNode(edge.n0);
                const auto& second = mesh.getNode(edge.n1);
                const Point2 t = Point2{second.x-first.x,second.y-first.y}.normalized();
                if (out.touchesInsulator && std::abs(t.x()*tangent.y()-t.y()*tangent.x()) > 1e-12)
                    corner = true;
                tangent = t;
                out.touchesInsulator = true;
            }
            if (out.touchesInsulator && !corner) {
                const Point2 first = tangent * tangent.dot(g1);
                const Point2 second = tangent * tangent.dot(g2);
                out.insulatorTangentStencil={first.x()*f,first.y()*f,second.x()*f,second.y()*f};
            }
        }
        // PartialLayer: intersect all true boundary tangents. A contact vertex
        // overrides the projection and selects the complete electric gradient.
        bool projected=false,corner=false;Point2 tangent=Point2::Zero();
        if(partialLayer && !out.contact)for(Index e:cellEdges[cid]) {
            int transport=0;for(Index k:edgeCells[e])if(isTransportMaterial(materials[k]))++transport;
            if(transport!=1)continue;
            const auto& edge=mesh.getEdge(e);const auto& p=mesh.getNode(edge.n0);const auto& q=mesh.getNode(edge.n1);
            Point2 t{q.x-p.x,q.y-p.y};t.normalize();
            if(projected && std::abs(t.x()*tangent.y()-t.y()*tangent.x())>1e-12)corner=true;
            tangent=t;projected=true;
        }
        if(corner){g1.setZero();g2.setZero();}
        else if(projected){g1=tangent*tangent.dot(g1);g2=tangent*tangent.dot(g2);}
        out.stencil={g1.x()*f,g1.y()*f,g2.x()*f,g2.y()*f};
    }
}

template<class S, class Reference>
std::array<S,2> blendInterfaceHfsGradient(const std::array<S,2>& quasiFermiGradient,
    const std::array<S,2>& projectedPotentialGradient, const S& density, Reference reference)
{
    const S totalDensity = density + S(reference);
    const S electricWeight = S(reference) / totalDensity;
    const S qfWeight = density / totalDensity;
    return {qfWeight * quasiFermiGradient[0] - electricWeight * projectedPotentialGradient[0],
            qfWeight * quasiFermiGradient[1] - electricWeight * projectedPotentialGradient[1]};
}

struct ElementHighFieldDrive {
    Real field = 0.;
    std::array<Real, 3> derivative{};
    std::array<Real, 3> electricDerivative{};
    Real logDensityDerivative = 0.;
    bool electric = false;
};
inline ElementHighFieldDrive elementHighFieldDrive(const MobilityModelConfig& config,
    const DeviceMesh& mesh,Index cid,const VectorXd& psi,const VectorXd* qf,
    Real density=0.,Real reference=0.) {
    const auto& g=config.highFieldCells.at(cid);const auto& cell=mesh.getCell(cid);
    const bool interfaceParallel = config.usesInterfaceParallelHighField();
    const bool useElectric = interfaceParallel ||
        (g.contact && config.useElectricFieldAtGradQfContacts(true));
    if(!useElectric && (!qf || qf->size()!=psi.size()))throw std::invalid_argument("Element HFS requires live physical quasi-Fermi potentials");
    const auto& z=useElectric?psi:*qf;auto i=cell.node_ids[0],j=cell.node_ids[1],k=cell.node_ids[2];
    if (reference > 0.0 && g.touchesInsulator && !useElectric) {
        const auto q = tri3Gradient(std::array<Real, 3>{z(i),z(j),z(k)},g.fullStencil);
        const auto e = tri3Gradient(std::array<Real, 3>{psi(i),psi(j),psi(k)},g.insulatorTangentStencil);
        const auto gradient = blendInterfaceHfsGradient(q,e,density,reference);
        ElementHighFieldDrive out;
        out.field = std::hypot(gradient[0],gradient[1]);
        if (out.field >= 100. / config.internalFieldToVPerM) {
            const Real electricWeight = reference / (density + reference);
            const Real qfWeight = density / (density + reference);
            const auto projected = [&](const auto& stencil,std::size_t k) {
                return (gradient[0]*stencil[k]+gradient[1]*stencil[k+1])/out.field;
            };
            out.derivative[1] = qfWeight * projected(g.fullStencil,0);
            out.derivative[2] = qfWeight * projected(g.fullStencil,2);
            out.derivative[0] = -out.derivative[1] - out.derivative[2];
            out.electricDerivative[1] = -electricWeight * projected(g.insulatorTangentStencil,0);
            out.electricDerivative[2] = -electricWeight * projected(g.insulatorTangentStencil,2);
            out.electricDerivative[0] = -out.electricDerivative[1] - out.electricDerivative[2];
            out.logDensityDerivative = qfWeight * electricWeight *
                (gradient[0]*(q[0]+e[0])+gradient[1]*(q[1]+e[1])) / out.field;
        }
        return out;
    }
    const auto& s = interfaceParallel ? g.interfaceStencil : g.stencil;
    const auto [gx, gy] = tri3Gradient(std::array<Real, 3>{z(i), z(j), z(k)}, s);
    ElementHighFieldDrive out;out.electric=useElectric;out.field=std::hypot(gx,gy);
    const bool differentiable = usesMasettiElementHighField(config)
        ? out.field > 0.0 : out.field >= 100. / config.internalFieldToVPerM;
    if (differentiable) {
        out.derivative[1]=(gx*s[0]+gy*s[1])/out.field;
        out.derivative[2]=(gx*s[2]+gy*s[3])/out.field;
        out.derivative[0]=-out.derivative[1]-out.derivative[2];
    }
    return out;
}

inline void updateSurfaceMobilityCellGeometry(
    MobilityModelConfig& config,
    const DeviceMesh& mesh,
    const std::vector<std::vector<Index>>& edgeCells,
    const VectorXd& psi,
    Real fieldFactor,
    const std::vector<Material>* cellMaterials = nullptr)
{
    if (!isSurfaceMobilityModel(config))
        return;
    if (config.surface.cellNormalX.size() != mesh.numCells() ||
        config.surface.cellNormalY.size() != mesh.numCells() ||
        config.surface.cellDistances.size() != mesh.numCells()) {
        config.surface.cellNormalX.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        config.surface.cellNormalY.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        config.surface.cellDistances.assign(
            mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
        struct InterfaceSegment {
            Real ax;
            Real ay;
            Real bx;
            Real by;
            Real nx;
            Real ny;
            std::vector<std::string> regions;
        };
        std::vector<InterfaceSegment> interfaces;
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            std::vector<std::string> regions;
            for (Index adjacentCell : edgeCells.at(edgeId))
                regions.push_back(mesh.getRegion(
                    mesh.getCell(adjacentCell).region_id).name);
            if (regions.size() < 2 || edge.length <= 1.0e-30)
                continue;
            // With no explicit selector, Sentaurus Enormal uses the nearest
            // semiconductor/insulator interface.  Do not treat boundaries
            // between two transport regions as surface-scattering geometry.
            if (config.surface.surfaceInterface.empty() &&
                cellMaterials != nullptr) {
                bool hasTransport = false;
                bool hasInsulator = false;
                for (Index adjacentCell : edgeCells.at(edgeId)) {
                    const Material& material = cellMaterials->at(
                        static_cast<std::size_t>(adjacentCell));
                    const bool transport = material.mun > 0.0 || material.mup > 0.0;
                    hasTransport = hasTransport || transport;
                    hasInsulator = hasInsulator || !transport;
                }
                if (!hasTransport || !hasInsulator)
                    continue;
            }
            // A configured interface is an exact physical selector, not only
            // a per-cell applicability test.  Filter the geometry candidates
            // here so internal same-region edges do not participate in the
            // nearest-interface search.  This also changes the preprocessing
            // cost from O(cells * all_edges) to O(cells * selected_interface).
            if (!config.surface.surfaceInterface.empty()) {
                if (config.surface.surfaceInterface.size() != 2)
                    throw std::invalid_argument(
                        "surface mobility surface_interface must contain exactly two region names.");
                const std::string& interfaceA =
                    config.surface.surfaceInterface.at(0);
                const std::string& interfaceB =
                    config.surface.surfaceInterface.at(1);
                const bool hasA = std::find(
                    regions.begin(), regions.end(), interfaceA) != regions.end();
                const bool hasB = std::find(
                    regions.begin(), regions.end(), interfaceB) != regions.end();
                if (!hasA || !hasB)
                    continue;
            }
            const Node& a = mesh.getNode(edge.n0);
            const Node& b = mesh.getNode(edge.n1);
            interfaces.push_back({
                a.x, a.y, b.x, b.y,
                -(b.y - a.y) / edge.length,
                 (b.x - a.x) / edge.length,
                std::move(regions)});
        }
        if(usesElementDistanceLombardi(config)) {
            if(interfaces.empty())throw std::invalid_argument("Element Lombardi requires a semiconductor-insulator interface");
            config.surface.nodeDistances.assign(mesh.numNodes(),std::numeric_limits<Real>::infinity());
            for(Index n=0;n<mesh.numNodes();++n) {
                const auto& point=mesh.getNode(n);
                for(const auto& s:interfaces) {
                    Real dx=s.bx-s.ax,dy=s.by-s.ay;
                    Real t=std::clamp(((point.x-s.ax)*dx+(point.y-s.ay)*dy)/(dx*dx+dy*dy),0.,1.);
                    config.surface.nodeDistances[n]=std::min(config.surface.nodeDistances[n],std::hypot(point.x-s.ax-t*dx,point.y-s.ay-t*dy));
                }
            }
        }
        // Applicability depends on the region and fixed interface selectors,
        // not on the cell. Preserve interface order for nearest-distance ties.
        std::unordered_map<Index,std::vector<const InterfaceSegment*>> interfacesByRegion;
        for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
            const Region& region = mesh.getRegion(mesh.getCell(cellId).region_id);
            if(usesElementDistanceLombardi(config)) {
                const auto& cell=mesh.getCell(cellId);
                if(cell.type!=CellType::Tri3 || cell.node_ids.size()!=3)throw std::invalid_argument("Element Lombardi requires triangles");
                const auto& p0=mesh.getNode(cell.node_ids[0]);const auto& p1=mesh.getNode(cell.node_ids[1]);const auto& p2=mesh.getNode(cell.node_ids[2]);
                Real x1=p1.x-p0.x,y1=p1.y-p0.y,x2=p2.x-p0.x,y2=p2.y-p0.y,det=x1*y2-x2*y1;
                if(std::abs(det)<1e-300)throw std::invalid_argument("Degenerate element Lombardi triangle");
                const auto& distance=config.surface.nodeDistances;
                Real d0=distance[cell.node_ids[0]],d1=distance[cell.node_ids[1]]-d0,d2=distance[cell.node_ids[2]]-d0;
                config.surface.cellNormalX[cellId]=(d1*y2-d2*y1)/det;
                config.surface.cellNormalY[cellId]=(x1*d2-x2*d1)/det;
                config.surface.cellDistances[cellId]=d0+(d1+d2)/3;
                continue;
            }
            const auto [cx, cy] = cellCentroid(mesh, cellId);
            Real nearest = std::numeric_limits<Real>::infinity();
            const Index regionId=mesh.getCell(cellId).region_id;
            auto [applicable,inserted]=interfacesByRegion.try_emplace(regionId);
            if(inserted)for(const auto& segment:interfaces)
                if(surfaceMobilityAppliesToRegionPair(config,region.name,segment.regions))
                    applicable->second.push_back(&segment);
            for (const InterfaceSegment* candidate : applicable->second) {
                const InterfaceSegment& segment=*candidate;
                const Real abx = segment.bx - segment.ax;
                const Real aby = segment.by - segment.ay;
                const Real length2 = abx * abx + aby * aby;
                const Real projection = std::clamp(
                    ((cx - segment.ax) * abx + (cy - segment.ay) * aby) /
                        length2,
                    0.0, 1.0);
                const Real nearestX = segment.ax + projection * abx;
                const Real nearestY = segment.ay + projection * aby;
                const Real distance = std::hypot(cx - nearestX, cy - nearestY);
                if (distance < nearest) {
                    nearest = distance;
                    const bool distanceNormal = isIALMobilityModel(config) && distance > 0.0;
                    config.surface.cellNormalX[cellId] = distanceNormal
                        ? (cx - nearestX) / distance : segment.nx;
                    config.surface.cellNormalY[cellId] = distanceNormal
                        ? (cy - nearestY) / distance : segment.ny;
                    config.surface.cellDistances[cellId] = distance;
                }
            }
        }
    }
    if (usesElementHighField(config)) {
        if (!cellMaterials)
            throw std::invalid_argument("HFS requires material geometry");
        updateElementHighFieldGeometry(config, mesh, edgeCells, *cellMaterials);
    }
    config.surface.cellNormalFields.assign(
        mesh.numCells(), std::numeric_limits<Real>::quiet_NaN());
    for (Index cellId = 0; cellId < mesh.numCells(); ++cellId) {
        if (!std::isfinite(config.surface.cellNormalX[cellId]) ||
            !std::isfinite(config.surface.cellNormalY[cellId]))
            continue;
        bool validGradient = false;
        Real doubleArea = 0.0;
        const Point2 gradient = cellScalarGradient(
            mesh, mesh.getCell(cellId), [&](Index node) {
                return psi(static_cast<int>(node));
            }, validGradient, doubleArea);
        if (!validGradient)
            continue;
        config.surface.cellNormalFields[cellId] = std::abs(
            gradient.x() * config.surface.cellNormalX[cellId] +
            gradient.y() * config.surface.cellNormalY[cellId]) * fieldFactor;
    }
}

inline Real liveSurfaceNormalFieldForCell(
    const MobilityModelConfig& config,
    const DeviceMesh& mesh,
    const VectorXd& psi,
    Index cellId,
    const VectorXd* psiLow = nullptr)
{
    if (cellId >= config.surface.cellNormalX.size() ||
        cellId >= config.surface.cellNormalY.size() ||
        !std::isfinite(config.surface.cellNormalX[cellId]) ||
        !std::isfinite(config.surface.cellNormalY[cellId])) {
        return std::numeric_limits<Real>::quiet_NaN();
    }
    const Cell& cell = mesh.getCell(cellId);
    if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
        return std::numeric_limits<Real>::quiet_NaN();
    const Node& p0 = mesh.getNode(cell.node_ids[0]);
    const Node& p1 = mesh.getNode(cell.node_ids[1]);
    const Node& p2 = mesh.getNode(cell.node_ids[2]);
    const Real dx10 = p1.x - p0.x;
    const Real dy10 = p1.y - p0.y;
    const Real dx20 = p2.x - p0.x;
    const Real dy20 = p2.y - p0.y;
    const Real det = dx10 * dy20 - dy10 * dx20;
    if (std::abs(det) <= 1.0e-300)
        return std::numeric_limits<Real>::quiet_NaN();
    if (psiLow) {
        using numerics::SplitCoordinate;
        const auto drop = [&](Index to) {
            const Index from = cell.node_ids[0];
            return SplitCoordinate::sum(psi[to], -psi[from])
                .added(SplitCoordinate::sum((*psiLow)[to], -(*psiLow)[from]));
        };
        const Real nx = config.surface.cellNormalX[cellId];
        const Real ny = config.surface.cellNormalY[cellId];
        const auto alongFirst = SplitCoordinate::sum(dy20 * nx, -dx20 * ny);
        const auto alongSecond = SplitCoordinate::sum(dx10 * ny, -dy10 * nx);
        // Round the projected field only after combining the two potential drops.
        return std::abs(drop(cell.node_ids[1]).multiplied(alongFirst)
            .added(drop(cell.node_ids[2]).multiplied(alongSecond))
            .divided(det).scaled(config.surface.coordinateFieldFactor).hi);
    }
    const Real dv10 = psi(static_cast<int>(cell.node_ids[1])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real dv20 = psi(static_cast<int>(cell.node_ids[2])) -
        psi(static_cast<int>(cell.node_ids[0]));
    const Real gradientX = (dv10 * dy20 - dv20 * dy10) / det;
    const Real gradientY = (dx10 * dv20 - dx20 * dv10) / det;
    return std::abs(
        gradientX * config.surface.cellNormalX[cellId] +
        gradientY * config.surface.cellNormalY[cellId]) *
        config.surface.coordinateFieldFactor;
}

} // namespace vela::detail
