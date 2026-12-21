#include "vela/post/BoxCurrentProjection.h"
#include "vela/equation/ExtendedPhuMobPopulation.h"
#include "vela/physics/ExtendedPhuMobEvaluation.h"

#include "vela/discretization/ScharfetterGummel.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/equation/FiniteVolumeGeometry.h"
#include "vela/equation/SurfaceFields.h"
#include "vela/equation/Tri3LocalForwardAD.h"
#include "vela/mesh/AverageBox.h"
#include "vela/mesh/ClippedVoronoi.h"
#include "vela/physics/CarrierStatistics.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>

namespace vela {
namespace {

using Scalar = ArithmeticReal;
using Dual = ArithmeticPhuMobTriangleResult::Dual;
using Vector = std::array<Dual, 2>;
using TriangleValues = std::array<Dual, 3>;

Dual magnitude(const Vector& vector)
{
    Dual result(std::hypot(vector[0].value, vector[1].value));
    if (result.value > 0)
        for (std::size_t k = 0; k < result.derivative.size(); ++k)
            result.derivative[k] =
                (vector[0].value / result.value) * vector[0].derivative[k] +
                (vector[1].value / result.value) * vector[1].derivative[k];
    return result;
}

Vector gradient(const std::array<Scalar, 4>& gradients, const Dual& first, const Dual& second)
{
    return {first * gradients[0] + second * gradients[2],
            first * gradients[1] + second * gradients[3]};
}

Dual surfaceMobility(const Dual& bulk, const Dual& field, Scalar distance, Scalar impurity,
                     Scalar temperature, const ArithmeticPhuMobTransportCoefficients::Lombardi& p)
{
    if (!(bulk.value > 0) || !std::isfinite(distance) || field.value == 0)
        return bulk;
    const auto F = field.value;
    const auto inverse = elementLombardiInverse(F, distance, impurity, temperature, p);
    const auto mu = 1 / (1 / bulk.value + inverse);
    const auto z = p.C * std::pow(temperature / 300, -p.k) *
        std::pow((impurity + p.N2) / p.N0, p.lambda) * std::pow(F, Scalar(2) / 3);
    const auto den = p.B + z;
    const auto acoustic = (p.B + z / 3) / (den * den);
    const auto roughness = p.A * std::pow(F / 100, p.A) / (p.delta * F) + 3 * F * F / p.eta;
    const auto damping = p.criticalLength > 1 ? Scalar(1) : std::exp(-distance / p.criticalLength);
    const auto bulkSlope = mu / bulk.value;
    const auto fieldSlope = -mu * mu * damping *
        (p.acousticFactor * acoustic + p.roughnessFactor * roughness);
    return Dual(mu) + (bulk - bulk.value) * (bulkSlope * bulkSlope) + (field - F) * fieldSlope;
}

Dual saturatedMobility(const Dual& low, const Dual& field,
                       const ArithmeticPhuMobTransportCoefficients::HighField& p)
{
    const Scalar cutoff = p.cutoff_V_per_m;
    const auto mu = elementCanali(low.value, field.value, p, cutoff);
    if (field.value < cutoff || low.value <= 0)
        return low;
    const auto z = low.value * field.value / p.saturationVelocity;
    const auto slope = std::pow(1 + std::pow(z, p.beta), -1 - 1 / p.beta);
    const auto fieldSlope = -low.value * low.value / p.saturationVelocity *
        std::pow(z, p.beta - 1) * slope;
    return Dual(mu) + (low - low.value) * slope + (field - field.value) * fieldSlope;
}

Dual ionization(const Dual& field, const ArithmeticElementIonizationCurve& p, Scalar minimum, bool smooth)
{
    if (field.value <= 0 || field.value < minimum)
        return {};
    const auto crossover = p.switchField_V_per_m;
    if (smooth && crossover > 0 && field.value > .95L * crossover && field.value < 1.05L * crossover &&
        (p.lowA_per_m != p.highA_per_m || p.lowB_V_per_m != p.highB_V_per_m)) {
        // Match both values and slopes at the ends of the transition.
        constexpr Scalar frequency = 10 * std::numbers::pi_v<Scalar>;
        const auto angle = frequency * (field.value / crossover - 1);
        const auto weight = Dual((1 + std::sin(angle)) / 2) +
            (field - field.value) * (frequency * std::cos(angle) / (2 * crossover));
        const auto low = Dual(p.lowA_per_m) * detail::dualExp(-Dual(p.lowB_V_per_m) / field);
        const auto high = Dual(p.highA_per_m) * detail::dualExp(-Dual(p.highB_V_per_m) / field);
        return low + (high - low) * weight;
    }
    const bool high = field.value >= crossover;
    const auto a = high ? p.highA_per_m : p.lowA_per_m;
    const auto b = high ? p.highB_V_per_m : p.lowB_V_per_m;
    return Dual(a) * detail::dualExp(-Dual(b) / field);
}

Dual populationEdge(const std::array<ArithmeticFermiPopulationVertex, 3>& points,
                    std::size_t i, std::size_t j, std::size_t carrier,
                    Scalar potentialScale, Scalar vt, Scalar coefficient,
                    CarrierStatisticsModel model, bool quantumTransport)
{
    const auto& a = points[i];
    const auto& b = points[j];
    const bool electron = carrier == 0;
    std::optional<std::array<Scalar, 2>> quantum;
    if (quantumTransport)
        quantum = std::array{a.quantumPotential_V[carrier], b.quantumPotential_V[carrier]};
    const auto value = sgFermiPopulationEdge(a.potential, b.potential,
        electron ? a.electrons : a.holes, electron ? b.electrons : b.holes,
        electron ? a.electronIntrinsic : a.holeIntrinsic, electron ? b.electronIntrinsic : b.holeIntrinsic,
        electron ? a.electronDOS : a.holeDOS, electron ? b.electronDOS : b.holeDOS,
        electron ? potentialScale : -potentialScale, vt, coefficient, model, quantum);
    Dual flux(value.flux);
    flux.derivative[3 * i] = -value.potential1;
    flux.derivative[3 * j] = value.potential1;
    flux.derivative[3 * i + carrier + 1] = value.population0;
    flux.derivative[3 * j + carrier + 1] = value.population1;
    if (quantum) {
        flux.derivative[9 + 2 * i + carrier] = value.quantum0;
        flux.derivative[9 + 2 * j + carrier] = value.quantum1;
    }
    return flux;
}

} // namespace

ArithmeticPhuMobTriangleResult evaluateArithmeticPhuMobTriangle(
    const ArithmeticPhuMobTriangle& geometry, const std::array<ArithmeticFermiPopulationVertex, 3>& state,
    const ArithmeticPhuMobTransportCoefficients& coefficients,
    Scalar vt, Scalar temperature, bool mobilityContactField, bool ionizationContactField, Scalar potentialScale_V,
    CarrierStatisticsModel model, const ExtendedPhuMobTangentOptions& tangent)
{
    if (!(vt > 0 && temperature > 0 && potentialScale_V > 0) || geometry.sourceVertex >= 3)
        throw std::invalid_argument("Invalid extended PhuMob triangle");
    if (!(tangent.avalancheRoundoffFactor >= 0) || !std::isfinite(tangent.avalancheRoundoffFactor))
        throw std::invalid_argument("Invalid avalanche roundoff tangent scale");
    if (!(tangent.avalancheStrength >= 0 && tangent.avalancheStrength <= 1))
        throw std::invalid_argument("Invalid avalanche continuation strength");
    const auto x1 = geometry.coordinates[1][0] - geometry.coordinates[0][0];
    const auto y1 = geometry.coordinates[1][1] - geometry.coordinates[0][1];
    const auto x2 = geometry.coordinates[2][0] - geometry.coordinates[0][0];
    const auto y2 = geometry.coordinates[2][1] - geometry.coordinates[0][1];
    const auto determinant = x1 * y2 - x2 * y1;
    if (determinant == 0 || !std::isfinite(determinant))
        throw std::invalid_argument("Degenerate extended PhuMob triangle");
    const std::array fullGradient{y2 / determinant, -x2 / determinant, -y1 / determinant, x1 / determinant};
    TriangleValues psi, electrons, holes;
    for (std::size_t k = 0; k < 3; ++k) {
        psi[k] = Dual::variable(state[k].potential, 3 * k);
        electrons[k] = Dual::variable(state[k].electrons, 3 * k + 1);
        holes[k] = Dual::variable(state[k].holes, 3 * k + 2);
    }
    const auto electric = gradient(fullGradient, (psi[1] - psi[0]) * potentialScale_V,
                                   (psi[2] - psi[0]) * potentialScale_V);
    const auto electricMagnitude = magnitude(electric);
    const auto normal = detail::dualAbs(electric[0] * geometry.surfaceNormal[0] +
                                        electric[1] * geometry.surfaceNormal[1]);
    // Use the P1 gradient of the distance to the interface as in SurfaceFields.
    // Its length matters at corners. Only HFS uses the projected electric field.
    const auto parallel = [&]() -> Dual {
        if (!coefficients.interfaceParallelHighField)
            return {};
        const auto& n = geometry.surfaceNormal;
        const auto dot = electric[0] * n[0] + electric[1] * n[1];
        return magnitude(Vector{electric[0] - dot * n[0], electric[1] - dot * n[1]});
    }();
    const auto cellMeasure = geometry.vertexMeasure[0] + geometry.vertexMeasure[1] + geometry.vertexMeasure[2];
    if (cellMeasure == 0 && std::ranges::all_of(geometry.vertexMeasure, [](auto value) { return value == 0; }))
        return {};
    if (!(cellMeasure > 0) || !std::isfinite(cellMeasure))
        throw std::invalid_argument("Invalid extended PhuMob control volumes");

    ArithmeticPhuMobTriangleResult out;
    const bool atAvalancheElectrode = geometry.touchesExternalElectrode.value_or(geometry.touchesContact);
    const bool atMobilityElectrode = geometry.touchesExternalElectrodeVertex.value_or(geometry.touchesContact);
    for (std::size_t carrier = 0; carrier < 2; ++carrier) {
        const bool electron = carrier == 0;
        const auto species = electron ? CarrierType::Electron : CarrierType::Hole;
        const auto& density = electron ? electrons : holes;
        const auto sign = electron ? Scalar(1) : Scalar(-1);
        std::array<Scalar, 3> intrinsic, dos;
        TriangleValues correction, quantum;
        for (std::size_t k = 0; k < 3; ++k) {
            intrinsic[k] = electron ? state[k].electronIntrinsic : state[k].holeIntrinsic;
            dos[k] = electron ? state[k].electronDOS : state[k].holeDOS;
            if (!(density[k].value > 0 && intrinsic[k] > 0 && dos[k] > 0))
                throw std::domain_error("Extended PhuMob requires positive populations and DOS");
            if (tangent.quantumTransport)
                quantum[k] = Dual::variable(state[k].quantumPotential_V[carrier], 9 + 2 * k + carrier);
            const auto factor = extendedFermiDegeneracy(static_cast<long double>(density[k].value) / dos[k], model);
            correction[k] = Dual(static_cast<Scalar>(factor.logCorrection)) +
                (density[k] - density[k].value) * static_cast<Scalar>(factor.logSlope / density[k].value);
            if (tangent.quantumTransport)
                correction[k] = correction[k] + quantum[k] / vt;
        }
        const auto drop = [&](std::size_t i, std::size_t j) {
            Dual logRatio(arithmeticPopulationLogRatio(density[i].value, density[j].value));
            logRatio.derivative[3 * i + carrier + 1] += 1 / density[i].value;
            logRatio.derivative[3 * j + carrier + 1] -= 1 / density[j].value;
            const auto classical = (psi[j] - psi[i]) * (sign * potentialScale_V / vt) +
                arithmeticPopulationLogRatio(intrinsic[j], intrinsic[i]);
            return (classical + logRatio + (correction[i] - correction[j])) * vt;
        };
        const auto firstDrop = drop(0, 1), secondDrop = drop(0, 2);
        const auto drive = magnitude(gradient(geometry.partialLayerGradient, firstDrop, secondDrop));
        const bool useElectricHfs = atMobilityElectrode && mobilityContactField;
        const Scalar reference = coefficients.interfaceHfsRefDensity_m3[carrier];
        const bool blendInterfaceHfs = reference > 0 && geometry.insulatorTangentGradient && !useElectricHfs;
        Vector qfGradient{}, projectedPotentialGradient{};
        if (blendInterfaceHfs) {
            // The population edge drop is the signed quasi-Fermi difference.
            qfGradient = gradient(fullGradient, sign * firstDrop, sign * secondDrop);
            projectedPotentialGradient = gradient(*geometry.insulatorTangentGradient,
                (psi[1] - psi[0]) * potentialScale_V, (psi[2] - psi[0]) * potentialScale_V);
        }
        const bool useElectricAvalanche = ionizationContactField && atAvalancheElectrode;
        const auto ionizationField = useElectricAvalanche ? electricMagnitude : drive;

        TriangleValues mobility;
        Dual mean;
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& vertex = state[k];
            const ExtendedPhuMobScalarState local{
                vertex.donors, vertex.acceptors, vertex.electrons, vertex.holes, temperature};
            const auto [value, slopes] = evaluateExtendedPhuMobWithLogDensityDerivatives(
                species, local, coefficients.bulk);
            Dual bulk(static_cast<Scalar>(value));
            bulk.derivative[3 * k + 1] = static_cast<Scalar>(slopes.electrons / vertex.electrons);
            bulk.derivative[3 * k + 2] = static_cast<Scalar>(slopes.holes / vertex.holes);
            const auto hfsField = coefficients.interfaceParallelHighField ? parallel : blendInterfaceHfs
                ? magnitude(detail::blendInterfaceHfsGradient(qfGradient, projectedPotentialGradient, density[k], reference))
                : (useElectricHfs ? electricMagnitude : drive);
            mobility[k] = saturatedMobility(surfaceMobility(bulk, normal, geometry.interfaceDistance[k],
                vertex.donors + vertex.acceptors, temperature, coefficients.surface[carrier]),
                tangent.freezeHighFieldDrive ? Dual(hfsField.value) : hfsField, coefficients.highField[carrier]);
            mean = mean + mobility[k] * (geometry.vertexMeasure[k] / cellMeasure);
        }
        TriangleValues edge;
        out.mobility_m2_per_Vs[carrier] = mean.value;
        for (std::size_t k = 0; k < 3; ++k) {
            edge[k] = populationEdge(state, k, (k + 1) % 3, carrier, potentialScale_V,
                vt, vt, model, tangent.quantumTransport);
            out.edgeFlux[carrier][k] = edge[k] * mean * geometry.edgeCouple[k];
        }
        if (tangent.avalancheStrength == 0 && !tangent.quantumTransport && !coefficients.interfaceParallelHighField)
            continue;
        const auto best = geometry.sourceVertex;
        TriangleValues fromSource;
        fromSource[(best + 1) % 3] = edge[best];
        fromSource[(best + 2) % 3] = -edge[(best + 2) % 3];
        const auto& stencil = atAvalancheElectrode ? fullGradient : geometry.partialLayerGradient;
        const auto j = gradient(stencil, fromSource[1] - fromSource[0], fromSource[2] - fromSource[0]);
        if (tangent.quantumTransport || coefficients.interfaceParallelHighField) {
            const auto currentScale = -sign * constants::arithmeticConstants<long double>().q * mean.value;
            const auto report = coefficients.projectBoxCurrent
                ? detail::projectBoxCurrent(geometry.coordinates, geometry.edgeCouple, cellMeasure,
                    fullGradient, std::array{edge[0].value, edge[1].value, edge[2].value})
                : std::array{j[0].value, j[1].value};
            for (int axis = 0; axis < 2; ++axis)
                out.currentDensity_A_per_m2[carrier][axis] = currentScale * report[axis];
        }
        if (tangent.avalancheStrength == 0)
            continue;
        const auto alpha = [&] {
            if (coefficients.okutoCrowell) {
                const auto result = evaluateOkutoCrowell(
                    ionizationField.value, temperature, (*coefficients.okutoCrowell)[carrier]);
                return Dual(result.inverse_m) +
                    (ionizationField - ionizationField.value) * result.derivative_per_V;
            }
            return ionization(ionizationField,
                electron ? coefficients.ionization.electron : coefficients.ionization.hole,
                coefficients.ionization.minimumField_V_per_m, coefficients.smoothIonizationSwitch);
        }();
        auto current = magnitude(j);
        // The current direction can be determined by the subtraction of two
        // almost equal SG terms. Attenuate only the norm tangent at that scale.
        if (tangent.avalancheRoundoffFactor > 0 && current.value > 0) {
            const auto edgeRoundoff = [&](std::size_t i, std::size_t k) {
                const auto drift = (psi[k].value - psi[i].value) * (sign * potentialScale_V / vt) +
                    arithmeticPopulationLogRatio(intrinsic[k], intrinsic[i]) +
                    (correction[i].value - correction[k].value);
                return (std::numeric_limits<Scalar>::epsilon() * vt) *
                    std::max(density[i].value, density[k].value) * (1 + std::abs(drift));
            };
            const auto next = (best + 1) % 3;
            const auto prev = (best + 2) % 3;
            std::array<Scalar, 3> nodalRadius{};
            nodalRadius[next] = edgeRoundoff(best, next);
            nodalRadius[prev] = edgeRoundoff(best, prev);
            const auto radius = [&](std::size_t axis) {
                return std::abs(stencil[axis] + stencil[axis + 2]) * nodalRadius[0] +
                    std::abs(stencil[axis]) * nodalRadius[1] +
                    std::abs(stencil[axis + 2]) * nodalRadius[2];
            };
            const auto uncertainty = tangent.avalancheRoundoffFactor * std::hypot(radius(0), radius(1));
            const auto weight = current.value / std::hypot(current.value, uncertainty);
            for (auto& partial : current.derivative)
                partial *= weight;
        }
        const auto source = alpha * mobility[best] * current * tangent.avalancheStrength;
        out.generation_m3_per_s[carrier] = source.value;
        const auto& sourceMeasure = geometry.avalancheMeasure ? *geometry.avalancheMeasure : geometry.vertexMeasure;
        for (std::size_t k = 0; k < 3; ++k)
            out.avalanche[k] = out.avalanche[k] + source * sourceMeasure[k];
    }
    return out;
}


ExtendedPhuMobMeshSupport prepareExtendedPhuMobMesh(
    const DeviceMesh& mesh, Scalar lengthScale_m, const ExtendedPhuMobMeshOptions& options)
{
    if (!(lengthScale_m > 0) || !std::isfinite(lengthScale_m) ||
        mesh.poissonPermittivityPolicy() != BoxGeometryBuilder::PoissonPermittivityPolicy::CellMaterial)
        throw std::invalid_argument("Extended PhuMob requires cell-material AverageBox geometry");

    ExtendedPhuMobMeshSupport result;
    result.siliconArea_m2.resize(mesh.numNodes());
    result.electrodeOwner.assign(mesh.numNodes(), -1);
    for (const auto& contact : mesh.contacts()) {
        for (auto node : contact.node_ids) {
            auto& owner = result.electrodeOwner.at(node);
            if (owner >= 0)
                throw std::invalid_argument("Overlapping extended PhuMob contacts");
            owner = static_cast<int>(result.electrodes.size());
        }
        result.electrodes.push_back(contact.name);
    }

    using Point = std::array<Scalar, 2>;
    const auto coordinate = [&](Index node) {
        const auto [x, y] = mesh.arithmeticCoordinates(node);
        return Point{x, y};
    };
    const auto delta = [](const Point& a, const Point& b) { return Point{b[0] - a[0], b[1] - a[1]}; };
    const auto dot = [](const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1]; };
    const auto adjacency = detail::buildEdgeCellMap(mesh);
    const auto edgeIds = detail::buildCellEdgeMap(adjacency, mesh);
    const auto faces = buildArithmeticAverageCellBox(mesh);
    std::vector<int> role(mesh.numCells());
    for (const auto& cell : mesh.cells()) {
        const auto& name = mesh.getRegion(cell.region_id).material;
        role[cell.id] = name == "Si" ? 1 : (name == "PolySi" || name == "PolySilicon") ? 2 : 0;
    }
    std::vector<std::array<Point, 2>> interfaces;
    std::vector<bool> boundary(mesh.numEdges());
    detail::NativeElectrodeAdjacency electrodes;
    std::set<std::pair<Index, Index>> metalEdges;
    if (options.metalInterfaceEdges) {
        electrodes = detail::nativeElectrodeAdjacency(mesh, *options.metalInterfaceEdges);
        for (const auto& edge : *options.metalInterfaceEdges)
            metalEdges.insert(std::minmax(edge[0], edge[1]));
    }
    for (const auto& edge : mesh.edges()) {
        const auto& adjacent = adjacency.at(edge.id);
        const auto transport = std::ranges::count_if(adjacent, [&](auto cell) { return role[cell] != 0; });
        const bool splitMetalInterface = adjacent.size() == 1 && metalEdges.contains(std::minmax(edge.n0, edge.n1));
        boundary[edge.id] = transport == 1 && !splitMetalInterface;
        if (adjacent.size() == 2 && transport == 1)
            interfaces.push_back({coordinate(edge.n0), coordinate(edge.n1)});
    }
    std::vector<Scalar> distance(mesh.numNodes(), std::numeric_limits<Scalar>::infinity());
    for (Index node = 0; node < mesh.numNodes(); ++node) {
        const auto point = coordinate(node);
        for (const auto& segment : interfaces) {
            const auto direction = delta(segment[0], segment[1]);
            const auto position = delta(segment[0], point);
            const auto projection = std::clamp(dot(position, direction) / dot(direction, direction), Scalar(0), Scalar(1));
            distance[node] = std::min(distance[node], std::hypot(position[0] - projection * direction[0],
                                                                  position[1] - projection * direction[1]));
        }
    }
    for (const auto& cell : mesh.cells()) {
        if (!role[cell.id])
            continue;
        if (cell.type != CellType::Tri3 || cell.node_ids.size() != 3)
            throw std::invalid_argument("Extended PhuMob requires Tri3 cells");
        ExtendedPhuMobMeshSupport::Cell entry{};
        entry.silicon = role[cell.id] == 1;
        auto& geom = entry.geometry;
        geom.edgeCouple = faces.at(cell.id);
        if (options.metalInterfaceEdges) {
            geom.touchesExternalElectrode = electrodes.edgeCells.at(cell.id);
            geom.touchesExternalElectrodeVertex = electrodes.vertexCells.at(cell.id);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            const auto i = cell.node_ids[k], j = cell.node_ids[(k + 1) % 3];
            entry.nodes[k] = i;
            const auto position = coordinate(i);
            geom.coordinates[k] = {(position[0] - coordinate(cell.node_ids[0])[0]) * lengthScale_m,
                (position[1] - coordinate(cell.node_ids[0])[1]) * lengthScale_m};
            geom.interfaceDistance[k] = distance[i] * lengthScale_m;
            const auto edge = delta(position, coordinate(j));
            const auto area = geom.edgeCouple[k] * dot(edge, edge) * lengthScale_m * lengthScale_m / 4;
            geom.vertexMeasure[k] += area;
            geom.vertexMeasure[(k + 1) % 3] += area;
            geom.touchesContact |= result.electrodeOwner[i] >= 0;
        }
        if (entry.silicon && options.clippedAvalancheVolumes) {
            std::array<Eigen::Matrix<Scalar, 2, 1>, 3> corners;
            for (std::size_t k = 0; k < corners.size(); ++k)
                corners[k] = {geom.coordinates[k][0], geom.coordinates[k][1]};
            geom.avalancheMeasure = detail::clippedVoronoiTriangleAreas(corners);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            if (entry.silicon)
                result.siliconArea_m2[entry.nodes[k]] += geom.vertexMeasure[k];
            const auto best = geom.sourceVertex;
            if (geom.vertexMeasure[k] > geom.vertexMeasure[best] ||
                (geom.vertexMeasure[k] == geom.vertexMeasure[best] && entry.nodes[k] < entry.nodes[best]))
                geom.sourceVertex = k;
        }

        const auto a = delta(coordinate(entry.nodes[0]), coordinate(entry.nodes[1]));
        const auto b = delta(coordinate(entry.nodes[0]), coordinate(entry.nodes[2]));
        const auto determinant = (a[0] * b[1] - a[1] * b[0]) * lengthScale_m;
        if (determinant == 0 || !std::isfinite(determinant))
            throw std::invalid_argument("Degenerate extended PhuMob geometry");
        Point first{b[1] / determinant, -b[0] / determinant};
        Point second{-a[1] / determinant, a[0] / determinant};
        if (std::ranges::all_of(geom.interfaceDistance, [](auto x) { return std::isfinite(x); })) {
            const auto d1 = (distance[entry.nodes[1]] - distance[entry.nodes[0]]) * lengthScale_m;
            const auto d2 = (distance[entry.nodes[2]] - distance[entry.nodes[0]]) * lengthScale_m;
            geom.surfaceNormal = {first[0] * d1 + second[0] * d2, first[1] * d1 + second[1] * d2};
        }
        const auto projectedGradient = [&](bool insulatorOnly) -> std::optional<std::array<Scalar, 4>> {
            std::optional<Point> tangent;
            for (auto edgeId : edgeIds.at(cell.id)) {
                if (!boundary[edgeId] || (insulatorOnly && adjacency.at(edgeId).size() != 2)) continue;
                const auto& edge = mesh.getEdge(edgeId);
                auto direction = delta(coordinate(edge.n0), coordinate(edge.n1));
                const auto length = std::hypot(direction[0], direction[1]);
                direction = {direction[0] / length, direction[1] / length};
                if (tangent && std::abs((*tangent)[0] * direction[1] - (*tangent)[1] * direction[0]) > 1e-12L)
                    return std::array<Scalar, 4>{};
                tangent = direction;
            }
            if (!tangent) return std::nullopt;
            const auto alongFirst = dot(first, *tangent), alongSecond = dot(second, *tangent);
            return std::array{alongFirst * (*tangent)[0], alongFirst * (*tangent)[1],
                alongSecond * (*tangent)[0], alongSecond * (*tangent)[1]};
        };
        geom.partialLayerGradient = {first[0], first[1], second[0], second[1]};
        if (!geom.touchesExternalElectrode.value_or(geom.touchesContact))
            geom.partialLayerGradient = projectedGradient(false).value_or(geom.partialLayerGradient);
        if (entry.silicon && options.interfaceHfsInterpolation)
            geom.insulatorTangentGradient = projectedGradient(true);
        result.cells.push_back(entry);
    }
    return result;
}

ExtendedIalPopulationContinuity assembleExtendedPhuMobPopulationContinuity(
    const ExtendedPhuMobMeshSupport& support, const DopingModel& doping,
    const ExtendedPopulationState& state, const ExtendedEquilibriumMaterials& material,
    const ArithmeticPhuMobTransportCoefficients& coefficients, const std::array<Scalar, 2>& polyMobility,
    Scalar vt, Scalar temperature, bool mobilityContactField, bool ionizationContactField,
    const RecombinationModel& recombination, const ArithmeticBoltzmannSourceCoefficients& source,
    std::span<const Index> portNodes, ExtendedContactCurrents* allContacts,
    std::span<const unsigned char> omitAvalancheJacobian,
    const ExtendedPhuMobTangentOptions& tangent, ExtendedPhuMobContinuityTerms* terms,
    ExtendedIalPopulationFields* fields)
{
    if constexpr (compiledArithmeticPrecision != ArithmeticPrecision::Extended80)
        throw std::logic_error("Extended PhuMob assembly requires the extended80 runner");
    const auto size = static_cast<int>(doping.numNodes());
    const int blocks = tangent.quantumTransport ? 5 : 3;
    if (size <= 0 || doping.numNodes() > static_cast<std::size_t>(std::numeric_limits<int>::max() / blocks) ||
        std::ssize(support.siliconArea_m2) != size || state.coordinates.size() != 3 * size ||
        state.quantumPotential_V.size() != (tangent.quantumTransport ? 2 * size : 0) ||
        material.intrinsic.size() != size || material.electronDOS.size() != size || material.holeDOS.size() != size ||
        material.electronIntrinsic.size() != size || material.holeIntrinsic.size() != size)
        throw std::invalid_argument("Invalid extended PhuMob population state");
    if (!omitAvalancheJacobian.empty() && omitAvalancheJacobian.size() != support.cells.size())
        throw std::invalid_argument("Avalanche Jacobian mask must match extended PhuMob cells");
    // The shared device assembler supplies TCAD populations and Poisson rows.
    // Convert only the local transport operands and convert tangents back.
    constexpr Scalar tcadToSI = 1000000;
    if (state.concentrationScale_m3 != tcadToSI)
        throw std::invalid_argument("Extended PhuMob uses the TCAD population view");
    std::vector<bool> port(size);
    for (auto node : portNodes)
        port.at(node) = true;
    ExtendedIalPopulationContinuity out;
    out.residual = ExtendedVector::Zero(2 * size);
    if (terms)
        *terms = {ExtendedVector::Zero(2 * size), ExtendedVector::Zero(2 * size),
                  ExtendedVector::Zero(2 * size), ExtendedVector::Zero(2 * size)};
    if (fields) {
        fields->currentArea.setZero(size);
        fields->srhRate.setZero(size);
        fields->augerRate.setZero(size);
        fields->mobilityArea.setZero(size);
        fields->avalancheArea.setZero(size);
        for (int carrier = 0; carrier < 2; ++carrier) {
            fields->mobilityIntegral[carrier].setZero(size);
            fields->avalancheIntegral[carrier].setZero(size);
            for (auto& component : fields->currentIntegral[carrier])
                component.setZero(size);
        }
    }
    for (auto& derivative : out.currentDerivative)
        derivative = ExtendedVector::Zero(blocks * size);
    std::vector<Eigen::Triplet<long double>> entries;
    entries.reserve(support.cells.size() * 50);
    std::vector<Eigen::Triplet<long double>> contactFlux;
    const auto add = [&](int row, int col, long double value) {
        if (value != 0)
            entries.emplace_back(row, col, value);
    };

    const long double currentScale = -constants::arithmeticConstants<long double>().q * 1e-6L;
    std::array<long double, 2> portCorrection{};
    std::vector<std::array<long double, 2>> current(support.electrodes.size()), currentCorrection(current.size());
    const auto accumulate = [](long double term, long double& sum, long double& correction) {
        const auto next = sum + term;
        correction += std::abs(sum) >= std::abs(term) ? (sum - next) + term : (term - next) + sum;
        sum = next;
    };
    for (std::size_t cellIndex = 0; cellIndex < support.cells.size(); ++cellIndex) {
        const auto& cell = support.cells[cellIndex];
        const bool omitAvalanche = !omitAvalancheJacobian.empty() && omitAvalancheJacobian[cellIndex];
        std::array<ArithmeticFermiPopulationVertex, 3> point;
        for (int k = 0; k < 3; ++k) {
            const auto i = cell.nodes[k];
            const auto impurity = doping.dopingOperandsForAssembly(i);
            point[k] = {static_cast<Scalar>(state.coordinates[i]),
                static_cast<Scalar>(state.coordinates[i + size] * tcadToSI),
                static_cast<Scalar>(state.coordinates[i + 2 * size] * tcadToSI),
                static_cast<Scalar>(material.electronIntrinsic[i] * tcadToSI), static_cast<Scalar>(material.holeIntrinsic[i] * tcadToSI),
                static_cast<Scalar>(material.electronDOS[i] * tcadToSI), static_cast<Scalar>(material.holeDOS[i] * tcadToSI),
                impurity[0] * tcadToSI, impurity[1] * tcadToSI};
            if (tangent.quantumTransport)
                point[k].quantumPotential_V = {static_cast<Scalar>(state.quantumPotential_V[i]),
                                               static_cast<Scalar>(state.quantumPotential_V[size + i])};
        }
        ArithmeticPhuMobTriangleResult local{};
        if (cell.silicon) {
            local = evaluateArithmeticPhuMobTriangle(cell.geometry, point, coefficients, vt, temperature,
                mobilityContactField, ionizationContactField,
                static_cast<Scalar>(state.potentialScale_V), material.statistics, tangent);
            if (fields) {
                const auto& transport = cell.geometry.vertexMeasure;
                // This uses geometric area, even if box weights were clipped.
                Scalar inverseArea = 0;
                if (coefficients.inverseAreaMobilityOutput) {
                    const auto& p = cell.geometry.coordinates;
                    const auto twiceArea = (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) -
                                           (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]);
                    inverseArea = 2 / std::abs(twiceArea);
                }
                const auto& avalanche = cell.geometry.avalancheMeasure ? *cell.geometry.avalancheMeasure : transport;
                for (int k = 0; k < 3; ++k) {
                    const auto node = cell.nodes[k];
                    const auto weight = coefficients.inverseAreaMobilityOutput ? inverseArea : transport[k];
                    fields->currentArea[node] += transport[k];
                    fields->mobilityArea[node] += weight;
                    fields->avalancheArea[node] += avalanche[k];
                    for (int carrier = 0; carrier < 2; ++carrier) {
                        fields->mobilityIntegral[carrier][node] += weight * local.mobility_m2_per_Vs[carrier];
                        fields->avalancheIntegral[carrier][node] += avalanche[k] * local.generation_m3_per_s[carrier];
                        for (int axis = 0; axis < 2; ++axis)
                            fields->currentIntegral[carrier][axis][node] += transport[k] * local.currentDensity_A_per_m2[carrier][axis];
                    }
                }
            }
        } else {
            for (int c = 0; c < 2; ++c)
                for (int k = 0; k < 3; ++k) {
                    const int j = (k + 1) % 3;
                    local.edgeFlux[c][k] = populationEdge(point, k, j, c,
                        static_cast<Scalar>(state.potentialScale_V), vt,
                        vt * polyMobility[c] * cell.geometry.edgeCouple[k], material.statistics,
                        tangent.quantumTransport);
                }
        }
        for (int c = 0; c < 2; ++c)
            for (int k = 0; k < 3; ++k) {
                const auto i = cell.nodes[k], j = cell.nodes[(k + 1) % 3];
                const auto row = c * size + static_cast<int>(i);
                const auto opposite = c * size + static_cast<int>(j);
                const auto& edge = local.edgeFlux[c][k];
                const auto& avalanche = local.avalanche[k];
                out.residual[row] += edge.value - avalanche.value;
                out.residual[opposite] -= edge.value;
                if (terms) {
                    terms->flux[row] += edge.value;
                    terms->flux[opposite] -= edge.value;
                    terms->absoluteFlux[row] += std::abs(edge.value);
                    terms->absoluteFlux[opposite] += std::abs(edge.value);
                    terms->avalanche[row] -= avalanche.value;
                }
                const auto mask = static_cast<int>(port[i]) - static_cast<int>(port[j]);
                for (int d = 0; d < 3 * blocks; ++d) {
                    const auto localNode = d < 9 ? d / 3 : (d - 9) / 2;
                    const auto block = d < 9 ? d % 3 : 3 + (d - 9) % 2;
                    const auto col = static_cast<int>(cell.nodes[localNode]) + block * size;
                    const auto scale = block == 1 || block == 2 ? tcadToSI : Scalar(1);
                    const auto partial = edge.derivative[d] * scale;
                    add(row, col, partial - (omitAvalanche ? 0 : avalanche.derivative[d] * scale));
                    add(opposite, col, -partial);
                    if (terms && tangent.quantumTransport && partial != 0.L) {
                        if (support.electrodeOwner[i] >= 0)
                            contactFlux.emplace_back(row, col, partial);
                        if (support.electrodeOwner[j] >= 0)
                            contactFlux.emplace_back(opposite, col, -partial);
                    }
                    if (mask)
                        out.currentDerivative[c][col] += currentScale * mask * partial;
                }
                if (mask)
                    accumulate(currentScale * mask * edge.value, out.current_A_per_um[c], portCorrection[c]);
                if (allContacts) {
                    const auto first = support.electrodeOwner[i], second = support.electrodeOwner[j];
                    if (first == second)
                        continue;
                    if (first >= 0)
                        accumulate(currentScale * edge.value, current[first][c], currentCorrection[first][c]);
                    if (second >= 0)
                        accumulate(-currentScale * edge.value, current[second][c], currentCorrection[second][c]);
                }
            }
    }
    for (int i = 0; i < size; ++i) {
        const auto area = support.siliconArea_m2[i];
        if (area == 0)
            continue;
        const auto impurity = doping.dopingOperandsForAssembly(i);
        const auto n = static_cast<Scalar>(state.coordinates[size + i]);
        const auto p = static_cast<Scalar>(state.coordinates[2 * size + i]);
        const auto rates = material.statistics == CarrierStatisticsModel::Boltzmann
            ? recombination.boltzmannPopulationLinearization(n, p, material.intrinsic[i], impurity[0], impurity[1], source)
            : recombination.fermiPopulationLinearization(n, p, material.intrinsic[i],
                material.electronDOS[i], material.holeDOS[i], impurity[0], impurity[1], source, material.statistics);
        if (fields) {
            fields->srhRate[i] = rates.srh;
            fields->augerRate[i] = rates.auger;
        }
        for (const auto row : {i, size + i}) {
            const auto integrated = area * tcadToSI * (rates.srh + rates.auger);
            out.residual[row] += integrated;
            if (terms)
                terms->recombination[row] += integrated;
            add(row, size + i, area * tcadToSI * (rates.dSrhDn + rates.dAugerDn));
            add(row, 2 * size + i, area * tcadToSI * (rates.dSrhDp + rates.dAugerDp));
        }
    }
    for (int c = 0; c < 2; ++c)
        out.current_A_per_um[c] += portCorrection[c];
    if (allContacts) {
        allContacts->clear();
        for (std::size_t k = 0; k < current.size(); ++k) {
            auto values = current[k];
            for (int c = 0; c < 2; ++c)
                values[c] += currentCorrection[k][c];
            allContacts->emplace(support.electrodes[k], values);
        }
    }
    out.jacobian.resize(2 * size, blocks * size);
    out.jacobian.setFromTriplets(entries.begin(), entries.end());
    if (terms && tangent.quantumTransport) {
        terms->contactFluxJacobian.resize(2 * size, blocks * size);
        terms->contactFluxJacobian.setFromTriplets(contactFlux.begin(), contactFlux.end());
    }
    if (!out.residual.allFinite() || !out.currentDerivative[0].allFinite() || !out.currentDerivative[1].allFinite() ||
        !std::ranges::all_of(out.current_A_per_um, [](auto v) { return std::isfinite(v); }) ||
        !std::all_of(out.jacobian.valuePtr(), out.jacobian.valuePtr() + out.jacobian.nonZeros(),
                     [](auto v) { return std::isfinite(v); }))
        throw std::runtime_error("Nonfinite extended PhuMob assembly");
    return out;
}

} // namespace vela
