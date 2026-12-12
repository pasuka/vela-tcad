#include "DensityGradientDiagnostics.h"
#include "vela/core/PhysicalConstants.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace vela::dg_detail {

static std::string csvField(const std::string& value)
{
    if (value.find_first_of(",\"\r\n") == std::string::npos)
        return value;
    std::string quoted = "\"";
    for (const char ch : value) {
        quoted += ch;
        if (ch == '"')
            quoted += '"';
    }
    quoted += '"';
    return quoted;
}

void writeEq231ResidualDiagnostic(
    const std::string& prefixValue,
    const DeviceMesh& mesh,
    const Eq231ResidualDiagnostic& diagnostic,
    const VectorXd& state,
    const VectorXd& nodeOutputBandDrive_V,
    const std::vector<bool>& activeNodes,
    const std::unordered_map<Index, Real>& dirichletLambda_V,
    bool stateIsLambda)
{
    namespace fs = std::filesystem;
    const fs::path prefix(prefixValue);
    if (!prefix.parent_path().empty())
        fs::create_directories(prefix.parent_path());
    const auto open = [&](const std::string& suffix) {
        std::ofstream stream(prefix.string() + suffix);
        if (!stream)
            throw std::runtime_error(
                "failed to create Eq. 231 residual diagnostic: " +
                prefix.string() + suffix);
        stream << std::setprecision(17);
        return stream;
    };

    using EdgeKey = std::pair<Index, Index>;
    std::map<EdgeKey, std::vector<Index>> edgeCells;
    for (const auto& record : diagnostic.cells) {
        for (int local = 0; local < 3; ++local) {
            Index a = record.nodes[local];
            Index b = record.nodes[(local + 1) % 3];
            if (a > b)
                std::swap(a, b);
            edgeCells[{a, b}].push_back(record.cellId);
        }
    }
    std::map<Index, std::set<std::pair<Index, Index>>> interfacePairsByCell;
    for (const auto& [edge, cells] : edgeCells) {
        (void)edge;
        if (cells.size() != 2)
            continue;
        const Index region0 = mesh.getCell(cells[0]).region_id;
        const Index region1 = mesh.getCell(cells[1]).region_id;
        if (region0 == region1)
            continue;
        const auto pair = std::minmax(region0, region1);
        interfacePairsByCell[cells[0]].insert(pair);
        interfacePairsByCell[cells[1]].insert(pair);
    }
    const auto pairText = [&](Index cellId) {
        std::ostringstream value;
        const auto found = interfacePairsByCell.find(cellId);
        if (found == interfacePairsByCell.end())
            return value.str();
        bool first = true;
        for (const auto& [region0, region1] : found->second) {
            if (!first)
                value << ';';
            first = false;
            value << mesh.getRegion(region0).name << '|'
                  << mesh.getRegion(region1).name;
        }
        return value.str();
    };

    auto cells = open("_cells.csv");
    cells << "cell_id,region_id,region_name,material,is_interface_cell,"
             "interface_pairs,is_transport,local_node,node_id,x_internal,y_internal,"
             "is_active,is_dirichlet,area_m2,lambda_V,w,grad_w_squared_per_m2,"
             "stiffness,gradient_squared,reaction,total\n";
    for (const auto& record : diagnostic.cells) {
        const Region& region = mesh.getRegion(record.regionId);
        const bool interfaceCell = interfacePairsByCell.contains(record.cellId);
        const std::string pairs = pairText(record.cellId);
        for (int local = 0; local < 3; ++local) {
            const Index node = record.nodes[local];
            const Node& point = mesh.getNode(node);
            const Real total = record.stiffness[local] +
                record.gradientSquared[local] + record.reaction[local];
            cells << record.cellId << ',' << record.regionId << ','
                  << csvField(region.name) << ',' << csvField(region.material) << ','
                  << (interfaceCell ? 1 : 0) << ',' << csvField(pairs) << ','
                  << (record.isTransport ? 1 : 0) << ','
                  << local << ',' << node << ',' << point.x << ',' << point.y << ','
                  << (activeNodes[node] ? 1 : 0) << ','
                  << (dirichletLambda_V.contains(node) ? 1 : 0) << ','
                  << record.area_m2 << ',' << record.lambda_V[local] << ','
                  << record.auxiliary[local] << ','
                  << record.gradientSquaredPerM2 << ','
                  << record.stiffness[local] << ','
                  << record.gradientSquared[local] << ','
                  << record.reaction[local] << ',' << total << '\n';
        }
    }

    auto nodes = open("_nodes.csv");
    nodes << "node_id,x_internal,y_internal,is_active,is_dirichlet,"
             "potential_like_V,output_lambda_V,stiffness,gradient_squared,"
             "reaction,raw_total,solver_total,interface_boundary\n";
    Index maxFreeNode = 0;
    Real maxFreeResidual = -1.0;
    for (int row = 0; row < state.size(); ++row) {
        const Index node = static_cast<Index>(row);
        const Node& point = mesh.getNode(node);
        const bool fixed = dirichletLambda_V.contains(node);
        const Real rawTotal = diagnostic.stiffness(row) +
            diagnostic.gradientSquared(row) + diagnostic.reaction(row) +
            diagnostic.interfaceBoundary(row);
        Real solverTotal = rawTotal;
        if (!activeNodes[node])
            solverTotal = state(row);
        if (fixed)
            solverTotal = state(row) - (stateIsLambda
                ? dirichletLambda_V.at(node)
                : dirichletLambda_V.at(node) - nodeOutputBandDrive_V(row));
        if (activeNodes[node] && !fixed && std::abs(rawTotal) > maxFreeResidual) {
            maxFreeResidual = std::abs(rawTotal);
            maxFreeNode = node;
        }
        nodes << node << ',' << point.x << ',' << point.y << ','
              << (activeNodes[node] ? 1 : 0) << ',' << (fixed ? 1 : 0) << ','
              << (stateIsLambda
                    ? state(row) - nodeOutputBandDrive_V(row)
                    : state(row))
              << ',' << (stateIsLambda
                    ? state(row)
                    : state(row) + nodeOutputBandDrive_V(row)) << ','
              << diagnostic.stiffness(row) << ','
              << diagnostic.gradientSquared(row) << ','
              << diagnostic.reaction(row) << ',' << rawTotal << ','
              << solverTotal << ',' << diagnostic.interfaceBoundary(row) << '\n';
    }

    if (!diagnostic.fittedEdges.empty()) {
        auto edges = open("_fitted_edges.csv");
        edges << "cell_id,region_id,region_name,material,row_node,column_node,"
                 "row_w,column_w,half_jump,branch,stiffness,flux_contribution,"
                 "jacobian_contribution\n";
        for (const auto& edge : diagnostic.fittedEdges) {
            const Region& region = mesh.getRegion(edge.regionId);
            edges << edge.cellId << ',' << edge.regionId << ','
                  << csvField(region.name) << ',' << csvField(region.material)
                  << ',' << edge.rowNode << ',' << edge.columnNode << ','
                  << edge.rowW << ',' << edge.columnW << ',' << edge.halfJump
                  << ',' << (edge.exponentialBranch ? "exponential" : "quadratic")
                  << ',' << edge.stiffness << ',' << edge.fluxContribution
                  << ',' << edge.jacobianContribution << '\n';
        }
    }

    struct RegionAggregate {
        std::set<Index> cells;
        std::set<Index> interfaceCells;
        Real stiffnessL1Free = 0.0;
        Real gradientL1Free = 0.0;
        Real reactionL1Free = 0.0;
        Real totalL1Free = 0.0;
        Real totalL1All = 0.0;
        Real interfaceTotalL1Free = 0.0;
        Real maxCellResidual = -1.0;
        Index maxCellId = 0;
    };
    std::map<Index, RegionAggregate> aggregates;
    Real globalStiffnessL1Free = 0.0;
    Real globalGradientL1Free = 0.0;
    Real globalReactionL1Free = 0.0;
    Real globalInterfaceBoundaryL1Free = 0.0;
    Real globalTotalL1Free = 0.0;
    for (const auto& record : diagnostic.cells) {
        auto& aggregate = aggregates[record.regionId];
        aggregate.cells.insert(record.cellId);
        const bool interfaceCell = interfacePairsByCell.contains(record.cellId);
        if (interfaceCell)
            aggregate.interfaceCells.insert(record.cellId);
        Real cellMaxFree = 0.0;
        for (int local = 0; local < 3; ++local) {
            const Index node = record.nodes[local];
            const Real total = record.stiffness[local] +
                record.gradientSquared[local] + record.reaction[local];
            aggregate.totalL1All += std::abs(total);
            if (!activeNodes[node] || dirichletLambda_V.contains(node))
                continue;
            aggregate.stiffnessL1Free += std::abs(record.stiffness[local]);
            aggregate.gradientL1Free += std::abs(record.gradientSquared[local]);
            aggregate.reactionL1Free += std::abs(record.reaction[local]);
            aggregate.totalL1Free += std::abs(total);
            globalStiffnessL1Free += std::abs(record.stiffness[local]);
            globalGradientL1Free += std::abs(record.gradientSquared[local]);
            globalReactionL1Free += std::abs(record.reaction[local]);
            globalTotalL1Free += std::abs(total);
            if (interfaceCell)
                aggregate.interfaceTotalL1Free += std::abs(total);
            cellMaxFree = std::max(cellMaxFree, std::abs(total));
        }
        if (cellMaxFree > aggregate.maxCellResidual) {
            aggregate.maxCellResidual = cellMaxFree;
            aggregate.maxCellId = record.cellId;
        }
    }
    for (int row = 0; row < diagnostic.interfaceBoundary.size(); ++row) {
        const Index node = static_cast<Index>(row);
        if (activeNodes[node] && !dirichletLambda_V.contains(node))
            globalInterfaceBoundaryL1Free +=
                std::abs(diagnostic.interfaceBoundary(row));
    }
    auto regions = open("_regions.csv");
    regions << "region_id,region_name,material,cell_count,interface_cell_count,"
               "stiffness_l1_free,gradient_squared_l1_free,reaction_l1_free,"
               "total_l1_free,total_l1_all,interface_total_l1_free,"
               "max_cell_residual_free,max_cell_id\n";
    for (const auto& [regionId, aggregate] : aggregates) {
        const Region& region = mesh.getRegion(regionId);
        regions << regionId << ',' << csvField(region.name) << ','
                << csvField(region.material) << ',' << aggregate.cells.size() << ','
                << aggregate.interfaceCells.size() << ','
                << aggregate.stiffnessL1Free << ','
                << aggregate.gradientL1Free << ','
                << aggregate.reactionL1Free << ','
                << aggregate.totalL1Free << ',' << aggregate.totalL1All << ','
                << aggregate.interfaceTotalL1Free << ','
                << aggregate.maxCellResidual << ',' << aggregate.maxCellId << '\n';
    }

    auto summary = open("_summary.txt");
    summary << "max_free_node=" << maxFreeNode << '\n'
            << "max_free_residual=" << maxFreeResidual << '\n'
            << "stiffness_l1_free=" << globalStiffnessL1Free << '\n'
            << "gradient_squared_l1_free=" << globalGradientL1Free << '\n'
            << "reaction_l1_free=" << globalReactionL1Free << '\n'
            << "interface_boundary_l1_free="
            << globalInterfaceBoundaryL1Free << '\n'
            << "cell_total_l1_free=" << globalTotalL1Free << '\n';
}

} // namespace vela::dg_detail
