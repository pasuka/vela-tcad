#include "vela/equation/CoupledDDAssembler.h"
#include "vela/discretization/EdgeSource.h"
#include "vela/core/PerformanceProfiler.h"
#include <Eigen/Sparse>
#include <algorithm>
#include <bit>
#include <stdexcept>
#include <utility>

namespace vela {

namespace {

std::uint64_t sparseEntryKey(int row, int col)
{
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(row)) << 32)
        | static_cast<std::uint32_t>(col);
}

} // namespace

std::vector<std::uint64_t> CoupledDDAssembler::jacobianStructureKey(
    const std::vector<bool>& constrainedRows, bool includeCellStencil) const
{
    // Exact comparison, not a hash: equal node/edge counts alone do not prove
    // compatible numbering, active transport support or neighboring stencils.
    // Geometry/material preparation is immutable during this assembler's life.
    if (structureBaseKey_.empty()) {
        auto& key = structureBaseKey_;
        const auto real = [&](Real value) { key.push_back(std::bit_cast<std::uint64_t>(value)); };
        key = {mesh_.numNodes(), mesh_.numEdges(), mesh_.numCells(),
               transportMobilityDerivativeEnabled_, highFieldMobilityEnabled_,
               vectorQfMobilityEnabled_, impactIonizationCoupled_,
               mobilityConfig_.ialmobTransportFeedbackDerivatives,
               detail::edgeSourceSupport(impactIonizationConfig_.sourceMappingMode) ==
                   detail::EdgeSourceSupport::AdjacentCells};
        real(Vt_);
        for (Index i = 0; i < mesh_.numNodes(); ++i) {
            const auto& node = mesh_.getNode(i);
            key.push_back(node.id); real(node.x); real(node.y);
            real(bands_.ni[i]); real(bands_.Nc[i]); real(bands_.Nv[i]);
        }
        for (const auto& edge : edgeAssemblyKernels_) {
            key.push_back(edge.n0); key.push_back(edge.n1);
            real(edge.length); real(edge.coupling); real(edge.poissonCoupling);
            key.push_back(edge.activeTransport);
            key.push_back(edge.avalancheStencilNodeCount);
            for (std::size_t i = 0; i < edge.avalancheStencilNodeCount; ++i)
                key.push_back(edge.avalancheStencilNodes[i]);
        }
        for (const auto& cell : mesh_.cells()) {
            key.push_back(cell.id); key.push_back(cell.region_id);
            key.push_back(cell.node_ids.size());
            key.insert(key.end(), cell.node_ids.begin(), cell.node_ids.end());
        }
    }
    auto key = structureBaseKey_;
    key.push_back(includeCellStencil);
    for (bool constrained : constrainedRows) key.push_back(constrained);
    return key;
}

void CoupledDDAssembler::rebuildFixedJacobianPattern(
    const std::vector<bool>& constrainedRows,
    bool includeCellStencil,
    std::uint64_t boundarySignature) const
{
    std::vector<std::uint64_t> key;
    if (structureCache_) {
        ScopedPerformanceTimer cacheTimer("jacobian.structure_cache_check");
        key = jacobianStructureKey(constrainedRows, includeCellStencil);
        if (structureCache_->data && structureCache_->key == key) {
            fixedJacobian_ = structureCache_->data;
            fixedJacobianBoundarySignature_ = boundarySignature;
            fixedJacobianIncludesCellStencil_ = includeCellStencil;
            hasFixedJacobianPattern_ = true;
            incrementPerformanceCounter("jacobian.structure_cache_hits");
            return;
        }
        incrementPerformanceCounter("jacobian.structure_cache_misses");
    }
    ScopedPerformanceTimer patternTimer("jacobian.pattern_build");
    auto data = std::make_shared<FixedJacobianData>();
    data->constrainedRows = constrainedRows;
    const int nodeCount = static_cast<int>(mesh_.numNodes());
    std::vector<Eigen::Triplet<double>> patternTriplets;
    patternTriplets.reserve(static_cast<std::size_t>(nodeCount) * 45);
    std::unordered_set<std::uint64_t> entries;
    entries.reserve(static_cast<std::size_t>(nodeCount) * 45);
    auto addPattern = [&](int row, int col) {
        if (constrainedRows[static_cast<std::size_t>(row)] && row != col)
            return;
        const std::uint64_t key = sparseEntryKey(row, col);
        if (entries.insert(key).second)
            patternTriplets.emplace_back(row, col, 1.0);
    };

    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        const int i = static_cast<int>(node);
        const int psi = psiOffset() + i;
        const int phin = phinOffset() + i;
        const int phip = phipOffset() + i;
        addPattern(psi, psi);
        addPattern(phin, phin);
        addPattern(phip, phip);
        if (bands_.ni[node] > 0.0) {
            addPattern(psi, phin);
            addPattern(psi, phip);
            for (int col : {psi, phin, phip}) {
                addPattern(phin, col);
                addPattern(phip, col);
            }
        }
    }

    for (const Edge& edge : mesh_.edges()) {
        const int i = static_cast<int>(edge.n0);
        const int j = static_cast<int>(edge.n1);
        const int psiColumns[2] = {psiOffset() + i, psiOffset() + j};
        const int phinColumns[2] = {phinOffset() + i, phinOffset() + j};
        const int phipColumns[2] = {phipOffset() + i, phipOffset() + j};
        for (int rowNode : {i, j}) {
            const int psiRow = psiOffset() + rowNode;
            const int phinRow = phinOffset() + rowNode;
            const int phipRow = phipOffset() + rowNode;
            for (int col : psiColumns)
                addPattern(psiRow, col);
            if (bands_.ni[edge.n0] > 0.0 || bands_.ni[edge.n1] > 0.0) {
                for (int col : psiColumns) {
                    addPattern(phinRow, col);
                    addPattern(phipRow, col);
                }
                for (int col : phinColumns)
                    addPattern(phinRow, col);
                for (int col : phipColumns)
                    addPattern(phipRow, col);
                if (isPhuMobModel(mobilityConfig_)) {
                    // Carrier-carrier scattering couples each continuity flux
                    // to both endpoint carrier populations.
                    for (int col : phipColumns)
                        addPattern(phinRow, col);
                    for (int col : phinColumns)
                        addPattern(phipRow, col);
                }
            }
        }
    }

    if (transportMobilityDerivativeEnabled_ && highFieldMobilityEnabled_ &&
        vectorQfMobilityEnabled_) {
        // Vector HFS couples each flux row to the same carrier at adjacent
        // transport-cell vertices. Do not add cross-carrier structural zeros:
        // they needlessly change ordering, including in HFS-off controls.
        for (const EdgeAssemblyKernel& edge : edgeAssemblyKernels_) {
            if (!edge.activeTransport)
                continue;
            for (std::size_t k = 0; k < edge.avalancheStencilNodeCount; ++k) {
                const int node = static_cast<int>(edge.avalancheStencilNodes[k]);
                for (Index row : {edge.n0, edge.n1}) {
                    addPattern(phinOffset() + row, phinOffset() + node);
                    addPattern(phipOffset() + row, phipOffset() + node);
                }
            }
        }
    }

    if (includeCellStencil) {
        for (const Cell& cell : mesh_.cells()) {
            const bool hasTransportNode = std::any_of(
                cell.node_ids.begin(), cell.node_ids.end(),
                [&](Index node) { return bands_.ni[node] > 0.0; });
            if (!hasTransportNode)
                continue;
            for (Index rowNode : cell.node_ids) {
                const int row = static_cast<int>(rowNode);
                const int carrierRows[2] = {
                    phinOffset() + row, phipOffset() + row};
                for (Index columnNode : cell.node_ids) {
                    const int column = static_cast<int>(columnNode);
                    const int columns[3] = {
                        psiOffset() + column,
                        phinOffset() + column,
                        phipOffset() + column};
                    for (int carrierRow : carrierRows)
                        for (int col : columns)
                            addPattern(carrierRow, col);
                }
            }
        }
    }

    // Opposite vertices on the two sides of an edge need not belong to a
    // common triangle. Cell distribution couples each row to both sides.
    if (impactIonizationCoupled_ && detail::edgeSourceSupport(impactIonizationConfig_.sourceMappingMode) ==
            detail::EdgeSourceSupport::AdjacentCells) {
        for (const auto& edge : edgeAssemblyKernels_) {
            if (!edge.activeTransport) continue;
            for (std::size_t r = 0; r < edge.avalancheStencilNodeCount; ++r) {
                const int row = static_cast<int>(edge.avalancheStencilNodes[r]);
                for (std::size_t k = 0; k < edge.avalancheStencilNodeCount; ++k) {
                    const int col = static_cast<int>(edge.avalancheStencilNodes[k]);
                    for (int offset : {phinOffset(), phipOffset()})
                        for (int variable : {psiOffset(), phinOffset(), phipOffset()})
                            addPattern(offset + row, variable + col);
                }
            }
        }
    }

    data->pattern = SparseMatrixd(3 * nodeCount, 3 * nodeCount);
    data->pattern.setFromTriplets(
        patternTriplets.begin(), patternTriplets.end());
    std::fill(data->pattern.valuePtr(),
              data->pattern.valuePtr() +
                  data->pattern.nonZeros(),
              0.0);

    data->offsets.clear();
    data->offsets.reserve(
        static_cast<std::size_t>(data->pattern.nonZeros()));
    for (Eigen::Index col = 0; col < data->pattern.outerSize(); ++col) {
        const JacobianStorageIndex begin =
            data->pattern.outerIndexPtr()[col];
        const JacobianStorageIndex end =
            data->pattern.outerIndexPtr()[col + 1];
        for (JacobianStorageIndex offset = begin; offset < end; ++offset) {
            const int row = data->pattern.innerIndexPtr()[offset];
            data->offsets.emplace(
                sparseEntryKey(row, static_cast<int>(col)), offset);
        }
    }

    const auto offsetOrInvalid = [&](int row, int col) {
        const auto found = data->offsets.find(sparseEntryKey(row, col));
        return found == data->offsets.end()
            ? invalidJacobianOffset
            : found->second;
    };

    data->edgeScatter.assign(mesh_.numEdges(), {});
    for (Index edgeId = 0; edgeId < mesh_.numEdges(); ++edgeId) {
        auto& scatter = data->edgeScatter[edgeId];
        scatter.fill(invalidJacobianOffset);
        const Edge& edge = mesh_.getEdge(edgeId);
        const int nodes[2] = {
            static_cast<int>(edge.n0), static_cast<int>(edge.n1)};
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock) {
            for (int colBlock = 0; colBlock < 3; ++colBlock) {
                for (int localRow = 0; localRow < 2; ++localRow) {
                    for (int localCol = 0; localCol < 2; ++localCol) {
                        const std::size_t index = static_cast<std::size_t>(
                            (((rowBlock * 3 + colBlock) * 2 + localRow) * 2) +
                            localCol);
                        scatter[index] = offsetOrInvalid(
                            rowBlock * nodeCount + nodes[localRow],
                            colBlock * nodeCount + nodes[localCol]);
                    }
                }
            }
        }
    }

    // Only source assembly consumes this table. Vector-QF mobility still needs
    // the separate edge stencil and gradient sensitivities with avalanche off.
    data->avalancheScatter.assign(
        impactIonizationCoupled_ ? mesh_.numEdges() : 0, {});
    for (Index edgeId = 0; edgeId < data->avalancheScatter.size(); ++edgeId) {
        auto& scatter = data->avalancheScatter[edgeId];
        scatter.fill(invalidJacobianOffset);
        const EdgeAssemblyKernel& edge = edgeAssemblyKernels_[edgeId];
        const int node0 = static_cast<int>(edge.n0);
        const int node1 = static_cast<int>(edge.n1);
        std::array<int, maxEdgeAvalancheDerivativeColumns> columns{};
        std::size_t columnCount = 0;
        columns[columnCount++] = psiOffset() + node0;
        columns[columnCount++] = psiOffset() + node1;
        if (surfaceMobilityEnabled_) {
            for (std::size_t k = 0; k < edge.avalancheStencilNodeCount; ++k) {
                const Index node = edge.avalancheStencilNodes[k];
                if (node != edge.n0 && node != edge.n1)
                    columns[columnCount++] = psiOffset() + static_cast<int>(node);
            }
        }
        for (std::size_t stencilIndex = 0;
             stencilIndex < edge.avalancheStencilNodeCount; ++stencilIndex) {
            columns[columnCount++] = phinOffset() + static_cast<int>(
                edge.avalancheStencilNodes[stencilIndex]);
        }
        for (std::size_t stencilIndex = 0;
             stencilIndex < edge.avalancheStencilNodeCount; ++stencilIndex) {
            columns[columnCount++] = phipOffset() + static_cast<int>(
                edge.avalancheStencilNodes[stencilIndex]);
        }
        const int rows[4] = {
            phinOffset() + node0, phipOffset() + node0,
            phinOffset() + node1, phipOffset() + node1};
        for (std::size_t rowSlot = 0; rowSlot < 4; ++rowSlot) {
            for (std::size_t columnSlot = 0;
                 columnSlot < columnCount; ++columnSlot) {
                scatter[rowSlot * maxEdgeAvalancheDerivativeColumns +
                        columnSlot] =
                    offsetOrInvalid(rows[rowSlot], columns[columnSlot]);
            }
        }
    }

    data->nodeScatter.assign(mesh_.numNodes(), {});
    for (Index node = 0; node < mesh_.numNodes(); ++node) {
        auto& scatter = data->nodeScatter[node];
        scatter.fill(invalidJacobianOffset);
        const int i = static_cast<int>(node);
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock)
            for (int colBlock = 0; colBlock < 3; ++colBlock)
                scatter[static_cast<std::size_t>(rowBlock * 3 + colBlock)] =
                    offsetOrInvalid(
                        rowBlock * nodeCount + i,
                        colBlock * nodeCount + i);
    }

    data->cellScatter.assign(
        includeCellStencil ? mesh_.numCells() : 0, {});
    for (Index cellId = 0; cellId < data->cellScatter.size(); ++cellId) {
        auto& scatter = data->cellScatter[cellId];
        scatter.fill(invalidJacobianOffset);
        const Cell& cell = mesh_.getCell(cellId);
        for (int rowBlock = 0; rowBlock < 3; ++rowBlock) {
            for (int colBlock = 0; colBlock < 3; ++colBlock) {
                for (int localRow = 0; localRow < 3; ++localRow) {
                    for (int localCol = 0; localCol < 3; ++localCol) {
                        const std::size_t index = static_cast<std::size_t>(
                            (((rowBlock * 3 + colBlock) * 3 + localRow) * 3) +
                            localCol);
                        scatter[index] = offsetOrInvalid(
                            rowBlock * nodeCount + static_cast<int>(
                                cell.node_ids[static_cast<std::size_t>(localRow)]),
                            colBlock * nodeCount + static_cast<int>(
                                cell.node_ids[static_cast<std::size_t>(localCol)]));
                    }
                }
            }
        }
    }

    fixedJacobianBoundarySignature_ = boundarySignature;
    fixedJacobianIncludesCellStencil_ = includeCellStencil;
    hasFixedJacobianPattern_ = true;
    fixedJacobian_ = std::move(data);
    if (structureCache_) {
        structureCache_->key = std::move(key);
        structureCache_->data = fixedJacobian_;
    }
    incrementPerformanceCounter("jacobian.pattern_build_calls");
}

CoupledDDAssembler::JacobianStorageIndex
CoupledDDAssembler::fixedJacobianOffset(int row, int col) const
{
    const auto found = fixedJacobian_->offsets.find(sparseEntryKey(row, col));
    if (found == fixedJacobian_->offsets.end()) {
        throw std::logic_error(
            "CoupledDDAssembler: fixed Jacobian pattern misses assembled entry (" +
            std::to_string(row) + "," + std::to_string(col) + ").");
    }
    return found->second;
}

} // namespace vela
