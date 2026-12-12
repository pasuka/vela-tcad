#pragma once

#include "vela/physics/DensityGradientQuantumPotential.h"
#include <array>

namespace vela::dg_detail {

struct Eq231CellResidualRecord {
    Index cellId = 0;
    Index regionId = 0;
    bool isTransport = true;
    std::array<Index, 3> nodes{};
    std::array<Real, 3> lambda_V{};
    std::array<Real, 3> auxiliary{};
    std::array<Real, 3> stiffness{};
    std::array<Real, 3> gradientSquared{};
    std::array<Real, 3> reaction{};
    Real area_m2 = 0.0;
    Real gradientSquaredPerM2 = 0.0;
};

struct Eq231FittedEdgeRecord {
    Index cellId = 0;
    Index regionId = 0;
    Index rowNode = 0;
    Index columnNode = 0;
    Real rowW = 0.0;
    Real columnW = 0.0;
    Real halfJump = 0.0;
    bool exponentialBranch = false;
    Real stiffness = 0.0;
    Real fluxContribution = 0.0;
    Real jacobianContribution = 0.0;
};

struct Eq231ResidualDiagnostic {
    std::vector<Eq231CellResidualRecord> cells;
    std::vector<Eq231FittedEdgeRecord> fittedEdges;
    VectorXd stiffness;
    VectorXd gradientSquared;
    VectorXd reaction;
    VectorXd interfaceBoundary;
};

void writeEq231ResidualDiagnostic(
    const std::string& prefixValue,
    const DeviceMesh& mesh,
    const Eq231ResidualDiagnostic& diagnostic,
    const VectorXd& state,
    const VectorXd& nodeOutputBandDrive_V,
    const std::vector<bool>& activeNodes,
    const std::unordered_map<Index, Real>& dirichletLambda_V,
    bool stateIsLambda);

} // namespace vela::dg_detail
