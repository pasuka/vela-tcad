#pragma once

#include "vela/core/PhysicalConstants.h"
#include "vela/discretization/SgFluxArithmetic.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/physics/BandgapNarrowing.h"
#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/DopingModel.h"
#include <string>
#include <vector>

namespace vela::detail {

/// Transport material data in the active concentration units. Keep the
/// material lookup temperature separate from the supplied thermal voltage
/// so contact and equation callers preserve their original conversion paths.
struct NodeBandData {
    std::vector<Real> ni, reference, niElectron, niHole, Nc, Nv;

    NodeBandData(const DeviceMesh& mesh, const MaterialDatabase& matdb,
                 Real temperature_K, Real prefactorVt, std::vector<Real> effectiveNi);
    NodeBandData(const std::string& context, const DeviceMesh& mesh,
                 const MaterialDatabase& matdb, const DopingModel& doping,
                 const BandgapNarrowingConfig& config, Real vt, Real temperature_K,
                 CarrierStatisticsModel statistics);
};

/// Build per-node intrinsic concentration vector from the material database.
/// At semiconductor/insulator interfaces, prefer the transport-capable material
/// so an ordering where oxide cells precede silicon cells cannot assign ni=0 to
/// an Ohmic contact or semiconductor interface node.  Preserve first-found
/// semantics between materials of the same transport class.
std::vector<Real> buildNodeNi(const DeviceMesh&       mesh,
                                     const MaterialDatabase& matdb,
                                     Real                    temperature_K = constants::T0);

/// Material reference for disconnected, isothermal semiconductor components.
/// A shared semiconductor node cannot have two different intrinsic references;
/// this implementation does not approximate a heterojunction interface law.
std::vector<Real> buildNodeIntrinsicReference(
    const DeviceMesh& mesh, const MaterialDatabase& matdb, Real temperature_K);

/// Carrier-specific Boltzmann prefactors. Their product remains ni^2, so the
/// physical intrinsic density used by recombination is never changed.
std::vector<Real> carrierReferencePrefactor(
    const std::vector<Real>& ni,const std::vector<Real>& offsets,Real vt,bool electrons);

/// Build per-node effective conduction/valence density of states.  Shared
/// semiconductor/insulator nodes use the transport-capable material, matching
/// buildNodeNi ownership semantics.
std::vector<Real> buildNodeDensityOfStates(
    const DeviceMesh& mesh,
    const MaterialDatabase& matdb,
    Real temperature_K,
    bool electrons);

/// Validate that the doping model has one entry per mesh node.
void validateDopingMeshSize(const DeviceMesh& mesh,
                                   const DopingModel& doping,
                                   const std::string& context);

std::vector<SgBandOffset> buildSeparateSgBandOffsets(
    const DeviceMesh& mesh, const DopingModel& doping, const std::vector<Material>& materials,
    const BandgapNarrowingConfig& config, Real thermalVoltage);

/// Build per-node effective intrinsic concentration including bandgap narrowing.
std::vector<Real> buildEffectiveNodeNi(const DeviceMesh&       mesh,
                                              const MaterialDatabase& matdb,
                                              const DopingModel&      doping,
                                              const BandgapNarrowingConfig& config,
                                              Real                    thermalVoltage,
                                              CarrierStatisticsModel statistics = CarrierStatisticsModel::FermiDirac);

/// Validate inputs before building effective intrinsic concentrations.
std::vector<Real> buildValidatedEffectiveNodeNi(
    const std::string&             context,
    const DeviceMesh&              mesh,
    const MaterialDatabase&        matdb,
    const DopingModel&             doping,
    const BandgapNarrowingConfig&  bandgapNarrowingConfig,
    Real                           thermalVoltage,
    CarrierStatisticsModel statistics = CarrierStatisticsModel::FermiDirac);

} // namespace vela::detail
