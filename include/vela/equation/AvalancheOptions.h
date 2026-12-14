#pragma once

#include "vela/physics/ImpactIonizationModel.h"
#include "vela/physics/MobilityModel.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <string_view>

namespace vela::detail {

inline Real interpolatedAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                              Real                               drivingField,
                                              Real                               electricField,
                                              Real                               carrierDensity,
                                              Real                               referenceDensity)
{
    if (config.debugRawVanOverstraeten ||
        config.drivingForceInterpolation != "quasi_fermi_to_electric_field" ||
        referenceDensity <= 0.0) {
        return drivingField;
    }
    const Real carrier = std::max(carrierDensity, 0.0);
    const Real weight = carrier / (carrier + referenceDensity);
    return weight * drivingField + (1.0 - weight) * electricField;
}

inline Real electronAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                          Real                               drivingField,
                                          Real                               electricField,
                                          Real                               electronDensity)
{
    return interpolatedAvalancheDrivingField(
        config,
        drivingField,
        electricField,
        electronDensity,
        config.electronDrivingForceRefDensity);
}

inline Real holeAvalancheDrivingField(const ImpactIonizationModelConfig& config,
                                      Real                               drivingField,
                                      Real                               electricField,
                                      Real                               holeDensity)
{
    return interpolatedAvalancheDrivingField(
        config,
        drivingField,
        electricField,
        holeDensity,
        config.holeDrivingForceRefDensity);
}

inline bool usesCurrentAlignedAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.drivingForce == "grad_potential_parallel_j" ||
           config.drivingForce == "effective_field_parallel_j" ||
           config.drivingForce == "eparallel";
}

inline bool usesSentaurusEparallelAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.drivingForce == "eparallel";
}

inline bool usesQuasiFermiAvalancheDrivingForce(
    const ImpactIonizationModelConfig& config)
{
    return config.debugRawVanOverstraeten ||
           config.drivingForce == "quasi_fermi_gradient";
}

inline Real parallelCurrentAvalancheDrivingField(Real signedDrivingField,
                                                Real signedCurrentProxy)
{
    if (!std::isfinite(signedDrivingField) || !std::isfinite(signedCurrentProxy) ||
        std::abs(signedCurrentProxy) <= 0.0) {
        return 0.0;
    }
    const Real currentSign = signedCurrentProxy > 0.0 ? 1.0 : -1.0;
    return std::max(signedDrivingField * currentSign, 0.0);
}

/// Sentaurus Eparallel drive: the non-negative electric-field component in
/// the direction of the conventional carrier current, E dot J / |J|.
inline Real sentaurusEparallelAvalancheDrivingField(
    const Point2& electricField,
    const Point2& conventionalCurrent)
{
    if (!electricField.allFinite() || !conventionalCurrent.allFinite())
        return 0.0;
    const Real currentMagnitude = conventionalCurrent.norm();
    if (currentMagnitude <= 1.0e-300)
        return 0.0;
    return std::max(
        electricField.dot(conventionalCurrent) / currentMagnitude, 0.0);
}

/// Resolves the legacy SG edge-current avalanche source-volume factor used in
/// `factor * h * edge.couple`. A finite `source_volume_factor` overrides the
/// named `source_volume_policy` preset; `0` falls back to the preset.
inline Real avalancheSourceVolumeFactor(const ImpactIonizationModelConfig& config)
{
    if (config.sourceVolumeFactor > 0.0)
        return config.sourceVolumeFactor;
    return config.sourceVolumePolicy == "edge_box" ? 1.0 : 0.5;
}


inline bool usesIalElementAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return config.currentApproximation=="ialmob_element_density_grad_qf";
}

inline bool usesPhuMobElementAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return config.currentApproximation=="phumob_element_density_grad_qf" ||
           config.currentApproximation=="phumob_element_sg_best_vertex";
}

/// Validates the impact-ionization configuration shared by the Gummel and
/// Newton solver config loaders. `context` is prefixed to any thrown message.
inline void validateImpactIonizationDrivingForce(const ImpactIonizationModelConfig& config,
                                                 const char* context)
{
    const bool observedIal=usesIalElementAvalancheSource(config);
    const bool phumobElement=usesPhuMobElementAvalancheSource(config);
    if (config.sgVertexReferenceLengthUm) {
        const Real length = *config.sgVertexReferenceLengthUm;
        if (config.currentApproximation != "phumob_element_sg_best_vertex" ||
            !(length > 0.) || !std::isfinite(length))
            throw std::invalid_argument(std::string(context) +
                ": sg_vertex_reference_length_um requires a positive finite length and phumob_element_sg_best_vertex");
    }
    if (config.sgBernoulliReferenceDensityCm3 || config.sgBernoulliUseMaterialNi) {
        const Real reference = config.sgBernoulliReferenceDensityCm3.value_or(1.);
        if (config.currentApproximation != "phumob_element_sg_best_vertex" ||
            (config.sgBernoulliUseMaterialNi && config.sgBernoulliReferenceDensityCm3) ||
            !(reference > 0.) || !std::isfinite(reference * 1e6))
            throw std::invalid_argument(std::string(context) +
                ": sg_bernoulli_reference_density_cm3 requires a positive finite concentration or material_ni, and phumob_element_sg_best_vertex");
    }
    const bool laggedPhuMobSgSource =
        config.currentApproximation=="phumob_element_sg_best_vertex" &&
        config.sourceJacobianMode=="frozen";
    if (phumobElement &&
        (config.model!="van_overstraeten" || config.generation!="current_density" ||
         config.drivingForce!="quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization!="cell_gradient" ||
         config.sourceMappingMode!="element_vertex_box_measure" ||
         (config.sourceJacobianMode!="local_ad" && !laggedPhuMobSgSource) ||
         config.ialmobBoundaryFieldProjection ||
         config.drivingForceInterpolation!="none" ||
         config.electronDrivingForceRefDensity!=0. || config.holeDrivingForceRefDensity!=0. ||
         config.quasiFermiCarrierTruncation!=0. || config.sourceVolumeFactor!=0. ||
         config.sourceGeometryScale!=1. || config.edgeSourcePartition!="symmetric" ||
         config.currentMagnitudeMode!="edge_scalar_abs" ||
         (config.sourceVolumePolicy!="genius_truncated" && config.sourceVolumePolicy!="clipped_element_voronoi") ||
         config.debugRawVanOverstraeten || config.temperature_K!=300. || config.referenceTemperature_K!=300. ||
         (!config.gradQfContactField && config.contactElectricFieldFallback &&
          (config.contactElectricFieldFallbackScope!="contact_node_cell" ||
           config.contactElectricFieldFallbackMode!="cell_gradient_magnitude"))))
        throw std::invalid_argument(std::string(context)+": PhuMob source requires its explicit 300 K GradQF profile, with frozen tangents supported only for SG");
    if (observedIal &&
        (config.model!="van_overstraeten" || config.generation!="current_density" ||
         config.drivingForce!="quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization!="cell_gradient" ||
         config.sourceMappingMode!="element_vertex_box_measure" ||
         config.sourceJacobianMode!="local_ad" ||
         !config.ialmobBoundaryFieldProjection ||
         config.contactElectricFieldFallbackScope!="contact_node_cell" ||
         config.contactElectricFieldFallbackMode!="cell_gradient_magnitude" ||
         config.drivingForceInterpolation!="none" ||
         config.electronDrivingForceRefDensity!=0. || config.holeDrivingForceRefDensity!=0. ||
         config.quasiFermiCarrierTruncation!=0. || config.sourceVolumeFactor!=0. ||
           config.sourceGeometryScale!=1. || config.edgeSourcePartition!="symmetric" ||
         config.currentMagnitudeMode!="edge_scalar_abs" ||
         (config.sourceVolumePolicy!="genius_truncated" && config.sourceVolumePolicy!="clipped_element_voronoi") ||
         config.debugRawVanOverstraeten || config.temperature_K!=300. ||
         config.referenceTemperature_K!=300.))
        throw std::invalid_argument(std::string(context)+": observed IALMob source requires its explicit 300 K GradQF/local_ad profile");
    if (config.ialmobBoundaryFieldProjection &&
        ((!observedIal && config.currentApproximation != "element_edge_sg_gss_laux") ||
         config.generation != "current_density" ||
         config.drivingForce != "quasi_fermi_gradient")) {
        throw std::invalid_argument(std::string(context) +
            ": ialmob_boundary_field_projection requires element-edge SG/GSS-Laux "
            "current-density avalanche with a quasi-Fermi-gradient drive.");
    }
    if (config.couplingMode != "self_consistent" &&
        config.couplingMode != "postprocess_only") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.coupling_mode must be 'self_consistent' or "
            "'postprocess_only'.");
    }
    const bool configuredCurrentAlignedDrivingForce =
        usesCurrentAlignedAvalancheDrivingForce(config);
    const bool currentAlignedDrivingForce =
        !config.debugRawVanOverstraeten && configuredCurrentAlignedDrivingForce;
    if (config.contactElectricFieldFallbackScope != "contact_node_cell" &&
        config.contactElectricFieldFallbackScope != "contact_boundary_face") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback_scope must be "
            "'contact_node_cell' or 'contact_boundary_face'.");
    }

    const bool validContactFallbackMode =
        config.contactElectricFieldFallbackMode == "cell_gradient_magnitude" ||
        config.contactElectricFieldFallbackMode == "face_normal" ||
        config.contactElectricFieldFallbackMode == "one_sided" ||
        config.contactElectricFieldFallbackMode == "distance_weighted_blend";
    if (!validContactFallbackMode) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback_mode must be "
            "'cell_gradient_magnitude', 'face_normal', 'one_sided', or "
            "'distance_weighted_blend'.");
    }
    if (config.contactElectricFieldFallbackMode != "cell_gradient_magnitude" &&
        config.contactElectricFieldFallbackScope != "contact_boundary_face") {
        throw std::invalid_argument(
            std::string(context) +
            ": contact-face fallback modes require scope 'contact_boundary_face'.");
    }

    if (!config.gradQfContactField && config.contactElectricFieldFallback &&
        (config.drivingForce != "quasi_fermi_gradient" ||
         config.quasiFermiGradientDiscretization != "cell_gradient" ||
         config.generation != "current_density" ||
         (config.sourceMappingMode != "triangle_gss_gradqf_truncated" &&
          config.sourceMappingMode != "element_vertex_box_measure"))) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.contact_electric_field_fallback requires "
            "current-density GradQF with cell_gradient and a triangle or "
            "element-vertex-box source mapping.");
    }

    if (config.drivingForce != "electric_field" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !configuredCurrentAlignedDrivingForce) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force must be 'electric_field', "
            "'quasi_fermi_gradient', 'grad_potential_parallel_j', "
            "'effective_field_parallel_j', or 'eparallel'.");
    }
    if (config.generation != "carrier_density" &&
        config.generation != "current_density") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.generation must be 'carrier_density' or "
            "'current_density'.");
    }
    if (config.currentApproximation != "mobility_density_gradient" &&
        config.currentApproximation != "density_gradient" &&
        config.currentApproximation != "grad_qf" &&
        config.currentApproximation != "cell_reconstructed" &&
        config.currentApproximation != "psi_gradient_proxy" &&
        config.currentApproximation != "cell_current_reconstructed" &&
        config.currentApproximation != "cell_vector_current_reconstructed" &&
        config.currentApproximation != "nodal_vector_current_reconstructed" &&
        config.currentApproximation != "element_edge_sg_gss_laux" &&
        config.currentApproximation != "ialmob_element_density_grad_qf" &&
        config.currentApproximation != "phumob_element_density_grad_qf" &&
        config.currentApproximation != "phumob_element_sg_best_vertex" &&
        config.currentApproximation != "conserved_total_current") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.current_approximation must be "
            "'mobility_density_gradient', 'density_gradient', 'grad_qf', "
            "'cell_reconstructed', 'psi_gradient_proxy', 'cell_current_reconstructed', "
            "'cell_vector_current_reconstructed', 'nodal_vector_current_reconstructed', "
            "'element_edge_sg_gss_laux', "
            "or 'conserved_total_current'.");
    }
    if (config.currentMagnitudeMode != "edge_scalar_abs" &&
        config.currentMagnitudeMode != "dual_face_vector_mag") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.current_magnitude_mode must be "
            "'edge_scalar_abs' or 'dual_face_vector_mag'.");
    }
    if (config.eparallelFieldRecovery != "edge_adjacent_cells" &&
        config.eparallelFieldRecovery != "nodal_vertex_star") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.eparallel_field_recovery must be "
            "'edge_adjacent_cells' or 'nodal_vertex_star'.");
    }
    if (config.eparallelFieldRecovery == "nodal_vertex_star" &&
        !usesSentaurusEparallelAvalancheDrivingForce(config)) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.eparallel_field_recovery='nodal_vertex_star' "
            "requires driving_force='eparallel'.");
    }
    if (config.cellReconstructedMidpointDensity != "bernoulli" &&
        config.cellReconstructedMidpointDensity != "arithmetic" &&
        config.cellReconstructedMidpointDensity != "gss_logistic") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.cell_reconstructed_midpoint_density must be "
            "'bernoulli', 'arithmetic', or 'gss_logistic'.");
    }
    if (config.drivingForceInterpolation != "none" &&
        config.drivingForceInterpolation != "quasi_fermi_to_electric_field") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force_interpolation.mode must be "
            "'none' or 'quasi_fermi_to_electric_field'.");
    }
    const bool eparallelVectorCurrent =
        usesSentaurusEparallelAvalancheDrivingForce(config) &&
        (config.currentApproximation == "cell_vector_current_reconstructed" ||
         config.currentApproximation == "nodal_vector_current_reconstructed");
    if (currentAlignedDrivingForce &&
        (config.generation != "current_density" ||
         (config.currentApproximation != "density_gradient" &&
          config.currentApproximation != "grad_qf" &&
          !eparallelVectorCurrent))) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization current-aligned driving forces require "
            "generation='current_density' with current_approximation='density_gradient', "
            "'grad_qf', or Sentaurus Eparallel with "
            "'cell_vector_current_reconstructed' or "
            "'nodal_vector_current_reconstructed'.");
    }
    if (config.drivingForceInterpolation != "none" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !config.debugRawVanOverstraeten) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.driving_force_interpolation requires "
            "driving_force='quasi_fermi_gradient'.");
    }
    if (config.quasiFermiGradientDiscretization != "edge_difference" &&
        config.quasiFermiGradientDiscretization != "cell_gradient") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_gradient_discretization must be "
            "'edge_difference' or 'cell_gradient'.");
    }
    if (config.quasiFermiGradientDiscretization == "cell_gradient" &&
        config.drivingForce != "quasi_fermi_gradient" &&
        !config.debugRawVanOverstraeten) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_gradient_discretization='cell_gradient' "
            "requires driving_force='quasi_fermi_gradient'.");
    }
    if (!std::isfinite(config.electronDrivingForceRefDensity) ||
        !std::isfinite(config.holeDrivingForceRefDensity) ||
        config.electronDrivingForceRefDensity < 0.0 ||
        config.holeDrivingForceRefDensity < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization driving-force reference densities must be "
            "finite and non-negative.");
    }
    if (!std::isfinite(config.sourceGeometryScale) ||
        config.sourceGeometryScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_geometry_scale must be positive and finite.");
    }
    if (config.sourceVolumePolicy != "genius_truncated" &&
        config.sourceVolumePolicy != "genius_conservative" &&
        config.sourceVolumePolicy != "edge_half_box" &&
        config.sourceVolumePolicy != "edge_box" &&
        config.sourceVolumePolicy != "clipped_element_voronoi") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_volume_policy must be 'genius_truncated', "
            "'genius_conservative', 'edge_half_box', 'edge_box', or 'clipped_element_voronoi'.");
    }
    if (config.sourceVolumePolicy == "clipped_element_voronoi" && !phumobElement && !observedIal)
        throw std::invalid_argument(std::string(context) +
            ": clipped_element_voronoi requires a PhuMob or IALMob element avalanche source");
    if (config.sourceVolumeFactor != 0.0 &&
        (!std::isfinite(config.sourceVolumeFactor) ||
         config.sourceVolumeFactor < 0.5 ||
         config.sourceVolumeFactor > 1.0)) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_volume_factor must be 0 or within [0.5, 1.0].");
    }
    if (config.sourceMappingMode != "node_F_node_alpha_node_G" &&
        config.sourceMappingMode != "edge_F_edge_alpha_edge_G_to_node" &&
        config.sourceMappingMode != "cell_F_cell_alpha_cell_G_to_node" &&
        config.sourceMappingMode != "nodal_eparallel_p1" &&
        config.sourceMappingMode != "triangle_gss_gradqf_truncated" &&
        config.sourceMappingMode != "element_vertex_box_measure") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_mapping_mode must be 'node_F_node_alpha_node_G', "
            "'edge_F_edge_alpha_edge_G_to_node', 'cell_F_cell_alpha_cell_G_to_node', "
            "'nodal_eparallel_p1', 'triangle_gss_gradqf_truncated', or "
            "'element_vertex_box_measure'.");
    }
    if (config.sourceJacobianMode != "local_ad" &&
        config.sourceJacobianMode != "finite_difference" &&
        config.sourceJacobianMode != "frozen") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.source_jacobian must be "
            "'local_ad', 'finite_difference', or 'frozen'.");
    }
    if (config.sourceMappingMode == "nodal_eparallel_p1" &&
        (config.couplingMode != "postprocess_only" ||
         config.drivingForce != "eparallel" ||
         config.generation != "current_density" ||
         config.currentApproximation != "nodal_vector_current_reconstructed" ||
         config.eparallelFieldRecovery != "nodal_vertex_star")) {
        throw std::invalid_argument(
            std::string(context) +
            ": nodal_eparallel_p1 requires postprocess_only current-density "
            "eparallel with nodal_vector_current_reconstructed and "
            "eparallel_field_recovery='nodal_vertex_star'.");
    }
    const bool elementEdgeGssLauxRequested =
        config.currentApproximation == "element_edge_sg_gss_laux" ||
        (config.sourceMappingMode == "element_vertex_box_measure" && !observedIal && !phumobElement);
    if (elementEdgeGssLauxRequested &&
        (config.generation != "current_density" ||
         (config.drivingForce != "quasi_fermi_gradient" &&
          config.drivingForce != "electric_field") ||
         config.currentApproximation != "element_edge_sg_gss_laux" ||
         (config.drivingForce == "quasi_fermi_gradient" &&
          config.quasiFermiGradientDiscretization != "cell_gradient") ||
         config.sourceMappingMode != "element_vertex_box_measure")) {
        throw std::invalid_argument(
            std::string(context) +
            ": element_edge_sg_gss_laux requires the canonical element-box configuration.");
    }
    if (config.sourceMappingMode == "triangle_gss_gradqf_truncated" &&
        (config.generation != "current_density" ||
         config.drivingForce != "quasi_fermi_gradient" ||
         config.currentApproximation != "cell_reconstructed" ||
         config.currentMagnitudeMode != "edge_scalar_abs" ||
         config.cellReconstructedMidpointDensity != "gss_logistic" ||
         config.quasiFermiGradientDiscretization != "cell_gradient" ||
         config.sourceVolumePolicy != "genius_truncated" ||
         config.sourceVolumeFactor != 0.0 ||
         config.sourceGeometryScale != 1.0 ||
         config.edgeSourcePartition != "symmetric" ||
         config.drivingForceInterpolation != "none" ||
         config.minimumField != 0.0 ||
         config.electronDrivingForceRefDensity != 0.0 ||
         config.holeDrivingForceRefDensity != 0.0)) {
        throw std::invalid_argument(
            std::string(context) +
            ": triangle_gss_gradqf_truncated requires the canonical GSS GradQf configuration.");
    }
    if (config.cellReconstructedMidpointDensity == "gss_logistic" &&
        config.sourceMappingMode != "triangle_gss_gradqf_truncated") {
        throw std::invalid_argument(
            std::string(context) +
            ": cell_reconstructed_midpoint_density='gss_logistic' requires "
            "source_mapping_mode='triangle_gss_gradqf_truncated'.");
    }
    if (config.edgeSourcePartition != "symmetric" &&
        config.edgeSourcePartition != "qf_gradient") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.edge_source_partition must be 'symmetric' or 'qf_gradient'.");
    }
    if (!std::isfinite(config.quasiFermiCarrierTruncation) ||
        config.quasiFermiCarrierTruncation < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.quasi_fermi_carrier_truncation must be non-negative and finite.");
    }
    if (!std::isfinite(config.minimumField) || config.minimumField < 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.minimum_field_V_m must be non-negative and finite.");
    }
    if (!std::isfinite(config.aScale) || config.aScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.A_scale must be positive and finite.");
    }
    if (config.aScale != 1.0 && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.A_scale requires model='van_overstraeten'.");
    }
    if (!std::isfinite(config.bScale) || config.bScale <= 0.0) {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.B_scale must be positive and finite.");
    }
    if (config.bScale != 1.0 && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.B_scale requires model='van_overstraeten'.");
    }
    if (config.debugRawVanOverstraeten && config.model != "van_overstraeten") {
        throw std::invalid_argument(
            std::string(context) +
            ": impact_ionization.debug_raw_vanoverstraeten requires model='van_overstraeten'.");
    }
}

inline bool usesTriangleGssAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.sourceMappingMode == "triangle_gss_gradqf_truncated";
}

inline bool usesElementEdgeGssLauxAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "element_edge_sg_gss_laux" &&
           config.sourceMappingMode == "element_vertex_box_measure";
}

inline bool usesElementLocalAvalancheSource(const ImpactIonizationModelConfig& config)
{
    return usesElementEdgeGssLauxAvalancheSource(config) || usesIalElementAvalancheSource(config) || usesPhuMobElementAvalancheSource(config);
}

inline bool usesDensityGradientAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "density_gradient";
}

inline bool usesCellReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_reconstructed";
}

inline bool usesPsiGradientProxyAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "psi_gradient_proxy";
}

inline bool usesCellCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_current_reconstructed";
}

inline bool usesCellVectorCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "cell_vector_current_reconstructed";
}

inline bool usesNodalVectorCurrentReconstructedAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "nodal_vector_current_reconstructed";
}

/// Avalanche source driven by the conserved total-current magnitude |F_p-F_n|
/// on each edge instead of the per-carrier local-density SG flux. The total
/// charge current is divergence-free in the converged state, so it does not
/// collapse on the depleted side of a reverse-biased junction where the
/// per-carrier flux (and hence the generation seed) otherwise vanishes.
inline bool usesConservedTotalCurrentAvalancheCurrent(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           config.currentApproximation == "conserved_total_current";
}

inline Real conservedTotalCurrentFluxMagnitude(Real electronContinuityFlux,
                                               Real holeContinuityFlux)
{
    return std::abs(holeContinuityFlux - electronContinuityFlux);
}

inline Real reconstructedAvalancheCurrentDensityMagnitude(Real mobility,
                                                         Real carrierDensity,
                                                         Real drivingField)
{
    if (mobility <= 0.0)
        return 0.0;
    return mobility * std::max(carrierDensity, 0.0) * std::abs(drivingField);
}

inline Real selectAvalancheCurrentFluxProxy(
    const ImpactIonizationModelConfig& config,
    Real rawFluxMagnitude,
    Real reconstructedFluxMagnitude,
    Real mobility,
    Real midpointDensity,
    Real impactField,
    Real electricField,
    Real conservedTotalFluxMagnitude)
{
    const bool reconstructedCurrent =
        config.currentMagnitudeMode == "dual_face_vector_mag" ||
        usesCellCurrentReconstructedAvalancheCurrent(config) ||
        usesCellVectorCurrentReconstructedAvalancheCurrent(config) ||
        usesNodalVectorCurrentReconstructedAvalancheCurrent(config);
    if (reconstructedCurrent)
        return reconstructedFluxMagnitude;
    if (usesPsiGradientProxyAvalancheCurrent(config)) {
        return reconstructedAvalancheCurrentDensityMagnitude(
            mobility, midpointDensity, electricField);
    }
    if (usesCellReconstructedAvalancheCurrent(config)) {
        return reconstructedAvalancheCurrentDensityMagnitude(
            mobility, midpointDensity, impactField);
    }
    if (usesConservedTotalCurrentAvalancheCurrent(config))
        return conservedTotalFluxMagnitude;
    return rawFluxMagnitude;
}

/// Fermi/logistic weight aux2(x) = 1 / (1 + exp(x)); numerically stable.
inline Real avalancheMidpointAux2(Real x)
{
    if (x >= 0.0)
        return 1.0 / (1.0 + std::exp(x));
    const Real ex = std::exp(x);
    return 1.0 / (1.0 + ex);
}

/// Bernoulli/exponentially weighted edge-midpoint carrier density:
///   n_mid = n_i * aux2((V_i - V_j) / (2 Vt)) + n_j * aux2((V_j - V_i) / (2 Vt))
/// with aux2(x) = 1/(1+exp(x)); the two weights sum to 1. For electrons pass the
/// electrostatic potentials as (V_i, V_j); for holes swap them so the potential
/// enters with the opposite sign.
inline Real bernoulliWeightedMidpointDensity(Real density_i,
                                             Real density_j,
                                             Real potential_i,
                                             Real potential_j,
                                             Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_i - potential_j) / (2.0 * Vt);
    const Real weight_i = avalancheMidpointAux2(arg);
    const Real weight_j = avalancheMidpointAux2(-arg);
    return density_i * weight_i + density_j * weight_j;
}

inline Real cellReconstructedAvalancheMidpointDensity(
    const ImpactIonizationModelConfig& config,
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (config.cellReconstructedMidpointDensity == "arithmetic")
        return 0.5 * (density_i + density_j);
    return bernoulliWeightedMidpointDensity(density_i, density_j, potential_i, potential_j, Vt);
}

inline Real gssElectronAvalancheMidpointDensity(
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_j - potential_i) / (2.0 * Vt);
    return density_i * avalancheMidpointAux2(arg) +
           density_j * avalancheMidpointAux2(-arg);
}

inline Real gssHoleAvalancheMidpointDensity(
    Real density_i,
    Real density_j,
    Real potential_i,
    Real potential_j,
    Real Vt)
{
    if (Vt <= 0.0)
        return 0.5 * (density_i + density_j);
    const Real arg = (potential_i - potential_j) / (2.0 * Vt);
    return density_i * avalancheMidpointAux2(arg) +
           density_j * avalancheMidpointAux2(-arg);
}

inline bool usesEdgeCurrentAvalancheSource(
    const ImpactIonizationModelConfig& config)
{
    return config.generation == "current_density" &&
           (config.currentApproximation == "density_gradient" ||
            config.currentApproximation == "grad_qf" ||
            config.currentApproximation == "cell_reconstructed" ||
            config.currentApproximation == "psi_gradient_proxy" ||
            config.currentApproximation == "cell_current_reconstructed" ||
            config.currentApproximation == "cell_vector_current_reconstructed" ||
            config.currentApproximation == "nodal_vector_current_reconstructed" ||
            config.currentApproximation == "element_edge_sg_gss_laux" ||
            config.currentApproximation == "ialmob_element_density_grad_qf" ||
            usesPhuMobElementAvalancheSource(config) ||
            config.currentApproximation == "conserved_total_current");
}

inline bool usesDirectionalEdgeAvalancheSourcePartition(
    const ImpactIonizationModelConfig& config)
{
    return usesEdgeCurrentAvalancheSource(config) &&
           (config.currentApproximation == "grad_qf" ||
            config.edgeSourcePartition == "qf_gradient");
}

inline bool usesQuasiFermiCarrierTruncation(const ImpactIonizationModelConfig& config)
{
    return !config.debugRawVanOverstraeten &&
           config.quasiFermiCarrierTruncation > 0.0;
}

inline bool usesCellGradientQuasiFermiAvalancheDrive(
    const ImpactIonizationModelConfig& config)
{
    return usesQuasiFermiAvalancheDrivingForce(config) &&
           config.quasiFermiGradientDiscretization == "cell_gradient";
}

} // namespace vela::detail
