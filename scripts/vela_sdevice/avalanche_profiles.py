"""Qualified PN2D avalanche and geometry bundles used by both front ends.

The obtuse-mesh exception belongs to the deck qualification path only.
Neither bundle sets a global solver default.
"""

BV_AVALANCHE_CURRENT_SUPPORT_PROFILES = {
    "element_edge_sg_gss_laux": {
        "current_approximation": "element_edge_sg_gss_laux",
        "source_mapping_mode": "element_vertex_box_measure",
        "cell_reconstructed_midpoint_density": "bernoulli",
    },
    "legacy_cell_reconstructed": {
        "current_approximation": "cell_reconstructed",
        "source_mapping_mode": "triangle_gss_gradqf_truncated",
        "cell_reconstructed_midpoint_density": "gss_logistic",
    },
}
BV_CONFIGURATION_PROFILES = {
    "element_edge_sg_gss_laux": {
        "impact_ionization": BV_AVALANCHE_CURRENT_SUPPORT_PROFILES[
            "element_edge_sg_gss_laux"
        ],
        "mesh_geometry": {
            "node_volume_policy": "mixed_voronoi",
            "require_non_obtuse": True,
        },
    },
    "legacy_cell_reconstructed": {
        "impact_ionization": BV_AVALANCHE_CURRENT_SUPPORT_PROFILES[
            "legacy_cell_reconstructed"
        ],
        "mesh_geometry": {
            "node_volume_policy": "barycentric",
            "require_non_obtuse": False,
        },
    },
}
