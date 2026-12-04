"""Versioned numerical profiles for explicitly qualified SDevice runs."""

# Keep decimal tokens intact when loading effective solver controls.
PROFILES = {
    "bjt-m1-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "solver": {
    "population_linear_defect": "eft"
  }
}""",
    "bjt-m0-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "solver": {
    "method": "newton",
    "reltol": 1e-08,
    "line_search": false,
    "warm_start": true,
    "state_variables": "potential_density",
    "primary_variable_coordinates": "unit",
    "population_stopping_rule": "native_approx",
    "population_update_convergence": {
      "digits": 5,
      "electron_reference_cm3": 10000000.0,
      "hole_reference_cm3": 10000000.0
    },
    "global_continuity_closure": {
      "mode": "report",
      "tolerance": 0.01,
      "source_floor": 1e-14
    },
    "quasi_fermi_reference": "none",
    "continuity_row_scaling": {
      "enabled": false
    },
    "quasi_fermi_update_limit_V": 0.0,
    "abstol": 1e-09,
    "population_linear_defect": "eft",
    "carrier_row_convergence": {
      "mode": "report",
      "eps_row": 0.001,
      "scale_floor": 1e-30,
      "min_source_scale": 1e-18,
      "min_source_scale_fraction": 0.001,
      "min_source_global_fraction": 1e-06,
      "min_flux_scale_fraction": 1e-06,
      "min_flux_scale": 0.0,
      "min_newton_max_iter": 200,
      "min_carrier_density_cm3": 1e+16
    }
  },
  "sweep": {
    "vtk_fields": [
      "ElectrostaticPotential"
    ],
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "emitter",
          "base",
          "collector"
        ]
      }
    }
  }
}""",
    "bjt-current-bc-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "element_box_vertex",
  "mesh_geometry": {
    "cell_box_policy": "delaunay_transfer",
    "poisson_permittivity_policy": "cell_material"
  },
  "solver": {
    "method": "newton",
    "mobility": {
      "edge_averaging": "element_box",
      "contact_electric_field_fallback": true
    },
    "region_resolved_interface_assembly": {
      "transport_edge_geometry": "element_box",
      "poisson_charge_node_volume": "signed_transport"
    },
    "state_variables": "potential_density",
    "primary_variable_coordinates": "unit",
    "reltol": 1e-09,
    "abstol": 1e-10,
    "auger_with_generation": false,
    "auger_excess_product": "classical_np",
    "population_linear_defect": "eft",
    "quasi_fermi_reference": "none",
    "quasi_fermi_update_limit_V": 0.0,
    "continuity_row_scaling": {
      "enabled": false
    },
    "population_update_convergence": {
      "digits": 5,
      "electron_reference_cm3": 10000000.0,
      "hole_reference_cm3": 10000000.0
    },
    "population_stopping_rule": "native_approx"
  },
  "sweep": {
    "voltage_to_current": {
      "max_inner_voltage_step_V": 0.01
    }
  }
}""",
    "bvmethods-method-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "bvmethods_operator_profile": "bvmethods_tri3_qf",
  "sweep": {
    "vtk_fields": [
      "ElectrostaticPotential",
      "eDensity",
      "hDensity",
      "SpaceCharge",
      "DopingConcentration"
    ]
  },
  "solver": {
    "diagnostics": true,
    "diagnostic_history": true
  }
}""",
    "singledevice-idvg-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "apply_to": [0, 1, 2, 4, 5],
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "state_variables": "potential_quasi_fermi",
    "quasi_fermi_reference": "contact_basin",
    "quasi_fermi_update_limit_V": 0.1,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "quantum_band_edge",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti",
      "prepare_box_masetti_lombardi": true
    },
    "carrier_statistics": {
      "sg_formulation": "generalized_einstein"
    },
    "abstol": 1e-12,
    "carrier_row_convergence": {
      "mode": "report"
    },
    "global_continuity_closure": {
      "mode": "report"
    },
    "electron_quantum_potential": {
      "include_insulators": true,
      "global_discretization": "sentaurus_box",
      "coefficient_mass_ratio": 1.0906506732296395,
      "sentaurus_interface_insulator_half_jump_offset": 0.0201099255,
      "sentaurus_interface_insulator_at_silicon_reaction_weight": 2.596802987,
      "sentaurus_interface_insulator_at_polysilicon_reaction_weight": 2.596802987,
      "outer_absolute_tolerance_V": 0.001,
      "outer_max_iterations": 80,
      "max_iterations": 60
    },
    "max_iter": 80,
    "reltol": 1e-07
  },
  "sweep": {
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "transport-idvd-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "state_variables": "potential_density",
    "primary_variable_coordinates": "unit",
    "population_stopping_rule": "native_approx",
    "population_linear_defect": "eft",
    "population_update": {
      "local_retained_fraction": 0.5
    },
    "population_predictor_low_density_limit_cm3": 1e-50,
    "quasi_fermi_reference": "none",
    "quasi_fermi_update_limit_V": 0.0,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "sentaurus_default",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti"
    },
    "carrier_statistics": {
      "sg_formulation": "effective_potential"
    }
  },
  "sweep": {
    "vtk_fields": [
      "ElectrostaticPotential"
    ],
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "transport-dg-idvd-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "state_variables": "potential_quasi_fermi",
    "quasi_fermi_reference": "contact_basin",
    "quasi_fermi_update_limit_V": 0.025,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "sentaurus_default",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti"
    },
    "carrier_statistics": {
      "sg_formulation": "generalized_einstein"
    },
    "abstol": 1e-12,
    "carrier_row_convergence": {
      "mode": "report"
    },
    "global_continuity_closure": {
      "mode": "report"
    },
    "electron_quantum_potential": {
      "include_insulators": true,
      "global_discretization": "sentaurus_box",
      "coefficient_mass_ratio": 1.0906506732296395,
      "outer_absolute_tolerance_V": 0.01,
      "outer_max_iterations": 80,
      "max_iterations": 60
    },
    "max_iter": 80,
    "reltol": 1e-07
  },
  "sweep": {
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "transport-idvg-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "state_variables": "potential_density",
    "primary_variable_coordinates": "unit",
    "population_stopping_rule": "native_approx",
    "population_linear_defect": "eft",
    "reuse_fixed_voltage_bordered_analysis": true,
    "diagnostic_fermi_node_cache": true,
    "population_update": {
      "local_retained_fraction": 0.5
    },
    "population_predictor_low_density_limit_cm3": 1e-50,
    "quasi_fermi_reference": "none",
    "quasi_fermi_update_limit_V": 0.0,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "sentaurus_default",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti",
      "prepare_box_masetti_lombardi": true
    },
    "carrier_statistics": {
      "sg_formulation": "effective_potential"
    }
  },
  "sweep": {
    "vtk_fields": [
      "ElectrostaticPotential"
    ],
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "transport-deep-off-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "diagnostic_fermi_node_cache": true,
    "state_variables": "potential_density",
    "primary_variable_coordinates": "unit",
    "compensated_population_state": true,
    "population_predictor_low_density_limit_cm3": 1e-50,
    "quasi_fermi_reference": "none",
    "quasi_fermi_update_limit_V": 0.0,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "sentaurus_default",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti",
      "prepare_box_masetti_lombardi": true
    },
    "carrier_statistics": {
      "sg_formulation": "effective_potential"
    },
    "carrier_row_convergence": {
      "mode": "report"
    },
    "global_continuity_closure": {
      "mode": "report"
    }
  },
  "sweep": {
    "vtk_fields": [
      "ElectrostaticPotential"
    ],
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "transport-dg-idvg-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "sentaurus_step_control": true,
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "method": "newton",
    "warm_start": true,
    "line_search": true,
    "state_variables": "potential_quasi_fermi",
    "quasi_fermi_reference": "contact_basin",
    "quasi_fermi_update_limit_V": 0.025,
    "continuity_row_scaling": {
      "enabled": false
    },
    "srh_density_coupling": "sentaurus_default",
    "region_resolved_interface_assembly": {
      "poisson_charge_node_volume": "signed_transport",
      "transport_edge_geometry": "element_box"
    },
    "mobility": {
      "jacobian_field_derivatives": false,
      "edge_averaging": "element_box_masetti"
    },
    "carrier_statistics": {
      "sg_formulation": "generalized_einstein"
    },
    "abstol": 1e-12,
    "carrier_row_convergence": {
      "mode": "report"
    },
    "global_continuity_closure": {
      "mode": "report"
    },
    "electron_quantum_potential": {
      "include_insulators": true,
      "global_discretization": "sentaurus_box",
      "coefficient_mass_ratio": 1.0906506732296395,
      "damping": 1.0,
      "outer_absolute_tolerance_V": 0.01,
      "outer_max_iterations": 80,
      "max_iterations": 60
    },
    "max_iter": 80,
    "reltol": 1e-07
  },
  "sweep": {
    "diagnostics": {
      "terminal_balance": {
        "enabled": true,
        "contacts": [
          "source",
          "drain",
          "gate",
          "substrate"
        ]
      }
    }
  },
  "mesh_geometry": {
    "node_volume_policy": "barycentric",
    "require_non_obtuse": false,
    "poisson_permittivity_policy": "cell_material",
    "cell_box_policy": "delaunay_transfer"
  }
}""",
    "pn2d-bv-legacy-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "description": "Explicit PN2D BV atomic current/source/volume bundle qualified by docs/validation/pn2d_bv_validation.md; requires non-obtuse mesh. Native cmd/par models and coefficients remain unchanged.",
  "avalanche_current_support_profile": "element_edge_sg_gss_laux",
  "high_field_gradient_discretization": "transport_cell_vector"
}""",
    "pn2d-bv-compensated-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "description": "Explicit PN2D BV atomic current/source/volume bundle qualified by docs/validation/pn2d_bv_validation.md; requires non-obtuse mesh. Native cmd/par models and coefficients remain unchanged.",
  "avalanche_current_support_profile": "element_edge_sg_gss_laux",
  "high_field_gradient_discretization": "transport_cell_vector",
  "solver": {
    "compensated_population_state": true
  }
}""",
}

# The frozen Workbench replay predates the qualified box-mobility preparation.
PROFILES["singledevice-idvg-workbench-v1"] = PROFILES["singledevice-idvg-v1"].replace(
    ',\n      "prepare_box_masetti_lombardi": true', '', 1
)
