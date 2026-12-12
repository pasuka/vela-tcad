"""Versioned numerical profiles for explicitly qualified SDevice runs."""

import json

from .box_transport import transport_dd, transport_dg


def _encode(controls):
    return json.dumps(controls, indent=2, allow_nan=False)


BASIC_STATE_FIELDS = ("ElectrostaticPotential", "eDensity", "hDensity", "SpaceCharge", "DopingConcentration")


def tri3_qf_controls(*, basic_state=False, history=False):
    """Independent operator, output and diagnostic choices for the Tri3 path."""
    controls = {"schema": "vela.sdevice_sidecar.v1", "bvmethods_operator_profile": "bvmethods_tri3_qf"}
    if basic_state:
        controls["sweep"] = {"vtk_fields": list(BASIC_STATE_FIELDS)}
    if history:
        controls["solver"] = {"diagnostics": True, "diagnostic_history": True}
    return controls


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
    "bvmethods-method-v1": _encode(tri3_qf_controls(basic_state=True, history=True)),
    "singledevice-idvg-v1": _encode(transport_dg(single_device=True)),
    "transport-idvd-v1": _encode(transport_dd()),
    "transport-dg-idvd-v1": _encode(transport_dg()),
    "transport-idvg-v1": _encode(transport_dd(gate=True)),
    "transport-deep-off-v1": _encode(transport_dd(gate=True, deep_off=True)),
    "transport-dg-idvg-v1": _encode(transport_dg(gate=True)),
    "pn2d-bv-legacy-v1": """{
  "schema": "vela.sdevice_sidecar.v1",
  "description": "Explicit PN2D BV atomic current/source/volume bundle qualified by docs/validation/pn2d_bv_validation.md; requires non-obtuse mesh. Native cmd/par models and coefficients remain unchanged.",
  "avalanche_current_support_profile": "element_edge_sg_gss_laux",
  "high_field_gradient_discretization": "transport_cell_vector"
}""",
    "singledevice-idvg-workbench-v1": _encode(transport_dg(single_device=True, workbench=True)),
}

# Keep the legacy atomic avalanche bundle intact when enabling compensation.
_compensated = json.loads(PROFILES["pn2d-bv-legacy-v1"])
_compensated["solver"] = {"compensated_population_state": True}
PROFILES["pn2d-bv-compensated-v1"] = json.dumps(_compensated, indent=2)
