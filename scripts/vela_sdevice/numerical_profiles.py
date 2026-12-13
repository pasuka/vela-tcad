"""Versioned numerical profiles for explicitly qualified SDevice runs."""

import json

from .bipolar_transport import bipolar_controls
from .box_transport import DGInterface, transport_dd, transport_dg


def _legacy_dg(*, workbench=False):
    return transport_dg(interface=DGInterface(0.0201099255, 2.596802987, 2.596802987),
                        active_stages=(0, 1, 2, 4, 5), workbench=workbench)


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
    "bjt-m1-v1": _encode({"schema": "vela.sdevice_sidecar.v1", "solver": {"population_linear_defect": "eft"}}),
    "bjt-m0-v1": _encode(bipolar_controls(current=False, contacts=("emitter", "base", "collector"),
                                           math={"digits": 5}, defect="eft")),
    "bjt-current-bc-v1": _encode(bipolar_controls(current=True, contacts=(), math={"digits": 5}, defect="eft")),
    "bvmethods-method-v1": _encode(tri3_qf_controls(basic_state=True, history=True)),
    "singledevice-idvg-v1": _encode(_legacy_dg()),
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
    "singledevice-idvg-workbench-v1": _encode(_legacy_dg(workbench=True)),
}

# Keep the legacy atomic avalanche bundle intact when enabling compensation.
_compensated = json.loads(PROFILES["pn2d-bv-legacy-v1"])
_compensated["solver"] = {"compensated_population_state": True}
PROFILES["pn2d-bv-compensated-v1"] = json.dumps(_compensated, indent=2)
