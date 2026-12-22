"""Resolve explicit frontend controls once, before stage emission."""
from hashlib import sha256
import json
import math

from ..bipolar_transport import BipolarTransport
from ..box_transport import BoxTransport, DGInterface
from ..cmd_parser.syntax import SourceNumber
from ..transport_controls import terminal_names
from ..numerical_profiles import PROFILES, tri3_qf_controls


SCHEMA = "vela.sdevice_sidecar.v1"


def _fingerprint_value(value):
    if isinstance(value, SourceNumber):
        return {"decimal": value.literal}
    if isinstance(value, dict):
        return {key: _fingerprint_value(child) for key, child in value.items()}
    if isinstance(value, list):
        return [_fingerprint_value(child) for child in value]
    return value


def select_transport(options, ir):
    calibration = getattr(options, "dg_interface", None)
    if getattr(options, "mos_box_transport", False):
        interface = DGInterface(*calibration) if calibration is not None else None
        return BoxTransport.from_command(ir, compensated=getattr(options, "compensated_population", False),
                                         interface=interface)
    if calibration is not None:
        raise ValueError("--dg-interface requires --mos-box-transport")
    if getattr(options, "bipolar_population", False):
        return BipolarTransport.from_command(ir, defect=getattr(options, "population_linear_defect", None))
    return None


def resolve_configuration(options, *, transport=None, ir=None):
    profile = getattr(options, "numerics_profile", None)
    path = getattr(options, "vela_config", None)
    operator = getattr(options, "coupled_operator", None)
    basic_state = getattr(options, "basic_state_plot", False)
    if basic_state and not operator:
        raise ValueError("--basic-state-plot requires --coupled-operator tri3_qf")
    source = {}
    if getattr(options, "mos_box_transport", False) or getattr(options, "bipolar_population", False):
        if transport is None or operator or path or profile or getattr(options, "slot_reference_deck", None):
            raise ValueError("Expected a single explicit transport selection")
        # Preserve the same decimal tokens as the versioned numerical controls.
        overrides = json.loads(json.dumps(transport.controls(), allow_nan=False), parse_float=SourceNumber)
        source.update(transport.provenance())
    elif operator is not None:
        if operator != "tri3_qf" or profile or path or getattr(options, "pn2d_population", False):
            raise ValueError("Expected a standalone tri3_qf operator selection")
        history = "solver-history" in getattr(options, "diagnostic", ())
        overrides = tri3_qf_controls(basic_state=basic_state, history=history)
        source.update(coupled_operator=operator, basic_state_plot=basic_state, solver_history=history)
    elif path is not None:
        path = path.resolve(strict=True)
        data = path.read_bytes()
        source.update(path=str(path), source_sha256=sha256(data).hexdigest())
        overrides = json.loads(data.decode("utf-8"), parse_float=SourceNumber)
        if not isinstance(overrides, dict):
            raise ValueError("--vela-config must be a JSON object")
    elif profile is not None:
        source["profile"] = profile
        overrides = json.loads(PROFILES[profile], parse_float=SourceNumber)
        # Legacy BJT/MOS profiles list canonical diagnostic names. Bind to the
        # command before fingerprinting, without rewriting user sidecars.
        balance = overrides.get("sweep", {}).get("diagnostics", {}).get("terminal_balance")
        if balance and ir is not None and ir["verdict"]["accepted"]:
            names = terminal_names(ir, len(balance["contacts"]))
            if set(names) != set(balance["contacts"]):
                balance["contacts"] = list(names)
    else:
        overrides = {}

    if reference := getattr(options, "slot_reference_deck", None):
        if profile or path or operator or getattr(options, "pn2d_population", False):
            raise ValueError("SLOT binding cannot be combined with numerical overrides or PN2D")
        slot = {"reference_deck": str(reference), "dfise_grid": str(options.slot_dfise_grid),
                "parameter_sha256": options.slot_parameter_sha256}
        if poly := options.slot_poly_parameters:
            slot["poly_material_parameters"] = {"file": poly[0], "sha256": poly[1]}
        if states := getattr(options, "slot_load_state", ()):
            slot["load_states"] = dict(states)
            if len(slot["load_states"]) != len(states):
                raise ValueError("Duplicate --slot-load-state prefix")
        overrides.update(schema=SCHEMA, slot_ialmob=slot)

    snapshots = {}
    for spec in getattr(options, "field_snapshot", ()):
        stage, sep, voltages = spec.partition(":")
        if not sep or not stage.isascii() or not stage.isdecimal():
            raise ValueError(f"Invalid --field-snapshot {spec!r}; expected STAGE:VOLTAGES")
        stage = str(int(stage))
        if stage in snapshots:
            raise ValueError(f"Duplicate --field-snapshot for stage {stage}")
        values = [SourceNumber(value) for value in voltages.split(",")] if voltages else []
        if not all(map(math.isfinite, values)):
            raise ValueError("--field-snapshot values must be finite")
        snapshots[stage] = values
    if snapshots:
        if "stage_vtk_bias_points" in overrides or "slot_ialmob" in overrides:
            raise ValueError("--field-snapshot conflicts with configured snapshot or SLOT controls")
        overrides.update(schema=overrides.get("schema", SCHEMA), stage_vtk_bias_points=snapshots)

    if coupling := getattr(options, "dg_coupling", None):
        solver = overrides.get("solver")
        dg = solver.get("electron_quantum_potential") if isinstance(solver, dict) else None
        if not isinstance(dg, dict):
            raise ValueError("--dg-coupling requires a density-gradient numerical profile")
        if coupling == "monolithic_box" or "coupling_mode" in dg:
            dg["coupling_mode"] = coupling

    if not overrides and path is None:
        return None, None, None
    payload = json.dumps(_fingerprint_value(overrides), sort_keys=True, separators=(",", ":"), allow_nan=False)
    source.update(fingerprint="vela.sdevice_configuration.v1",
                  effective_sha256=sha256(payload.encode("utf-8")).hexdigest())
    return overrides, source, path
