"""SDevice frontend gates and stage execution (WP5)."""
from __future__ import annotations
import json
from decimal import Decimal
from hashlib import sha256
import math
import os
from pathlib import Path
import queue
import re
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time

from .. import adaptive_density
from ..cmd_parser import parse_cmd_file
from ..keyword_audit import math_keywords, solve_observation
from ..linear_selection import resolve_linear_solver
from ..cmd_parser.syntax import SourceNumber
from .configuration import resolve_configuration, select_transport
from .newton_report import attempt_summary, history_stamp
from ..deck_emit import DeckEmitError, EmitOptions, bind_current_start, emit_stage_plan, rebase_stage, write_stage_plan
from ..physics_selection import active_models_from_ir, apply_intrinsic_density_default, bind_physics
from ..materials import MaterialsError, default_models_par_path, emit_materials, write_materials
from ..deck_emit.math_controls import mixed_population_policy
from ..log_levels import WORKBENCH_COMMAND_ENV, log_enabled
from ..mesh_import import MeshImportError, import_grid, check_electrodes
from ..mesh_import.doping import DopingPolicy
from ..mesh_import.finite_metal import solver_layout
from ..resources import resource_root
from .. import schema_validator as sv
from .outputs import OutputPublisher
from .tdr import _mesh_geometry, write_final_tdr
from ..output_metadata import accepted_records, resolve_plot_fields, vtu_metadata
from .extended_stage import control_decimal, read_accepted_extended_stage, verify_extended_stage_parent
from .arithmetic_input import collect_effective_doping, collect_input, collect_slot_input
from .sti_ialmob import bind_sti_ialmob, validate_sti_terminals
from ..device_policy import slot_phumob_eligible as _is_slot_idvd_profile, trenchgate_dc_policy
from .slot_ialmob import (_slot_idvd_ohmic_polarity, bind_slot_stage_inputs, check_slot_effective_doping,
                          stage_slot_decimal_material)
from .pn2d_obtuse import allow_obtuse_reference, classify as classify_pn2d_obtuse
from .checkpoints import (accepted_checkpoint, file_sha256, terminal_currents, termination_reason,
                          verify_parent, verify_secant)
from .support import RunError, RunLock, write_json


def executable(name, bin_dir):
    variable = {
        "vela_example_runner": "VELA_EXAMPLE_RUNNER",
        "vela_example_runner_extended80": "VELA_EXAMPLE_RUNNER_EXTENDED80",
        "sentaurus_import": "VELA_SENTAURUS_IMPORT",
    }[name]
    override = os.environ.get(variable)
    if override:
        path = Path(override).resolve()
        if not path.is_file():
            raise RunError("E202", f"Option '{variable}' names a missing executable")
        return [sys.executable, str(path)] if path.suffix == ".py" else [str(path)]
    suffix = ".exe" if os.name == "nt" else ""
    for root in (bin_dir, bin_dir.parent):
        path = root / (name + suffix)
        if path.is_file():
            return [str(path.resolve())]
    found = shutil.which(name + suffix)
    return [found] if found else None


def arithmetic_capabilities(runner, cwd):
    try:
        done = subprocess.run(runner + ["--arithmetic-capabilities"], cwd=cwd,
                              capture_output=True, encoding="utf-8", timeout=10, check=True)
        capabilities = json.loads(done.stdout)
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        raise RunError("E202", "Selected runner did not provide arithmetic capabilities") from error
    if not isinstance(capabilities, dict):
        raise RunError("E202", "Selected runner returned invalid arithmetic capabilities")
    return capabilities


def record_extended80_capabilities(runner, cwd, audit):
    audit["capability_check"] = "failed"
    audit["executable"] = runner[-1]
    capabilities = arithmetic_capabilities(runner, cwd)
    audit["reported_capabilities"] = capabilities
    if (capabilities.get("arithmetic_precision"), capabilities.get("radix"),
            capabilities.get("significand_bits"), capabilities.get("max_exponent")) != (
            "extended80", 2, 64, 16384):
        raise RunError("E202", "Selected runner does not have the requested 80-bit arithmetic format")
    return capabilities


def version_info():
    root = resource_root()
    if (root / "version.json").is_file():
        return json.loads((root / "version.json").read_text(encoding="utf-8"))
    version = re.search(r"project\([^\s)]+\s+VERSION\s+(\S+)",
                        (root / "CMakeLists.txt").read_text()).group(1)
    done = subprocess.run(["git", "-c", "core.fsmonitor=false", "rev-parse", "HEAD"],
                          cwd=root, capture_output=True, text=True)
    return {"version": version, "commit": done.stdout.strip() if done.returncode == 0 else "unknown"}


class DeviceRun:
    def __init__(self, cmd, options):
        self.cmd, self.options = Path(cmd).resolve(), options
        source_arithmetic = {}
        self.physics_defaults = {}
        self.math_sources = []
        self.ir = parse_cmd_file(self.cmd, arithmetic_input=source_arithmetic, math_sources=self.math_sources,
            population_rhs_controls=getattr(options, "population_rhs_controls", False),
            record_unmapped_rhs=bool(getattr(options, "trenchgate_nmos_dc", False)
                                     or getattr(options, "trenchgate_nmos_bv", None)),
            native_sti_avalanche=bool(getattr(options, "ideal_metal", None)
                                      or getattr(options, "finite_metal", None)))
        self.source_temperature = source_arithmetic.get("temperature_K")
        self.arithmetic_input = source_arithmetic if getattr(options, "check_arithmetic_input", False) else None
        stem = self.cmd.stem
        if not re.fullmatch(r"[A-Za-z0-9._-]+", stem):
            stem = "device_" + self.ir["source"]["sha256"][:8]
        self.work = self.cmd.parent / (stem + "_vela")
        self.log_path = self.cmd.parent / self.ir["files"]["output"]["resolved"]
        self.invocation = os.environ.get(WORKBENCH_COMMAND_ENV)
        self.lock = RunLock(self.work / ".lock")
        self.stream = None
        self.stage = None
        self.history_before = None
        self.proc = None
        self.interrupted = False
        self.signal_number = None
        self.handlers = {}
        self.result = None
        self.publisher = None
        self.extended_states = {}
        self.finite_metal_layout = None
        self.manifest = {"schema": "vela.sdevice_run_manifest.v1", "cmd": str(self.cmd),
            "sha256": self.ir["source"]["sha256"], "version": version_info(), "check_only": options.check,
            "arguments": list(getattr(options, "invocation_arguments", ())),
            "input_files": {"cmd": {"path": self.cmd.name, "sha256": source_arithmetic["raw_sha256"]}},
            "stages": [], "outputs": [], "decisions": [], "sidecar_overrides": [], "exit_code": None}
        if diagnostics := getattr(options, "diagnostic", ()):
            self.manifest["requested_diagnostics"] = list(dict.fromkeys(diagnostics))

    def log(self, level, text):
        if self.stream and log_enabled(self.options.log_level, level, text):
            self.stream.write(f"[{level}] {text}\n")
            self.stream.flush()

    def _signals(self):
        def handler(number, frame):
            self.interrupted, self.signal_number = True, number
        for name in ("SIGINT", "SIGTERM", "SIGBREAK"):
            number = getattr(signal, name, None)
            if number is not None:
                self.handlers[number] = signal.signal(number, handler)

    def _restore_signals(self):
        for number, handler in self.handlers.items():
            signal.signal(number, handler)

    def _stop_child(self):
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait(timeout=5)

    def run(self):
        exit_code = 0
        try:
            self.work.mkdir(parents=True, exist_ok=True)
            self.lock.acquire()
            for record in ("current_plot.json", "physics_resolution.json", "math_resolution.json", "solve_resolution.json",
                           "sti_ialmob_binding.json", "slot_ialmob_binding.json"):
                (self.work / record).unlink(missing_ok=True)
            self.log_path.parent.mkdir(parents=True, exist_ok=True)
            self.stream = self.log_path.open("a", encoding="utf-8")
            self._signals()
            self.log("HEADER", json.dumps({**self.manifest["version"], "cmd": str(self.cmd),
                "sha256": self.manifest["sha256"], "time": time.time(), "host": socket.gethostname(), "pid": os.getpid()}))
            if self.invocation is not None:
                self.log("INVOCATION", self.invocation)
            self.log("CMD", "Command file echo begins")
            if log_enabled(self.options.log_level, "CMD"):
                self.stream.write(self.cmd.read_text(encoding="utf-8-sig", errors="replace") + "\n")
            self.log("CMD", "Command file echo ends")
            if self.lock.stale:
                owner = self.lock.previous
                self.log("WARNING", f"W701: Stale lock from PID {owner['pid']} on {owner['host']} replaced")
            slot_context = slot_report = sti_binding = None
            finite_metal_path = getattr(self.options, "finite_metal", None)
            try:
                transport = select_transport(self.options, self.ir)
                sidecar, configuration, sidecar_path = resolve_configuration(self.options, transport=transport, ir=self.ir)
                if configuration is not None:
                    self.manifest["configuration"] = configuration
                if isinstance(sidecar, dict) and "slot_ialmob" in sidecar:
                    sv.validate(sv.load_schema(resource_root() / "schemas/vela.sdevice_sidecar.v1.schema.json"), sidecar)
                    if set(sidecar) - {"schema", "description", "slot_ialmob"} or getattr(self.options, "pn2d_population", False):
                        raise ValueError("SLOT binding cannot be combined with other overrides or PN2D")
                    self.ir, slot_report, slot_context = bind_slot_stage_inputs(self.ir, self.cmd, sidecar["slot_ialmob"])
                    write_json(self.work / "slot_ialmob_binding.json", slot_report)
                    self.manifest["slot_ialmob_binding"] = "slot_ialmob_binding.json"
                if isinstance(sidecar, dict) and "sti_ialmob" in sidecar:
                    sv.validate(sv.load_schema(resource_root() / "schemas/vela.sdevice_sidecar.v1.schema.json"), sidecar)
                    if (set(sidecar) - {"schema", "description", "sti_ialmob"}
                            or getattr(self.options, "pn2d_population", False)
                            or (getattr(self.options, "ideal_metal", None) is None and finite_metal_path is None)):
                        raise ValueError("STI IALMob requires a metal model and its dedicated sidecar")
                    self.ir, sti_binding = bind_sti_ialmob(self.ir, self.cmd, sidecar["sti_ialmob"])
                    write_json(self.work / "sti_ialmob_binding.json", sti_binding)
                    self.manifest["sti_ialmob_binding"] = "sti_ialmob_binding.json"
                # SLOT and STI can qualify an initially rejected Enormal model.
                # Decide only after they have supplied the final execution IR.
                if self.ir["verdict"]["accepted"]:
                    try:
                        self.manifest["linear_solver"] = resolve_linear_solver(
                            self.ir, self.math_sources, getattr(self.options, "linear_solver", None),
                            os.environ.get("VELA_LINEAR_SOLVER") or None,
                            fixed=bool(getattr(self.options, "trenchgate_nmos_bv", None)))
                    except ValueError as exc:
                        raise RunError("E407", str(exc)) from exc
            except (OSError, ValueError, KeyError, TypeError, sv.SchemaError, sv.ValidationError) as error:
                raise RunError("E409", f"Invalid explicit Vela configuration: {error}") from error
            finally:
                # Keep unresolved parser findings even on failure or at log level error.
                self.manifest["input_warnings"] = list(self.ir["warnings"])
                for warning in self.manifest["input_warnings"]:
                    self.log("WARNING", json.dumps(warning))
            if not self.ir["verdict"]["accepted"]:
                for error in self.ir["errors"]:
                    self.log("FATAL", json.dumps(error))
                identifier = min(self.ir["verdict"]["fatal_ids"], key=lambda x: int(x[1]))
                raise RunError(identifier, "Command file failed input gates", findings=self.ir["errors"])
            write_json(self.work / "execution_ir.json", self.ir)
            (self.work / "fail_report.json").unlink(missing_ok=True)
            for key, identifier in (("grid", "E302"), ("parameter", "E303")):
                path = self.cmd.parent / self.ir["files"][key]["resolved"]
                if not path.is_file():
                    raise RunError(identifier, f"{key.capitalize()} file '{path}' not found")
            location = Path(os.environ.get("VELA_BIN", Path(sys.argv[0]).resolve().parent))
            precision = self.ir["math"].get("arithmetic_precision", "double")
            mixed_policy = mixed_population_policy(self.ir["math"], self.options)
            strict_extended80 = precision == "extended80" and mixed_policy is None
            if self.arithmetic_input is not None and precision != "extended80":
                raise RunError("E202", "--check-arithmetic-input requires ExtendedPrecision in Math")
            runner_name = "vela_example_runner_extended80" if precision == "extended80" else "vela_example_runner"
            self.manifest["arithmetic"] = {"requested": precision, "runner": runner_name,
                "capability_check": "not_evaluated",
                "linear_solver_override": self.manifest["linear_solver"]["backend"]}
            try:
                runner = (None if self.options.check and self.arithmetic_input is None
                          else executable(runner_name, location))
            except RunError:
                self.manifest["arithmetic"]["capability_check"] = "failed"
                raise
            importer = executable("sentaurus_import", location)
            grid_path = self.cmd.parent / self.ir["files"]["grid"]["resolved"]
            export_tdr = bool(getattr(self.options, "tdr_format", None)) and not self.options.check
            if export_tdr and importer is None:
                raise RunError("E202", f"--tdr-format={self.options.tdr_format} requires the native sentaurus_import executable")
            if doping_file := self.ir["files"].get("doping"):
                declared = self.cmd.parent / doping_file["resolved"]
                sources = {grid_path.resolve(), grid_path.with_suffix(".dat").resolve()} if grid_path.suffix.lower() == ".grd" else {grid_path.resolve()}
                if declared.resolve() not in sources:
                    raise RunError("E402", "File{Doping} names a separate mesh input; only Grid or its DF-ISE DAT is supported")
            registry = list(getattr(self.options, "datexcodes", ()))
            local_registry = self.cmd.parent / "datexcodes.txt"
            if local_registry.is_file() and local_registry.resolve() not in {path.resolve() for path in registry}:
                registry.append(local_registry)
            mode = getattr(self.options, "doping_mode", "auto")
            compute_net = self.ir["math"].get("compute_doping_concentration", False)
            if compute_net and mode != "auto":
                raise RunError("E402", "ComputeDopingConcentration requires --doping-mode auto")
            try:
                policy = DopingPolicy.from_inputs(mode, compute_net, registry if mode == "auto" else ())
            except (OSError, ValueError) as error:
                raise RunError("E402", f"Cannot load datexcodes: {error}") from error
            decimal_mesh = strict_extended80 and slot_context is None
            ideal_metal_path = getattr(self.options, "ideal_metal", None)
            ideal_metal = None
            finite_metal = None
            if finite_metal_path is not None:
                if slot_context or transport is not None or self.arithmetic_input is not None:
                    raise RunError("E407", "finite metal is incompatible with reference bindings or arithmetic audits")
                if not self.options.check and not strict_extended80:
                    raise RunError("E407", "finite metal solving requires a supported ExtendedPrecision STI profile")
                try:
                    metal_bytes = finite_metal_path.read_bytes()
                    finite_metal = json.loads(metal_bytes.decode("utf-8-sig"), parse_float=SourceNumber)
                    if not isinstance(finite_metal, dict):
                        raise ValueError("expected a JSON object")
                except (OSError, ValueError) as error:
                    raise RunError("E402", f"Cannot load finite metal settings: {error}") from error
            if ideal_metal_path is not None:
                if slot_context or transport is not None or self.arithmetic_input is not None:
                    raise RunError("E407", "equipotential metal is incompatible with reference bindings or arithmetic audits")
                try:
                    ideal_metal = json.loads(ideal_metal_path.read_text(encoding="utf-8"), parse_float=SourceNumber)
                    if not isinstance(ideal_metal, dict):
                        raise ValueError("expected a JSON object")
                except (OSError, ValueError) as error:
                    raise RunError("E402", f"Cannot load equipotential metal settings: {error}") from error
            mesh = import_grid(grid_path, self.work,
                               importer=importer[0] if importer else None,
                               decimal_doping=decimal_mesh, decimal_coordinates=decimal_mesh,
                               doping_policy=policy, capture_geometry=export_tdr,
                               ideal_metal=ideal_metal, finite_metal=finite_metal)
            inputs = self.manifest["input_files"]
            source = mesh["source"]
            imported_geometry = None
            inputs["grid"] = {"path": source["grid_file"], "sha256": source["sha256"]}
            if "companion_file" in source:
                inputs["grid_data"] = {"path": source["companion_file"], "sha256": source["companion_sha256"]}
            reduction = None
            if ideal_metal is not None:
                reduction = json.loads((self.work / "ideal_metal.json").read_text(encoding="utf-8"))
                self.manifest["ideal_metal"] = reduction
            if sti_binding and finite_metal is None and [mesh["nodes"]["count"], mesh["elements"]["count"]] != sti_binding["counts"]:
                raise RunError("E407", "STI projected mesh counts differ from the bound IALMob geometry")
            findings = [f for f in check_electrodes(mesh, [e["name"] for e in self.ir["electrodes"]]) if not f["matched"]]
            if findings:
                raise RunError("E401", "Electrodes have no matching mesh contacts", findings=findings)
            sv.validate(sv.load_schema(resource_root() / "schemas/vela.mesh_qualification.v1.schema.json"), mesh)
            if finite_metal is not None:
                native = json.loads((self.work / "finite_metal.json").read_bytes())
                pads = {face["terminal"]: face for face in native["faces"] if face["kind"] == "pad"}
                electrodes = {electrode["name"]: electrode for electrode in self.ir["electrodes"]}
                for name, face in pads.items():
                    electrode = electrodes.get(name)
                    if electrode is None or set(electrode["attributes"]) - {"resist_ohm_um"}:
                        raise RunError("E407", f"Unsupported conductor pad {name} at edge {face['nodes']}, region {face['region']}")
                self.manifest["doping"] = mesh["doping"]["resolution"]
                self.manifest["finite_metal"] = {
                    "status": "topology_qualified", "solver_qualified": False,
                    "report": "finite_metal.json", "counts": native["counts"],
                    "parameter_spec_sha256": sha256(metal_bytes).hexdigest(),
                    "cmd_parameter_sha256":
                        sha256((self.cmd.parent / self.ir["files"]["parameter"]["resolved"]).read_bytes()).hexdigest(),
                    "components": [{"id": item["id"], "terminal": item["terminal"],
                                    "region_ids": item["region_ids"]} for item in native["components"]],
                }
                self.log("INFO", f"Finite metal input gates passed: {json.dumps(self.manifest['finite_metal'])}")
                if self.options.check and not sti_binding:
                    return exit_code
                original_mesh = self.work / "native_mesh.json"
                (self.work / "mesh.json").replace(original_mesh)
                (self.work / "mesh_qualification.json").replace(self.work / "native_mesh_qualification.json")
                projection = {"work_functions_eV": {
                    r["material"]: SourceNumber(r["parameters"]["work_function_eV"]) for r in native["regions"]},
                    "corner_priority": finite_metal.get("corner_priority", [])}
                mesh = import_grid(grid_path, self.work, importer=importer[0] if importer else None,
                                   decimal_doping=decimal_mesh, decimal_coordinates=decimal_mesh,
                                   doping_policy=policy, ideal_metal=projection)
                if mesh["source"]["sha256"] != native["grid_sha256"]:
                    raise RunError("E402", "Grid changed while assembling the native metal and device partitions")
                if sti_binding and [mesh["nodes"]["count"], mesh["elements"]["count"]] != sti_binding["counts"]:
                    raise RunError("E407", "STI device partition differs from the bound IALMob geometry")
                reduction = json.loads((self.work / "ideal_metal.json").read_bytes())
                self.finite_metal_layout = "finite_metal_layout.json"
                layout = solver_layout(native, json.loads(original_mesh.read_bytes()),
                                       json.loads((self.work / "mesh.json").read_bytes()),
                                       self.source_temperature or self.ir["physics"]["temperature_K"] or 300)
                write_json(self.work / self.finite_metal_layout, layout)
                self.manifest["finite_metal"]["layout"] = self.finite_metal_layout
            if sti_binding:
                validate_sti_terminals(sti_binding, mesh)
            constants_profile = getattr(self.options, "physical_constants_profile", None) or "sentaurus_u2022_12"
            try:
                bindings = bind_physics(self.ir["physics"], mesh["regions"])
                if bindings:
                    self.manifest["physics_bindings"] = bindings
                if transport is not None:
                    transport.validate_mesh(mesh)
            except ValueError as error:
                raise RunError("E407", str(error)) from error
            electrode_materials = [e["attributes"]["material"] for e in self.ir["electrodes"] if "material" in e["attributes"]]
            default_par = getattr(self.options, "default_par", None)
            parameter_path = self.cmd.parent / self.ir["files"]["parameter"]["resolved"]
            obtuse_case = None
            if not slot_context:
                is_obtuse_reference, obtuse_case = classify_pn2d_obtuse(
                    self.ir["source"]["sha256"], grid_path, parameter_path, default_models_par_path(), mesh,
                    allow_reference=allow_obtuse_reference(precision, constants_profile, default_par,
                                                            mode, registry, sidecar))
                if is_obtuse_reference and not obtuse_case:
                    raise RunError("E407", "PN2D BV obtuse input does not match a qualified CMD/GRD/DAT/PAR set")
                if obtuse_case:
                    self.manifest["pn2d_obtuse_qualification"] = obtuse_case
            if slot_context:
                if default_par is not None:
                    raise RunError("E407", "--default-par applies to the generic material importer")
                if export_tdr and source["format"] == "dfise":
                    # The bound solver mesh can omit DF-ISE boundary metadata.
                    _, imported_geometry = _mesh_geometry(self.work, mesh)
                constants_profile = slot_context["reference"].get("physical_constants_profile", "codata2018")
                slot_report["effective_doping"] = check_slot_effective_doping(
                    self.work / "doping.csv", Path(slot_report["inputs"]["doping"]["path"]))
                for entry in slot_report["inputs"].values():
                    if "copy_as" in entry:
                        target = self.work / entry["copy_as"]
                        shutil.copyfile(entry["path"], target)
                        if sha256(target.read_bytes()).hexdigest() != entry["sha256"]:
                            raise RunError("E409", f"SLOT input changed during copy: {target.name}")
                if precision == "extended80":
                    stage_slot_decimal_material(self.work / "materials.json", slot_report,
                                                slot_context["reference"], self.source_temperature)
                write_json(self.work / "slot_ialmob_binding.json", slot_report)
                material_report = {"schema": "vela.sdevice_materials_report.v1", "lossy": [], "inert": []}
                inputs["parameter"] = slot_report["inputs"]["par"]
            else:
                if default_par is not None and not default_par.is_file():
                    raise RunError("E303", f"Material defaults file '{default_par}' is unavailable")
                slot_idvd = _is_slot_idvd_profile(self.ir, mesh)
                self.physics_defaults = apply_intrinsic_density_default(self.ir, slot_phumob=slot_idvd)
                if self.physics_defaults:
                    write_json(self.work / "execution_ir.json", self.ir)
                    self.manifest["bandgap_narrowing_default"] = "bennett_wilson"
                    self.log("PHYSICS", "Bennett–Wilson selected by the SLOT Fermi/PhuMob profile")
                schottky = [e["attributes"] for e in self.ir["electrodes"] if e["attributes"].get("schottky")]
                materials = emit_materials(parameter_path,
                    default_par=default_par,
                    constants_profile=constants_profile,
                    active_models=active_models_from_ir(self.ir), temperature_K=self.ir["physics"]["temperature_K"] or 300,
                    mesh_materials=mesh["materials"], mesh_regions=mesh["regions"],
                    electrode_materials=electrode_materials,
                    effective_models=self.ir["physics"]["effective"], allow_lossy=self.options.allow_lossy,
                    band_edge_sensitive=bool(schottky),
                    schottky_work_function=precision == "double" and bool(schottky) and all(
                        "barrier_V" not in e and ("workfunction_eV" in e or "material" in e) for e in schottky),
                    capture_arithmetic_inputs=self.arithmetic_input is not None,
                    extended80_temperature_literal=self.source_temperature if precision == "extended80" else None)
                if slot_idvd and precision == "extended80":
                    materials.report["slot_idvd_population_coordinates"] = True
                write_materials(self.work, materials)
                material_report = materials.report
                if sti_binding:
                    definitions = json.loads((self.work / "materials.json").read_bytes())["materials"]
                    poly = next((entry for entry in definitions if entry["name"] == "PolySilicon"), None)
                    if poly is not None:
                        sti_binding["mobility"]["ialmob"]["constant_material_mobility_cm2_per_Vs"] = {
                            "PolySilicon": {"electron": poly["electron_mobility_cm2_per_V_s"], "hole": poly["hole_mobility_cm2_per_V_s"]}}
                    material_report["sti_ialmob"] = sti_binding
                inputs["parameter"] = material_report["parameter_file"]
                inputs["default_parameters"] = material_report["default_library"]
            self.manifest["physical_constants_profile"] = constants_profile
            self.manifest["doping"] = mesh["doping"]["resolution"]
            write_json(self.work / "mesh_qualification.json", mesh)
            seed_path = getattr(self.options, "equilibrium_seed", None)
            equilibrium_seed = None
            if seed_path is not None:
                if precision != "double" or slot_context or transport is not None:
                    raise RunError("E407", "equilibrium seeds require the generic binary64 path")
                if seed_path.suffix.lower() != ".h5" or not seed_path.is_file():
                    raise RunError("E407", "equilibrium seed must be an existing Vela HDF5 state")
                equilibrium_seed = "equilibrium_seed.h5"
                target = self.work / equilibrium_seed
                if seed_path.resolve() != target.resolve():
                    shutil.copyfile(seed_path, target)
                self.manifest["equilibrium_seed"] = {"file": equilibrium_seed,
                                                     "sha256": sha256(target.read_bytes()).hexdigest()}
            for kind in ("lossy", "inert"):
                for parameter in material_report[kind]:
                    self.log("MATERIAL", json.dumps({"status": kind, **parameter}))
            self.adaptive = getattr(self.options, "adaptive_population", False)
            self.result = emit_stage_plan(self.ir, mesh_qualification=mesh, materials_report=material_report,
                work_dir=self.work.name, cmd_basename=self.cmd.name, cmd_sha256=self.ir["source"]["sha256"],
                options=EmitOptions(exit_on_failure=self.options.exit_on_failure, threads=self.options.threads,
                    plot_final_only=self.options.plot_final_only, vtu_binary=self.options.vtu_binary,
                    keep_intermediate=self.options.keep_intermediate, allow_lossy=self.options.allow_lossy,
                    defer_current_times=True, pn2d_population=bool(obtuse_case) or getattr(self.options, "pn2d_population", False),
                    compensated_population=bool(obtuse_case) or (
                        transport is None and getattr(self.options, "compensated_population", False)),
                    adaptive_population=self.adaptive, pn2d_obtuse_qualification=obtuse_case,
                    two_terminal_population=getattr(self.options, "two_terminal_population", False),
                    allow_mixed_extended80=getattr(self.options, "allow_mixed_extended80", False),
                    population_linear_defect=getattr(self.options, "population_linear_defect", None),
                    population_rhs_controls=getattr(self.options, "population_rhs_controls", False),
                    diagnostics=tuple(getattr(self.options, "diagnostic", ())), equilibrium_seed=equilibrium_seed),
                sidecar=sidecar, slot_context=slot_context, metal_reduction=reduction)
            self.probing_density = self.adaptive
            if self.probing_density:
                if (precision != "double" or self.arithmetic_input is not None
                        or getattr(self.options, "compensated_population", False)
                        or getattr(self.options, "trenchgate_nmos_bv", None)
                        or any(s.get("break") for s in self.result.stage_plan["stages"])):
                    raise RunError("E407", "Adaptive population requires a double voltage sweep without stops")
                try:
                    adaptive_density.prepare(self.result.decks)
                except ValueError as error:
                    raise RunError("E407", str(error)) from error
                self.manifest["adaptive_population"] = {"policy": "continuity", "selection": "pending"}
            if material_report.get("slot_idvd_population_coordinates"):
                contacts = self.result.decks[0]["contacts"]
                audit = _slot_idvd_ohmic_polarity(self.work, contacts)
                self.manifest["ohmic_contact_doping"] = audit
                self.log("PHYSICS", f"Node-local Ohmic contact doping counts: {json.dumps(audit)}")
            self._write_plan()
            self.log("INFO", "Multi-stage PLT time resets per stage; sign factor +1 (WP10 pending)")
            if self.interrupted:
                raise RunError("E801", f"Interrupted by signal {self.signal_number} during input gates")
            if self.options.check:
                if self.arithmetic_input is None:
                    if strict_extended80 and reduction is not None and any(
                            deck["solver"].get("extended80_stage_profile") in ("sti_population_bv_v1",)
                            for deck in self.result.decks):
                        runner = executable(runner_name, location)
                        if runner is None:
                            raise RunError("E202", f"Runner '{runner_name}' for extended80 arithmetic cannot be resolved")
                        self._require_extended80(runner)
                    self.log("INFO", "Check-only gates passed; runner not invoked")
                else:
                    self._check_arithmetic_input(runner, sidecar_path, constants_profile, material_report,
                                                 slot_report, mesh["doping"]["source_fields"])
            elif getattr(self.options, "trenchgate_nmos_bv", None):
                from ..trenchgate_bv import run_profile
                wide = executable("vela_example_runner_extended80", location)
                if not wide or precision != "double" or constants_profile != "sentaurus_u2022_12":
                    raise RunError("E202", "TrenchGate BV requires a double input deck and U-2022.12 extended80 runner")
                if self.options.initial_only or self.options.tdr_format or self.finite_metal_layout:
                    raise RunError("E407", "TrenchGate BV requires all stages, ideal contacts and VTU output")
                run_profile(self, wide, self.options.trenchgate_nmos_bv.resolve(strict=True))
            else:
                if runner is None:
                    self.manifest["arithmetic"]["capability_check"] = "failed"
                    raise RunError("E202", f"Runner '{runner_name}' for {precision} arithmetic cannot be resolved")
                if strict_extended80:
                    self._require_extended80(runner)
                elif precision == "extended80":
                    audit = self.manifest["arithmetic"]
                    capabilities = record_extended80_capabilities(runner, self.work, audit)
                    if mixed_policy == "regional_qf_mixed":
                        scope = capabilities.get(mixed_policy)
                        if (not isinstance(scope, dict) or scope.get("source_laws") != "extended80"
                                or scope.get("source_reduction") != "extended80"):
                            raise RunError("E202", "Selected runner lacks extended80 regional QF source support")
                    audit["capability_check"] = mixed_policy
                    self.log("INFO", f"{mixed_policy} uses extended arithmetic with the mixed-precision linear solver and state path")
                self.publisher = OutputPublisher(self.cmd.parent, self.work, self.result)
                count = 1 if self.options.initial_only else len(self.result.decks)
                accepted_currents = {}
                index = -1
                while index + 1 < count:
                    index += 1
                    self.stage = index
                    self.history_before = None
                    if self.interrupted:
                        raise RunError("E801", f"Interrupted by signal {self.signal_number} before stage {index}")
                    stage = self.result.stage_plan["stages"][index]
                    if stage.get("sweep", {}).get("mode") == "current":
                        contact = stage["sweep"]["contact"]
                        if not index or not records:
                            raise RunError("E407", "Current stage has no preceding accepted state")
                        current = accepted_currents[index - 1].get(contact)
                        if current is None:
                            raise RunError("E407", f"Previous accepted state has no measured current for '{contact}'")
                        self.result = bind_current_start(self.result, index, current, voltages)
                        self.publisher.result = self.result
                        self._write_plan()
                        if strict_extended80:
                            self._require_extended80(runner)
                        stage = self.result.stage_plan["stages"][index]
                        self.log("INFO", f"Current Time mapping bound to {current} A/um at stage {index}")
                    self.log("STAGE", f"Begin stage {index}: {stage['kind']}")
                    started = time.perf_counter()
                    status, records, stderr, reported_precision, trace = self._execute(index, runner)
                    elapsed = time.perf_counter() - started
                    reached, voltages = self._reached(index, records)
                    stopped = self._break_reached(index, records)
                    runtime = {"index": index, "runner_exit_code": status, "goal_reached": reached,
                               "accepted_points": len(records), "reached_voltages_V": voltages,
                               "termination": termination_reason(status, records, reached, stopped),
                               "input_stage": self.result.input_stages.get(index),
                               "requested_arithmetic_precision": precision,
                               "reported_arithmetic_precision": reported_precision}
                    self._record_linear_trace(runtime, trace)
                    if self.ir["math"].get("wall_clock"):
                        runtime["wall_time_s"] = elapsed
                    if records:
                        last = records[-1]
                        terminal = self.result.decks[index]["sweep"]["contact"]
                        runtime["terminal"] = {"contact": terminal, "device_voltage_V": voltages[terminal],
                                               "supply_voltage_V": float(last.get("outer_voltage_V") or last["bias_V"])}
                        if stopped == "voltage":
                            runtime["trigger"] = {"criterion": last["voltage_stop_criterion"],
                                                  "contact": stage["break"]["voltage"]["contact"],
                                                  "voltage_V": float(last["stop_voltage_V"])}
                    reasons = {}
                    for row in records:
                        if reason := row.get("newton_convergence_reason"):
                            reasons[reason] = reasons.get(reason, 0) + 1
                    if reasons:
                        runtime["newton_convergence_reasons"] = reasons
                    if index in self.extended_states:
                        runtime["accepted_extended80_state"] = self.extended_states[index].record
                    if stopped:
                        runtime["stop_criterion_reached"] = stopped
                    self.manifest["stages"].append(runtime)
                    self.log("STAGE", json.dumps(runtime))
                    if self.interrupted:
                        raise RunError("E801", f"Interrupted by signal {self.signal_number} at stage {index}; partial outputs kept")
                    if status == 2:
                        raise RunError("E406", f"Generated deck '{stage['deck']}' was rejected by runner", stderr=stderr)
                    if status not in (0, 1):
                        raise RunError("E503", f"Solver terminated abnormally (exit code {status})", stderr=stderr)
                    if ((status == 0 or self.adaptive) and self.manifest["linear_solver"]["source"] in ("cli", "cmd")
                            and runtime["linear_solve_trace"]["status"] in ("override_not_observed", "unreported")):
                        raise RunError("E503", "Explicit linear solver selection could not be verified", stderr=stderr)
                    if self.adaptive:
                        try:
                            violation = adaptive_density.first_failure(records)
                        except ValueError as error:
                            raise RunError("E503", str(error)) from error
                        if self.probing_density:
                            trigger = None
                            if status == 1 and not reached:
                                trigger = adaptive_density.newton_failure(self.work / stage["csv"], len(records))
                            elif (status == 0 and reached and records
                                  and (self.work / stage["output_state"]).is_file()):
                                trigger = violation
                            if trigger:
                                audit = self.manifest["adaptive_population"]
                                audit.update(selection="compensated", trigger=dict(stage=index, **trigger))
                                self.log("INFO", "Restarting density chain: " + json.dumps(audit))
                                adaptive_density.promote(self.result.decks)
                                self.probing_density = False
                                self.manifest["stages"].clear()
                                accepted_currents.clear()
                                self._write_plan()
                                index = -1
                                continue
                        elif status == 0 and violation:
                            raise RunError("E503", "Compensated stage failed continuity checks")
                    if index == 0 and (status != 0 or not records):
                        raise RunError("E501", "Equilibrium stage failed", stderr=stderr)
                    if (status != 0 or not (reached or stopped)) and (
                            self.adaptive or self.result.stage_plan["exit_on_failure"]):
                        detail = "failed during adaptive density solve" if self.adaptive else "failed with ExitOnFailure"
                        raise RunError("E502", f"Stage {index} {detail}", stderr=stderr)
                    if not records or not (self.work / stage["output_state"]).is_file():
                        raise RunError("E503", f"Stage {index} produced no accepted state for the next stage", stderr=stderr)
                    runtime["checkpoint"] = accepted_checkpoint(self.work, stage, self.extended_states.get(index))
                    secant = self.result.decks[index]["sweep"].get("write_secant_file")
                    if reached and secant:
                        try:
                            runtime["checkpoint"].update(secant=secant, secant_sha256=file_sha256(self.work / secant))
                        except OSError as error:
                            raise RunError("E503", f"Missing accepted secant '{secant}': {error}") from error
                    parent = self.result.input_stages.get(index)
                    exact = self.extended_states.get(index)
                    if stage["kind"] == "load" and parent is not None:
                        # Frozen replay need not recompute terminal currents.
                        accepted_currents[index] = accepted_currents[parent]
                    elif exact is not None:
                        accepted_currents[index] = exact.currents
                    else:
                        accepted_currents[index] = terminal_currents(last, voltages)
                    circuit = "external_circuit" in self.result.decks[index]["sweep"]
                    current_mode = stage.get("sweep", {}).get("mode") == "current"
                    if index + 1 < count and (not reached or stage.get("fixed_contact_current")
                                               or current_mode or circuit):
                        self.result = rebase_stage(
                            self.result, index + 1, voltages, update_saved_state=True,
                            supply_V=(exact.outer if exact else runtime["terminal"]["supply_voltage_V"]) if circuit else None,
                            current_A_per_um=accepted_currents[index].get(terminal) if current_mode and not reached else None)
                        self.publisher.result = self.result
                        self.log("WARNING", f"W206: stage {index} reached {voltages}; rebasing later decks")
                        self._write_plan()
                        if strict_extended80:
                            self._require_extended80(runner)
                if self.adaptive:
                    # Publish only a complete chain. A failed replay must never
                    # leak trial points or partial compensated curves.
                    if self.probing_density:
                        self.manifest["adaptive_population"]["selection"] = "ordinary"
                    try:
                        for completed in range(count):
                            self.publisher.update(completed, final=True)
                    except (OSError, ValueError) as error:
                        raise RunError("E602", f"Output writer failed: {error}") from error
                fields = resolve_plot_fields(self.publisher.last_vtu, self.ir["plot"]["fields"])
                if fields:
                    self.manifest["final_plot_fields"] = fields
                    for field in fields:
                        if field["status"] in ("unavailable", "no_snapshot"):
                            self.log("WARNING", f"W202: {field['name']} ({field['component']}) "
                                     f"not written to final VTU ({field['status']})")
                if export_tdr:
                    snapshot = self.publisher.last_vtu
                    target = self.cmd.parent / Path(self.result.stage_plan["outputs"]["final_vtu"]).with_suffix(".tdr")
                    if target.resolve() == grid_path.resolve():
                        raise RunError("E602", f"TDR output '{target.name}' would overwrite the input grid")
                    if snapshot is None or not snapshot.name.startswith(f"stage{index:02d}_"):
                        raise RunError("E602", "Cannot export TDR: the final stage has no accepted field snapshot")
                    metadata = vtu_metadata(snapshot) or {}
                    if metadata.get("PointIndex") != len(records) - 1:
                        raise RunError("E602", "Cannot export TDR: field snapshot is older than the final accepted point")
                    format_name = self.options.tdr_format
                    if reduction is not None:
                        _, imported_geometry = _mesh_geometry(self.work, mesh, device_partition=True)
                    digest = write_final_tdr(snapshot, self.work, mesh, importer, target,
                                             lambda: self.interrupted, format_name,
                                             imported_geometry=imported_geometry)
                    self.publisher.outputs.add(str(target))
                    self.manifest["tdr_output"] = {"format": format_name, "version": {"hdf5": 16, "ogawa": 17}[format_name],
                                                   "path": str(target), "sha256": digest,
                                                   "stage": index, "accepted_point_index": len(records) - 1,
                                                   "electrode_voltages_V": voltages}
                    if reduction is not None:
                        self.manifest["tdr_output"]["geometry_scope"] = "device_partition"
                    self.log("INFO", f"Final {format_name.upper()} TDR: {target}")
                if self.finite_metal_layout and all(
                        stage["runner_exit_code"] == 0 and (stage["goal_reached"] or stage.get("stop_criterion_reached"))
                        for stage in self.manifest["stages"]):
                    self.manifest["finite_metal"]["status"] = "requested_stages_completed"
        except (DeckEmitError, MaterialsError, MeshImportError) as error:
            exit_code = self._failure(RunError(error.message_id, getattr(error, "message", str(error))))
        except RunError as error:
            exit_code = self._failure(error)
        except (sv.SchemaError, sv.ValidationError, ValueError, KeyError, TypeError) as error:
            exit_code = self._failure(RunError("E406", f"Input/deck validation failed: {error}"))
        except OSError as error:
            exit_code = self._failure(RunError("E601", f"Cannot write output file: {error}"))
        finally:
            self._stop_child()
            if self.interrupted and exit_code == 0:
                exit_code = self._failure(RunError("E801", f"Interrupted by signal {self.signal_number}; partial outputs kept"))
            if self.lock.owned:
                self.manifest["exit_code"] = exit_code
                self.manifest["outputs"] = sorted(self.publisher.outputs) if self.publisher else []
                try:
                    if self.publisher:
                        write_json(self.work / "output_index.json", self.publisher.index_document(self.manifest["stages"]))
                        self.manifest["output_index"] = "output_index.json"
                        measurements = self.publisher.current_plot
                        if measurements["stages"]:
                            self.manifest["current_plot"] = "current_plot.json"
                            if measurements["unavailable"]:
                                self.log("WARNING", f"W202: {measurements['unavailable']} CurrentPlot "
                                         "measurements unavailable, see current_plot.json")
                    self.manifest["math_keywords"] = math_keywords(
                        self.math_sources, self.ir, self.manifest,
                        self.result.stage_plan if self.result else None, self.options.threads)
                    write_json(self.work / "run_manifest.json", self.manifest)
                    self.log("SUMMARY", json.dumps({"exit_code": exit_code, "stages": self.manifest["stages"],
                        "outputs": self.manifest["outputs"]}))
                    if exit_code == 0 and not self.options.keep_intermediate and not self.options.check:
                        # Keep the manifest and diagnostics; remove only known generated runner products.
                        for path in self.work.glob("stage*.csv"):
                            path.unlink(missing_ok=True)
                        for path in self.work.glob("stage*.vtu"):
                            path.unlink(missing_ok=True)
                except OSError as error:
                    exit_code = self._failure(RunError("E601", f"Cannot finalize output files: {error}"))
                    self.manifest["exit_code"] = exit_code
                    try:
                        write_json(self.work / "run_manifest.json", self.manifest)
                    except OSError:
                        pass
                finally:
                    self.lock.release()
            self._restore_signals()
            if self.stream:
                self.stream.close()
        return exit_code

    def _failure(self, error):
        report = {"stage": self.stage, "message_id": error.message_id, "message": error.message,
                  "details": error.details, "exit_code": error.exit_code}
        if self.stage is not None and self.result is not None:
            entry = self.result.stage_plan["stages"][self.stage]
            report["deck"] = entry["deck"]
            for key in ("physics_resolution", "math_resolution", "solve_resolution"):
                if key in self.manifest:
                    report[key] = self.manifest[key]
            if error.message_id in ("E501", "E502", "E503"):
                summary = attempt_summary(self.work, entry, self.result.decks[self.stage], self.history_before)
                if summary:
                    report["newton_attempt"] = summary
        try:
            self.log("FATAL", str(error))
        except OSError:
            pass
        print(str(error), file=sys.stderr)
        if self.lock.owned:
            try:
                write_json(self.work / "fail_report.json", report)
            except OSError:
                pass
        return error.exit_code

    def _require_extended80(self, runner):
        audit = self.manifest["arithmetic"]
        capabilities = record_extended80_capabilities(runner, self.work, audit)
        override = audit["linear_solver_override"]
        coverage = audit["frontend_input_check"]
        backends = capabilities.get("end_to_end_linear_backends")
        consumers = capabilities.get("end_to_end_input_consumers", [])
        scoped = False
        if capabilities.get("scope") != "end_to_end":
            profiles = capabilities.get("scoped_extended80_profiles", {})
            requested_profiles = {stage.get("profile") for stage in coverage["stages"]}
            if len(requested_profiles) == 1 and None not in requested_profiles and isinstance(profiles, dict):
                profile = profiles.get(next(iter(requested_profiles)))
                if isinstance(profile, dict):
                    scoped = True
                    backends = profile.get("linear_backends")
                    consumers = profile.get("input_consumers")
        if not isinstance(backends, list) or not all(isinstance(backend, str) for backend in backends):
            raise RunError("E202", "Selected runner did not identify its end-to-end linear backends")
        if override is not None and override not in backends:
            raise RunError("E202", f"VELA_LINEAR_SOLVER={override} is unsupported for end-to-end extended80")
        if capabilities.get("scope") != "end_to_end" and not scoped:
            raise RunError("E202", "ExtendedPrecision requires end-to-end extended80; "
                           f"the selected runner reports {capabilities.get('scope', 'unknown')} precision")
        if not isinstance(consumers, list) or not all(isinstance(item, str) for item in consumers):
            raise RunError("E202", "Selected runner did not identify its end-to-end input consumers")
        supported = set(consumers)
        for stage in coverage["stages"]:
            stage["binary64_consumers"] = [
                item for item in stage["required_consumers"] if item not in supported
            ]
        if any(stage["binary64_consumers"] or stage["missing_inputs"] for stage in coverage["stages"]):
            raise RunError("E202", "Frontend input conversion is binary64 on the selected path",
                           input_coverage=coverage)
        if not backends:
            raise RunError("E202", "Selected runner has no end-to-end extended80 linear backend")
        coverage["status"] = "passed"
        audit["capability_check"] = "passed"

    def _check_arithmetic_input(self, runner, sidecar_path, profile, materials, slot_binding, doping_fields):
        if runner is None:
            raise RunError("E202", "Extended80 runner is required for the arithmetic input check")
        source = collect_input(self.cmd, self.arithmetic_input,
            self.cmd.parent / self.ir["files"]["parameter"]["resolved"],
            self.cmd.parent / self.ir["files"]["grid"]["resolved"], sidecar_path, profile,
            tdr_export=self.work / "tdr_export", doping_fields=doping_fields)
        if sidecar_path and source["sources"]["sidecar"]["sha256"] != self.manifest["configuration"]["source_sha256"]:
            raise RunError("E409", "Explicit numerical configuration changed after it was read")
        if slot_binding is None:
            source["materials"] = {row["name"]: row["arithmetic_input"] for row in materials["materials"]
                                   if "arithmetic_input" in row}
            source["sources"]["effective_doping"] = collect_effective_doping(self.work / "doping.csv")
        else:
            stage_decks = [self.work / stage["deck"] for stage in self.result.stage_plan["stages"]]
            reference = Path(slot_binding["inputs"]["deck"]["path"])
            sources, source["materials"] = collect_slot_input(self.work, slot_binding, reference, stage_decks)
            source["sources"].update(sources)
        input_path = self.work / "arithmetic_input.json"
        write_json(input_path, source)
        try:
            result = subprocess.run(runner + ["--check-arithmetic-input", input_path.name],
                                    cwd=self.work, capture_output=True, encoding="utf-8", timeout=90)
            if result.returncode:
                raise RunError("E202", "C++ arithmetic input check failed", stderr=result.stderr)
            report = json.loads(result.stdout)
            if (report["arithmetic_precision"], report["radix"], report["significand_bits"],
                    report["max_exponent"], report["simulation_started"]) != ("extended80", 2, 64, 16384, False):
                raise RunError("E202", "Arithmetic input check did not use the extended80 scalar in isolation")
            summary = {role: value["number_count"] for role, value in report["sources"].items()}
            if summary != {role: len(value["numbers"]) for role, value in source["sources"].items()} or any(
                    report["sources"][role]["sha256"] != value["sha256"] for role, value in source["sources"].items()):
                raise RunError("E202", "Arithmetic input report identity does not match its inputs")
            if set(report.get("materials", {})) != set(source["materials"]):
                raise RunError("E202", "Arithmetic input report does not cover the selected materials")
        except (OSError, subprocess.SubprocessError, ValueError, TypeError, KeyError) as error:
            raise RunError("E202", f"Cannot verify C++ arithmetic input: {error}") from error
        if slot_binding is not None:
            report["slot_binding"] = {
                "report": "slot_ialmob_binding.json",
                "materials_recomputed": sorted(source["materials"]),
                "scope": "input_audit_only",
            }
        write_json(self.work / "arithmetic_input_report.json", report)
        self.manifest["arithmetic"]["input_check"] = {"format": "extended80", "counts": summary,
            "report": "arithmetic_input_report.json", "simulation_started": False}
        self.log("INFO", f"Extended80 input check completed for {summary}")

    def _record_solver_threads(self):
        requested = self.ir["math"].get("number_of_solver_threads")
        if requested is None:
            return
        # The native direct backends accept only 1, 2 and 4. Preserve explicit
        # environment settings, and cap a CMD request by an explicit CLI limit.
        override = os.environ.get("VELA_LINEAR_THREADS")
        cap = self.options.threads
        if getattr(self.options, "trenchgate_nmos_bv", None):
            source, value = "fixed_sparse_lu", None
        elif override:
            source, value = "environment", override
        elif cap is not None and cap < requested:
            source, value = "cli_cap", str(max(n for n in (1, 2, 4) if n <= cap))
        else:
            source, value = "cmd", str(requested)
        self.manifest["solver_threads"] = {
            "requested": requested, "source": source, "VELA_LINEAR_THREADS": value}

    def _write_plan(self):
        self._record_solver_threads()
        if getattr(self.options, "trenchgate_nmos_dc", False):
            decks = self.result.decks
            try:
                policy = trenchgate_dc_policy(decks)
            except ValueError as error:
                raise RunError("E407", str(error)) from error
            if policy == "mos":
                for deck in decks:
                    deck["solver"]["recombination_volume_policy"] = "material_local_box"
            decks[-1]["sweep"].update(vtk_box_transport=True, vtk_average_box_electric_field=True)
        if self.finite_metal_layout:
            for deck in self.result.decks:
                if deck["solver"].get("extended80_stage_profile") not in ("sti_population_bv_v1",):
                    raise RunError("E407", "Finite metal requires the ExtendedPrecision STI population stage profile")
                deck["finite_metal_layout_file"] = self.finite_metal_layout
        self.manifest["arithmetic"]["planned_stages"] = [
            {"index": index, "requested": deck["solver"].get("arithmetic_precision", "double"),
             "require_end_to_end": deck["solver"].get("require_end_to_end_precision", False)}
            for index, deck in enumerate(self.result.decks)
        ]
        if self.manifest["arithmetic"]["requested"] == "extended80":
            stages = []
            selected_decks = self.result.decks[:1] if self.options.initial_only else self.result.decks
            for index, deck in enumerate(selected_decks):
                solver = deck["solver"]
                mobility = solver.get("mobility", {})
                profile = solver.get("extended80_stage_profile")
                required = ["mesh", "doping", "materials", "temperature", "contacts", "sweep"]
                if mobility.get("model") == "ialmob":
                    required.append("ialmob")
                elif mobility.get("model") == "phumob_field_lombardi":
                    required.append("phumob")
                if any(mobility.get(f"{carrier}_interface_hfs_ref_density_cm3", 0) > 0
                       for carrier in ("electron", "hole")):
                    required.append("interface_hfs")
                if solver.get("impact_ionization", {}).get("source_volume_policy") == "clipped_element_voronoi":
                    required.append("clipped_avalanche_volumes")
                if any("bias_from" in contact for contact in deck.get("contacts", [])):
                    required.append("linked_metal_contacts")
                if self.finite_metal_layout:
                    required.append("finite_metal_layout")
                if deck["sweep"].get("initial_state_file") or deck["sweep"].get("write_state_file"):
                    required.append("state_archive")
                missing = []
                control = deck.get("decimal_stage_controls")
                if not control or not all(key in control for key in ("contacts", "sweep", "solver")):
                    missing.append("decimal_stage_controls")
                elif (profile in ("slot_population_phumob_fixed_bias_v1", "sti_population_bv_v1" )
                      and not control["solver"].get("slot_source_coefficients")):
                    missing.append("slot_source_coefficients")
                if profile in ("sti_population_bv_v1",) and not (control or {}).get("metal_work_functions_eV"):
                    missing.append("metal_work_functions_eV")
                stages.append({"index": index, "profile": profile, "required_consumers": required,
                               "binary64_consumers": list(required), "missing_inputs": missing})
            self.manifest["arithmetic"]["frontend_input_check"] = {"status": "blocked", "stages": stages}
        for index, deck in enumerate(self.result.decks):
            stage = self.result.stage_plan["stages"][index]
            metadata = {"CmdSHA256": self.ir["source"]["sha256"], "Stage": index}
            swept = deck["sweep"]["contact"]
            dynamic = {swept, stage.get("fixed_contact_current", {}).get("contact")}
            dynamic.update(g["contact"] for g in deck["sweep"].get("voltage_goals", []))
            for name, bias in stage["electrode_voltages_start_V"].items():
                if name not in dynamic:
                    metadata[name + "_OuterVoltage_V"] = bias
                    metadata[name + "_InnerVoltage_V"] = bias
            deck["sweep"]["vtk_field_data"] = metadata
            deck.setdefault("runtime_log", {})["append"] = True
        if configuration := self.manifest.get("configuration"):
            inputs = self.result.stage_plan["inputs"]
            inputs.pop("sidecar", None)
            inputs["configuration"] = configuration
        write_stage_plan(self.work, self.result, math_sources=self.math_sources,
                         physics_defaults=self.physics_defaults)
        self.manifest["physics_resolution"] = "physics_resolution.json"
        self.manifest["math_resolution"] = "math_resolution.json"
        self.manifest["solve_resolution"] = "solve_resolution.json"
        self.manifest["decisions"] = self.result.decisions
        self.manifest["sidecar_overrides"] = [{"stage": s["index"], "keys": s["sidecar_overrides"]}
                                             for s in self.result.stage_plan["stages"]]
        for decision in self.result.decisions:
            self.log("DECISION", json.dumps(decision))

    def _record_linear_trace(self, runtime, trace):
        observation = solve_observation(trace, self.manifest["arithmetic"]["linear_solver_override"])
        runtime["linear_solve_trace"] = observation
        if self.ir["math"].get("print_linear_solver"):
            report = {"stage": runtime["index"], "selection": self.manifest["linear_solver"],
                      "observation": observation}
            runtime["linear_solver_report"] = report
            level = "WARNING" if observation["status"] == "unreported" else "INFO"
            self.log(level, "PrintLinearSolver " + json.dumps(report, sort_keys=True))

    def _execute(self, index, runner):
        stage = self.result.stage_plan["stages"][index]
        strict = self.result.decks[index]["solver"].get("require_end_to_end_precision", False)
        parent = self.result.input_stages.get(index)
        if parent is not None:
            if strict:
                verify_extended_stage_parent(self.work, stage["input_state"],
                                             self.extended_states.get(parent))
            else:
                verify_parent(self.work, parent, stage["input_state"], self.manifest["stages"])
        sweep = self.result.decks[index]["sweep"]
        if "resume_secant_file" in sweep:
            verify_secant(self.work, sweep["resume_secant_file"], self.manifest["stages"])
        if "write_secant_file" in sweep:
            (self.work / sweep["write_secant_file"]).unlink(missing_ok=True)
        for path in [self.work / stage["csv"], *self.work.glob(f"stage{index:02d}_*.vtu")]:
            path.unlink(missing_ok=True)
        if stage["output_state"] != stage["input_state"]:
            (self.work / stage["output_state"]).unlink(missing_ok=True)
        env = dict(os.environ)
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "EIGEN_NUM_THREADS"):
            env[key] = str(self.result.stage_plan["threads"])
        if binding := self.manifest.get("solver_threads"):
            env["VELA_LINEAR_THREADS"] = binding["VELA_LINEAR_THREADS"]
        env["HDF5_USE_FILE_LOCKING"] = "FALSE"
        env["VELA_TRACE_LINEAR_SOLVES"] = "1"
        if self.manifest["linear_solver"]["source"] in ("cli", "cmd"):
            env["VELA_LINEAR_SOLVER"] = self.manifest["linear_solver"]["backend"]
        profile = "debug" if self.options.verbose else self.result.decks[index].get("runtime_log", {}).get("profile", "default")
        # Keep runner arguments ASCII. Its narrow filesystem API cannot accept
        # Unicode Windows paths; Python publishes the user's log and filenames.
        runner_log = self.work / f"stage{index:02d}_runner.log"
        runner_log.unlink(missing_ok=True)
        # Keep a relative parent for MSYS2 runners. Expanding an empty
        # parent to the Windows cwd can corrupt non-ASCII paths in narrow I/O.
        deck_path = stage["deck"]
        if os.name == "nt" and not str(self.work).isascii():
            deck_path = "./" + deck_path
        args = runner + ["--config", deck_path, "--log", runner_log.name, "--log-profile", profile]
        self.history_before = history_stamp(self.work, stage, self.result.decks[index])
        try:
            self.proc = subprocess.Popen(args, cwd=self.work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace", creationflags=subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0)
        except OSError as error:
            raise RunError("E503", f"Solver could not start: {error}") from error
        lines, errors = queue.Queue(), queue.Queue()
        stop = threading.Event()
        progress_count = [0]
        report_progress = not self.adaptive and (not self.options.quiet or self.invocation is not None)

        def read_output():
            for line in self.proc.stdout:
                lines.put(("RUNNER", line.rstrip()))

        def publish():
            seen = 0
            while not stop.wait(.05):
                try:
                    records = self.publisher.update(index)
                    if report_progress:
                        for row in records[seen:]:
                            lines.put(("PROGRESS", f"stage={index} bias={row['bias_V']} V accepted"))
                    seen = len(records)
                    progress_count[0] = seen
                except (FileNotFoundError, ValueError, PermissionError):
                    continue  # wait for complete CSV/file publication; final read is strict
                except Exception as error:
                    errors.put(error)
                    return
        reader = threading.Thread(target=read_output, daemon=True)
        regional_mixed = self.manifest["arithmetic"]["capability_check"] == "regional_qf_mixed"
        # A capability probe cannot confirm the precision of an individual solve.
        # Keep output private until its stage summary agrees with the request.
        writer = (None if strict or regional_mixed or self.adaptive
                  else threading.Thread(target=publish, daemon=True))
        reader.start()
        if writer:
            writer.start()
        captured = []

        def record(category, line):
            if category == "PROGRESS":
                if not self.options.quiet:
                    print(line, flush=True)
                if self.invocation is not None:
                    self.log(category, line)
            else:
                captured.append(line)
                self.log(category, line)

        try:
            while self.proc.poll() is None:
                if self.interrupted or not errors.empty():
                    self._stop_child()
                    break
                try:
                    record(*lines.get(timeout=.05))
                except queue.Empty:
                    pass
        finally:
            stop.set()
            # A slow filesystem can keep update() busy beyond five seconds.
            # Final publication must never overlap this publisher's mutation
            # of PLT/PVD temporary files and its accepted-record bookkeeping.
            if writer:
                writer.join()
            reader.join()
            self.proc.stdout.close()
        while not lines.empty():
            record(*lines.get_nowait())
        reported_precision = None
        accepted_summary = {}
        for line in captured:
            if "vtk_fields_skipped" in line:
                self.log("WARNING", "W202: " + line)
            if line.startswith("{"):
                try:
                    summary = json.loads(line)
                except ValueError:
                    continue
                if isinstance(summary, dict) and summary.get("config") in (stage["deck"], deck_path):
                    reported_precision = summary.get("arithmetic_precision")
                    accepted_summary = summary
        if runner_log.exists():
            for line in runner_log.read_text(encoding="utf-8", errors="replace").splitlines():
                self.log("RUNTIME", line)
                if "vtk_fields_skipped" in line:
                    self.log("WARNING", "W202: " + line)
        if not errors.empty():
            raise RunError("E602", f"Output writer failed: {errors.get()}")
        if regional_mixed and reported_precision != "extended80" and not self.interrupted:
            if self.proc.returncode == 0 or (self.proc.returncode == 1 and
                                             accepted_records(self.work / stage["csv"])):
                self.manifest["arithmetic"]["capability_check"] = "failed"
                raise RunError("E202", f"Regional QF stage {index} did not confirm extended80 "
                               f"arithmetic (reported {reported_precision!r})")
        if strict and not self.interrupted:
            records = accepted_records(self.work / stage["csv"])
            if records:
                self.extended_states[index] = read_accepted_extended_stage(
                    self.work, stage, accepted_summary, records, self.result.decks[index]["sweep"]["contact"],
                    runner)
            elif self.proc.returncode == 0:
                raise RunError("E202", "Extended80 stage reported success without accepted state data")
        if strict and index not in self.extended_states:
            return self.proc.returncode, [], "\n".join(captured), reported_precision, None
        try:
            if self.adaptive:
                read_rows = adaptive_density.accepted_rows if self.proc.returncode == 0 else accepted_records
                records = read_rows(self.work / stage["csv"])
            else:
                records = self.publisher.update(index, final=True)
        except (OSError, ValueError) as error:
            raise RunError("E602", f"Output writer failed: {error}") from error
        if report_progress:
            for row in records[progress_count[0]:]:
                record("PROGRESS", f"stage={index} bias={row['bias_V']} V accepted")
        return (self.proc.returncode, records, "\n".join(captured), reported_precision,
                accepted_summary.get("linear_solve_trace"))

    def _reached(self, index, records):
        stage = self.result.stage_plan["stages"][index]
        voltages = dict(stage["electrode_voltages_start_V"])
        if not records:
            return False, voltages
        sweep = stage.get("sweep", {})
        contact = self.result.decks[index]["sweep"]["contact"]
        exact = self.extended_states.get(index)
        if exact is not None:
            if sweep.get("mode") == "current":
                reached = abs(control_decimal(exact.currents[contact]) -
                              control_decimal(sweep["stop_current_A_per_um"])) <= Decimal("1e-10")
            else:
                reached = abs(control_decimal(exact.outer) -
                              control_decimal(stage["electrode_voltages_goal_V"][contact])) <= Decimal("1e-12")
            return reached, exact.voltages.copy()
        last = records[-1]
        voltages[contact] = float(last.get("inner_voltage_V") or last["bias_V"])
        if fixed := stage.get("fixed_contact_current"):
            held = fixed["contact"]
            voltages[held] = float(last[f"contact_{held}_voltage_V"])
        if sweep.get("mode") == "current":
            return abs(float(last["current_total_A_per_um"]) - sweep["stop_current_A_per_um"]) <= 1e-10, voltages
        outer = float(last.get("outer_voltage_V") or last["bias_V"])
        reached = abs(outer - stage.get("restored_supply_V", stage["electrode_voltages_goal_V"][contact])) <= 1e-12
        if "restored_supply_V" in stage:
            reached = reached and abs(voltages[contact] - stage["electrode_voltages_goal_V"][contact]) <= 1e-12
        for goal in self.result.decks[index]["sweep"].get("voltage_goals", []):
            name = goal["contact"]
            voltages[name] = float(last[f"contact_{name}_voltage_V"])
            reached = reached and abs(voltages[name] - goal["stop_V"]) <= 1e-12
        return reached, voltages

    def _break_reached(self, index, records):
        """A configured physical stop completes a stage before the sweep goal."""
        if not records:
            return None
        last = records[-1]
        criteria = self.result.stage_plan["stages"][index].get("break", {})
        if ionization := criteria.get("ionization_integral"):
            event = last.get("ionization_stop_criterion", "")
            if event.startswith(f"path_ionization_integral_rank_{ionization['rank']}_"):
                return "ionization_integral"
        if "voltage" in criteria and last.get("voltage_stop_criterion") in (
                "voltage_min", "voltage_max", "voltage_abs"):
            return "voltage"
        for criterion in criteria.get("current", []):
            contact = criterion["contact"]
            exact = self.extended_states.get(index)
            if exact is not None:
                value = control_decimal(exact.currents[contact])
                threshold = lambda key: control_decimal(criterion[key])
            else:
                value = last.get(f"contact_{contact}_total_A_per_um")
                if value in (None, "") and last.get("current_contact") == contact:
                    value = last.get("current_total_A_per_um")
                if value in (None, "") or not math.isfinite(float(value)):
                    continue
                value = float(value)
                threshold = criterion.__getitem__
            if ("abs_val_A_per_um" in criterion and abs(value) >= threshold("abs_val_A_per_um") or
                    "min_val_A_per_um" in criterion and value <= threshold("min_val_A_per_um") or
                    "max_val_A_per_um" in criterion and value >= threshold("max_val_A_per_um")):
                return "current"
        return None
