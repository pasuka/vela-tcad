"""Run the archived device campaign as grouped Sentaurus Workbench experiments."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from xml.etree import ElementTree


SLOTS = {
    "slot-ldmos": 4, "transportmodels": 2, "singledevice": 1, "pn2d": 4,
    "bvmethods": 2, "bjt": 1, "gate": 1, "schottky": 1,
}
GROUP_COUNTS = {
    "slot-ldmos": 4, "transportmodels": 4, "singledevice": 1, "pn2d": 21,
    "bvmethods": 4, "bjt": 3, "gate": 1, "schottky": 3,
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def project_template(directory, cases, template, root, group, python):
    directory.mkdir()
    (directory / "results").mkdir()
    for name in (".project", ".organization", "gtooldb.tcl"):
        shutil.copy2(template / name, directory / name)
    first = cases[0]
    tree = [
        "# swbtree vcurrent", "", "# --- simulation flow", 'sd_sim bash "" {}',
        f'sd_sim CaseId "{first}" {{{" ".join(cases)}}}',
        "# --- variables", "# --- scenarios and parameter specs",
        'scenario default CaseId ""', "# --- simulation tree", "0 1 0 {} {default} 0",
    ]
    tree.extend(f"1 {node} 1 {{{case}}} {{default}} 0" for node, case in enumerate(cases, 2))
    (directory / "gtree.dat").write_text("\n".join(tree) + "\n", encoding="ascii")
    command = [python, root / "workbench.py", "worker", root, group, "@CaseId@", "@node@"]
    script = (
        "#!/bin/bash\nset -euo pipefail\n"
        "unset LD_LIBRARY_PATH LD_PRELOAD LD_AUDIT PYTHONHOME PYTHONPATH\n"
        "exec " + shlex.join(map(str, command)) + "\n"
    )
    (directory / "sd_sim_bsh.cmd").write_text(script, encoding="ascii")


def prepare(root, archive, template, runtime_archive, source, gsub, pilot, tdr_format):
    root.mkdir(parents=True, exist_ok=True)
    project_root = root / "projects"
    project_root.mkdir()
    worker = root / "workbench.py"
    script = Path(__file__).resolve()
    if script != worker.resolve():
        shutil.copy2(script, worker)
    (root / "runtime").mkdir()
    subprocess.run(["tar", "-xzf", runtime_archive, "-C", root / "runtime"], check=True)
    runtime = root / "runtime/vela"
    python = runtime / "bin/python/bin/python3"
    help_result = subprocess.run([runtime / "run-sd-sim", "--help"],
                                 text=True, capture_output=True, check=True)
    if "--tdr-format" not in help_result.stdout or tdr_format not in help_result.stdout:
        raise ValueError(f"The candidate runtime does not advertise {tdr_format} TDR export")
    metadata = {"archive": str(archive), "python": str(python), "source": str(source),
                "runtime": str(runtime), "runtime_archive": str(runtime_archive),
                "package_sha256": sha256(runtime_archive), "gsub": str(gsub), "pilot": str(pilot),
                "tdr_format": tdr_format, "projects": {}}
    for group, expected_count in GROUP_COUNTS.items():
        cases = [entry.name for entry in sorted((archive / "cases" / group).iterdir()) if entry.is_dir()]
        if len(cases) != expected_count:
            raise ValueError(f"{group}: expected {expected_count} cases, got {len(cases)}")
        projects = dict(enumerate(cases, 2))
        metadata["projects"][group] = projects
        project_template(project_root / group, cases, template, root, group, python)
    write_json(root / "campaign.json", metadata)
    (root / "README.md").write_text(
        "# Grouped sd-sim experiments in Sentaurus Workbench\n\n"
        "Open a directory directly under projects/ in Workbench 2024. "
        "Each CaseId selects one archived device verification case. "
        "Node logs are n*_bsh.out and n*_bsh.err. Result locations are recorded in "
        "n*_sd_sim_results.txt. Each run has a comparison.json and keeps the solver logs, "
        f"PLT curves, VTU fields and final {tdr_format} TDR alongside the solver manifest.\n\n"
        "The candidate is the bundled Vela runtime. The comparison reference is the earlier "
        "qualified sd-sim archive, with identical captured input files and solver arguments "
        "apart from the final TDR output request.\n", encoding="ascii")


def files_named(directory, extension):
    return {item.name: item for item in directory.glob(f"*{extension}") if item.is_file()}


def bias_key(row, electrodes):
    return tuple(round(row[electrode]["outer_voltage_V"], 11) for electrode in electrodes)


def compare_plt(reference, candidate):
    from vela_sdevice.plt import read_plt_document

    left_electrodes, left = read_plt_document(reference.read_text(encoding="utf-8"))
    right_electrodes, right = read_plt_document(candidate.read_text(encoding="utf-8"))
    if left_electrodes != right_electrodes or not left or not right:
        raise ValueError(f"{candidate}: PLT electrode list mismatch or missing curve rows")
    left_groups = defaultdict(list)
    right_groups = defaultdict(list)
    for row in left:
        left_groups[bias_key(row, left_electrodes)].append(row)
    for row in right:
        right_groups[bias_key(row, right_electrodes)].append(row)
    max_errors = {}
    matched = 0
    for bias in left_groups.keys() & right_groups.keys():
        for a, b in zip(left_groups[bias], right_groups[bias]):
            matched += 1
            for electrode in left_electrodes:
                for field in a[electrode].keys() & b[electrode].keys():
                    error = abs(a[electrode][field] - b[electrode][field])
                    max_errors[field] = max(max_errors.get(field, 0.0), error)
    return {
        "reference_points": len(left), "candidate_points": len(right), "matched_bias_points": matched,
        "byte_identical": sha256(reference) == sha256(candidate), "numeric_identical": left == right,
        "matched_bias_max_abs": max_errors,
        "reference_final": {electrode: left[-1][electrode] for electrode in left_electrodes},
        "candidate_final": {electrode: right[-1][electrode] for electrode in right_electrodes},
    }


def compare_vtu(reference, candidate):
    from vela_sdevice.vtu import read_numeric_array

    if sha256(reference) == sha256(candidate):
        return {"byte_identical": True, "mesh_equal": True, "fields_equal": True}
    left, right = (ElementTree.parse(path).getroot() for path in (reference, candidate))
    mesh_arrays = ("Points/DataArray", "Cells/DataArray")
    mesh_equal = True
    for selector in mesh_arrays:
        before = left.findall(f"./UnstructuredGrid/Piece/{selector}")
        after = right.findall(f"./UnstructuredGrid/Piece/{selector}")
        if len(before) != len(after) or not before:
            mesh_equal = False
        mesh_equal &= all(read_numeric_array(a, left) == read_numeric_array(b, right)
                          for a, b in zip(before, after))
    left_fields = {element.get("Name"): element for element in left.findall("./UnstructuredGrid/Piece/PointData/DataArray")}
    right_fields = {element.get("Name"): element for element in right.findall("./UnstructuredGrid/Piece/PointData/DataArray")}
    differences = {}
    for name in sorted(left_fields.keys() & right_fields.keys()):
        before = read_numeric_array(left_fields[name], left)
        after = read_numeric_array(right_fields[name], right)
        if len(before) != len(after):
            differences[name] = {"reference_size": len(before), "candidate_size": len(after)}
        elif before != after:
            maximum = max(abs(a - b) for a, b in zip(before, after))
            scale = max(map(abs, before), default=0.0)
            differences[name] = {"max_abs": maximum, "reference_peak_abs": scale}
    missing_fields = sorted(left_fields.keys() - right_fields.keys())
    additional_fields = sorted(right_fields.keys() - left_fields.keys())
    return {"byte_identical": False, "mesh_equal": bool(mesh_equal),
            "fields_equal": not (differences or missing_fields or additional_fields),
            "additional_fields": additional_fields, "missing_fields": missing_fields,
            "field_differences": differences}


def solver_environment(environment, runtime):
    env = dict(os.environ)
    for key in list(env):
        if key.startswith(("VELA_", "PYTHON", "LD_")):
            env.pop(key)
    env.update(environment)
    env.pop("VELA_WORKBENCH_COMMAND", None)
    env.pop("VELA_MKL_RT_DLL", None)
    env.update(VELA_BIN=str(runtime / "bin"),
               VELA_SENTAURUS_IMPORT=str(runtime / "bin/sentaurus_import"),
               VELA_MKL_RT_LIBRARY=str(runtime / "lib/libmkl_rt.so.3"),
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    return env


def replay_arguments(metadata, inputs):
    from migrate_sdevice_replay import replay_options

    args = list(metadata["replay_argv"])
    archived_config = inputs / Path(args[-1]).with_suffix(".vela.json")
    controls = {"--vela-config", "--numerics-profile", "--slot-reference-deck",
                "--population-linear-defect", "--two-terminal-population", "--coupled-operator", "--mos-box-transport",
                "--bipolar-population"}
    if archived_config.is_file() and not any(arg.split("=", 1)[0] in controls for arg in args):
        args[-1:-1] = replay_options(archived_config)
    return args


def run_attempt(record, dest, runtime, tdr_format):
    from sdevice_regression_outputs import require_final_tdr

    metadata = read_json(record)
    old = record.parent / "results"
    shutil.copytree(record.parent / "inputs", dest)
    args = replay_arguments(metadata, dest)
    expected = metadata["exit_code"]
    if expected == 0 and not metadata["check_only"]:
        args.append(f"--tdr-format={tdr_format}")
    env = solver_environment(metadata["environment"], runtime)
    started = time.monotonic()
    with (dest / "workbench-sd-sim.log").open("wb") as log:
        proc = subprocess.run([runtime / "run-sd-sim", *args], cwd=dest, env=env,
                              stdout=log, stderr=subprocess.STDOUT)
    attempt = {"archive_attempt": record.parent.name, "argv": args, "expected_exit": expected,
               "exit_code": proc.returncode, "seconds": round(time.monotonic() - started, 3),
               "directory": str(dest), "check_only": metadata["check_only"]}
    write_json(dest / "attempt.json", attempt)
    if proc.returncode != expected:
        raise ValueError(f"{dest}: sd-sim exited {proc.returncode} (expected {expected})")
    if expected != 0 or metadata["check_only"]:
        if expected and "E407" not in (dest / "workbench-sd-sim.log").read_text(errors="replace"):
            raise ValueError(f"{dest}: expected the PN2D mesh guard E407")
        return attempt
    manifests = list(dest.glob("*_vela/run_manifest.json"))
    if len(manifests) != 1:
        raise ValueError(f"{dest}: expected one sd-sim run manifest, found {len(manifests)}")
    manifest = read_json(manifests[0])
    tdr = require_final_tdr(manifest, expected_format=tdr_format)
    inventory_path = dest / "final-tdr-inventory.json"
    with (dest / "final-tdr-readback.log").open("wb") as log:
        subprocess.run([runtime / "bin/sentaurus_import", "--tdr", tdr["path"], "--inventory-json", inventory_path],
                       cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    inventory = read_json(inventory_path)
    if inventory["vertex_count"] <= 0 or inventory["dataset_count"] <= 0:
        raise ValueError(f"{dest}: empty TDR mesh or datasets")
    ref_plts, new_plts = files_named(old, ".plt"), files_named(dest, ".plt")
    if not ref_plts or ref_plts.keys() != new_plts.keys():
        raise ValueError(f"{dest}: PLT outputs differ: archived={list(ref_plts)}, new={list(new_plts)}")
    curves = {name: compare_plt(ref_plts[name], new_plts[name]) for name in sorted(ref_plts)}
    plan = read_json(manifests[0].with_name("stage_plan.json"))
    final_basename = Path(plan["outputs"]["final_vtu"]).name
    fields = compare_vtu(old / final_basename, dest / final_basename)
    attempt.update(tdr=tdr, tdr_vertices=inventory["vertex_count"], tdr_datasets=inventory["dataset_count"],
                   curves=curves, final_vtu=final_basename, fields=fields, stages=manifest["stages"])
    write_json(dest / "attempt.json", attempt)
    return attempt


def worker(root, group, case, node):
    metadata = read_json(root / "campaign.json")
    sys.path.insert(0, str(Path(metadata["source"]) / "scripts"))
    if metadata["projects"][group][node] != case:
        raise ValueError(f"Wrong CaseId for {group} node {node}: {case}")
    project = root / "projects" / group
    run = Path(tempfile.mkdtemp(prefix=f"n{node}-{case}-", dir=project / "results"))
    pointer = project / f"n{node}_sd_sim_results.txt"
    pointer.write_text(f"{run}\n", encoding="ascii")
    print(f"{group} node {node}, CaseId={case}, results={run}", flush=True)
    records = sorted((Path(metadata["archive"]) / "cases" / group / case / "attempts").glob("*/invocation.json"))
    if not records:
        raise ValueError(f"No archived runs for {group}/{case}")
    report = {"group": group, "case": case, "node": int(node), "directory": str(run),
              "status": "running", "attempts": [], "start_epoch": time.time()}
    write_json(run / "comparison.json", report)
    try:
        for record in records:
            print(f"Replaying {record.parent.name}", flush=True)
            result = run_attempt(record, run / record.parent.name, Path(metadata["runtime"]),
                                 metadata.get("tdr_format", "hdf5"))
            report["attempts"].append(result)
            write_json(run / "comparison.json", report)
        report["status"] = "done"
    except Exception as error:
        report.update(status="failed", error=str(error))
        traceback.print_exc()
    report["finish_epoch"] = time.time()
    write_json(run / "comparison.json", report)
    return 0 if report["status"] == "done" else 1


def submit(root, wait_for_pilot, groups, remaining, allocation):
    metadata = read_json(root / "campaign.json")
    exit_file = Path(metadata["pilot"]) / "exit-code"
    if wait_for_pilot:
        for _ in range(240):
            if exit_file.is_file():
                break
            time.sleep(2)
        if not exit_file.is_file() or exit_file.read_text().strip() != "0":
            raise ValueError(f"Two-experiment PN2D pilot did not pass: {exit_file}")
    env = dict(os.environ, STDB=str(root / "projects"))
    gsub = metadata["gsub"]

    slots = SLOTS.copy()
    slots.update((key, int(count)) for key, count in (spec.split("=", 1) for spec in allocation))

    def dispatch(group):
        project = root / "projects" / group
        selector = ["-e", "all"]
        log_name, result_name = "submit.log", "scheduler.json"
        if remaining:
            nodes = []
            for node in metadata["projects"][group]:
                pointer = project / f"n{node}_sd_sim_results.txt"
                report = Path(pointer.read_text().strip()) / "comparison.json" if pointer.exists() else None
                if report is None or not report.exists() or read_json(report)["status"] != "done":
                    nodes.append(node)
            if not nodes:
                return {"group": group, "scheduler_exit": 0, "nodes": []}
            selector = ["-nodes", " ".join(nodes)]
            log_name, result_name = "submit-resume.log", "scheduler-resume.json"
        started = time.time()
        with (project / log_name).open("wb") as log:
            proc = subprocess.run([gsub, "-verbose", *selector, "-q", "local:default",
                                   "-maxExperiments", str(slots[group]), project],
                                  cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT)
        result = {"group": group, "scheduler_exit": proc.returncode, "start_epoch": started,
                  "finish_epoch": time.time()}
        write_json(project / result_name, result)
        print(result, flush=True)
        return result

    with ThreadPoolExecutor(max_workers=len(groups)) as pool:
        results = list(pool.map(dispatch, groups))
    summary(root)
    return 0 if all(entry["scheduler_exit"] == 0 for entry in results) else 1


def summary(root):
    metadata = read_json(root / "campaign.json")
    totals = Counter()
    by_group = defaultdict(Counter)
    rows = []
    for group, cases in metadata["projects"].items():
        for node, case in cases.items():
            pointer = root / "projects" / group / f"n{node}_sd_sim_results.txt"
            report = Path(pointer.read_text().strip()) / "comparison.json" if pointer.exists() else None
            run = read_json(report) if report is not None and report.exists() else {}
            state = run.get("status", "pending")
            totals[state] += 1
            by_group[group][state] += 1
            measurements = [item for item in run.get("attempts", []) if "tdr" in item]
            totals["tdrs"] += len(measurements)
            totals["guard_checks"] += sum(item["check_only"] and item["exit_code"] != 0
                                         for item in run.get("attempts", []))
            for item in measurements:
                totals["curves"] += len(item["curves"])
                totals["identical_curves"] += sum(curve["numeric_identical"] for curve in item["curves"].values())
                totals["identical_fields"] += item["fields"]["fields_equal"] and item["fields"]["mesh_equal"]
            rows.append({"group": group, "node": int(node), "case": case, "status": state,
                         "tdrs": len(measurements), "report": str(report) if report is not None else None,
                         "error": run.get("error")})
    result = {"totals": dict(totals), "groups": dict(by_group), "cases": rows}
    write_json(root / "summary.json", result)
    print(json.dumps({"totals": result["totals"], "groups": result["groups"]}, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for action in ("prepare", "worker", "submit", "summary"):
        commands.add_parser(action).add_argument("root", type=Path)
    for name in ("archive", "template", "runtime_archive", "source", "gsub", "pilot"):
        commands.choices["prepare"].add_argument(name, type=Path)
    commands.choices["prepare"].add_argument("--tdr-format", choices=("hdf5", "ogawa"), default="hdf5")
    for name in ("group", "case", "node"):
        commands.choices["worker"].add_argument(name)
    commands.choices["submit"].add_argument("--wait-for-pilot", action="store_true")
    commands.choices["submit"].add_argument("--groups", nargs="+", choices=SLOTS, default=list(SLOTS))
    commands.choices["submit"].add_argument("--remaining", action="store_true")
    commands.choices["submit"].add_argument("--allocation", nargs="*", default=[])
    options = vars(parser.parse_args())
    for name, value in options.items():
        if isinstance(value, Path):
            # Sentaurus dispatches its launcher symlinks by executable name.
            options[name] = value.absolute()
    return globals()[options.pop("action")](**options)


if __name__ == "__main__":
    sys.exit(main())
