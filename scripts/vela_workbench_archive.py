"""Read result manifests from the grouped sd-sim Workbench export."""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import xml.etree.ElementTree as ET


@dataclass(frozen=True)
class ArchiveRun:
    group: str
    case: str
    node: int
    directory: Path
    script: Path | None
    logs: tuple[Path, ...]
    curves: tuple[Path, ...]
    final_vtu: Path | None
    pvd: Path | None
    tdr: Path | None
    mesh: Path | None
    stages: tuple[dict, ...]
    check_only: bool
    arguments: tuple[str, ...] = ()
    builtin_case: str | None = None

    def sweep_terminals(self, curve):
        return tuple(dict.fromkeys(
            stage["sweep"]["contact"] for stage in self.stages
            if stage.get("current_file") == curve.name and (stage.get("sweep") or {}).get("contact")
        ))


def _child(root, name):
    path = (root / name).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Result path leaves its directory")
    return path


def _result_folder(project, pointer):
    parts = PurePosixPath(pointer).parts
    try:
        start = parts.index("projects")
    except ValueError as error:
        raise ValueError("Invalid Workbench result pointer") from error
    if parts[start + 1:start + 3] != (project.name, "results"):
        raise ValueError("Workbench result pointer refers to another project")
    return _child(project / "results", Path(*parts[start + 3:]))


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _run(project, case, node, directory, attempt):
    folder = _result_folder(project, attempt["directory"])
    if folder.parent != directory:
        raise ValueError("Run directory does not belong to its Workbench node")
    script = next((_child(folder, arg) for arg in attempt["argv"] if arg.lower().endswith(".cmd")), None)
    plans = sorted(folder.glob("*/stage_plan.json"))
    if len(plans) > 1:
        raise ValueError("Found multiple stage plans in a Workbench run")
    plan = _json(_child(folder, plans[0])) if plans else {}
    outputs = plan.get("outputs", {})
    mesh = _child(plans[0].parent.resolve(), plan.get("inputs", {}).get("mesh_json", "mesh.json")) if plans else None
    log_names = ([outputs["log"]] if outputs.get("log") else []) + ["workbench-sd-sim.log"]
    logs = tuple(path for path in dict.fromkeys(
        [_child(folder, name) for name in log_names] +
        [_child(project, f"n{node}_bsh.{suffix}") for suffix in ("out", "err")] +
        [_child(folder, path) for path in sorted(folder.rglob("*.log"))]
    ) if path.is_file())
    final = _child(folder, attempt["final_vtu"]) if attempt.get("final_vtu") else None
    pvd_name = outputs.get("pvd")
    pvd = _child(folder, pvd_name or final.with_suffix(".pvd").name) if final else None
    tdr = attempt.get("tdr")
    tdr_path = _result_folder(project, tdr["path"]) if tdr else None
    if tdr_path is not None and tdr_path.parent != folder:
        raise ValueError("TDR path does not belong to its Workbench run")
    return ArchiveRun(project.name, case, node, folder, script, logs,
                      tuple(_child(folder, name) for name in attempt.get("curves", {})),
                      final, pvd if pvd and pvd.is_file() else None, tdr_path, mesh,
                      tuple(plan.get("stages", [])), bool(attempt.get("check_only")), tuple(attempt["argv"]))


def read_archive(directory):
    directory = directory.resolve()
    catalog = directory / "catalog.json"
    if catalog.is_file():
        return _read_catalog(directory, _json(catalog))
    if (directory / "gtree.dat").is_file():
        projects = [directory]
    else:
        parent = directory / "projects" if (directory / "projects").is_dir() else directory
        projects = sorted(p.resolve() for p in parent.iterdir() if (p / "gtree.dat").is_file())
    runs = []
    for project in projects:
        pointers = []
        for pointer in project.glob("n*_sd_sim_results.txt"):
            match = re.fullmatch(r"n([0-9]+)_sd_sim_results\.txt", pointer.name)
            if match:
                pointers.append((int(match[1]), pointer))
        for node, pointer in sorted(pointers):
            folder = _result_folder(project, _child(project, pointer).read_text(encoding="utf-8").strip())
            report = _json(_child(folder, "comparison.json"))
            if report["group"] != project.name or report["node"] != node:
                raise ValueError("Workbench node does not match its result manifest")
            runs.extend(_run(project, report["case"], node, folder, attempt)
                        for attempt in report["attempts"])
    if not runs:
        raise ValueError("No grouped sd-sim Workbench results found")
    return runs


_FILE_KEYS = ("script", "final_vtu", "pvd", "tdr", "mesh")
_LIST_KEYS = ("logs", "curves")
_CATALOG_SCHEMA = "vela.sds.saved_results.v1"


def _read_catalog(directory, document):
    if document.get("schema") != _CATALOG_SCHEMA or not document.get("runs"):
        raise ValueError("Invalid SDS result catalog")
    runs = []
    for entry in document["runs"]:
        files = {key: _child(directory, entry[key]) if entry.get(key) else None for key in _FILE_KEYS}
        lists = {key: tuple(_child(directory, name) for name in entry[key]) for key in _LIST_KEYS}
        runs.append(ArchiveRun(entry["group"], entry["case"], entry["node"],
                               _child(directory, entry["directory"]), **files, **lists,
                               stages=tuple(entry["stages"]), check_only=entry["check_only"],
                               builtin_case=entry.get("builtin_case")))
    return runs


def catalog_case_name(run):
    if run.case == "reference_u2022_gate_contacts" and run.script:
        return f"{run.case}_{run.script.stem.removesuffix('_sdevice')}"
    return run.case


def match_builtin(run, cases):
    key = catalog_case_name(run)
    if run.builtin_case == key and key in cases:
        return key
    if key not in cases or not run.arguments or run.check_only:
        return None
    case = cases[key]
    output_flags = {"--plot-final-only", "--vtu-ascii", "--vtu-binary", "--tdr-format=hdf5", "--tdr-format=ogawa", "-q"}
    if [arg for arg in case.arguments if arg not in output_flags] != [
            arg for arg in run.arguments if arg not in output_flags]:
        return None
    text_types = {".cmd", ".dat", ".grd", ".par", ".json", ".csv", ".txt"}
    for name in case.hashes:
        archived = _child(run.directory, name)
        if not archived.is_file():
            return None
        original = (case.source / name).read_bytes()
        candidate = archived.read_bytes()
        if archived.suffix.lower() in text_types:
            original = original.replace(b"\r\n", b"\n")
            candidate = candidate.replace(b"\r\n", b"\n")
        if original != candidate:
            return None
    return key


def stage_result_catalog(source, destination, cases=None):
    """Copy the files used by SDS into a relocatable result catalog."""
    runs = read_archive(source)
    destination.mkdir()
    entries = []
    for index, run in enumerate(runs, 1):
        folder = destination / f"run-{index:02d}"
        folder.mkdir()

        def copy(path, target):
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
            return target.relative_to(destination).as_posix()

        entry = {
            "group": run.group, "case": run.case, "node": run.node, "directory": folder.name,
            "check_only": run.check_only,
            "builtin_case": match_builtin(run, cases) if cases is not None else run.builtin_case,
            "stages": [{k: stage[k] for k in ("current_file", "sweep") if k in stage}
                       for stage in run.stages],
        }
        for label in ("script", "final_vtu", "tdr"):
            path = getattr(run, label)
            entry[label] = copy(path, folder / path.name) if path else None
        entry["curves"] = [copy(path, folder / path.name) for path in run.curves]
        entry["logs"] = [
            copy(path, folder / (path.relative_to(run.directory) if path.is_relative_to(run.directory)
                                 else Path("logs", "workbench", path.name)))
            for path in run.logs
        ]
        entry["mesh"] = None
        if run.mesh and run.mesh.is_file():
            mesh = folder / "regions.json"
            keys = ("id", "name", "material")
            regions = [{key: region[key] for key in keys} for region in _json(run.mesh)["regions"]]
            mesh.write_text(json.dumps({"regions": regions}, ensure_ascii=False), encoding="utf-8")
            entry["mesh"] = mesh.relative_to(destination).as_posix()
        entry["pvd"] = None
        if run.pvd:
            pvd = folder / run.pvd.name
            entry["pvd"] = copy(run.pvd, pvd)
            for path in dict.fromkeys(path for _, path in read_snapshots(run.pvd)):
                target = folder / path.relative_to(run.pvd.parent)
                if path != run.final_vtu or not target.is_file():
                    copy(path, target)
        entries.append(entry)
    (destination / "catalog.json").write_text(
        json.dumps({"schema": _CATALOG_SCHEMA, "runs": entries}, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return len(runs)


def read_snapshots(pvd):
    if pvd is None:
        return ()
    try:
        root = ET.parse(pvd).getroot()
    except ET.ParseError as error:
        raise ValueError("Invalid PVD collection") from error
    return tuple((item.get("timestep", str(index)), _child(pvd.parent, item.attrib["file"]))
                 for index, item in enumerate(root.findall("./Collection/DataSet")))
