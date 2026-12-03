"""Read result manifests from the grouped sd-sim Workbench export."""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path, PurePosixPath
import re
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
        [_child(project, f"n{node}_bsh.{suffix}") for suffix in ("out", "err")]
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
                      tuple(plan.get("stages", [])), bool(attempt.get("check_only")))


def read_archive(directory):
    directory = directory.resolve()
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


def read_snapshots(pvd):
    if pvd is None:
        return ()
    try:
        root = ET.parse(pvd).getroot()
    except ET.ParseError as error:
        raise ValueError("Invalid PVD collection") from error
    return tuple((item.get("timestep", str(index)), _child(pvd.parent, item.attrib["file"]))
                 for index, item in enumerate(root.findall("./Collection/DataSet")))
