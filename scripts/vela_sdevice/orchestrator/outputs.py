"""Publish complete accepted CSV rows and finished VTU files incrementally."""
from __future__ import annotations
import csv
import json
import math
from pathlib import Path
import shutil

from ..current_plot import Measurements, requests
from ..output_metadata import indexed_accepted_records, vtu_metadata
from ..plt import rows_from_runner_csv, filter_rows, build_plt_document, write_plt_atomic, write_pvd_atomic
from .support import RunError, write_json


class OutputPublisher:
    def __init__(self, root, work, result):
        self.root, self.work, self.result = Path(root), Path(work), result
        self.completed_rows = {}
        self.entries = []
        self.outputs = set()
        self.published = set()
        self.last_vtu = None
        self.last_signature = None
        self.last_csv_key = None
        self.last_records = []
        self.stage_rows = []
        self.triggered_voltage_events = set()
        self.curves = {}
        self.fields = {}
        self.measurements = None
        entries = requests(getattr(result, "_context", {}).get("ir", {}))
        self.current_plot = {"schema": "vela.current_plot.v1", "requests": entries,
                             "stages": [], "unavailable": 0}
        self.accepted_index = 0
        # Explicit FilePrefix/Time names are reserved across the entire plan.
        # Additional per-accepted-point copies must never overwrite them.
        self.reserved_names = {series["pattern"].replace("NNNN", f'{series["global_index_start"] + n:04d}')
            for stage in result.stage_plan["stages"] for series in stage["vtu_write"]["series"]
            for n in range(len(series["t"]))}
        for stage in result.stage_plan["stages"]:
            self.reserved_names.update(event["file"] for event in stage["vtu_write"].get("voltage_events", ()))
            self.reserved_names.update(stage["vtu_write"].get("after_stage", ()))

    def _path(self, name):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        return path

    def update(self, index, *, final=False):
        stage = self.result.stage_plan["stages"][index]
        path = self.work / stage["csv"]
        try:
            stat = path.stat()
        except FileNotFoundError:
            key = (index, None)
        else:
            key = (index, stat.st_dev, stat.st_ino, stat.st_size,
                   stat.st_mtime_ns, stat.st_ctime_ns)
        # An append during publication changes the next poll's key. Always
        # re-read the finished CSV when committing the stage.
        if final or key != self.last_csv_key:
            records = self._publish_current(index, stage, path, final=final)
            self.last_csv_key, self.last_records = key, records
        self._publish_fields(index, stage, final=final)
        if final and index in self.curves and self.current_plot["requests"]:
            self._publish_measurements(index)
        return self.last_records

    def _publish_measurements(self, index):
        entries = self.current_plot["requests"]
        if self.measurements is None:
            mesh = json.loads((self.work / "mesh.json").read_bytes())
            self.measurements = Measurements(mesh, entries)
        frames = {}
        for frame in self.fields.get(index, []):
            point = frame["point_index"]
            if point in frames:
                raise ValueError(f"Ambiguous CurrentPlot frame for stage {index} point {point}")
            frames[point] = self.work / frame["source"]
        curve = self.curves[index]
        samples = []
        for accepted, t in zip(curve["accepted_indices"], curve["t"], strict=True):
            point = self.point_indices[accepted]
            values = (self.measurements.frame(frames[point]) if point in frames else
                      [{"status": "frame_unavailable"} for _ in entries])
            samples.append({"accepted_index": accepted, "point_index": point, "t": t, "values": values})
        stage = {"stage": index, "current_file": curve["file"],
                 "first_row": curve["first_row"], "samples": samples}
        missing = sum(v["status"] != "ok" for sample in samples for v in sample["values"])
        report = {**self.current_plot, "stages": [*self.current_plot["stages"], stage],
                  "unavailable": self.current_plot["unavailable"] + missing}
        write_json(self.work / "current_plot.json", report)
        self.current_plot = report

    def _publish_current(self, index, stage, csv_path, *, final):
        indexed = indexed_accepted_records(csv_path)
        records = [record for _, record in indexed]
        if final:
            self.point_indices = [i for i, _ in indexed]
        if records:
            # Give WP8 a stable snapshot of complete rows. Reading the live
            # CSV twice can expose a row the runner is still writing.
            snapshot = self.work / f"stage{index:02d}_publication.csv"
            with snapshot.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(records[0]))
                writer.writeheader()
                writer.writerows(records)
            names = [e["name"] for e in self.result.stage_plan["electrodes"]]
            sweep = stage.get("sweep", {})
            contact = sweep.get("contact", self.result.decks[index]["sweep"]["contact"])
            start, goal = stage["electrode_voltages_start_V"][contact], stage["electrode_voltages_goal_V"][contact]
            if sweep.get("mode") == "voltage":
                start = sweep["start_V"]
            rows = rows_from_runner_csv(snapshot, sweep_contact=contact, electrodes=names,
                t_to_bias=(start, goal), electrode_voltages=stage["electrode_voltages_start_V"])
            # Wide per-contact columns are authoritative for all electrodes.
            for row, record in zip(rows, records):
                for name in names:
                    for carrier, key in (("electron", "e_current_A_per_um"), ("hole", "h_current_A_per_um"), ("total", "total_current_A_per_um")):
                        value = record.get(f"contact_{name}_{carrier}_A_per_um")
                        if value not in (None, ""):
                            row[name][key] = float(value)
                    voltage = record.get(f"contact_{name}_voltage_V")
                    if voltage not in (None, ""):
                        row[name].update(outer_voltage_V=float(voltage), inner_voltage_V=float(voltage))
                if sweep.get("mode") == "current":
                    initial = float(records[0]["current_total_A_per_um"])
                    target = sweep["stop_current_A_per_um"]
                    row["time"] = 0.0 if target == initial else (float(record["current_total_A_per_um"]) - initial) / (target - initial)
            selected = list(filter_rows(rows, stage["plt_write"]))
            self.stage_rows = rows
            path = self._path(stage["current_file"])
            prior = self.completed_rows.get(stage["current_file"], [])
            text = build_plt_document(
                names, prior + selected, area_factor=self.result.stage_plan["outputs"].get("area_factor", 1.0))
            signature = (index, text)
            if signature != self.last_signature:
                write_plt_atomic(path, text)
                self.outputs.add(str(path))
                self.last_signature = signature
            if final:
                self.completed_rows[stage["current_file"]] = prior + selected
                selected_ids = {id(row) for row in selected}
                self.curves[index] = {
                    "file": stage["current_file"], "first_row": len(prior),
                    "accepted_indices": [i for i, row in enumerate(rows) if id(row) in selected_ids],
                    "t": [row["time"] for row in selected],
                }
        return records

    def _publish_fields(self, index, stage, *, final):
        for source in sorted(self.work.glob(f"stage{index:02d}_*.vtu")):
            if str(source) in self.published:
                continue
            meta = vtu_metadata(source)
            if meta is None:
                continue
            if "PointIndex" not in meta or "t" not in meta:
                raise RunError("E602", f"Output writer failed for '{source.name}': runner metadata missing")
            t = meta["t"]
            if not math.isfinite(meta["PointIndex"]) or int(meta["PointIndex"]) != meta["PointIndex"] or meta["PointIndex"] < 0:
                raise RunError("E602", f"Output writer failed for '{source.name}': invalid PointIndex")
            if not math.isfinite(t):
                raise RunError("E602", f"Output writer failed for '{source.name}': non-finite t")
            events = stage["vtu_write"].get("voltage_events", ())
            visible = []
            for n, event in enumerate(events):
                key = (index, n)
                if key in self.triggered_voltage_events:
                    continue
                field = event["contact"] + "_InnerVoltage_V"
                voltage = meta.get(field)
                if voltage is None or not math.isfinite(voltage):
                    raise RunError("E602", f"Output writer failed for '{source.name}': missing {field}")
                threshold = event["voltage_V"]
                reached = voltage >= threshold if event["ascending"] else voltage <= threshold
                if reached:
                    self.triggered_voltage_events.add(key)
                    visible.append(event["file"])
            for series in stage["vtu_write"]["series"]:
                for n, requested in enumerate(series["t"]):
                    if abs(t - requested) <= 1e-9:
                        visible.append(series["pattern"].replace("NNNN", f'{series["global_index_start"] + n:04d}'))
            if stage["vtu_write"]["per_accepted_step"]:
                prefix = Path(self.result.stage_plan["outputs"]["final_vtu"]).with_suffix("")
                prefix = str(prefix)
                if prefix.endswith("_des"):
                    prefix = prefix[:-4]
                name = f"{prefix}_{self.accepted_index:04d}_des.vtu"
                while name in self.reserved_names:
                    self.accepted_index += 1
                    name = f"{prefix}_{self.accepted_index:04d}_des.vtu"
                self.accepted_index += 1
                visible.append(name)
            frame = {"source": source.name, "point_index": int(meta["PointIndex"]), "t": t, "files": []}
            self.fields.setdefault(index, []).append(frame)
            if not self.result.stage_plan["outputs"]["plot_final_only"]:
                for name in dict.fromkeys(visible):
                    target = self._path(name)
                    shutil.copyfile(source, target)
                    self.outputs.add(str(target))
                    self.entries.append({"timestep": len(self.entries), "file": name})
                    frame["files"].append(name)
            self.last_vtu = source
            self.published.add(str(source))
            target = self._path(self.result.stage_plan["outputs"]["final_vtu"])
            shutil.copyfile(source, target)
            self.outputs.add(str(target))
            pvd = self._path(self.result.stage_plan["outputs"]["pvd"])
            entries = self.entries or [{"timestep": 0, "file": self.result.stage_plan["outputs"]["final_vtu"]}]
            write_pvd_atomic(pvd, entries)
            self.outputs.add(str(pvd))
        if final and self.last_vtu and self.last_vtu.name.startswith(f"stage{index:02d}_"):
            for name in stage["vtu_write"]["after_stage"]:
                target = self._path(name)
                shutil.copyfile(self.last_vtu, target)
                self.outputs.add(str(target))
                self.fields[index][-1]["files"].append(name)

    def index_document(self, stages):
        """Relate each saved state to the curve slice and fields it produced."""
        results = []
        for runtime in stages:
            index = runtime["index"]
            frames = self.fields.get(index, [])
            results.append({"stage": index, "input_stage": runtime.get("input_stage"),
                            "accepted_points": runtime["accepted_points"],
                            "checkpoint": runtime.get("checkpoint"),
                            "terminal": runtime.get("terminal"), "termination": runtime["termination"],
                            "curve": self.curves.get(index), "fields": frames})
        final = self.result.stage_plan["outputs"]["final_vtu"]
        return {"schema": "vela.output_index.v1", "stages": results,
                **({"current_plot": "current_plot.json"} if self.current_plot["stages"] else {}),
                "final_vtu": final if self.last_vtu else None,
                "final_source": self.last_vtu.name if self.last_vtu else None}
