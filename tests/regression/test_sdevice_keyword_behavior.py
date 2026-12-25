"""CMD controls are verified at the stage boundary and in the published files."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import unittest
import xml.etree.ElementTree as ET

from scripts.audit_sdevice_keywords import ROOT, matrix, registered_tests, validate_pairs
from scripts.vela_sdevice.cmd_parser import parse_cmd_text
from scripts.vela_sdevice.keyword_audit import math_keywords, solve_observation
from tests.regression.test_sdevice_cmd_parser import deck
from tests.regression.test_sdevice_tdr_roundtrip import CMD, GRID, Pn2dFixtures, read_json


class KeywordMatrix(unittest.TestCase):
    def test_fixture_matrix(self):
        expected = read_json(ROOT / "docs/sdevice_math_keywords.json")
        self.assertEqual(matrix(), expected)
        samples = list(expected["fixtures"].values())
        self.assertTrue(any(x["verdict"]["accepted"] for x in samples))
        self.assertTrue(any(not x["verdict"]["accepted"] for x in samples))
        for item in samples:
            for row in item["controls"]:
                if row["control"] in {"method", "submethod", "transient"}:
                    self.assertEqual(row["finding"], "W102")

    def test_registration_does_not_imply_execution(self):
        inventory = {"tests": [{"name": "renamed", "command": ["case.py", "--launcher", "x", "--check"]},
                               {"name": "run", "command": ["case.py", "--launcher", "x"]}]}
        entries = registered_tests(inventory)
        self.assertEqual(entries["renamed"]["role"], "check")
        self.assertEqual(entries["run"]["evidence"], "registered_only")
        with self.assertRaises(ValueError):
            registered_tests({"tests": []})
        with self.assertRaises(ValueError):
            matrix(inventory, {"schema": "vela.keyword_pairs.v1", "cases": []})
        with self.assertRaises(ValueError):
            validate_pairs([])

    def test_occurrences_aliases_and_invalid_requests(self):
        def resolve(text):
            sources = []
            ir = parse_cmd_text(deck() + "Math { " + text + " }", path_name="case.cmd", math_sources=sources)
            return ir, math_keywords(sources, ir, {})

        ir, rows = resolve("Number_Of_Threads=2 NumberOfThreads=4 NumberOfSolverThreads=3")
        self.assertEqual([row["status"] for row in rows], ["superseded", "parsed", "unsupported"])
        self.assertEqual([row["parsed"] for row in rows], [2, 4, 3])
        self.assertEqual(ir["warnings"][-1]["id"], "W102")
        _, rows = resolve("NumberOfThreads=1 NumberOfThreads = 0")
        self.assertNotIn("finding", rows[0])
        self.assertEqual(rows[1]["finding"], "E104")
        for text in ("Method", "-SubMethod=Pardiso", "Method=Blocked SubMethod", "NumberOfThreads=0",
                     "Method=3", "SubMethod=1.2", "Transient(Oops)=BE",
                     "NumberOfSolverThreads=1.5", "Transient=TR", "FutureSolver=1"):
            with self.subTest(text=text):
                ir, rows = resolve(text)
                self.assertFalse(ir["verdict"]["accepted"])
                self.assertTrue(ir["errors"])
                self.assertTrue(all(r["status"] == "blocked" for r in rows))

    def test_no_backend_inference(self):
        self.assertEqual(solve_observation(None, "umfpack")["status"], "unreported")
        for count in (0, -1, "1", True):
            self.assertEqual(solve_observation({"completed": {"umfpack": count}},
                                               "umfpack")["status"], "unreported")
        self.assertEqual(solve_observation({"completed": {}}, "umfpack")["status"], "no_dispatch")
        trace = {"completed": {"sparselu": 1}}
        self.assertEqual(solve_observation(trace, "umfpack")["status"], "override_not_observed")
        self.assertEqual(solve_observation(trace, None)["status"], "observed")


class KeywordSolves(Pn2dFixtures, unittest.TestCase):
    def test_paired_controls(self):
        original = (self.source / CMD).read_text(encoding="utf-8")
        original = re.sub(r'Grid\s*=\s*"[^"]+"', f'Grid = "{GRID}"', original)
        original = re.sub(r"(?ms)^Plot\s*\{[^}]*\}", "Plot { Potential }", original)
        cases = []

        def solve(control="", backend="sparselu", *, check=False):
            folder = self.work / f"run-{len(cases)}-{int(check)}"
            shutil.copytree(self.source, folder)
            text = original.replace("Math {", "Math {\n  " + control, 1)
            (folder / CMD).write_text(text, encoding="utf-8")
            args = ["--allow-lossy", "--plot-final-only", "--keep-intermediate"]
            if check:
                args.append("--check")
            env = dict(os.environ, VELA_LINEAR_SOLVER=backend)
            env.pop("VELA_LINEAR_THREADS", None)
            self.run_command(self.launcher, [*args, CMD], folder, env=env)
            work = folder / (Path(CMD).stem + "_vela")
            run = read_json(work / "run_manifest.json")
            plan = read_json(work / "stage_plan.json")
            if check:
                self.assertTrue(run["check_only"])
                self.assertFalse(run["stages"])
                self.assertEqual(run["math_keywords"][0]["status"], "configured")
                return
            self.assertFalse(run["check_only"])
            self.assertTrue(run["stages"])
            self.assertTrue(all(s["goal_reached"] for s in run["stages"]))
            policies = [s["linear_solve_trace"]["completed"] for s in run["stages"]]
            self.assertEqual({key for counts in policies for key in counts}, {backend})
            vtu = ET.parse(folder / plan["outputs"]["final_vtu"])
            arrays = sorted(a.get("Name") for a in vtu.findall(".//PointData/DataArray"))
            curve = next(folder.glob("*.plt"))
            item = {k: run[k] for k in ("exit_code", "check_only", "math_keywords", "input_warnings")}
            item.update(control=control, backend=backend, expanded_cmd=text,
                        threads=plan["threads"], fields=arrays,
                        plt_sha256=hashlib.sha256(curve.read_bytes()).hexdigest(),
                        stages=[{k: s[k] for k in ("index", "accepted_points", "goal_reached",
                                "linear_solve_trace", "wall_time_s") if k in s} for s in run["stages"]])
            cases.append(item)
            return item

        solve("WallClock", check=True)
        reference = solve()
        self.assertIn("eDensity", reference["fields"])
        self.assertTrue(all("wall_time_s" not in s for s in reference["stages"]))
        for control in ("Method=Blocked", "Method=ParDiSo", "SubMethod=Pardiso",
                        "Transient=BE", "NumberOfSolverThreads=3"):
            with self.subTest(control=control):
                trial = solve(control)
                row, = trial["math_keywords"]
                self.assertEqual(row["finding"], "W102")
                self.assertIn(row["line"], [w["line"] for w in trial["input_warnings"] if w["id"] == "W102"])
                self.assertEqual(row["status"], {"Transient=BE": "not_applicable",
                                 "NumberOfSolverThreads=3": "unsupported"}.get(control, "ignored"))
                for key in ("plt_sha256", "stages", "fields"):
                    self.assertEqual(trial[key], reference[key])
        self.assertEqual(reference["threads"], 1)
        self.assertEqual(solve("NumberOfThreads=2")["threads"], 2)
        self.assertTrue(all(s["wall_time_s"] > 0 for s in solve("WallClock")["stages"]))
        self.assertEqual(solve("PlotExplicit")["fields"], ["ElectrostaticPotential"])
        if os.environ.get("VELA_KEYWORD_TEST_MKL") == "1":
            for n in (1, 2):
                trial = solve(f"NumberOfSolverThreads={n}", "pardiso_mkl")
                limits = {k for s in trial["stages"] for k in s["linear_solve_trace"]["pardiso_thread_limits"]}
                self.assertEqual(limits, {str(n)})
        validate_pairs(cases)
        with self.assertRaises(ValueError):
            validate_pairs([reference, dict(cases[1], expanded_cmd=reference["expanded_cmd"]), *cases[2:]])
        with self.assertRaises(ValueError):
            validate_pairs([reference, dict(cases[1], input_warnings=[]), *cases[2:]])
        if output := os.environ.get("VELA_KEYWORD_EVIDENCE"):
            Path(output).write_text(json.dumps({"schema": "vela.keyword_pairs.v1", "cases": cases},
                                               indent=2, allow_nan=False), encoding="utf-8")
