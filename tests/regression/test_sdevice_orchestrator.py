"""WP5 gate, lifecycle, publication and hermetic archive acceptance."""
from __future__ import annotations
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import tempfile
import time
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from build_vela_sdevice_pyz import build_archive
from vela_sdevice.log_levels import WORKBENCH_COMMAND_ENV
from vela_sdevice.materials import default_models_par_path
from vela_sdevice.output_metadata import resolve_plot_fields
from vela_sdevice.plt import read_plt_document
from vela_sdevice.vtu import read_numeric_array
from vela_sdevice.orchestrator.outputs import vtu_metadata
import run_pn2d_same_mesh_sdevice_vector_export as dfise_writers

FAKE = REPO / "tests/fixtures/sdevice_fake_runner/fake_runner.py"


def inputs(root, *, multistage=False, fixture=False):
    nodes = {0: (0., 0.), 1: (1., 0.), 2: (1., 1.), 3: (0., 1.)}
    triangles, contacts = [(0, 1, 2), (0, 2, 3)], {"anode": [0, 3], "cathode": [1, 2]}
    grid = dfise_writers.render_dfise_grid(nodes, triangles, contacts)
    grid = grid.replace('"Anode"', '"anode"').replace('"Cathode"', '"cathode"')
    (root / "mesh.grd").write_text(grid)
    doping = root / "doping_source.csv"
    doping.write_text("node_id,donors_cm3,acceptors_cm3\n" + "".join(f"{i},1e15,0\n" for i in range(4)))
    (root / "mesh.dat").write_text(dfise_writers.render_dfise_doping(nodes, triangles, contacts, doping))
    (root / "models.par").write_bytes(default_models_par_path().read_bytes())
    cmd = root / "device_des.cmd"
    if fixture:
        text = (REPO / "tests/fixtures/sdevice/pn2d_sentaurus2018/pn2d_iv_sdevice.cmd").read_text()
        import re
        text = re.sub(r'Grid\s*=\s*"[^"]+"', 'Grid="mesh.grd" Parameter="models.par"', text)
        text = text.replace('"Anode"', '"anode"').replace('"Cathode"', '"cathode"')
        cmd.write_text(text)
    else:
        second = 'Quasistationary(Goal {Name="anode" Voltage=2}) {Coupled {Poisson Electron Hole}}' if multistage else ""
        cmd.write_text('''File {Grid="mesh.grd" Parameter="models.par" Output="run" Current="current" Plot="final"}
            Electrode { {Name="anode" Voltage=0} {Name="cathode" Voltage=0} }
            Solve { Coupled {Poisson} Coupled {Poisson Electron Hole}
              Quasistationary(Goal {Name="anode" Voltage=1}) {Coupled {Poisson Electron Hole}}
        ''' + second + "}")
    return cmd


def write_two_regions(root, nodes, triangles, contacts, pairs):
    grid = dfise_writers.render_dfise_grid(nodes, triangles, contacts)
    grid = grid.replace('"Anode"', '"anode"').replace('"Cathode"', '"cathode"')
    grid = grid.replace("nb_regions = 3", "nb_regions = 4").replace('[ "R.Si"', '[ "left" "right"')
    grid = grid.replace("[ Silicon Contact", "[ Silicon Silicon Contact")
    half = len(triangles) // 2
    left = " ".join(map(str, range(half)))
    right = " ".join(map(str, range(half, len(triangles))))
    blocks = "".join(f'  Region ("{name}") {{\n    material = Silicon\n    Elements ({half}) {{\n {ids}\n    }}\n  }}\n'
                     for name, ids in (("left", left), ("right", right)))
    grid = grid[:grid.index('  Region ("R.Si")')] + blocks + grid[grid.index('  Region ("cathode")'):]
    (root / "mesh.grd").write_text(grid)
    doping = root / "doping_source.csv"
    doping.write_text("node_id,donors_cm3,acceptors_cm3\n" + "".join(f"{i},{nd},{na}\n" for i, (nd, na) in enumerate(pairs)))
    dat = dfise_writers.render_dfise_doping(nodes, triangles, contacts, doping)
    (root / "mesh.dat").write_text(dat.replace("nb_regions = 3", "nb_regions = 4")
                                  .replace('    validity = [ "R.Si" ]\n', ''))


def nonlinear_junction(root, lifetime="1e-8", *, intervals=40, refine_junction=False):
    """2 um by 1 um silicon PN junction. The central column is compensated."""
    if intervals < 2 or intervals % 2:
        raise ValueError("The junction must lie on a central grid column")
    cmd = inputs(root)
    def position(i):
        x = 2*i / intervals
        # Same number of cells, endpoints and compensated junction column.
        return 1 + (x-1)*abs(x-1) if refine_junction else x

    nodes = {2*x+y: (position(x), float(y)) for x in range(intervals+1) for y in range(2)}
    end = 2*intervals
    triangles = [tri for i in range(0, end, 2) for tri in ((i, i+2, i+3), (i, i+3, i+1))]
    contacts = {"anode": [0, 1], "cathode": [end, end+1]}
    doping = [(1e16 if x > 1 else 0, 1e16 if x < 1 else 0) if x != 1 else (5e15, 5e15)
              for x, _ in nodes.values()]
    write_two_regions(root, nodes, triangles, contacts, doping)
    (root / "models.par").write_text(f'''Region = "left" {{
DopingDependence {{
 Cr = 2e16, 4e16
}}
Scharfetter {{
 taumin = 0, 0
 taumax = {lifetime}, {lifetime}
 Nref = 2e16, 3e16
 gamma = 2, 1.5
}}
HighFieldDependence {{
 vsat0 = 5e6, 4e6
 beta0 = 2, 2
}}
}}
''')
    cmd.write_text('Physics { Mobility(DopingDep HighFieldSaturation(GradQuasiFermi)) '
                   'Recombination(SRH(DopingDep)) }\n' + cmd.read_text().replace("Voltage=1", "Voltage=0.2"))
    return cmd


def silicon_slab(root, right_mu=500, *, right_hole_mu=None):
    """Two equal-length silicon resistors with a shared vertical mesh edge."""
    cmd = inputs(root)
    nodes = {2*x+y: (float(x), float(y)) for x in range(3) for y in range(2)}
    triangles = [(0, 2, 3), (0, 3, 1), (2, 4, 5), (2, 5, 3)]
    contacts = {"anode": [0, 1], "cathode": [4, 5]}
    write_two_regions(root, nodes, triangles, contacts, [(1e15, 0)] * len(nodes))
    (root / "models.par").write_text(f'''Material = "Silicon" {{
ConstantMobility {{
 mumax = 1000, 400
}}
}}
Region = "left" {{
Scharfetter {{
 taumax = 2e-8, 3e-8
}}
}}
Region = "right" {{
ConstantMobility {{
 mumax = {right_mu}, {right_mu * 0.4 if right_hole_mu is None else right_hole_mu}
}}
Auger {{
 A = 1e-31, 2e-31
}}
}}
''')
    cmd.write_text('Physics(Region="left") { Recombination(SRH) }\n'
                   'Physics(Region="right") { Recombination(Auger) }\n'
                   + cmd.read_text().replace("Voltage=1", "Voltage=0.01"))
    return cmd


class AdaptiveDensityTests(unittest.TestCase):
    @staticmethod
    def deck(parent=None):
        return dict(solver=dict(method="newton", max_iter=40, state_variables="potential_density",
                                primary_variable_coordinates="unit", population_stopping_rule="native_approx",
                                population_linear_defect="eft", mobility={"model": "masetti"},
                                global_continuity_closure={"mode": "report", "tolerance": .003}),
                    sweep=dict(mode="iv", initial_state_file=parent,
                               write_state_file="ramp.h5" if parent else "init.h5"))

    def test_restart_preserves_thresholds_and_changes_the_whole_chain(self):
        from vela_sdevice.adaptive_density import prepare, promote
        decks = [self.deck(), self.deck("init.h5")]
        prepare(decks)
        for deck in decks:
            self.assertEqual(deck["solver"]["carrier_row_convergence"]["mode"], "report")
            self.assertNotIn("compensated_population_state", deck["solver"])
        promote(decks)
        for deck in decks:
            s = deck["solver"]
            self.assertTrue(s["compensated_population_state"])
            self.assertNotIn("population_stopping_rule", s)
            self.assertNotIn("population_linear_defect", s)
            self.assertEqual(s["global_continuity_closure"],
                             {"tolerance": .003, "mode": "enforce", "source_floor": 1e-14})
            self.assertEqual(s["carrier_row_convergence"]["mode"], "enforce")

    def test_unsupported_modes_do_not_bypass_ordinary_or_strict_guards(self):
        from vela_sdevice.adaptive_density import prepare
        for key, value in (("arithmetic_precision", "extended80"), ("state_variables", "potential_quasi_fermi"),
                           ("coupled_operator", "bvmethods_tri3_qf"), ("compensated_population_state", True),
                           ("global_continuity_closure", {"mode": "enforce"}),
                           ("electron_quantum_potential", {"enabled": True}),
                           ("impact_ionization", {"model": "van_overstraeten"})):
            deck = self.deck()
            deck["solver"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                prepare([deck])
        with self.assertRaises(ValueError):
            prepare([self.deck("unverified.h5")])
        deck = self.deck()
        deck["sweep"]["external_circuit"] = {}
        with self.assertRaises(ValueError):
            prepare([deck])

    def test_initial_and_warm_stages_use_source_aware_thresholds_with_explicit_precedence(self):
        from vela_sdevice.adaptive_density import prepare, promote
        decks = [self.deck(), self.deck("init.h5")]
        decks[0]["solver"]["carrier_row_convergence"] = {"min_source_scale": 0., "eps_row": 1e-6}
        decks[1]["solver"]["global_continuity_closure"]["source_floor"] = 1e-20
        prepare(decks)
        promote(decks)
        initial, warm = [d["solver"] for d in decks]
        self.assertEqual(initial["carrier_row_convergence"]["min_source_scale"], 0.)
        self.assertEqual(initial["carrier_row_convergence"]["eps_row"], 1e-6)
        self.assertEqual(warm["carrier_row_convergence"]["min_source_scale"], 1e-18)
        self.assertEqual(initial["global_continuity_closure"]["source_floor"], 1e-14)
        self.assertEqual(warm["global_continuity_closure"]["source_floor"], 1e-20)

    def test_only_complete_terminal_newton_rejections_allow_replay(self):
        from vela_sdevice.adaptive_density import accepted_rows, newton_failure
        header = ("bias_V,converged,iterations,failure_reason,final_psi_residual_norm,"
                  "final_electron_continuity_residual_norm,final_hole_continuity_residual_norm\n")
        failure = "0,0,20,coupled Newton iteration budget exhausted,0,1e-6,0\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "stage.csv"
            path.write_text(header + failure)
            self.assertEqual(newton_failure(path, 0)["iterations"], 20)
            self.assertIsNone(newton_failure(path, 1))
            with self.assertRaises(ValueError):
                accepted_rows(path)
            good = failure.replace(",0,20,", ",1,20,")
            path.write_text(header + good + good.rstrip())
            with self.assertRaises(ValueError):
                accepted_rows(path)
            for row in (failure.rstrip(), failure.replace("1e-6", "nan"),
                        failure.replace(",0,20,", ",1,20,"), failure.replace("20,", "0,"),
                        failure.replace("exhausted", "exhausted unexpectedly"), failure[:-3] + "\n"):
                with self.subTest(row=row):
                    path.write_text(header + row)
                    self.assertIsNone(newton_failure(path, 0))

    def test_assess_all_rows_and_do_not_escalate_on_absolute_pass(self):
        from vela_sdevice.adaptive_density import first_failure
        clean = dict(bias_V="0", carrier_row_violations="0", global_continuity_closure_satisfied="1",
                     global_electron_continuity_closure_qualified="0", final_psi_residual_norm="1e-14",
                     final_electron_continuity_residual_norm="0", final_hole_continuity_residual_norm="0")
        self.assertIsNone(first_failure([clean]))
        leak = dict(clean, bias_V=".05", global_continuity_closure_satisfied="0")
        bad = dict(clean, bias_V=".1", carrier_row_violations="1")
        self.assertEqual(first_failure([clean, leak, bad])["point"], 1)
        self.assertTrue(first_failure([leak])["global_failure"])
        self.assertEqual(first_failure([bad])["carrier_row_violations"], 1)
        for key in ("carrier_row_violations", "final_electron_continuity_residual_norm",
                    "global_continuity_closure_satisfied", "bias_V"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                first_failure([leak, dict(clean, **{key: "nan"})])


class OrchestratorTests(unittest.TestCase):
    def test_workbench_main_log_keeps_progress_at_info_and_streams_it_at_error(self):
        inputs(self.root, multistage=True)
        invocation = 'sd-sim.exe device_des.cmd'
        log_path = self.root / "run_des.log"
        for level in ("info", "error"):
            with self.subTest(level=level):
                log_path.unlink(missing_ok=True)
                done = self.call(str(self.cmd), "--log-level", level, env={WORKBENCH_COMMAND_ENV: invocation})
                self.assert_exit(0, done)
                points = [line for line in done.stdout.splitlines() if line.endswith(" V accepted")]
                self.assertGreater(len(points), 1)
                self.assertEqual(len(points), len(set(points)))
                self.assertGreater(len({line.split()[0] for line in points}), 1)
                lines = log_path.read_text(encoding="utf-8").splitlines()
                self.assertEqual(lines.count(f"[INVOCATION] {invocation}"), 1)
                logged_points = [line.removeprefix("[PROGRESS] ") for line in lines if line.startswith("[PROGRESS] ")]
                self.assertEqual(logged_points, points if level == "info" else [])
                self.assertTrue(any(line.startswith("[SUMMARY] ") for line in lines))

    def test_workbench_launcher_error_writes_main_log(self):
        from vela_workbench_cases import Case, run_case

        log_name = "logs/test_des.log"
        case = Case(name="test", source=self.root, arguments=[self.cmd.name],
                    hashes={}, work=self.work.name, log=log_name)
        with self.assertRaises(FileNotFoundError):
            run_case(self.root / "missing-sd-sim", case, self.root, log_level="error")
        lines = (self.root / log_name).read_text(encoding="utf-8").splitlines()
        self.assertTrue(lines[0].startswith("[INVOCATION] "))
        self.assertTrue(lines[1].startswith("[FATAL] "))
        self.assertEqual(list(self.root.rglob("*.log")), [self.root / log_name])

    def test_workbench_frontend_error_preserves_console_diagnostic(self):
        from vela_workbench_cases import Case, run_case

        case = Case(name="test", source=self.root, hashes={}, work=self.work.name, log="run_des.log",
                    arguments=["-c", "import sys; sys.stderr.write('invalid input\\n'); sys.exit(4)"])
        self.assertEqual(run_case(sys.executable, case, self.root), ("Solver exited (code {})", 4))
        lines = (self.root / case.log).read_text(encoding="utf-8").splitlines()
        self.assertTrue(lines[0].startswith("[INVOCATION] "))
        self.assertEqual(lines[1:], ["[FATAL] sd-sim exited with code 4", "[CONSOLE] invalid input"])

    def test_current_stop_completes_stage_before_voltage_goal(self):
        text = self.cmd.read_text().replace('Solve {',
            'Math {BreakCriteria {Current(Contact="anode" AbsVal=4e-8)}} Solve {')
        self.cmd.write_text(text)
        done = self.call(str(self.cmd), '--exit-on-failure', mode='partial')
        self.assert_exit(0, done)
        runtime = json.loads((self.work/'run_manifest.json').read_text())['stages'][1]
        self.assertFalse(runtime['goal_reached'])
        self.assertEqual(runtime['stop_criterion_reached'], 'current')
        self.assertAlmostEqual(runtime['reached_voltages_V']['anode'], .5)

    def test_unmet_current_stop_does_not_hide_incomplete_stage(self):
        text = self.cmd.read_text().replace('Solve {',
            'Math {BreakCriteria {Current(Contact="anode" AbsVal=9e-8)}} Solve {')
        self.cmd.write_text(text)
        done = self.call(str(self.cmd), '--exit-on-failure', mode='partial')
        self.assert_exit(5, done)
        runtime = json.loads((self.work/'run_manifest.json').read_text())['stages'][1]
        self.assertFalse(runtime['goal_reached'])
        self.assertNotIn('stop_criterion_reached', runtime)

    def test_slow_background_publisher_finishes_before_final_publication(self):
        from vela_sdevice.__main__ import main
        from vela_sdevice.orchestrator.outputs import OutputPublisher
        runner = self.root / "delayed_runner.py"
        runner.write_text("import time,runpy\ntime.sleep(.3)\nrunpy.run_path(" + repr(str(FAKE)) +
                          ",run_name='__main__')\n", encoding="utf-8")
        started, active = threading.Event(), threading.Event()
        original = OutputPublisher.update

        def slow_update(publisher, index, *, final=False):
            if threading.current_thread() is not threading.main_thread() and not started.is_set():
                started.set()
                active.set()
                try:
                    time.sleep(6)
                finally:
                    active.clear()
            if final:
                self.assertFalse(active.is_set(), "Final publication overlapped an unfinished background update")
            return original(publisher, index, final=final)

        environment = dict(self.env, VELA_EXAMPLE_RUNNER=str(runner))
        with patch.dict(os.environ, environment), patch.object(OutputPublisher, "update", slow_update):
            self.assertEqual(main(["device", str(self.cmd), "-q"]), 0)
        self.assertTrue(started.is_set(), "Slow background publication was not exercised")
        self.assertTrue((self.root / "final_des.vtu").is_file())
        self.assertFalse((self.work / ".lock").exists())

    def test_unchanged_csv_is_published_once_until_final_read(self):
        from vela_sdevice.orchestrator.outputs import OutputPublisher

        stage = {
            "csv": "stage00.csv", "current_file": "current_des.plt",
            "electrode_voltages_start_V": {"anode": 0.},
            "electrode_voltages_goal_V": {"anode": 1.},
            "plt_write": "all_accepted_steps", "vtu_write": {"series": []},
        }
        result = SimpleNamespace(stage_plan={"stages": [stage], "electrodes": [{"name": "anode"}], "outputs": {}},
                                 decks=[{"sweep": {"contact": "anode"}}])
        publisher = OutputPublisher(self.root, self.root, result)
        path = self.root / stage["csv"]
        path.write_text("bias_V,current_total_A_per_um\n0,1e-12\n")
        with patch.object(publisher, "_publish_current", wraps=publisher._publish_current) as publish:
            self.assertEqual(len(publisher.update(0)), 1)
            self.assertEqual(len(publisher.update(0)), 1)
            self.assertEqual(publish.call_count, 1)
            with path.open("a") as stream:
                stream.write("1,2e-12")
            self.assertEqual(len(publisher.update(0)), 1)
            with path.open("a") as stream:
                stream.write("\n")
            self.assertEqual(len(publisher.update(0)), 2)
            self.assertEqual(len(publisher.update(0, final=True)), 2)
            self.assertEqual(publish.call_count, 4)
        self.assertEqual(len(publisher.completed_rows[stage["current_file"]]), 2)
        _, rows = read_plt_document((self.root / stage["current_file"]).read_text())
        self.assertEqual([row["time"] for row in rows], [0., 1.])

    def test_plot_when_uses_inner_voltage_on_first_accepted_point(self):
        from vela_sdevice.orchestrator.outputs import OutputPublisher

        stage = {"vtu_write": {"series": [], "after_stage": [], "per_accepted_step": False, "voltage_events": [
            {"contact": "drain", "voltage_V": 0.0195, "ascending": True, "file": "before_0000_des.vtu"},
            {"contact": "drain", "voltage_V": 0.0198, "ascending": True, "file": "between_0000_des.vtu"},
        ]}}
        plan = {"stages": [stage], "outputs": {
            "plot_final_only": False, "final_vtu": "final.vtu", "pvd": "series.pvd"}}
        publisher = OutputPublisher(self.root, self.root, SimpleNamespace(stage_plan=plan))

        def accepted(point, outer, inner):
            fields = {"PointIndex": point, "t": outer / 0.05, "drain_OuterVoltage_V": outer,
                      "drain_InnerVoltage_V": inner}
            text = "".join(f'<DataArray type="Float64" Name="{name}">{value}</DataArray>'
                           for name, value in fields.items())
            (self.root / f"stage00_{point:04d}.vtu").write_text(f"<VTKFile>{text}</VTKFile>")

        accepted(0, 0.02, 0.019675)
        publisher._publish_fields(0, stage, final=False)
        self.assertTrue((self.root / "before_0000_des.vtu").exists())
        self.assertFalse((self.root / "between_0000_des.vtu").exists())
        accepted(1, 0.04, 0.03945)
        publisher._publish_fields(0, stage, final=False)
        selected = (self.root / "between_0000_des.vtu").read_text()
        self.assertIn('Name="PointIndex">1<', selected)
        accepted(2, 0.05, 0.04937)
        publisher._publish_fields(0, stage, final=True)
        self.assertEqual((self.root / "between_0000_des.vtu").read_text(), selected)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="vela-orchestrator-")
        self.root = Path(self.temp.name)
        self.cmd = inputs(self.root)
        self.work = self.root / "device_des_vela"
        self.count = self.root / "count.jsonl"
        self.env = dict(os.environ, PYTHONPATH=str(REPO / "scripts"), VELA_EXAMPLE_RUNNER=str(FAKE),
                        FAKE_RUNNER_COUNT_FILE=str(self.count), FAKE_RUNNER_MODE="ok")

    def tearDown(self):
        self.temp.cleanup()

    def call(self, *args, mode="ok", target=None, env=None):
        environment = dict(self.env, FAKE_RUNNER_MODE=mode)
        environment.update(env or {})
        profile=[]
        runner=environment.get("VELA_EXAMPLE_RUNNER")
        if runner and Path(runner).resolve()!=FAKE.resolve() and "--physical-constants-profile" not in args:
            # Exercise explicit historical builds as well as the fresh default;
            # never feed compatible materials to a CODATA-only binary.
            profile=self.runner_constants_args(runner)
        return subprocess.run([sys.executable, "-m", "vela_sdevice", "device", *(args or [str(target or self.cmd)]), *profile],
                              cwd=self.root, env=environment, capture_output=True, text=True, encoding="utf-8", timeout=30)

    def runner_constants_args(self, runner):
        done=subprocess.run([runner,"--physical-constants"],capture_output=True,text=True,check=True,timeout=10)
        return ["--physical-constants-profile",json.loads(done.stdout)["profile"]]

    def assert_exit(self, code, done):
        self.assertEqual(done.returncode, code, done.stdout + done.stderr)

    def calls(self):
        return [json.loads(line) for line in self.count.read_text().splitlines()] if self.count.exists() else []

    def test_check_preserves_ignored_input_diagnostics_at_error_log_level(self):
        self.cmd.write_text("Math { Method=ParDiSo RhsMin=1e-19 }\nCurrentPlot { ProbeUnknown }\n"
                            + self.cmd.read_text().replace('Name="anode" Voltage=0',
                                                           'Name="anode" Voltage=0 eRecVelocity=1e5'))
        self.assert_exit(0, self.call(str(self.cmd), "--check", "--log-level", "error"))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        warnings = manifest["input_warnings"]
        self.assertEqual({w["id"] for w in warnings}, {"W102", "W115", "W117", "W118"})
        self.assertTrue(all(w["line"] and w["text"] and w["message"] for w in warnings))
        self.assertNotIn("final_plot_fields", manifest)
        self.assertFalse(self.calls())

    def test_two_region_physics_inheritance_and_rejections(self):
        cmd = silicon_slab(self.root)
        self.assert_exit(0, self.call(str(cmd), "--check"))
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        self.assertEqual(solver["method"], "newton")
        left, right = solver["region_physics"]
        manifest = json.loads((self.work / "run_manifest.json").read_bytes())
        trace = json.loads((self.work / manifest["physics_resolution"]).read_bytes())
        self.assertEqual(trace["schema"], "vela.physics_resolution.v1")
        self.assertEqual(trace["stages"][1]["solver"]["mobility"], solver["mobility"])
        regions = trace["stages"][1]["regions"]
        self.assertEqual([r["name"] for r in regions], ["left", "right"])
        self.assertEqual([r["effective"]["recombination"] for r in regions], [["srh"], ["auger"]])
        self.assertTrue(any(row["par_inputs"] for row in regions))
        self.assertEqual([left["name"], right["name"]], ["left", "right"])
        self.assertEqual([left["recombination"], right["recombination"]], [["srh"], ["auger"]])
        self.assertEqual([left["mun_cm2_V_s"], right["mun_cm2_V_s"]], [1000, 500])
        self.assertEqual([left["tau_n_s"], right["tau_n_s"]], [2e-8, 1e-5])
        self.assertAlmostEqual(right["auger_cn_cm6_per_s"] / 1e-31, 1 + 2.45 - 0.22)
        original = cmd.read_text()
        cmd.write_text(original.replace("Recombination(Auger)", ""))
        self.assert_exit(0, self.call(str(cmd), "--check"))
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        self.assertEqual(solver["region_physics"][1]["recombination"], [])
        cmd.write_text('Physics { Fermi }\n' + original)
        failed = self.call(str(cmd), "--check")
        self.assert_exit(4, failed)
        self.assertIn("E407", failed.stderr)
        cmd.write_text(original)
        par = self.root / "models.par"
        par.write_text(par.read_text().replace("500, 200", "0, 200"))
        failed = self.call(str(cmd), "--check")
        self.assert_exit(4, failed)
        self.assertIn("E404", failed.stderr)

    def test_nonlinear_region_projection_and_invalid_lifetimes(self):
        cmd = nonlinear_junction(self.root)
        self.assert_exit(0, self.call(str(cmd), "--check"))
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        self.assertEqual(solver["method"], "newton")
        self.assertEqual(solver["mobility"]["model"], "masetti_field")
        left, right = solver["region_physics"]
        self.assertEqual(left["mobility"]["electron_cr_cm3"], 2e16)
        self.assertEqual(right["mobility"]["electron_cr_cm3"], 9.68e16)
        self.assertEqual(left["mobility"]["hole_saturation_velocity_cm_s"], 4e6)
        self.assertEqual(right["mobility"]["electron_field_beta"], 1.109)
        self.assertEqual(left["srh_doping_dependence"]["hole"]["gamma"], 1.5)
        self.assertEqual(right["srh_doping_dependence"]["electron"]["tau_max_s"], 1e-5)
        par = self.root / "models.par"
        original = par.read_text()
        for source, replacement, error in (("5e6, 4e6", "0, 4e6", "E404"),
                                            ("taumin = 0", "taumin = 1e-6", "E407"),
                                            ("Cr = 2e16", "Cr = -1", "E404")):
            par.write_text(original.replace(source, replacement))
            failed = self.call(str(cmd), "--check")
            self.assert_exit(4, failed)
            self.assertIn(error, failed.stderr)

    def test_region_model_selection_independent_of_declaration_order(self):
        cmd = nonlinear_junction(self.root)
        rest = cmd.read_text().split("\n", 1)[1]
        blocks = ['Physics(Region="left") { Mobility(DopingDep HighFieldSaturation(GradQuasiFermi)) '
                  'Recombination(SRH(DopingDep)) }',
                  'Physics(Region="right") { Mobility(ConstantMobility) Recombination(SRH) }']
        configs = []
        for order in (blocks, list(reversed(blocks))):
            cmd.write_text("\n".join(order + [rest]))
            self.assert_exit(0, self.call(str(cmd), "--check"))
            solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
            left, right = solver["region_physics"]
            self.assertEqual(left["mobility"]["model"], "masetti_field")
            self.assertEqual(right["mobility"], {"model": "constant"})
            self.assertEqual(right["srh_doping_dependence"], {"enabled": False})
            self.assertEqual(right["tau_n_s"], 1e-5)
            configs.append(solver)
        self.assertEqual(*configs)

    def test_regional_effective_values_filter_inactive_models(self):
        from vela_sdevice.deck_emit.regional import effective_region
        solver = {"mobility": {"model": "masetti_field", "electron_cr_cm3": 4e16,
                               "electron_field_beta": 1.1, "high_field_driving_force": "electric_field"},
                  "recombination": ["srh", "auger"], "tau_n_s": 1.e-6, "auger_cn_cm6_per_s": 1.e-31,
                  "impact_ionization": {"model": "van_overstraeten", "electron_a_low_cm_inv": 1.e5}}
        local = {"name": "right", "recombination": ["srh"], "mobility": {"model": "constant"},
                 "impact_ionization": {"model": "none"}}
        result = effective_region(solver, local)
        self.assertEqual(result["mobility"], {"model": "constant"})
        self.assertEqual(result["impact_ionization"], {"model": "none"})
        self.assertNotIn("auger_cn_cm6_per_s", result)
        self.assertEqual(result["tau_n_s"], 1.e-6)
        self.assertEqual(effective_region(solver, {"name": "left"})["mobility"]["electron_cr_cm3"], 4.e16)

    def test_uniform_masetti_custom_mobility_across_reference_temperature(self):
        original = self.cmd.read_text()
        (self.root / "models.par").write_text("""Material = "Silicon" {
ConstantMobility {
 mumax = 1000, 400
 Exponent = 2.5, 2
}
}
""")
        for t in (299.999, 300, 300.001):
            with self.subTest(temperature=t):
                self.cmd.write_text(f"Physics {{ Temperature={t} Mobility(DopingDep) }}\n" + original)
                self.assert_exit(0, self.call(str(self.cmd), "--check"))
                solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
                self.assertNotIn("region_physics", solver)
                mu = solver["mobility"]
                self.assertAlmostEqual(mu["electron_mu_const_cm2_V_s"], 1000 * (300 / t)**2.5)
                self.assertAlmostEqual(mu["hole_mu_const_cm2_V_s"], 400 * (300 / t)**2)

    def test_regional_temperature_inheritance(self):
        cmd = nonlinear_junction(self.root)
        rest = cmd.read_text().split("\n", 1)[1]
        (self.root / "models.par").write_text("""Material = "Silicon" {
ConstantMobility {
 mumax = 1200, 500
 Exponent = 2, 1
}
}
Region = "left" {
ConstantMobility {
 Exponent = 3, 0
}
Scharfetter {
 Talpha = -2, 0
}
}
""")
        for model in ("SRH(TempDependence)", "SRH"):
            cmd.write_text("Physics { Temperature=400 Mobility(DopingDep) Recombination("
                           + model + ") }\n" + rest)
            result = self.call(str(cmd), "--check")
            self.assert_exit(0, result)
            solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
            left, right = solver["region_physics"]
            if model == "SRH":
                # Inactive PAR operands must not activate a temperature law.
                self.assertNotIn("srh_doping_dependence", left)
                self.assertFalse(solver.get("srh_doping_dependence", {}).get("temperature_dependence"))
                continue
            self.assertAlmostEqual(solver["mobility"]["electron_mu_const_cm2_V_s"], 675)
            self.assertAlmostEqual(solver["mobility"]["hole_mu_const_cm2_V_s"], 375)
            self.assertAlmostEqual(left["mobility"]["electron_mu_const_cm2_V_s"], 506.25)
            self.assertEqual(left["mobility"]["hole_mu_const_cm2_V_s"], 500)
            self.assertEqual(left["srh_doping_dependence"]["hole_temperature_exponent"], 0)
            self.assertEqual(right["mobility"]["electron_mu_const_cm2_V_s"],
                             solver["mobility"]["electron_mu_const_cm2_V_s"])
            self.assertEqual(right["srh_doping_dependence"]["hole_temperature_exponent"], -1.5)

    def test_regional_population_sidecar_does_not_override_physics(self):
        cmd = nonlinear_junction(self.root)
        cmd.write_text("Physics { Recombination(SRH(DopingDep)) }\n" +
                       cmd.read_text().split("\n", 1)[1])
        sidecar = self.root / "numerics.json"
        controls = {"state_variables": "potential_density", "primary_variable_coordinates": "unit",
                    "compensated_population_state": True, "continuity_row_scaling": {"enabled": False},
                    "quasi_fermi_reference": "none", "quasi_fermi_update_limit_V": 0.0}
        spec = {"schema": "vela.sdevice_sidecar.v1", "solver": controls}
        args = (str(cmd), "--check", "--vela-config", str(sidecar))
        sidecar.write_text(json.dumps(spec))
        self.assert_exit(0, self.call(*args))
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        self.assertTrue(solver["compensated_population_state"])
        self.assertEqual({r["name"] for r in solver["region_physics"]}, {"left", "right"})
        # Valid for a non-regional sidecar. Exercise the regional guard,
        # rather than failing schema validation on an unknown option.
        controls["mobility"] = {"edge_averaging": "element_box"}
        sidecar.write_text(json.dumps(spec))
        result = self.call(*args)
        self.assert_exit(4, result)
        self.assertIn("regional Physics", result.stderr)

    def test_regional_population_requires_supported_bulk_transport(self):
        from vela_sdevice.deck_emit.regional import validate_regional_stage
        from vela_sdevice.deck_emit.common import DeckEmitError
        model = {"method": "newton", "state_variables": "potential_density",
                 "primary_variable_coordinates": "unit", "mobility": {"model": "constant"},
                 "impact_ionization": {"model": "none"}}
        validate_regional_stage(model, {})
        validate_regional_stage({**model, "compensated_population_state": True}, {})
        for change in ({"mobility": {"model": "masetti"}},
                       {"primary_variable_coordinates": "physical"},
                       {"impact_ionization": {"model": "van_overstraeten"}},
                       {"arithmetic_precision": "extended80", "require_end_to_end_precision": False}):
            with self.subTest(change=change), self.assertRaisesRegex(DeckEmitError, "regional Physics"):
                validate_regional_stage({**model, **change}, {})

    def test_regional_capability_matrix(self):
        from copy import deepcopy
        from vela_sdevice.deck_emit.regional import validate_regional_stage
        from vela_sdevice.deck_emit.common import DeckEmitError
        model = {"method": "newton", "temperature_K": 300, "mobility": {"model": "constant"},
                 "impact_ionization": {"model": "van_overstraeten", "generation": "current_density",
                                       "current_approximation": "density_gradient", "driving_force": "electric_field"}}
        diagnostics = {"diagnostics": {"path_ionization_integrals": {"enabled": True}}}
        for mobility in ("constant", "constant_field", "masetti", "masetti_field"):
            for drive in ("electric_field", "quasi_fermi_gradient"):
                with self.subTest(mobility=mobility, drive=drive):
                    solver = deepcopy(model)
                    solver["mobility"]["model"] = mobility
                    solver["impact_ionization"]["driving_force"] = drive
                    validate_regional_stage(solver, diagnostics)
        for temperature in (250, 300, 350, 400):
            validate_regional_stage(dict(model, temperature_K=temperature), diagnostics)
        for field, value in (("method", "gummel"), ("temperature_K", 0), ("temperature_K", float("nan")),
                             ("state_variables", "potential_density"), ("split_dd_state", True),
                             ("arithmetic_precision", "extended80"), ("carrier_statistics", {"model": "fermi"}),
                             ("electron_quantum_potential", {"enabled": True}),
                             ("coupled_operator", "bvmethods_tri3_qf"), ("mobility", {"model": "phumob"}),
                             ("band_to_band", {"model": "hurkx"}), ("recombination", ["other"]),
                             ("impact_ionization", {"model": "none"})):
            with self.subTest(field=field), self.assertRaisesRegex(DeckEmitError, "regional Physics"):
                validate_regional_stage({**model, field: value}, diagnostics)
        for field, value in (("model", "other"), ("driving_force", "eparallel"), ("parameter_set", "fit"),
                             ("source_jacobian", "analytic"), ("source_volume_policy", "mixed_voronoi"),
                             ("source_mapping_mode", "nodal_eparallel_p1"), ("source_volume_factor", 2),
                             ("current_magnitude_mode", "vector"), ("quasi_fermi_gradient_discretization", "cell")):
            solver = deepcopy(model)
            solver["impact_ionization"][field] = value
            with self.subTest(field=field), self.assertRaisesRegex(DeckEmitError, "regional Physics"):
                validate_regional_stage(solver, diagnostics)

    def test_regional_integral_plan_and_provenance(self):
        cmd = nonlinear_junction(self.root)
        rest = cmd.read_text().split("\n", 1)[1]
        common = 'Physics { Mobility(DopingDep) Recombination(SRH(DopingDep)) }\n'
        blocks = ['Physics(Region="left") { Recombination(Avalanche(ElectricField)) }',
                  'Physics(Region="right") { }']
        snapshots = []
        for order in (blocks, blocks[::-1]):
            cmd.write_text(common + "\n".join(order) +
                           "\nMath { ComputeIonizationIntegrals BreakAtIonIntegral(1 0.9) }\n" + rest)
            self.assert_exit(0, self.call(str(cmd), "--check"))
            deck = json.loads((self.work / "simulation_stage01.json").read_text())
            self.assertEqual(deck["sweep"]["diagnostics"]["path_ionization_integrals"],
                             {"enabled": True, "break_rank": 1, "break_value": 0.9})
            decisions = json.loads((self.work / "decisions.json").read_text())
            left, right = next(d["vela_value"] for d in decisions
                               if d["keyword"] == "Effective regional Physics" and d["stage"] == 1)
            self.assertEqual(left["name"], "left")
            self.assertEqual(left["effective"]["impact_ionization"]["model"], "van_overstraeten")
            self.assertEqual(right["effective"]["impact_ionization"], {"model": "none"})
            for row, origin in ((left, "user_region"), (right, "vela_default")):
                cr = next(p for p in row["par_inputs"] if p["section"] == "DopingDependence"
                          and p["parameter"] == "Cr" and p["carrier"] == "electron")
                self.assertEqual(cr["origin"], origin)
                self.assertTrue(cr["unit"] and cr["source"]["line"])
                self.assertEqual(cr["value"], row["effective"]["mobility"]["electron_cr_cm3"])
            snapshots.append([r["effective"] for r in (left, right)])
        self.assertEqual(*snapshots)
        cmd.write_text(cmd.read_text().replace("ComputeIonizationIntegrals ", ""))
        self.assert_exit(4, self.call(str(cmd), "--check"))

    def test_regional_path_integrals_use_the_active_side(self):
        import csv
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        for drive in ("ElectricField", "GradQuasiFermi"):
            cmd = nonlinear_junction(self.root)
            rest = cmd.read_text().split("\n", 1)[1].replace("Voltage=0.2", "Voltage=-3")
            cmd.write_text('Physics { Mobility(DopingDep) Recombination(SRH(DopingDep)) }\n'
                           f'Physics(Region="left") {{ Recombination(Avalanche({drive})) }}\n'
                           'Physics(Region="right") { }\nMath { ComputeIonizationIntegrals }\n' + rest)
            self.assert_exit(0, self.call(str(cmd), "--keep-intermediate", env={"VELA_EXAMPLE_RUNNER": runner}))
            deck = json.loads((self.work / "simulation_stage01.json").read_text())
            for mode in ("edge_graph", "continuous_cell"):
                with self.subTest(drive=drive, mode=mode):
                    if mode == "continuous_cell":
                        deck["sweep"]["diagnostics"]["path_ionization_integrals"].update(
                            tracing_mode=mode, segments_csv_file="continuous.csv")
                        (self.work / "trace.json").write_text(json.dumps(deck))
                        done = subprocess.run([runner, "--config", "trace.json"], cwd=self.work,
                                              text=True, capture_output=True, timeout=30)
                        self.assert_exit(0, done)
                        path = self.work / "continuous.csv"
                    else:
                        path = self.work / "stage01_path_ionization_integrals_segments.csv"
                    with path.open(encoding="utf-8-sig", newline="") as stream:
                        rows = [r for r in csv.DictReader(stream) if abs(float(r["bias_V"]) + 3.) < 1.e-8]
                    self.assertTrue(rows)
                    left, right = [], []
                    for r in rows:
                        if mode == "edge_graph":
                            x = (float(r["x0_um"]) + float(r["x1_um"])) / 2
                        else:
                            x = 0 if int(r["cell_id"]) < 40 else 2
                        if abs(x - 1.) > 1.e-8:
                            (left if x < 1. else right).extend(
                                float(r[k]) for k in ("electron_alpha_m_inv", "hole_alpha_m_inv"))
                    self.assertTrue(left and right)
                    self.assertGreater(max(left), 0)
                    self.assertTrue(all(v == 0 for v in right))

    def test_regional_avalanche_projection_and_rejections(self):
        cmd = nonlinear_junction(self.root)
        rest = cmd.read_text().split("\n", 1)[1]
        blocks = ['Physics(Region="left") { Recombination(Avalanche(GradQuasiFermi) SRH) }',
                  'Physics(Region="right") { Recombination(SRH) }']
        par = self.root / "models.par"
        params = ('Region = "left" {\nvanOverstraetendeMan {\n'
                  " a(low) = 0, 8e5\n a(high) = 6e5, 7e5\n b(low) = 1e6, 2e6\n"
                  " b(high) = 1.1e6, 1.2e6\n E0 = 3e5, 3e5\n}\n}\n")
        par.write_text(params)
        configs = []
        for order in (blocks, blocks[::-1]):
            cmd.write_text("\n".join(order + [rest]))
            self.assert_exit(0, self.call(str(cmd), "--check"))
            solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
            self.assertEqual(solver["impact_ionization"]["driving_force"], "quasi_fermi_gradient")
            left, right = (r["impact_ionization"] for r in solver["region_physics"])
            self.assertEqual(left["electron_a_low_cm_inv"], 0)
            self.assertEqual(left["hole_a_high_cm_inv"], 7e5)
            self.assertEqual(left["electron_b_low_V_per_cm"], 1e6)
            self.assertEqual(left["hole_b_high_V_per_cm"], 1.2e6)
            self.assertEqual(left["switch_field_V_per_cm"], 3e5)
            self.assertEqual(right, {"model": "none"})
            configs.append(solver)
        self.assertEqual(*configs)
        # Global selection with regional coefficients must retain the law
        # across every parameter, including both branches of the same key.
        cmd.write_text("Physics { Recombination(Avalanche(ElectricField)) }\n" + rest)
        self.assert_exit(0, self.call(str(cmd), "--check"))
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        left, right = (r["impact_ionization"] for r in solver["region_physics"])
        self.assertEqual(left["hole_a_low_cm_inv"], 8e5)
        self.assertEqual(left["hole_a_high_cm_inv"], 7e5)
        self.assertEqual(right["electron_a_high_cm_inv"], 7.03e5)
        self.assertEqual(right["switch_field_V_per_cm"], 4e5)
        for original, bad in [("3e5, 3e5", "3e5, 2e5"), ("1e6, 2e6", "0, 2e6"), ("0, 8e5", "-1, 8e5")]:
            par.write_text(params.replace(original, bad))
            result = self.call(str(cmd), "--check")
            self.assert_exit(4, result)
            self.assertIn("E404", result.stderr)
        par.write_text(params)
        cmd.write_text("\n".join(blocks + [rest]).replace("GradQuasiFermi", "Eparallel"))
        self.assert_exit(4, self.call(str(cmd), "--check"))

    def test_regional_avalanche_pn_generation_and_carrier_balance(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        generation = {}
        for case in ("left", "both", "half"):
            cmd = nonlinear_junction(self.root)
            rest = cmd.read_text().split("\n", 1)[1].replace("Voltage=0.2", "Voltage=-3")
            blocks = []
            for region in ("left", "right"):
                activation = " Avalanche(ElectricField)" if case != "left" or region == "left" else ""
                blocks.append(f'Physics(Region="{region}") {{ Mobility(DopingDep HighFieldSaturation(GradQuasiFermi)) '
                              f'Recombination(SRH(DopingDep){activation}) }}')
            if case == "half":
                with (self.root / "models.par").open("a") as par:
                    par.write('Region = "left" {\nvanOverstraetendeMan {\n'
                              ' a(low) = 3.515e5, 7.91e5\n a(high) = 3.515e5, 3.355e5\n}\n}\n')
            cmd.write_text("\n".join(blocks + ["Plot { AvalancheGeneration eAlphaAvalanche hAlphaAvalanche }", rest]))
            self.assert_exit(0, self.call(str(cmd), env={"VELA_EXAMPLE_RUNNER": runner}))
            _, rows = read_plt_document((self.root / "current_des.plt").read_text())
            self.assertEqual(rows[-1]["anode"]["outer_voltage_V"], -3)
            a, b = (rows[-1][name]["total_current_A_per_um"] for name in ("anode", "cathode"))
            self.assertLess(a, 0)
            self.assertAlmostEqual(b / a, -1., delta=1.e-4)
            vtk = ET.parse(self.root / "final_des.vtu").getroot()
            for field in ("AvalancheGeneration", "eAlphaAvalanche", "hAlphaAvalanche"):
                values = read_numeric_array(vtk.find(f'.//PointData/DataArray[@Name="{field}"]'), vtk)
                self.assertEqual(len(values), 82)
                for region in (0, 1):
                    side = read_numeric_array(vtk.find(
                        f'.//FieldData/DataArray[@Name="RegionPoint:{region}:{field}"]'), vtk)
                    self.assertEqual(len(side), 42)
                    if case == "left" and region == 1:
                        self.assertTrue(all(v == 0 for v in side))
                    else:
                        self.assertGreater(max(side), 0)
                    # Outside the interface each vertex belongs to exactly one side.
                    reference = values[:40] if region == 0 else values[42:]
                    for a_side, a_global in zip(side[:40] if region == 0 else side[2:], reference, strict=True):
                        self.assertTrue(math.isclose(a_side, a_global, rel_tol=1e-12))
                # The two shared nodes (40, 41) may receive contributions from either region.
                self.assertGreater(max(values[:40]), 0)
                if case == "left":
                    self.assertTrue(all(v == 0 for v in values[42:]))
                else:
                    self.assertGreater(max(values[42:]), 0)
                if field == "AvalancheGeneration":
                    generation[case] = max(values[:40]), max(values[42:])
        # At this weak multiplication bias the field feedback is small.
        self.assertAlmostEqual(generation["half"][0] / generation["both"][0], 0.5, delta=1.e-4)
        self.assertAlmostEqual(generation["half"][1] / generation["both"][1], 1., delta=1.e-4)

    def test_regional_pn_forward_recombination(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        currents = []
        for lifetime in ("1e-8", "1e-10"):
            cmd = nonlinear_junction(self.root, lifetime)
            self.assert_exit(0, self.call(str(cmd), env={"VELA_EXAMPLE_RUNNER": runner}))
            _, rows = read_plt_document((self.root / "current_des.plt").read_text())
            a, b = (rows[-1][name]["total_current_A_per_um"] for name in ("anode", "cathode"))
            self.assertGreater(a, 0)
            self.assertAlmostEqual(b / a, -1., delta=1.e-4)
            currents.append(a)
        self.assertGreater(currents[1], 2 * currents[0])

    def test_regional_mixed_precision_requires_opt_in_and_capability(self):
        cmd = silicon_slab(self.root)
        flag = "--allow-mixed-extended80"
        self.assert_exit(4, self.call(str(cmd), "--check", flag))
        cmd.write_text("Math { ExtendedPrecision(80) }\n" + cmd.read_text())
        strict = self.call(str(cmd), "--check")
        self.assert_exit(4, strict)
        self.assertIn(flag, strict.stderr)
        self.assert_exit(0, self.call(str(cmd), "--check", flag))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        stages = manifest["arithmetic"]["planned_stages"]
        self.assertTrue(stages)
        self.assertTrue(all(s["requested"] == "extended80" and not s["require_end_to_end"] for s in stages))
        self.assertEqual(self.calls(), [])
        previous = self.root / "previous.py"
        previous.write_text('import json, sys\nassert sys.argv[1:] == ["--arithmetic-capabilities"]\n'
                            'print(json.dumps(dict(arithmetic_precision="extended80", radix=2, '
                            'significand_bits=64, max_exponent=16384)))\n')
        old = self.call(str(cmd), flag, env={"VELA_EXAMPLE_RUNNER_EXTENDED80": str(previous)})
        self.assert_exit(2, old)
        self.assertIn("lacks extended80 regional QF source support", old.stderr)
        self.assertEqual(self.calls(), [])

    def test_regional_mixed_stage_must_confirm_requested_precision(self):
        cmd = silicon_slab(self.root)
        cmd.write_text("Math { ExtendedPrecision(80) }\n" + cmd.read_text())
        stub = self.root / "wrong_precision.py"
        for reported in ("double", None):
            with self.subTest(reported=reported):
                stub.write_text(
                    "import json, sys\n"
                    "if sys.argv[1:] == ['--arithmetic-capabilities']:\n"
                    "    print(json.dumps(dict(arithmetic_precision='extended80', radix=2, "
                    "significand_bits=64, max_exponent=16384, regional_qf_mixed=dict("
                    "source_laws='extended80', source_reduction='extended80'))))\n"
                    "else:\n"
                    "    import runpy\n"
                    f"    runpy.run_path({str(FAKE)!r})['main']()\n"
                    "    print(json.dumps(dict(config=sys.argv[2], "
                    f"arithmetic_precision={reported!r})))\n")
                result = self.call(str(cmd), "--allow-mixed-extended80",
                                   env={"VELA_EXAMPLE_RUNNER_EXTENDED80": str(stub)})
                self.assert_exit(2, result)
                self.assertIn("did not confirm extended80", result.stderr)
                manifest = json.loads((self.work / "run_manifest.json").read_text())
                self.assertEqual(manifest["arithmetic"]["capability_check"], "failed")
                self.assertEqual(manifest["stages"], [])
                self.assertFalse((self.root / "current_des.plt").exists())

    def test_regional_double_and_extended80_fields_and_currents(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        wide = os.environ.get("VELA_TEST_REGIONAL_RUNNER")
        if not runner or not wide:
            self.skipTest("Both runner targets required")
        env = {"VELA_EXAMPLE_RUNNER": runner, "VELA_EXAMPLE_RUNNER_EXTENDED80": wide}
        for case in ("balanced", "slab", "forward", "reverse"):
            with self.subTest(case=case):
                # Matched mobility ratios yield zero splitting. Change just the hole
                # mobility to get nonzero SRH and Auger rates for a relative check.
                slab = case in ("balanced", "slab")
                cmd = (silicon_slab(self.root, right_hole_mu=100 if case == "slab" else 200)
                       if slab else nonlinear_junction(self.root))
                source = cmd.read_text()
                if case == "forward":
                    source = source.replace("Physics {", "Physics { Temperature=350")
                fields = ["eLifetime", "hLifetime", "eMobility", "hMobility", "SRHRecombination",
                          "AugerRecombination", "TotalRecombination"]
                if case == "balanced":
                    fields += ["eQuasiFermi", "hQuasiFermi"]
                if case == "reverse":
                    source = source.replace("Voltage=0.2", "Voltage=-3").replace(
                        "SRH(DopingDep)", "SRH(DopingDep) Avalanche(ElectricField)")
                    fields += ["AvalancheGeneration", "eAlphaAvalanche", "hAlphaAvalanche"]
                source = ('CurrentPlot { eLifetime(Average(Region="left")) '
                          'eMobility(Average(Region="right")) }\nPlot { ' + " ".join(fields) + " }\n" + source)
                results = []
                for extended in (False, True):
                    cmd.write_text(("Math { ExtendedPrecision(80) }\n" if extended else "") + source)
                    args = ["--allow-mixed-extended80"] if extended else []
                    self.assert_exit(0, self.call(str(cmd), *args, env=env))
                    if extended:
                        audit = json.loads((self.work / "run_manifest.json").read_text())["arithmetic"]
                        self.assertEqual(audit["capability_check"], "regional_qf_mixed")
                        self.assertEqual(audit["reported_capabilities"]["significand_bits"], 64)
                    _, rows = read_plt_document((self.root / "current_des.plt").read_text())
                    a, b = (rows[-1][name]["total_current_A_per_um"] for name in ("anode", "cathode"))
                    self.assertGreater(-a if case == "reverse" else a, 0)
                    self.assertAlmostEqual(b / a, -1., delta=1.e-4)
                    doc = ET.parse(self.root / "final_des.vtu").getroot()
                    arrays = {x.attrib["Name"]: read_numeric_array(x, doc)
                              for x in doc.findall(".//FieldData/DataArray")
                              if x.attrib.get("Name", "").startswith("RegionPoint:")}
                    self.assertTrue(arrays)
                    sampled = json.loads((self.work / "current_plot.json").read_text())
                    self.assertEqual(sampled["unavailable"], 0)
                    sample = sampled["stages"][-1]["samples"][-1]["values"]
                    self.assertEqual([v["unit"] for v in sample], ["s", "cm^2/(V*s)"])
                    if case == "balanced":
                        e, h = (read_numeric_array(doc.find(f'.//PointData/DataArray[@Name="{c}QuasiFermiPotential"]'),
                                                   doc) for c in ("e", "h"))
                        self.assertEqual(len(e), 6)
                        self.assertLessEqual(max(abs(x-y) for x, y in zip(e, h, strict=True)), 64 * math.ulp(0.01))
                    if slab:
                        self.assertTrue(math.isclose(sample[0]["value"], 2.e-8, rel_tol=1.e-12))
                        self.assertTrue(math.isclose(sample[1]["value"], 500., rel_tol=1.e-12))
                    results.append((a, arrays, [v["value"] for v in sample]))
                (current, reference, samples), (other, actual, measurements) = results
                self.assertTrue(math.isclose(current, other, rel_tol=1.e-6), (current, other))
                for x, y in zip(samples, measurements, strict=True):
                    self.assertTrue(math.isclose(x, y, rel_tol=1.e-8))
                self.assertEqual(reference.keys(), actual.keys())
                required = {"eLifetime", "hLifetime", "eMobility", "hMobility", "srhRecombination",
                            "TotalRecombination"}
                if slab:
                    required.add("AugerRecombination")
                if case == "reverse":
                    required.update(("AvalancheGeneration", "eAlphaAvalanche", "hAlphaAvalanche"))
                self.assertLessEqual(required, {name.split(":")[-1] for name in reference})
                for name, values in reference.items():
                    self.assertTrue(all(map(math.isfinite, values + actual[name])))
                    scale = max(map(abs, values))
                    if slab and name.endswith("Recombination"):
                        if case == "balanced":
                            # Zero source has no relative scale. Even 1 cm^-3 s^-1
                            # in a 1 um^3 region contributes only 1.61e-31 A.
                            self.assertEqual(len(values), 4)
                            self.assertEqual(len(actual[name]), 4)
                            self.assertLess(max(map(abs, values + actual[name])), 1.)
                            continue
                        self.assertGreater(scale, 0., name)
                    error = max(abs(x - y) for x, y in zip(values, actual[name], strict=True))
                    self.assertLessEqual(error, 1.e-6 * scale, (name, error, scale))

    def test_region_lifetime_and_mobility_from_real_runner(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        cmd = silicon_slab(self.root, 500)
        par = self.root / "models.par"
        par.write_text(par.read_text().replace("Auger {", "Scharfetter {\n taumax = 6e-8, 9e-8\n}\nAuger {"))
        cmd.write_text('CurrentPlot { eLifetime(Average(Region="left")) '
                       'eLifetime(Average(Region="right")) hLifetime(Average(Semiconductor)) '
                       'eMobility(Minimum(Region="left")) eMobility(Maximum(Region="right")) }\n'
                       + cmd.read_text().replace("Recombination(Auger)", "Recombination(SRH)"))
        self.assert_exit(0, self.call(str(cmd), env={"VELA_EXAMPLE_RUNNER": runner}))
        report = json.loads((self.work / "current_plot.json").read_text())
        self.assertEqual(report["unavailable"], 0)
        values = report["stages"][-1]["samples"][-1]["values"]
        for result, expected in zip(values, (2.e-8, 6.e-8, 6.e-8, 1000., 500.), strict=True):
            self.assertEqual(result["unit"], "s" if expected < 1 else "cm^2/(V*s)")
            self.assertTrue(math.isclose(result["value"], expected, rel_tol=1.e-12), result)

    def test_two_region_series_conductance(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        # At finite bias the self-consistent charge near the mobility step
        # changes the conductance. Check the series law in the small-signal limit.
        ratios = []
        for voltage in ("0.01", "0.0001"):
            currents = []
            for mobility in (1000, 500):
                cmd = silicon_slab(self.root, mobility)
                cmd.write_text(cmd.read_text().replace("Voltage=0.01", "Voltage=" + voltage))
                self.assert_exit(0, self.call(str(cmd), env={"VELA_EXAMPLE_RUNNER": runner}))
                _, rows = read_plt_document((self.root / "current_des.plt").read_text())
                a, b = (rows[-1][name]["total_current_A_per_um"] for name in ("anode", "cathode"))
                self.assertGreater(abs(a), 1e-10)
                self.assertAlmostEqual(b / a, -1., delta=1.e-5)
                currents.append(a)
            ratios.append(currents[1] / currents[0])
        self.assertLess(abs(ratios[1] - 2 / 3), abs(ratios[0] - 2 / 3))
        self.assertAlmostEqual(ratios[1], 2 / 3, delta=1.e-4)

    def test_region_model_and_par_binding_before_solving(self):
        original = self.cmd.read_text()
        self.cmd.write_text('Physics(Region="R.Si") { Recombination(SRH) }\n' + original)
        (self.root / "models.par").write_text(
            'Region = "R.Si" {\nScharfetter {\n  taumax = 7e-6, 8e-6\n}\n}\n')
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        self.assertEqual(manifest["physics_bindings"][0]["regions"], ["R.Si"])
        report = json.loads((self.work / "materials_report.json").read_text())
        self.assertEqual(report["region_parameters"][0]["sources"][0]["origin"], "user_region")
        solver = json.loads((self.work / "simulation_stage01.json").read_text())["solver"]
        self.assertIn("srh", solver["recombination"])
        self.assertEqual((solver["tau_n_s"], solver["tau_p_s"]), (7e-6, 8e-6))
        self.cmd.write_text('Physics(Region="missing") { Recombination(SRH) }\n' + original)
        failed = self.call(str(self.cmd), "--check")
        self.assert_exit(4, failed)
        self.assertIn("E407", failed.stderr)
        self.assertFalse(self.calls())

    def test_adaptive_population_runs_once_or_restarts_after_a_late_failure(self):
        from run_mos_sdevice_ci import stage_simplemos
        stage_simplemos(self.root)
        work = self.root / "simplemos_des_vela"
        for mode, selection, calls in (("density_clean", "ordinary", 3), ("density_late", "compensated", 5)):
            with self.subTest(mode=mode):
                self.count.unlink(missing_ok=True)
                done = self.call("simplemos_des.cmd", "--adaptive-population", "--keep-intermediate",
                                 "--allow-lossy", "--vela-config", "numerics.json",
                                 "--physical-constants-profile", "sentaurus_u2022_12", mode=mode)
                self.assert_exit(0, done)
                manifest = json.loads((work / "run_manifest.json").read_text())
                audit = manifest["adaptive_population"]
                self.assertEqual(audit["selection"], selection)
                self.assertEqual(len(self.calls()), calls)
                self.assertEqual([s["index"] for s in manifest["stages"]], [0, 1, 2])
                if selection == "compensated":
                    self.assertEqual(audit["trigger"]["stage"], 1)
                    self.assertEqual(audit["trigger"]["point"], 1)
                for i in range(3):
                    solver = json.loads((work / f"simulation_stage{i:02}.json").read_text())["solver"]
                    self.assertEqual(solver.get("compensated_population_state", False), selection == "compensated")

    def test_adaptive_regional_sweep_preserves_materials_and_explicit_checks(self):
        cmd = silicon_slab(self.root)
        sidecar = self.root / "numerics.json"
        solver = dict(state_variables="potential_density", primary_variable_coordinates="unit",
                      quasi_fermi_reference="none", quasi_fermi_update_limit_V=0.,
                      continuity_row_scaling={"enabled": False})
        args = [str(cmd), "--adaptive-population", "--vela-config", str(sidecar)]
        for mode in (None, "report", "enforce"):
            with self.subTest(mode=mode):
                if mode:
                    solver.update(carrier_row_convergence={"mode": mode, "eps_row": 1e-5},
                                  global_continuity_closure={"mode": mode, "tolerance": .004})
                sidecar.write_text(json.dumps({"schema": "vela.sdevice_sidecar.v1", "solver": solver}))
                done = self.call(*args, mode="density_late")
                if mode == "enforce":
                    self.assert_exit(4, done)
                    self.assertIn("cannot replace", done.stderr)
                    continue
                self.assert_exit(0, done)
                for index in range(2):
                    active = json.loads((self.work / f"simulation_stage{index:02}.json").read_text())["solver"]
                    blocks = {r["name"]: r for r in active["region_physics"]}
                    self.assertEqual(blocks["left"]["tau_n_s"], 2e-8)
                    self.assertEqual(blocks["right"]["mun_cm2_V_s"], 500)
                    self.assertTrue(active["compensated_population_state"])
                    self.assertEqual(active["carrier_row_convergence"]["eps_row"], 1e-5 if mode else .001)
                    self.assertEqual(active["global_continuity_closure"]["tolerance"], .004 if mode else .01)

    def test_adaptive_slab_current_matches_uniform_conductivity(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner:
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        cmd = silicon_slab(self.root, right_mu=1000)
        (self.root / "models.par").write_bytes(default_models_par_path().read_bytes())
        cmd.write_text('''File { Grid="mesh.grd" Parameter="models.par" Current="curve.plt" Plot="final.tdr" }
Electrode { { Name="anode" Voltage=0 } { Name="cathode" Voltage=0 } }
Physics { Temperature=300 Recombination(SRH(TempDependence)) }
Math { Extrapolate RelErrControl Digits=5 Iterations=40 }
Solve {
 Coupled(Iterations=100) { Poisson }
 Coupled { Poisson Electron Hole }
 Quasistationary(InitialStep=0.1 MaxStep=0.25 MinStep=1e-6 Increment=1.4
     Goal { Name="anode" Voltage=0.2 }) { Coupled { Poisson Electron Hole } }
}
''')
        sidecar = self.root / "numerics.json"
        solver = dict(method="newton", state_variables="potential_density", primary_variable_coordinates="unit",
                      quasi_fermi_reference="none", quasi_fermi_update_limit_V=0.,
                      continuity_row_scaling={"enabled": False})
        sidecar.write_text(json.dumps({"schema": "vela.sdevice_sidecar.v1", "solver": solver}))
        # Ohmic n-type slab, 2 um long, 1 um wide. J = q n mu E, per um depth.
        constants = json.loads(subprocess.check_output([runner, "--physical-constants"], timeout=10))
        expected = constants["q_C"] * 1e15 * 1417 * (0.2 / 2e-4) * 1e-8
        original = cmd.read_text()
        for srh in (True, False):
            with self.subTest(srh=srh):
                cmd.write_text(original if srh else original.replace("Recombination(SRH(TempDependence))", ""))
                (self.root / "curve.plt").unlink(missing_ok=True)
                self.assert_exit(0, self.call(str(cmd), "--adaptive-population", "--exit-on-failure",
                                              "--plot-final-only", "--threads", "1", "--vela-config", str(sidecar),
                                              env={"VELA_EXAMPLE_RUNNER": runner}))
                manifest = json.loads((self.work / "run_manifest.json").read_text())
                self.assertEqual(len(manifest["stages"]), 2)
                self.assertTrue(all(s["goal_reached"] for s in manifest["stages"]))
                _, curve = read_plt_document((self.root / "curve.plt").read_text())
                ia, ic = (curve[-1][name]["total_current_A_per_um"] for name in ("anode", "cathode"))
                self.assertAlmostEqual(ia / expected, 1., delta=1e-7)
                self.assertAlmostEqual(ic / ia, -1., delta=1e-8)

    def test_adaptive_newton_replay_is_bounded_and_fails_closed(self):
        from run_mos_sdevice_ci import stage_simplemos
        stage_simplemos(self.root)
        work = self.root / "simplemos_des_vela"
        for mode, expected, sequence in (("density_io", 5, [0, 1]),
                                         ("density_repeat", 5, [0, 1, 0, 1]),
                                         ("density_stall", 0, [0, 1, 0, 1, 2])):
            with self.subTest(mode=mode):
                self.count.unlink(missing_ok=True)
                done = self.call("simplemos_des.cmd", "--adaptive-population", "--keep-intermediate",
                                 "--allow-lossy", "--vela-config", "numerics.json", "--exit-on-failure",
                                 "--physical-constants-profile", "sentaurus_u2022_12", mode=mode)
                self.assert_exit(expected, done)
                self.assertEqual([c["stage"] for c in self.calls()], sequence)
                manifest = json.loads((work / "run_manifest.json").read_text())
                audit = manifest["adaptive_population"]
                if mode == "density_io":
                    self.assertNotIn("trigger", audit)
                else:
                    self.assertEqual(audit["selection"], "compensated")
                    self.assertEqual(audit["trigger"]["reason"], "coupled line search rejected update")
                    self.assertEqual(audit["trigger"]["accepted_points"], 1)
                    self.assertEqual(audit["trigger"]["stage"], 1)
                    self.assertEqual(audit["trigger"]["iterations"], 3)
                if expected:
                    self.assertFalse(manifest["outputs"])
                    self.assertFalse(list(self.root.glob("*.plt")))
                else:
                    self.assertTrue((self.root / "IdVg_simplemos.plt").is_file())
                    self.assertTrue(all(s["goal_reached"] for s in manifest["stages"]))

    def test_mixed_extended80_needs_compensated_two_terminal_opt_in(self):
        source = self.cmd.read_text()
        flag = "--allow-mixed-extended80"
        controls = ["--two-terminal-population", "--compensated-population"]
        for math, args in (("RelErrControl", [*controls, flag]),
                           ("ExtendedPrecision RelErrControl", controls),
                           ("ExtendedPrecision RelErrControl", [controls[0], flag]),
                           ("ExtendedPrecision RelErrControl", ["--pn2d-population", controls[1], flag]),
                           ("ExtendedPrecision RelErrControl", [flag])):
            with self.subTest(math=math, options=args):
                self.cmd.write_text(source.replace("Solve {", f"Math {{ {math} }} Solve {{", 1))
                done = self.call(str(self.cmd), "--check", *args)
                self.assert_exit(4, done)
                self.assertIn(flag, done.stderr)
        done = self.call(str(self.cmd), "--check", *controls, flag)
        self.assert_exit(0, done)
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        stages = manifest["arithmetic"]["planned_stages"]
        self.assertTrue(stages)
        self.assertTrue(all(s["requested"] == "extended80" and not s["require_end_to_end"] for s in stages))
        self.assertTrue(any(d["keyword"] == flag for d in manifest["decisions"]))
        done = self.call(str(self.cmd), "--check-arithmetic-input", *controls, flag)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn(flag, done.stderr)
        self.assertEqual(self.calls(), [])

    def test_arithmetic_precision_dispatches_before_first_solve(self):
        source = self.cmd.read_text()
        missing = str(self.root / "missing-runner")
        for setting in ("", "-ExtendedPrecision"):
            with self.subTest(setting=setting):
                self.cmd.write_text(source.replace("Solve {", f"Math {{ {setting} }} Solve {{", 1))
                done = self.call(str(self.cmd), "-i", env={"VELA_EXAMPLE_RUNNER_EXTENDED80": missing})
                self.assert_exit(0, done)
                manifest = json.loads((self.work / "run_manifest.json").read_text())
                self.assertEqual(manifest["stages"][0]["requested_arithmetic_precision"], "double")
                self.assertFalse(any(s["require_end_to_end"] for s in manifest["arithmetic"]["planned_stages"]))

        self.count.unlink()
        extended = self.root / "extended.py"
        mixed = {"arithmetic_precision": "extended80", "radix": 2, "significand_bits": 64,
                 "max_exponent": 16384, "scope": "mixed", "end_to_end_linear_backends": []}
        for setting, capabilities, backend, expected in (
            ("ExtendedPrecision", None, "", "missing executable"),
            ("ExtendedPrecision", mixed | {"significand_bits": 53}, "", "80-bit arithmetic format"),
            ("ExtendedPrecision(80)", mixed, "pardiso_mkl", "VELA_LINEAR_SOLVER=pardiso_mkl"),
            ("ExtendedPrecision(80)", mixed, "", "reports mixed precision"),
            ("ExtendedPrecision(80)", mixed | {"scope": "end_to_end"}, "", "Frontend input conversion is binary64"),
        ):
            with self.subTest(setting=setting, expected=expected):
                self.cmd.write_text(source.replace("Solve {", f"Math {{ {setting} }} Solve {{", 1))
                extended.write_text(
                    "import sys\nassert sys.argv[1:] == ['--arithmetic-capabilities']\n"
                    f"print({json.dumps(capabilities)!r})\n", encoding="utf-8")
                done = self.call(str(self.cmd), env={
                    "VELA_EXAMPLE_RUNNER_EXTENDED80": str(extended) if capabilities else missing,
                    "VELA_LINEAR_SOLVER": backend,
                })
                self.assertNotEqual(done.returncode, 0)
                self.assertIn(expected, done.stderr)
                manifest = json.loads((self.work / "run_manifest.json").read_text())
                self.assertEqual(manifest["arithmetic"]["capability_check"], "failed")
                self.assertEqual(manifest["stages"], [])
                self.assertEqual(self.calls(), [])
                if capabilities:
                    self.assertEqual(manifest["arithmetic"]["reported_capabilities"], capabilities)
                    stages = manifest["arithmetic"]["planned_stages"]
                    self.assertGreater(len(stages), 1)
                    self.assertTrue(all(s["requested"] == "extended80" and s["require_end_to_end"]
                                        for s in stages))
                    input_check = manifest["arithmetic"]["frontend_input_check"]
                    self.assertEqual(input_check["status"], "blocked")
                    self.assertTrue(all(s["binary64_consumers"] for s in input_check["stages"]))

    def test_strict_arithmetic_requires_coverage_of_each_selected_stage(self):
        from vela_sdevice.orchestrator import DeviceRun, RunError

        required = ["mesh", "doping", "materials", "temperature", "contacts", "sweep", "ialmob", "state_archive"]
        complete = {"arithmetic_precision": "extended80", "radix": 2, "significand_bits": 64,
                    "max_exponent": 16384, "scope": "end_to_end",
                    "end_to_end_linear_backends": ["sparselu_extended80"],
                    "end_to_end_input_consumers": required}

        def verify(capabilities, missing):
            stages = [{"index": 0, "required_consumers": required[:-1], "binary64_consumers": [],
                       "missing_inputs": []},
                      {"index": 1, "required_consumers": required, "binary64_consumers": [],
                       "missing_inputs": missing}]
            coverage = {"status": "blocked", "stages": stages}
            audit = {"linear_solver_override": None, "frontend_input_check": coverage}
            device = SimpleNamespace(manifest={"arithmetic": audit}, work=self.work)
            with patch("vela_sdevice.orchestrator.arithmetic_capabilities", return_value=capabilities):
                DeviceRun._require_extended80(device, ["runner"])
            return audit

        audit = verify(complete, [])
        self.assertEqual(audit["capability_check"], "passed")
        self.assertEqual(audit["frontend_input_check"]["status"], "passed")
        with self.assertRaisesRegex(RunError, "Frontend input conversion is binary64"):
            verify(complete | {"end_to_end_input_consumers": required[:-1]}, [])
        with self.assertRaisesRegex(RunError, "Frontend input conversion is binary64"):
            verify(complete, ["decimal_stage_controls"])
        with self.assertRaisesRegex(RunError, "no end-to-end extended80 linear backend"):
            verify(complete | {"end_to_end_linear_backends": []}, [])

    def test_scoped_extended80_capability_does_not_enable_unrelated_stages(self):
        from vela_sdevice.orchestrator import DeviceRun, RunError

        profile = "slot_population_bvds_v1"
        capabilities = {"arithmetic_precision": "extended80", "radix": 2, "significand_bits": 64,
                        "max_exponent": 16384, "scope": "mixed", "end_to_end_linear_backends": [],
                        "scoped_extended80_profiles": {profile: {
                            "linear_backends": ["sparse_lu"],
                            "input_consumers": ["mesh", "state_archive"]}}}

        def verify(profiles, backend=None):
            coverage = {"status": "blocked", "stages": [
                {"profile": value, "required_consumers": ["mesh", "state_archive"],
                 "binary64_consumers": [], "missing_inputs": []} for value in profiles]}
            audit = {"linear_solver_override": backend, "frontend_input_check": coverage}
            device = SimpleNamespace(manifest={"arithmetic": audit}, work=self.work)
            with patch("vela_sdevice.orchestrator.arithmetic_capabilities", return_value=capabilities):
                DeviceRun._require_extended80(device, ["runner"])
            return audit["capability_check"]

        self.assertEqual(verify([profile, profile], "sparse_lu"), "passed")
        with self.assertRaisesRegex(RunError, "reports mixed precision"):
            verify([profile, None])
        with self.assertRaisesRegex(RunError, "unsupported for end-to-end extended80"):
            verify([profile], "pardiso_mkl")

    def test_extended80_stage_handoff_requires_archive_identity_before_publication(self):
        literal = "1.000000000000000000867361737988403547205962240695953369140625"
        text = self.cmd.read_text().replace("Voltage=0", "Voltage=1", 1)
        self.cmd.write_text(text.replace("Solve {", "Math { ExtendedPrecision(80) } Solve {", 1))
        runner = self.root / "future_extended.py"
        caps = {"arithmetic_precision": "extended80", "radix": 2, "significand_bits": 64,
                "max_exponent": 16384, "scope": "end_to_end",
                "end_to_end_linear_backends": ["sparselu_extended80"],
                "end_to_end_input_consumers":
                    ["mesh", "doping", "materials", "temperature", "contacts", "sweep", "state_archive"]}
        runner.write_text(f'''
import csv, hashlib, json, os, runpy, sys
from pathlib import Path
if sys.argv[1:] == ["--arithmetic-capabilities"]:
    print({json.dumps(caps)!r})
    raise SystemExit(0)
if sys.argv[1:] == ["--verify-extended80-stage-state"]:
    request = json.load(sys.stdin)
    assert request["device_voltage_V"] == {literal!r}
    assert request["supply_voltage_V"] == {literal!r}
    if os.environ.get("EXTENDED_STATE_MODE") == "diagnostic_in_file":
        print("Archive has a diagnostic role", file=sys.stderr)
        raise SystemExit(2)
    print(json.dumps({{"verified": True, "arithmetic_precision": "extended80"}}))
    raise SystemExit(0)
code = runpy.run_path({str(FAKE)!r})["main"]()
deck = Path(sys.argv[sys.argv.index("--config") + 1])
config = json.loads(deck.read_text())
archive = Path(config["sweep"]["write_state_file"])
csv_name = Path(config["output_csv"])
with csv_name.open() as stream:
    count = len(list(csv.DictReader(stream)))
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
mode = os.environ.get("EXTENDED_STATE_MODE")
record = {{"schema": "vela.extended80-stage-state.v1",
           "role": "diagnostic" if mode == "diagnostic" else "accepted",
           "archive": archive.name, "accepted_points": count, "deck_sha256": sha(deck),
           "node_count": 4, "mesh_sha256": "a"*64, "input_sha256": "b"*64,
           "csv_sha256": sha(csv_name),
           "archive_sha256": "0" * 64 if mode == "wrong_archive" else sha(archive),
           "voltages_V": {{"anode": {literal!r}, "cathode": "0"}},
           "outer_voltage_V": {literal!r},
           "currents_A_per_um": {{"anode": "1e-7", "cathode": "-1e-7"}}}}
print(json.dumps({{"config": deck.name, "arithmetic_precision": "extended80",
                  "accepted_extended80_state": record}}))
raise SystemExit(code)
''', encoding="utf-8")
        environment = {"VELA_EXAMPLE_RUNNER_EXTENDED80": str(runner), "VELA_LINEAR_SOLVER": ""}
        for invalid in ("diagnostic", "wrong_archive", "diagnostic_in_file"):
            with self.subTest(invalid=invalid):
                done = self.call(str(self.cmd), "-i", env=environment | {"EXTENDED_STATE_MODE": invalid})
                self.assertNotEqual(done.returncode, 0)
                self.assertIn("Cannot verify accepted extended80 stage state", done.stderr)
                self.assertFalse((self.root / "current_des.plt").exists())
        done = self.call(str(self.cmd), "-i", env=environment)
        self.assert_exit(0, done)
        audit = json.loads((self.work / "run_manifest.json").read_text())
        self.assertEqual(audit["arithmetic"]["capability_check"], "passed")
        stage = audit["stages"][0]
        self.assertTrue(stage["goal_reached"])
        self.assertEqual(stage["accepted_extended80_state"]["voltages_V"]["anode"], literal)
        self.assertTrue((self.root / "current_des.plt").exists())

    def test_secant_replacement_rejected_before_resume(self):
        from vela_sdevice.orchestrator.checkpoints import file_sha256, verify_secant
        from vela_sdevice.orchestrator.support import RunError
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            name = "mid.secant.h5"
            (work / name).write_bytes(b"accepted")
            stages = [{"checkpoint": {"secant": name, "secant_sha256": file_sha256(work / name)}}]
            verify_secant(work, name, stages)
            (work / name).write_bytes(b"replaced")
            with self.assertRaises(RunError):
                verify_secant(work, name, stages)

    def test_checkpoint_replacement_rejected_before_load(self):
        from vela_sdevice.orchestrator.checkpoints import accepted_checkpoint, verify_parent
        from vela_sdevice.orchestrator.support import RunError

        state = self.root / "equilibrium.h5"
        state.write_bytes(b"accepted state")
        completed = [{"index": 0, "checkpoint": accepted_checkpoint(self.root, {"output_state": state.name}, None)},
                     {"index": 1, "checkpoint": {"archive": "other.h5"}}]
        verify_parent(self.root, 0, state.name, completed)
        state.write_bytes(b"rejected trial")
        with self.assertRaisesRegex(RunError, "changed after acceptance"):
            verify_parent(self.root, 0, state.name, completed)
        state.unlink()
        with self.assertRaisesRegex(RunError, "Cannot restore"):
            verify_parent(self.root, 0, state.name, completed)

    def test_strict_load_checks_the_named_parent_before_starting_runner(self):
        from hashlib import sha256
        from vela_sdevice.orchestrator import DeviceRun
        from vela_sdevice.orchestrator.extended_stage import AcceptedExtendedStage
        from vela_sdevice.orchestrator.support import RunError

        device = DeviceRun.__new__(DeviceRun)
        device.work = self.root
        saved, latest = "saved.h5", "latest.h5"
        checkpoint = self.root / saved
        checkpoint.write_bytes(b"the accepted state")
        device.result = SimpleNamespace(
            stage_plan={"stages": [{"index": 0, "output_state": saved},
                                   {"index": 1, "output_state": latest},
                                   {"index": 2, "input_state": saved}]},
            input_stages={1: 0, 2: 0},
            decks=[{}, {}, {"solver": {"require_end_to_end_precision": True}}],
        )
        parent = AcceptedExtendedStage(
            {"archive": saved, "archive_sha256": sha256(checkpoint.read_bytes()).hexdigest()},
            {}, None, {},
        )
        device.extended_states = {1: parent}
        with self.assertRaisesRegex(RunError, "missing verified accepted parent"):
            device._execute(2, ["runner"])
        device.extended_states[0] = parent
        checkpoint.write_bytes(b"replaced contents")
        with self.assertRaisesRegex(RunError, "parent archive changed after acceptance"):
            device._execute(2, ["runner"])

    def test_arithmetic_input_keeps_original_numeric_tokens(self):
        from vela_sdevice.cmd_parser import parse_cmd_file
        from vela_sdevice.orchestrator.arithmetic_input import collect_input

        literal = "1.000000000000000000867361737988403547205962240695953369140625"
        temperature = "300.0000000000000002220446049250313080847263336181640625"
        source = self.cmd.read_text().replace("Voltage=0", f"Voltage={literal}", 1)
        self.cmd.write_text(source.replace("Solve {", f"Physics {{Temperature={temperature}}} Solve {{", 1))
        par = self.root / "models.par"
        par.write_text(par.read_text().replace("4.05", literal, 1))
        grd = self.root / "mesh.grd"
        head, vertices, tail = grd.read_text().partition("Vertices (")
        self.assertTrue(vertices)
        grd.write_text(head + vertices + tail.replace("1.000000000000000e+00", literal, 1))
        dat = self.root / "mesh.dat"
        dat.write_text(dat.read_text().replace("1.000000000000000e+15", literal, 1))
        sidecar = self.cmd.with_suffix(".vela.json")
        sidecar.write_text('{"~field/":' + literal + ', "description":"' + literal + '"}')
        captures = {}
        ir = parse_cmd_file(self.cmd, arithmetic_input=captures)
        result = collect_input(self.cmd, captures, par, grd, sidecar, "sentaurus_u2022_12")
        self.assertTrue(ir["verdict"]["accepted"])
        self.assertEqual(result["temperature_K"], temperature)
        self.assertEqual(ir["electrodes"][0]["voltage_V"], 1.0)
        self.assertEqual(result["sources"]["sidecar"]["numbers"], {"/~0field~1": literal})
        for role in ("cmd", "par", "grd", "dat"):
            with self.subTest(role=role):
                self.assertIn(literal, result["sources"][role]["numbers"].values())

    def test_tdr_arithmetic_input_labels_binary64_csv(self):
        from vela_sdevice.orchestrator.arithmetic_input import collect_tdr_export
        tdr = self.root / "sample.tdr"
        tdr.write_bytes(b"bound native input")
        (self.root / "nodes.csv").write_text("id,x_um,y_um\n0,0.10000000000000001,0\n")
        (self.root / "doping.csv").write_text("node_id,donors_cm3,acceptors_cm3\n0,1e15,0\n")
        sources = collect_tdr_export(tdr, self.root)
        self.assertEqual(sources["tdr_coordinates"]["numbers"]["0/x_um"], "0.10000000000000001")
        self.assertEqual(sources["tdr_coordinates"]["number_encoding"], "binary64_roundtrip")
        self.assertEqual(sources["tdr_doping"]["original_tdr_sha256"],
                         sources["tdr_coordinates"]["original_tdr_sha256"])

    def test_doping_declaration_and_explicit_net_recompute_reach_mesh_import(self):
        original = self.cmd.read_text()
        source = original.replace('Grid="mesh.grd"', 'Grid="mesh.grd" Doping="mesh.dat"')
        self.cmd.write_text(source.replace("Solve {", "Math {ComputeDopingConcentration} Solve {", 1))
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        self.assertTrue(manifest["doping"]["compute_net"])
        self.assertEqual(manifest["doping"]["regions"]["R.Si"]["mode"], "species")
        self.cmd.write_text(source.replace('Doping="mesh.dat"', 'Doping="different.tdr"'))
        self.assert_exit(4, self.call(str(self.cmd), "--check"))
        failure = json.loads((self.work / "fail_report.json").read_text())
        self.assertIn("separate mesh input", failure["message"])

    def test_slot_arithmetic_input_reads_bound_files_and_stage_lexemes(self):
        from hashlib import sha256
        from vela_sdevice.orchestrator.arithmetic_input import collect_slot_input
        from vela_sdevice.orchestrator.support import RunError

        literal = "1.000000000000000000867361737988403547205962240695953369140625"
        files = {
            "mesh": self.root / "mesh.json",
            "doping": self.root / "doping.csv",
            "deck": self.root / "reference.json",
        }
        files["mesh"].write_text('{"nodes":[{"id":0,"x":' + literal + ',"y":0}]}')
        files["doping"].write_text(f"node_id,donors_cm3,acceptors_cm3\n0,{literal},0\n")
        files["deck"].write_text('{"solver":{"mobility":{"electron_field_beta":' + literal + '}}}')
        material = self.root / "materials.json"
        material.write_text('{"materials":[{"name":"Si","ni":1,"decimal_semiconductor":{"temperature_K":"300"}},'
                            '{"name":"PolySilicon","ni":2}]}')
        stage = self.root / "simulation_stage00.json"
        stage.write_text(json.dumps({"decimal_stage_controls": {"sweep": {"vtk_bias_points": ["1", literal]}}}))
        binding = {"inputs": {key: {"sha256": sha256(path.read_bytes()).hexdigest()} for key, path in files.items()},
                   "decimal_material": {"staged_sha256": sha256(material.read_bytes()).hexdigest()}}
        sources, materials = collect_slot_input(self.root, binding, files["deck"], [stage])
        self.assertEqual(sources["slot_bound_coordinates"]["numbers"]["0/x"], literal)
        self.assertEqual(sources["slot_bound_doping"]["numbers"]["0/donors_cm3"], literal)
        self.assertEqual(sources["slot_reference_deck"]["numbers"]["/solver/mobility/electron_field_beta"], literal)
        self.assertEqual(sources[stage.stem]["numbers"]["/sweep/vtk_bias_points/1"], literal)
        self.assertEqual(materials, {"Si": {"temperature_K": "300"}})
        self.assertIn("/materials/1/ni", sources["slot_staged_materials"]["numbers"])
        files["doping"].write_text("node_id,donors_cm3,acceptors_cm3\n0,1,0\n")
        with self.assertRaisesRegex(RunError, "SLOT doping differs"):
            collect_slot_input(self.root, binding, files["deck"], [stage])

    def test_ok_outputs_log_and_manifest(self):
        done = self.call()
        self.assert_exit(0, done)
        self.assertEqual(done.stdout.count(" V accepted"), 4)
        log = (self.root / "run_des.log").read_text()
        for section in ("[HEADER]", "[CMD]", "[DECISION]", "[STAGE]", "[SUMMARY]"):
            self.assertIn(section, log)
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        self.assertTrue(all(s["goal_reached"] for s in manifest["stages"]))
        names, rows = read_plt_document((self.root / "current_des.plt").read_text())
        self.assertEqual(names, ["anode", "cathode"])
        self.assertEqual(rows[-1]["cathode"]["total_current_A_per_um"], -1e-7)
        self.assertTrue((self.root / "final_des.vtu").is_file())
        pvd = ET.parse(self.root / "final_des.pvd")
        for dataset in pvd.findall(".//DataSet"):
            self.assertTrue((self.root / dataset.attrib["file"]).is_file())
        self.assertFalse((self.work / ".lock").exists())

    def test_check_and_initial_only(self):
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        self.assertEqual(self.calls(), [])
        self.assertTrue(json.loads((self.work / "run_manifest.json").read_text())["check_only"])
        checked = json.loads((self.work / "mesh_qualification.json").read_text())["qualification"]["electrodes_checked"]
        self.assertEqual([entry["matched"] for entry in checked], [True, True])
        self.assert_exit(0, self.call(str(self.cmd), "-i"))
        self.assertEqual(len(self.calls()), 1)
        self.assertTrue((self.root / "final_des.vtu").exists())

    def test_solver_selection_after_profile_qualification(self):
        from copy import deepcopy
        from vela_sdevice.__main__ import main

        def qualify(ir, cmd, profile):
            self.assertEqual(ir["verdict"]["fatal_ids"], ["E106"])
            bound = deepcopy(ir)
            bound["errors"] = []
            bound["verdict"] = {"accepted": True, "exit_code": 0, "fatal_ids": []}
            return bound, {}, {}

        # Isolate the qualification boundary. Stop at the next file gate so
        # this test never presents a synthetic profile to the physical solver.
        original = self.cmd.read_text().replace("mesh.grd", "missing.grd")
        config = self.root / "slot.json"
        config.write_text(json.dumps({"schema": "vela.sdevice_sidecar.v1", "slot_ialmob": {
            "dfise_grid": "mesh.grd", "reference_deck": "ref.json", "parameter_sha256": "0" * 64}}))
        for method, expected in (("Pardiso", "E302"), ("Blocked", "E407")):
            with self.subTest(method=method), patch("vela_sdevice.orchestrator.bind_slot_stage_inputs",
                                                   side_effect=qualify) as binder:
                self.cmd.write_text("Physics { Mobility(Enormal(IALMob)) }\n"
                                    f"Math {{ Method={method} }}\n" + original)
                code = main(["device", str(self.cmd), "--check", "--vela-config", str(config),
                             "--linear-solver", "cmd"])
                binder.assert_called_once()
                self.assertEqual(code, int(expected[1]))
                self.assertIn(expected, (self.work / "fail_report.json").read_text())
                run = json.loads((self.work / "run_manifest.json").read_bytes())
                self.assertEqual(run["stages"], [])
                if method == "Pardiso":
                    self.assertEqual(run["linear_solver"]["backend"], "pardiso_mkl")
                    self.assertNotIn("W102", [w["id"] for w in run["input_warnings"]])

    def test_explicit_solver_requires_runner_evidence(self):
        # The legacy fake runner succeeds but has no linear solve trace.
        self.cmd.write_text("Math { Method=Pardiso PrintLinearSolver }\n" + self.cmd.read_text())
        result = self.call(str(self.cmd), "--linear-solver", "cmd", env={"VELA_LINEAR_SOLVER": "sparselu"})
        self.assert_exit(5, result)
        self.assertIn("E503", result.stderr)
        run = json.loads((self.work / "run_manifest.json").read_bytes())
        self.assertEqual(run["linear_solver"]["backend"], "pardiso_mkl")
        self.assertEqual(run["stages"][0]["linear_solve_trace"]["status"], "unreported")
        self.assertTrue(all(row["status"] == "limited" for row in run["math_keywords"]))

    def test_solver_threads_precedence_and_opt_in_stage_timing(self):
        self.cmd.write_text("Math { NumberOfThreads=3 NumberOfSolverThreads=4 WallClock }\n"
                            + self.cmd.read_text())
        for args, override, expected, origin in (([], "", "4", "cmd"),
                (["--threads", "3"], "", "2", "cli_cap"), ([], "1", "1", "environment")):
            with self.subTest(origin=origin):
                self.count.unlink(missing_ok=True)
                self.assert_exit(0, self.call(str(self.cmd), *args, env={"VELA_LINEAR_THREADS": override}))
                self.assertTrue(self.calls())
                for call in self.calls():
                    self.assertEqual((call["threads"], call["solver_threads"]), ("3", expected))
                manifest = json.loads((self.work / "run_manifest.json").read_bytes())
                self.assertEqual(manifest["solver_threads"]["source"], origin)
                rows = {r["control"]: r for r in manifest["math_keywords"]}
                self.assertEqual(rows["numberofthreads"]["effective"], 3)
                self.assertEqual(rows["numberofsolverthreads"]["effective"], expected)
                self.assertEqual(rows["numberofsolverthreads"]["origin"], origin)
                self.assertEqual(rows["wallclock"]["status"], "observed")
                self.assertTrue(all(row["wall_time_s"] > 0 for row in manifest["stages"]))
        self.cmd.write_text(self.cmd.read_text().replace("WallClock", "-WallClock"))
        self.assert_exit(0, self.call())
        manifest = json.loads((self.work / "run_manifest.json").read_bytes())
        self.assertTrue(all("wall_time_s" not in row for row in manifest["stages"]))

    def test_final_math_report_and_failure_link(self):
        self.cmd.write_text(self.cmd.read_text() +
                            "\nMath { NumberOfThreads=3 Digits=6 RHSMin=1e-12 Extrapolate }")
        self.assert_exit(0, self.call(str(self.cmd), "--check", "--threads", "1",
                                      "--diagnostic", "newton-history"))
        run = json.loads((self.work / "run_manifest.json").read_text())
        trace = json.loads((self.work / run["math_resolution"]).read_text())
        self.assertEqual(trace["threads"], 1)
        self.assertIn(("numberofthreads", "overridden", 1),
                      [(r["control"], r["status"], r.get("effective")) for r in run["math_keywords"]])
        self.assertEqual(trace["math"]["number_of_threads"], 3)
        self.assertEqual(trace["source"][-1]["keyword"], "Extrapolate")
        for row in trace["stages"]:
            deck = json.loads((self.work / row["deck"]).read_text())
            self.assertTrue(deck["sweep"]["diagnostics"]["newton_history"]["enabled"])
            self.assertEqual(row["solver"]["method"], deck["solver"]["method"])
        self.assertEqual(trace["stages"][-1]["predictor"]["mode"], "linear")
        self.assert_exit(5, self.call(mode="fail"))
        report = json.loads((self.work / "fail_report.json").read_text())
        self.assertEqual(report["math_resolution"], run["math_resolution"])
        self.assertEqual(report["physics_resolution"], run["physics_resolution"])
        self.assertEqual(report["deck"], trace["stages"][0]["deck"])
        self.assertNotIn("newton_attempt", report)

        bindings = ("sti_ialmob_binding.json", "slot_ialmob_binding.json")
        for name in bindings:
            (self.work / name).write_text("{}")
        self.cmd.write_text("Invalid {")
        self.assertNotEqual(self.call(str(self.cmd), "--check").returncode, 0)
        for name in (run["physics_resolution"], *bindings):
            self.assertFalse((self.work / name).exists())

    def test_newton_failure_context_uses_current_matching_rows_only(self):
        from vela_sdevice.orchestrator.newton_report import attempt_summary, history_stamp
        stage = {"csv": "stage03.csv"}
        deck = {"sweep": {"diagnostics": {"newton_history": {"enabled": True}}}}
        a = self.root / "stage03_newton_attempts.csv"
        i = self.root / "stage03_newton_iterations.csv"
        a.write_text("run_id,segment_id,attempt_id,reason\nr,4,7,old\n")
        previous = history_stamp(self.root, stage, deck)
        self.assertIsNone(attempt_summary(self.root, stage, deck, previous))
        a.write_text("run_id,segment_id,attempt_id,reason\nr,4,7,old\nr,4,8,step_rejected\n")
        i.write_text("run_id,segment_id,attempt_id,iteration,raw_update_norm,top_psi_node\n"
                     "r,4,8,3,0.001,21\nr,5,8,9,0.9,99\n")
        row = attempt_summary(self.root, stage, deck, previous)
        self.assertEqual(row["reason"], "step_rejected")
        self.assertEqual(row["last_iteration"]["top_psi_node"], "21")
        self.assertEqual(row["last_iteration"]["raw_update_norm"], "0.001")
        previous = history_stamp(self.root, stage, deck)
        a.write_text("run_id,segment_id,attempt_id,reason\nr,4,8,interrupted\n")
        self.assertNotIn("last_iteration", attempt_summary(self.root, stage, deck, previous))
        i.write_text("run_id,segment_id,attempt_id,iteration,event,raw_update_norm,top_psi_node\n"
                     "r,4,8,1,compensated_population,0,0\n")
        last = attempt_summary(self.root, stage, deck, previous)["last_iteration"]
        self.assertEqual(last, {"iteration": "1", "event": "compensated_population"})

    def test_check_records_input_byte_identity_and_cli_arguments(self):
        path = self.root / "numerics.json"
        path.write_bytes(b'{ "schema": "vela.sdevice_sidecar.v1" }\r\n')
        arguments = [str(self.cmd), "--check", "--threads", "1", "--vela-config", str(path)]
        self.assert_exit(0, self.call(*arguments))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        self.assertEqual(manifest["arguments"], ["device", *arguments])
        self.assertEqual(manifest["physical_constants_profile"], "sentaurus_u2022_12")
        for key, expected in (
                ("cmd", self.cmd), ("grid", self.root / "mesh.grd"),
                ("grid_data", self.root / "mesh.dat"), ("parameter", self.root / "models.par")):
            source = manifest["input_files"][key]
            self.assertEqual(source["path"], expected.name)
            self.assertEqual(source["sha256"], hashlib.sha256(expected.read_bytes()).hexdigest())

        self.assertEqual(manifest["configuration"]["source_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertEqual(Path(manifest["configuration"]["path"]), path)
        plan = json.loads((self.work / "stage_plan.json").read_text())
        self.assertEqual(manifest["configuration"], plan["inputs"]["configuration"])

    def test_explicit_snapshots_select_existing_bias_points(self):
        self.assert_exit(0, self.call(str(self.cmd), "--check", "--field-snapshot", "0:",
                                      "--field-snapshot", "1:1"))
        decks = [json.loads((self.work / f"simulation_stage{index:02d}.json").read_text())
                 for index in (0, 1)]
        self.assertEqual([deck["sweep"]["vtk_bias_points"] for deck in decks], [[], [1.0]])
        self.assert_exit(4, self.call(str(self.cmd), "--check", "--field-snapshot", "1:0.5",
                                      "--field-snapshot", "01:1"))

    def test_bvmethods_cmd_default_constants_and_explicit_override(self):
        text = self.cmd.read_text().replace('{Name="anode" Voltage=0}', '{Name="anode" Voltage=0 Resistor=1e7}')
        text = text.replace("Solve {", """
            Physics { EffectiveIntrinsicDensity(OldSlotboom) Fermi
              Mobility(DopingDep HighFieldSaturation(GradQuasiFermi) Enormal)
              Recombination(SRH(DopingDep) Avalanche(GradQuasiFermi)) }
            Plot { Potential eDensity hDensity SpaceCharge Doping }
            Math { Extrapolate AvalDerivatives Iterations=20 }
            Solve {""")
        self.cmd.write_text(text)

        for args, expected in (
            ([], "sentaurus_u2022_12"),
            (["--physical-constants-profile", "codata2018"], "codata2018"),
        ):
            with self.subTest(constants=expected):
                self.assert_exit(0, self.call(str(self.cmd), "--check", "--allow-lossy",
                                                   "--numerics-profile", "bvmethods-method-v1", *args))
                old = {p.name: p.read_bytes() for p in self.work.glob("simulation_stage*.json")}
                self.assertTrue(old)
                self.assert_exit(0, self.call(str(self.cmd), "--check", "--allow-lossy",
                                               "--coupled-operator", "tri3_qf", "--basic-state-plot",
                                               "--diagnostic", "solver-history", *args))
                self.assertEqual(old, {p.name: p.read_bytes() for p in self.work.glob("simulation_stage*.json")})
                report = json.loads((self.work / "materials_report.json").read_text())
                deck = json.loads((self.work / "simulation_stage01.json").read_text())
                self.assertEqual(report.get("physical_constants_profile", "codata2018"), expected)
                self.assertEqual(deck.get("physical_constants_profile", "codata2018"), expected)
                self.assertEqual(deck["sweep"]["external_circuit"]["max_iterations"], 20)
        self.assertEqual(self.calls(), [])

    def test_explicit_plot_names_cannot_be_overwritten_by_default_series(self):
        self.cmd.write_text(self.cmd.read_text().replace('Coupled {Poisson Electron Hole}}',
            'Coupled {Poisson Electron Hole} Plot(FilePrefix="final" Time=(0;0.5;1)) }', 1))
        self.assert_exit(0, self.call())
        for index, t in enumerate((0., .5, 1.)):
            metadata = vtu_metadata(self.root / f"final_{index:04d}_des.vtu")
            self.assertEqual(metadata["Stage"], 1)
            self.assertEqual(metadata["t"], t)
        self.assertEqual(len(list(self.root.glob("final_????_des.vtu"))), 7)

    def test_cli_identity_usage_parameters_and_filename_resolution(self):
        for option in ("-h", "-v", "-P"):
            self.assert_exit(0, self.call(option))
        self.assertEqual((self.root / "models.par").read_bytes(), default_models_par_path().read_bytes())
        self.assert_exit(0, self.call(str(self.cmd.with_suffix("")), "--check"))
        self.assert_exit(0, self.call(str(self.root / "device"), "--check"))
        for args in (("-d",), (str(self.cmd), "--threads", "0"), ()):
            command = [sys.executable, "-m", "vela_sdevice", "device", *args]
            done = subprocess.run(command, cwd=self.root, env=self.env, capture_output=True, text=True)
            self.assert_exit(2, done)

    def test_input_failures_exit_1_and_3(self):
        self.cmd.write_text(self.cmd.read_text() + "\n#include \"other.cmd\"\n")
        self.assert_exit(1, self.call())
        self.assertEqual(json.loads((self.work / "fail_report.json").read_text())["exit_code"], 1)
        inputs(self.root)
        (self.root / "mesh.grd").unlink()
        self.assert_exit(3, self.call())
        self.assert_exit(3, self.call(str(self.root / "missing.cmd")))

    def test_reserved_debug_export_fails_before_any_side_effects(self):
        before = {p.name: p.read_bytes() for p in self.root.iterdir() if p.is_file()}
        for args in (("-d",), (str(self.cmd), "-d"), ("missing.cmd", "-d"),
                     ("-d", "--check"), ("-d", "-P"), ("-d", "-v")):
            with self.subTest(args=args):
                done = self.call(*args)
                self.assert_exit(2, done)
                self.assertIn("E202: -d", done.stderr)
                self.assertIn("not implemented yet", done.stderr)
                self.assertEqual(done.stdout, "")
                self.assertEqual(self.calls(), [])
                self.assertFalse(self.work.exists())
                self.assertEqual(set(p.name for p in self.root.iterdir()), set(before))
                self.assertEqual({p.name: p.read_bytes() for p in self.root.iterdir()}, before)
        help_output = self.call("-h")
        self.assert_exit(0, help_output)
        self.assertIn("not implemented", help_output.stdout)

    def test_all_reserved_options_report_without_starting_or_writing(self):
        from vela_sdevice.__main__ import RESERVED_OPTIONS
        before = {p.name: p.read_bytes() for p in self.root.iterdir() if p.is_file()}
        cases = [(flag,) for flag in RESERVED_OPTIONS]
        cases += [("-P:Silicon",), ("-L:Silicon/Oxide",), ("-P:AlGaAs:0.3",),
                  ("--max_threads=4",), ("-ver", "T-2022.03"),
                  ("-rel", "T-2022.03-SP2"), ("-P", str(self.cmd))]
        for args in cases:
            with self.subTest(args=args):
                done = self.call(*args)
                self.assert_exit(2, done)
                self.assertIn("not implemented yet", done.stderr)
                self.assertIn("No simulation was started", done.stderr)
                self.assertEqual(done.stdout, "")
                self.assertEqual(set(p.name for p in self.root.iterdir()), set(before))
                self.assertEqual({p.name: p.read_bytes() for p in self.root.iterdir()}, before)

    def test_sd_sim_direct_zipapp_interface(self):
        archive = build_archive(self.root / "direct.pyz")
        for args, code, text in ((("-h",), 0, "usage: sd-sim"),
                                 (("-v",), 0, "Vela"),
                                 (("-d",), 2, "not implemented yet"),
                                 (("-P:Silicon",), 2, "not implemented yet"),
                                 (("--not-a-real-option",), 2, "E202"),
                                 ((str(self.cmd), "--check"), 0, ""),
                                 ((str(self.cmd),), 0, "")):
            with self.subTest(args=args):
                done = subprocess.run([sys.executable, "-I", "-S", str(archive), "sd-sim", *args],
                                      cwd=self.root, env=self.env, capture_output=True,
                                      text=True, encoding="utf-8", timeout=30)
                self.assert_exit(code, done)
                self.assertIn(text, done.stdout + done.stderr)

    def test_sidecar_and_runner_rejection_exit_4(self):
        adjacent = self.cmd.with_suffix(".vela.json")
        adjacent.write_text('{"schema":"vela.sdevice_sidecar.v1","contacts":[]}')
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        self.assert_exit(4, self.call(str(self.cmd), "--vela-config", str(adjacent)))
        self.assertEqual(self.calls(), [])
        self.assert_exit(4, self.call(mode="reject"))
        report = json.loads((self.work / "fail_report.json").read_text())
        self.assertIn("deck rejected", report["details"]["stderr"])

    def test_stage_log_profile_and_verbose_precedence(self):
        for profile, verbose in (("minimal", False), ("default", False), ("debug", False), ("minimal", True)):
            with self.subTest(profile=profile, verbose=verbose):
                self.count.unlink(missing_ok=True)
                config = self.root / "numerics.json"
                config.write_text(json.dumps({
                    "schema": "vela.sdevice_sidecar.v1", "apply_to": [1],
                    "runtime_log": {"profile": profile}}))
                self.assert_exit(0, self.call(str(self.cmd), "--vela-config", str(config), *(["--verbose"] if verbose else [])))
                calls = self.calls()
                self.assertEqual([c["log_profile"] for c in calls],
                                 ["debug", "debug"] if verbose else ["default", profile])
                self.assertTrue(all(c["deck"]["runtime_log"]["append"] for c in calls))
                self.assertEqual(calls[1]["deck"]["runtime_log"]["profile"], profile)

    def test_nonlinear_junction_is_invariant_to_contact_and_region_aliases(self):
        import csv
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        results = []
        for folder, aliases in (("original", {}), ("renamed", {
                "anode": "port_a", "cathode": "port_b", "left": "zone_a", "right": "zone_b"})):
            root = self.root / folder
            root.mkdir()
            cmd = nonlinear_junction(root)
            if aliases:
                cmd = cmd.rename(root / "unrelated.cmd")
                for path in (cmd, root / "mesh.grd", root / "mesh.dat", root / "models.par"):
                    data = path.read_text()
                    for old, new in aliases.items():
                        data = data.replace(f'"{old}"', f'"{new}"')
                    path.write_text(data)
            self.assert_exit(0, self.call(str(cmd), "--keep-intermediate", "--threads", "1",
                                         env={"VELA_EXAMPLE_RUNNER": runner, "VELA_LINEAR_SOLVER": "sparselu"}))
            work = root / (cmd.stem + "_vela")
            curve = []
            for stage in json.loads((work / "stage_plan.json").read_text())["stages"]:
                with (work / stage["csv"]).open() as stream:
                    curve.extend(tuple(float(row[k]) for k in ("bias_V", "current_total_A_per_um", "newton_iterations"))
                                 for row in csv.DictReader(stream) if row["converged"] == "1")
            self.assertEqual(curve[-1][0], 0.2)
            self.assertGreater(curve[-1][1], 0)
            doc = ET.parse(root / "final_des.vtu").getroot()
            fields = [read_numeric_array(doc.find(f'.//PointData/DataArray[@Name="{name}"]'), doc)
                      for name in ("ElectrostaticPotential", "eDensity", "hDensity")]
            self.assertTrue(all(len(values) == 82 for values in fields))
            results.append((curve, fields))
        self.assertEqual(*results)

    def test_final_plot_reads_array_descriptors_before_raw_appended_data(self):
        path = self.root / "raw.vtu"
        header = (b'<VTKFile><UnstructuredGrid><Piece><PointData>'
                  b'<DataArray Name="ElectricField" NumberOfComponents="3" format="appended" offset="0"/>'
                  b'</PointData><CellData><DataArray Name="Generation" format="appended" offset="16"/>'
                  b'</CellData></Piece></UnstructuredGrid><AppendedData encoding="raw">_')
        payload = b'\x0c\x00\x00\x00' + bytes(12) + b'\x04\x00\x00\x00\xff\x00<&'
        path.write_bytes(header + payload + b'</AppendedData>\n</VTKFile>')
        requests = [{"data_name": "ElectricField", "component": "vector"},
                    {"data_name": "Generation", "component": "element"},
                    {"data_name": "Generation", "component": "scalar"}]
        fields = resolve_plot_fields(path, requests)
        self.assertEqual([field["status"] for field in fields], ["written", "written", "unavailable"])

        for invalid in (b"<VTKFile><PointData></VTKFile>", header + payload):
            path.write_bytes(invalid)
            with self.assertRaisesRegex(OSError, "Invalid final VTU"):
                resolve_plot_fields(path, requests)

    def test_explicit_plot_skips_cell_unknown_and_inactive_quantum_fields(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        self.cmd.write_text("""Math { PlotExplicit }
Plot { Potential eDensity/Element hDensity/Typo eQuantumPotential }
""" + self.cmd.read_text().replace("Voltage=1", "Voltage=0.04"))
        self.assert_exit(0, self.call(env={"VELA_EXAMPLE_RUNNER": runner}))
        manifest = json.loads((self.work / "run_manifest.json").read_bytes())
        self.assertEqual([f["status"] for f in manifest["final_plot_fields"]],
                         ["written", "unavailable", "unknown", "unavailable"])
        grid = ET.parse(self.root / "final_des.vtu")
        self.assertEqual([a.get("Name") for a in grid.findall(".//PointData/DataArray")],
                         ["ElectrostaticPotential"])

    def test_current_plot_joins_original_point_after_rejection_and_handles_missing_frame(self):
        from vela_sdevice.orchestrator.outputs import OutputPublisher
        stage = {"csv": "stage00.csv", "current_file": "current_des.plt",
                 "electrode_voltages_start_V": {"a": 0.}, "electrode_voltages_goal_V": {"a": 1.},
                 "plt_write": [0., 1.], "vtu_write": {"series": [], "per_accepted_step": False,
                                                     "after_stage": []}}
        req = {"operation": "sample", "component": "scalar", "point_um": [0.25, 0.25],
               "data_name": "ElectrostaticPotential"}
        plan = {"stages": [stage], "electrodes": [{"name": "a"}],
                "outputs": {"plot_final_only": True, "final_vtu": "final.vtu", "pvd": "series.pvd"}}
        result = SimpleNamespace(stage_plan=plan, decks=[{"sweep": {"contact": "a"}}],
                                 _context={"ir": {"current_plot": {"entries": [{"request": req}]}}})
        (self.root / "mesh.json").write_text(json.dumps({
            "nodes": [{"x": x, "y": y} for x, y in [(0, 0), (1, 0), (0, 1)]],
            "triangles": [{"node_ids": [0, 1, 2]}]}))
        (self.root / stage["csv"]).write_text(
            "bias_V,current_total_A_per_um,converged\n0,1,1\n0.8,5,0\n0.5,2,1\n1,3,1\n")
        path = self.root / "stage00_0003.vtu"
        path.write_text("""<VTKFile><UnstructuredGrid><FieldData>
<DataArray type="Float64" Name="PointIndex">3</DataArray><DataArray type="Float64" Name="t">1</DataArray>
<DataArray type="String" Name="Unit:ElectrostaticPotential">86 0</DataArray></FieldData><Piece>
<Points><DataArray>0 0 0 1 0 0 0 1 0</DataArray></Points>
<PointData><DataArray Name="ElectrostaticPotential">0 4 8</DataArray></PointData>
</Piece></UnstructuredGrid></VTKFile>""")
        publisher = OutputPublisher(self.root, self.root, result)
        publisher.update(0, final=True)
        report = json.loads((self.root / "current_plot.json").read_text())
        self.assertEqual(report["unavailable"], 1)
        first, last = report["stages"][0]["samples"]
        self.assertEqual(first["values"], [{"status": "frame_unavailable"}])
        self.assertEqual((last["accepted_index"], last["point_index"]), (2, 3))
        self.assertEqual(last["values"], [{"status": "ok", "value": 3.0, "unit": "V"}])
        path.write_text(path.read_text().replace("1 0 0 0 1 0", "0 1 0 1 0 0"))
        with self.assertRaisesRegex(ValueError, "ordered mesh"):
            publisher.measurements.frame(path)

    def test_regional_current_plot_and_tdr_preserve_two_sides(self):
        from vela_sdevice.current_plot import Measurements
        from vela_sdevice.orchestrator.tdr import _snapshot
        vertices = [[0, 0], [2, 0], [0, 1], [2, 2]]
        mesh = {"nodes": [{"x": x, "y": y} for x, y in vertices],
                "triangles": [{"node_ids": [0, 1, 2]}, {"node_ids": [2, 3, 1]}],
                "regions": [{"id": i, "name": name, "material": "Si", "cell_ids": [i]}
                            for i, name in enumerate(["left", "right"])]}
        geometry = {"vertices": vertices, "regions": [
            {"index": 7-i, "type": 0, "name": r["name"], "triangles": [mesh["triangles"][i]["node_ids"]]}
            for i, r in enumerate(mesh["regions"])]}
        (self.root / "mesh.json").write_text(json.dumps(mesh))
        path = self.root / "regional.vtu"
        def field(i, value):
            key = f"RegionPoint:{i}:eLifetime"
            return (f'<DataArray type="String" Name="Unit:{key}">115 0</DataArray>'
                    f'<DataArray Name="{key}" NumberOfTuples="3">{value} {value} {value}</DataArray>')
        def write(fields):
            path.write_text('<VTKFile><UnstructuredGrid><FieldData>' + fields + '</FieldData><Piece>'
                '<Points><DataArray>0 0 0 2 0 0 0 1 0 2 2 0</DataArray></Points>'
                '<Cells><DataArray type="Int32" Name="connectivity">0 1 2 2 3 1</DataArray>'
                '<DataArray type="Int32" Name="offsets">3 6</DataArray>'
                '<DataArray type="UInt8" Name="types">5 5</DataArray></Cells>'
                '<CellData><DataArray type="Int32" Name="region_id">0 1</DataArray></CellData>'
                '</Piece></UnstructuredGrid></VTKFile>')
        def req(op, **options):
            return {"request": {"operation": op, "data_name": "eLifetime", "component": "scalar", **options}}
        entries = [req("average", scope="region", target="left"), req("average", scope="semiconductor"),
                   req("integrate", scope="all"), req("maximum", scope="all", coordinates=True),
                   req("sample", point_um=[1, 0.5]), req("sample", point_um=[1.75, 1.5])]
        model = Measurements(mesh, entries)
        write(field(0, 2e-9) + field(1, 8e-9))
        result = model.frame(path)
        self.assertEqual(resolve_plot_fields(path, [entries[0]["request"]])[0]["association"], "region_point")
        self.assertAlmostEqual(result[0]["value"] * 1e9, 2, places=13)
        self.assertAlmostEqual(result[1]["value"] * 1e9, 6)
        self.assertAlmostEqual(result[2]["value"] * 1e9, 18)
        self.assertEqual(result[2]["unit"], "(s)*um^2")
        self.assertEqual((result[3]["node_id"], result[3]["region_id"]), (1, 1))
        self.assertEqual(result[4]["status"], "ambiguous_interface")
        self.assertAlmostEqual(result[5]["value"] * 1e9, 8)
        def fields():
            return _snapshot(path, self.root, {}, imported_geometry=geometry)["fields"]
        self.assertEqual([(f["region"], f["unit"], f["values"]) for f in fields()],
                         [(7, "s", [2e-9]*3), (6, "s", [8e-9]*3)])
        path.write_text(path.read_text().replace("</FieldData>",
            '<DataArray type="String" Name="Unit:eLifetime">115 0</DataArray></FieldData>').replace(
            "<Piece>", '<Piece><PointData><DataArray Name="eLifetime">1 1 1 1</DataArray></PointData>'))
        self.assertEqual(len(fields()), 2)
        self.assertAlmostEqual(model.frame(path)[1]["value"] * 1e9, 6)
        write(field(0, 2e-9))
        self.assertEqual(model.frame(path)[1]["status"], "field_unavailable")
        self.assertEqual(len(fields()), 1)
        mesh["regions"][1]["material"] = "SiO2"
        self.assertAlmostEqual(Measurements(mesh, entries).frame(path)[1]["value"] * 1e9, 2, places=13)
        write(field(0, 2e-9) + field(0, 1e-9))
        with self.assertRaisesRegex(ValueError, "Conflicting regional"):
            model.frame(path)

    def test_trenchgate_measurements_require_matched_output_frames(self):
        from vela_sdevice.trenchgate_bv import publish_measurements
        req = {"request": dict(data_name="LatticeTemperature", operation="average",
                               scope="semiconductor", component="scalar")}
        result = SimpleNamespace(_context={"ir": {"current_plot": {"entries": [req]}}},
                                 stage_plan={"stages": []})
        run = SimpleNamespace(work=self.root, result=result, manifest={"stages": [{"accepted_points": 1}]})
        mesh = {"nodes": [{"x": x, "y": y} for x, y in [(0, 0), (2, 0), (0, 1)]],
                "triangles": [{"node_ids": [0, 1, 2]}],
                "regions": [{"id": 0, "name": "Si", "material": "Si", "cell_ids": [0]}]}
        (self.root / "mesh.json").write_text(json.dumps(mesh))
        (self.root / "out.csv").write_text("outer_voltage_V,converged\n3,1\n")
        path = self.root / "plot_000001.vtu"
        xml = ('<VTKFile><UnstructuredGrid><FieldData>'
               '<DataArray type="Float64" Name="PointIndex">0</DataArray>'
               '<DataArray type="Float64" Name="t">1</DataArray>'
               '<DataArray type="String" Name="Unit:LatticeTemperature">75 0</DataArray>'
               '</FieldData><Piece><Points><DataArray>0 0 0 2 0 0 0 1 0</DataArray></Points>'
               '<PointData><DataArray Name="LatticeTemperature">300 300 300</DataArray></PointData>'
               '</Piece></UnstructuredGrid></VTKFile>')
        path.write_text(xml)
        publish_measurements(run, 1, 1, 3)
        report = json.loads((self.root / run.manifest["current_plot"]).read_text())
        self.assertEqual(report["stages"][0]["samples"][0]["values"][0],
                         {"status": "ok", "unit": "K", "value": 300.0})
        index = json.loads((self.root / run.manifest["output_index"]).read_text())
        self.assertEqual(index["stages"][0]["curve"]["file"], "out.csv")
        path.write_text(xml.replace('Name="PointIndex">0', 'Name="PointIndex">1'))
        with self.assertRaisesRegex(ValueError, "Unmatched"):
            publish_measurements(run, 1, 1, 3)

    def test_current_plot_linear_fields_and_disjoint_regions(self):
        from vela_sdevice.current_plot import Measurements
        mesh = {"nodes": [{"x": x, "y": y} for x, y in [(0, 0), (2, 0), (0, 1), (2, 2)]],
                "triangles": [{"node_ids": [0, 1, 2]}, {"node_ids": [2, 3, 1]}],
                "regions": [{"name": "left", "material": "Si", "cell_ids": [0]},
                            {"name": "right", "material": "SiO2", "cell_ids": [1]}]}
        def measure(op, data, *, unit="V", vector=False, **args):
            req = dict(operation=op, component="vector" if vector else "scalar", **args)
            model = Measurements(mesh, [{"request": req}])
            return model.measure(req, model.weights[0], data, 3 if vector else 1, unit)
        field = [0, 2, 1, 4]  # x+y
        self.assertAlmostEqual(measure("sample", field, point_um=[0.5, 0.25])["value"], 0.75)
        self.assertEqual(measure("sample", field, point_um=[0, 2])["status"], "outside_mesh")
        self.assertEqual(measure("sample", [v for x in field for v in (x, -x, 0)], vector=True,
                                 point_um=[1, 0.5])["value"], [1.5, -1.5, 0])
        self.assertAlmostEqual(measure("average", field, scope="all")["value"], 17/9)
        self.assertAlmostEqual(measure("integrate", field, scope="region", target="right")["value"], 14/3)
        result = measure("integrate", [2e12]*4, unit="cm^-3*s^-1", scope="semiconductor")
        self.assertAlmostEqual(result["value"], 2)
        self.assertEqual(result["unit"], "1/(s*um)")
        peak = measure("maximum", field, scope="material", target="Silicon", coordinates=True)
        self.assertEqual((peak["value"], peak["point_um"]), (2, (2, 0)))
        self.assertEqual(measure("minimum", [1]*4, scope="all", coordinates=True)["node_id"], 0)
        self.assertEqual(measure("maximum", [float("nan")]*4, scope="all")["status"], "nonfinite_field")

    def test_spatial_current_plot_follows_plt_rows_with_real_runner(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        original = self.cmd.read_text()
        self.cmd.write_text("""Physics { Recombination(SRH) }
CurrentPlot { Doping(Integrate(Semiconductor)) Potential((0.2 0.3))
              ElectricField(Maximum(Semiconductor Coordinates)) ElectricField/Vector((0.5 0.5))
              eLifetime(Average(Semiconductor)) hLifetime(Minimum(Material="Silicon"))
              AvalancheGeneration(Integrate(Semiconductor)) Potential((2 3)) eTemperature((0 0)) }
""" + original.replace("Voltage=1", "Voltage=0.04").replace(
            "Hole}}", "Hole} CurrentPlot(Time=(Range=(0 1) Intervals=2)) }"))
        self.assert_exit(0, self.call(str(self.cmd), "--no-keep-intermediate", "--plot-final-only",
                                      "--vtu-binary", env={"VELA_EXAMPLE_RUNNER": runner}))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        index = json.loads((self.work / "output_index.json").read_text())
        output = self.work / manifest["current_plot"]
        report = json.loads(output.read_text())
        self.assertEqual(index["current_plot"], output.name)
        self.assertGreater(len(report["stages"]), 0)
        for stage in report["stages"]:
            curve = index["stages"][stage["stage"]]["curve"]
            self.assertEqual([s["accepted_index"] for s in stage["samples"]], curve["accepted_indices"])
            self.assertEqual([s["t"] for s in stage["samples"]], curve["t"])
            self.assertEqual(stage["first_row"], curve["first_row"])
        samples = report["stages"][-1]["samples"]
        self.assertGreaterEqual(len(samples), 2)
        for sample in samples:
            values = sample["values"]
            self.assertEqual([v["status"] for v in values], ["ok"]*7 + ["outside_mesh", "field_unavailable"])
            self.assertEqual(values[6]["unit"], "1/(s*um)")
            self.assertEqual(values[6]["value"], 0.)
            self.assertAlmostEqual(values[0]["value"], 1000)
            self.assertEqual(values[0]["unit"], "1/um")
            self.assertEqual(len(values[2]["point_um"]), 2)
            self.assertEqual(len(values[3]["value"]), 3)
            for v in values[4:6]:
                self.assertGreater(v["value"], 0)
                self.assertEqual(v["unit"], "s")
        self.assertIn("W202", (self.root / "run_des.log").read_text())
        self.cmd.write_text(original)
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        self.assertFalse(output.exists())

    def test_final_plot_reports_actual_arrays_and_isothermal_material_fields(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        self.cmd.write_text("""Physics { Temperature=320 }
Plot { Temperature IntrinsicDensity EffectiveIntrinsicDensity ElectricField/Vector
       eTemperature ProbeUnknown }
""" + self.cmd.read_text().replace("Voltage=1", "Voltage=0.04"))
        self.assert_exit(0, self.call(env={"VELA_EXAMPLE_RUNNER": runner}))
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        fields = manifest["final_plot_fields"]
        self.assertEqual([f["status"] for f in fields], ["written"] * 4 + ["unavailable", "unknown"])
        self.assertEqual(fields[0]["data_name"], "LatticeTemperature")
        root = ET.parse(self.root / "final_des.vtu").getroot()

        def values(name):
            return list(read_numeric_array(root.find(f'.//PointData/DataArray[@Name="{name}"]'), root))

        self.assertEqual(values("LatticeTemperature"), [320.0] * 4)
        # With no bandgap narrowing the projected intrinsic concentrations agree.
        intrinsic = values("IntrinsicDensity")
        self.assertEqual(intrinsic, values("EffectiveIntrinsicDensity"))
        self.assertTrue(all(1e9 < n < 1e12 for n in intrinsic))
        self.assertEqual(len(values("ElectricField")), 12)
        self.assertIsNone(root.find('.//PointData/DataArray[@Name="eTemperature"]'))

    def test_real_runner_stage_log_profile(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        for profile, verbose in (("minimal", False), ("debug", False), ("minimal", True)):
            with self.subTest(profile=profile, verbose=verbose):
                config = self.root / "numerics.json"
                config.write_text(json.dumps({
                    "schema": "vela.sdevice_sidecar.v1", "apply_to": [1],
                    "runtime_log": {"profile": profile}}))
                self.assert_exit(0, self.call(str(self.cmd), "--vela-config", str(config), *(["--verbose"] if verbose else []),
                                            env={"VELA_EXAMPLE_RUNNER": runner}))
                expected = ["debug", "debug"] if verbose else ["default", profile]
                for index, actual in enumerate(expected):
                    log = (self.work / f"stage{index:02d}_runner.log").read_text()
                    self.assertIn("profile: " + actual, log)
                manifest = json.loads((self.work / "run_manifest.json").read_text())
                self.assertTrue(all(stage["goal_reached"] for stage in manifest["stages"]))

    def test_solver_failure_exit_5(self):
        self.assert_exit(5, self.call(mode="fail"))
        self.assertEqual(json.loads((self.work / "fail_report.json").read_text())["message_id"], "E501")
        self.assert_exit(5, self.call(mode="crash"))

    def test_output_failure_exit_6(self):
        self.assert_exit(6, self.call(mode="bad_output"))
        self.assertFalse((self.work / ".lock").exists())

    def test_manifest_write_failure_releases_lock(self):
        self.work.mkdir()
        (self.work / "run_manifest.json").mkdir()
        done = self.call(str(self.cmd), "--check")
        self.assert_exit(6, done)
        self.assertNotIn("Traceback", done.stderr)
        self.assertEqual(json.loads((self.work / "fail_report.json").read_text())["exit_code"], 6)
        self.assertFalse((self.work / ".lock").exists())

    def test_live_lock_conflict_and_stale_lock_reclamation(self):
        self.work.mkdir()
        lock = self.work / ".lock"
        owner = {"pid": os.getpid(), "host": socket.gethostname(), "time": time.time(), "token": "owned"}
        lock.write_text(json.dumps(owner))
        self.assert_exit(7, self.call())
        self.assertEqual(json.loads(lock.read_text()), owner)
        owner["pid"] = 2147483647
        lock.write_text(json.dumps(owner))
        self.assert_exit(0, self.call())
        self.assertIn("W701", (self.root / "run_des.log").read_text())
        self.assertFalse(lock.exists())

    def test_partial_rebase_and_exit_on_failure(self):
        self.cmd = inputs(self.root, multistage=True)
        self.assert_exit(0, self.call(mode="partial"))
        self.assertEqual(self.calls()[-1]["deck"]["sweep"]["start"], .5)
        runtime = json.loads((self.work / "run_manifest.json").read_text())["stages"]
        self.assertFalse(runtime[1]["goal_reached"])
        self.assertTrue(runtime[2]["goal_reached"])
        self.count.unlink()
        self.assert_exit(5, self.call(str(self.cmd), "--exit-on-failure", mode="partial"))
        self.assertEqual(len(self.calls()), 2)

    def test_threads_quiet_binary_and_final_only(self):
        done = self.call(str(self.cmd), "-q", "--threads", "2", "--vtu-binary", "--plot-final-only", "--no-keep-intermediate")
        self.assert_exit(0, done)
        self.assertEqual(done.stdout, "")
        self.assertTrue(all(c["threads"] == "2" and c["hdf5_locking"] == "FALSE" for c in self.calls()))
        self.assertIn(b"\x00", (self.root / "final_des.vtu").read_bytes())
        self.assertEqual(len(list(self.root.glob("*.vtu"))), 1)
        self.assertEqual(vtu_metadata(self.root / "final_des.vtu")["Stage"], 1)
        self.assertFalse(list(self.work.glob("stage*.vtu")))

    def test_signal_retains_partial_plt_and_removes_lock_exit_8(self):
        env = dict(self.env, FAKE_RUNNER_MODE="hang")
        proc = subprocess.Popen([sys.executable, "-m", "vela_sdevice", "device", str(self.cmd)],
            cwd=self.root, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            creationflags=subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0)
        try:
            deadline = time.monotonic() + 10
            while not (self.root / "current_des.plt").exists() and time.monotonic() < deadline:
                time.sleep(.05)
            self.assertTrue((self.root / "current_des.plt").exists())
            try:
                os.kill(proc.pid, signal.CTRL_BREAK_EVENT if os.name == "nt" else signal.SIGTERM)
            except OSError as error:
                self.skipTest(f"CTRL_BREAK_EVENT unavailable in this console: {error}")
            stdout, stderr = proc.communicate(timeout=10)
            self.assertEqual(proc.returncode, 8, stdout + stderr)
            self.assertTrue(read_plt_document((self.root / "current_des.plt").read_text())[1])
            self.assertFalse((self.work / ".lock").exists())
        finally:
            if proc.poll() is None and self.calls():
                # A console without CTRL_BREAK support must not leave the hang
                # fixture running after the test is explicitly skipped.
                if os.name == "nt":
                    import ctypes
                    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
                    kernel.OpenProcess.restype = ctypes.c_void_p
                    kernel.TerminateProcess.argtypes = [ctypes.c_void_p, ctypes.c_uint]
                    kernel.CloseHandle.argtypes = [ctypes.c_void_p]
                    child = kernel.OpenProcess(1, False, self.calls()[-1]["pid"])
                    if child:
                        kernel.TerminateProcess(child, 1); kernel.CloseHandle(child)
                else:
                    os.kill(self.calls()[-1]["pid"], signal.SIGTERM)
            if proc.poll() is None:
                proc.terminate(); proc.wait(timeout=5)
            proc.stdout.close(); proc.stderr.close()

    def test_hermetic_zipapp_runs_version_defaults_and_check(self):
        archive = build_archive(self.root / "bin/vela_sdevice.pyz")
        env = dict(self.env, PYTHONPATH="")
        for args in (("-v",), ("-P",), (str(self.cmd), "--check"), (str(self.cmd),)):
            done = subprocess.run([sys.executable, "-I", "-S", str(archive), "device", *args], cwd=self.root,
                                  env=env, capture_output=True, text=True, encoding="utf-8", timeout=30)
            self.assert_exit(0, done)

    def test_zipapp_preserves_numbered_nonzero_exit_codes(self):
        archive = build_archive(self.root / "exit_codes.pyz")
        self.cmd.write_text(self.cmd.read_text() + '\nSystem {}\n')
        for arguments, expected, message in (([str(self.cmd),"--check"],1,"E105"),
                                            (["-d"],2,"not implemented yet"),
                                            (["--unsupported-option"],2,"E202"),
                                            (["missing_des.cmd"],3,"E305")):
            done = subprocess.run([sys.executable,"-I","-S",str(archive),"device",*arguments],cwd=self.root,
                env=self.env,capture_output=True,text=True,encoding="utf-8",timeout=30)
            self.assert_exit(expected,done)
            self.assertIn(message,done.stderr)

    def test_native_launcher_preserves_rejection_exit_code(self):
        launcher=os.environ.get("VELA_LAUNCHER")
        if not launcher or not Path(launcher).is_file():self.skipTest("VELA_LAUNCHER unavailable")
        self.cmd.write_text(self.cmd.read_text() + '\nSystem {}\n')
        env=dict(self.env,VELA_PYTHON=sys.executable);env.pop("VELA_SDEVICE_PYZ",None)
        done=subprocess.run([launcher,"device",str(self.cmd),"--check"],cwd=self.root,
            env=env,capture_output=True,text=True,encoding="utf-8",timeout=30)
        self.assert_exit(1,done);self.assertIn("E105",done.stderr)

    def test_real_runner_pn2d_fixture_in_unicode_directory(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        root = self.root / ("space " + chr(0x4e2d) + chr(0x6587))
        root.mkdir()
        cmd = inputs(root, fixture=True)
        # Full fixture voltages and Plot Time controls, on the synthetic mesh.
        launcher = os.environ.get("VELA_LAUNCHER")
        if launcher and Path(launcher).is_file():
            env = dict(self.env, VELA_EXAMPLE_RUNNER=runner, PYTHONPATH="", VELA_PYTHON=sys.executable)
            env.pop("VELA_SDEVICE_PYZ", None)
            done = subprocess.run([launcher, "device", str(cmd), "--allow-lossy", *self.runner_constants_args(runner)], cwd=root,
                env=env, capture_output=True, text=True, encoding="utf-8", timeout=30)
        else:
            done = self.call(str(cmd), "--allow-lossy", env={"VELA_EXAMPLE_RUNNER": runner})
        self.assert_exit(0, done)
        self.assertTrue(list(root.glob("*.log")))
        self.assertTrue(list(root.glob("*.plt")))
        self.assertTrue(list(root.glob("*.vtu")))
        self.assertTrue(list(root.glob("*.pvd")))
        self.assertFalse((root / "device_des_vela/.lock").exists())

    def test_current_time_mapping_and_next_voltage_rebase(self):
        text = self.cmd.read_text().rstrip()
        self.cmd.write_text(text[:-1] + '''
            Set("anode" mode current)
            Quasistationary(Goal {Name="anode" Current=2e-7}) {
              Coupled {Poisson Electron Hole} CurrentPlot(Time=(0;0.5;1)) }
            Set("anode" mode voltage)
            Quasistationary(Goal {Name="anode" Voltage=3}) {Coupled {Poisson Electron Hole}} }''')
        self.assert_exit(0, self.call(str(self.cmd), "--check"))
        self.assertEqual(self.calls(), [])
        self.assert_exit(0, self.call())
        calls = self.calls()
        control = calls[2]["deck"]["sweep"]["voltage_to_current"]
        self.assertEqual(control["current_points_A_per_um"], [1e-7, 1.5e-7, 2e-7])
        self.assertEqual(calls[3]["deck"]["sweep"]["start"], 2)

    def test_saved_partial_voltage_is_restored_on_load(self):
        text = self.cmd.read_text().rstrip()
        self.cmd.write_text(text[:-1] + ' Save(FilePrefix="partial") Load(FilePrefix="partial") }')
        self.assert_exit(0, self.call(mode="partial"))
        self.assertEqual(self.calls()[2]["deck"]["sweep"]["start"], .5)
        self.assertEqual(self.calls()[2]["deck"]["sweep"]["initial_state_file"], "partial_des.h5")

    def test_native_launcher_uses_bundled_archive(self):
        launcher = os.environ.get("VELA_LAUNCHER")
        if not launcher or not Path(launcher).is_file():
            self.skipTest("VELA_LAUNCHER unavailable")
        archive = Path(launcher).parent / "bin/vela_sdevice.pyz"
        self.assertTrue(archive.is_file())
        env = dict(self.env, PYTHONPATH="", VELA_PYTHON=sys.executable)
        env.pop("VELA_SDEVICE_PYZ", None)
        done = subprocess.run([launcher, "device", str(self.cmd)], cwd=self.root, env=env,
            capture_output=True, text=True, encoding="utf-8", timeout=30)
        self.assert_exit(0, done)
        self.assertTrue((self.root / "final_des.vtu").is_file())

    def test_device_partition_tdr_uses_solver_vertices_and_preserves_region_checks(self):
        from vela_sdevice.orchestrator.tdr import _mesh_geometry, _snapshot

        self.work.mkdir()
        mesh = {"nodes": [{"x": 0, "y": 0}, {"x": 1, "y": 0}, {"x": 0, "y": 1}],
                "triangles": [{"node_ids": [0, 1, 2]}],
                "regions": [{"id": 0, "name": "body", "cell_ids": [0]}],
                "contacts": [{"name": "drain", "node_ids": [0, 1],
                              "edge_node_ids": [[0, 1]], "region_id": 0}]}
        (self.work / "mesh.json").write_text(json.dumps(mesh))
        qualification = {"source": {"format": "tdr"},
                         "regions": [{"name": "body", "material": "Si"}]}
        _, geometry = _mesh_geometry(self.work, qualification, device_partition=True)
        self.assertEqual(geometry["regions"][1]["adjacent_regions"], [0])
        units = " ".join(map(str, b"cm^-3 s^-1"))
        vtu = self.work / "final.vtu"
        vtu.write_text(f"""<VTKFile><UnstructuredGrid>
            <FieldData><DataArray type="String" Name="Unit:eAvalancheGeneration">{units}</DataArray></FieldData>
            <Piece><Points><DataArray>0 0 0 1 0 0 0 1 0</DataArray></Points>
            <Cells><DataArray Name="connectivity">0 1 2</DataArray>
            <DataArray Name="types">5</DataArray><DataArray Name="offsets">3</DataArray></Cells>
            <CellData><DataArray Name="region_id">0</DataArray></CellData>
            <PointData><DataArray Name="eAvalancheGeneration">2 3 4</DataArray></PointData>
            </Piece></UnstructuredGrid></VTKFile>""")
        snapshot = _snapshot(vtu, self.work, qualification, imported_geometry=geometry)
        self.assertEqual(snapshot["fields"][0]["unit"], "cm^-3*s^-1")
        self.assertEqual(snapshot["fields"][0]["values"], [2, 3, 4])
        geometry["regions"][0]["triangles"][0] = [0, 0, 1]
        with self.assertRaisesRegex(ValueError, "triangle connectivity"):
            _snapshot(vtu, self.work, qualification, imported_geometry=geometry)
        geometry["vertices"].append([3, 4])
        with self.assertRaisesRegex(ValueError, "ordered vertices"):
            _snapshot(vtu, self.work, qualification, imported_geometry=geometry)

    def test_real_launcher_exports_only_the_final_accepted_tdr(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        launcher = os.environ.get("VELA_LAUNCHER")
        importer = os.environ.get("VELA_SENTAURUS_IMPORT")
        if not all(path and Path(path).is_file() for path in (runner, launcher, importer)):
            self.skipTest("Native launcher, runner and TDR helper required")
        root = self.root / ("tdr " + chr(0x4e2d))
        root.mkdir()
        cmd = inputs(root, fixture=True)
        env = dict(self.env, VELA_EXAMPLE_RUNNER=runner, VELA_SENTAURUS_IMPORT=importer,
                   PYTHONPATH="", VELA_PYTHON=sys.executable)
        env.pop("VELA_SDEVICE_PYZ", None)
        args = [launcher, "device", str(cmd), "--allow-lossy", "--tdr-format=hdf5",
                "--no-keep-intermediate", *self.runner_constants_args(runner)]
        for options in (["--check"], []):
            done = subprocess.run(args + options, cwd=root, env=env, capture_output=True, text=True,
                                  encoding="utf-8", timeout=30)
            self.assert_exit(0, done)
            if options:
                self.assertFalse(list(root.glob("*.tdr")))
        tdr, = root.glob("*.tdr")
        self.assertEqual(tdr.read_bytes()[:8], bytes.fromhex("894844460d0a1a0a"))
        manifest = json.loads((root / "device_des_vela/run_manifest.json").read_text())
        self.assertEqual(manifest["tdr_output"]["path"], str(tdr))
        self.assertEqual(manifest["tdr_output"]["stage"], manifest["stages"][-1]["index"])
        self.assertTrue(tdr.with_suffix(".vtu").is_file())
        self.assertFalse(list(root.glob(".tdr-*")))

    def test_current_prefix_and_checkpoint_index_across_load(self):
        text = self.cmd.read_text().replace('Quasistationary(', 'Save(FilePrefix="start") Quasistationary(')
        self.cmd.write_text(text.rstrip()[:-1] + '''
            NewCurrentPrefix="branch_" Load(FilePrefix="start")
            Quasistationary(Goal{Name="anode" Voltage=-.5}) {Coupled {Poisson Electron Hole}}
            Save(FilePrefix="end") Plot(FilePrefix="selected") }''')
        self.assert_exit(0, self.call())
        outputs = json.loads((self.work / "output_index.json").read_text())
        stages = outputs["stages"]
        self.assertEqual(stages[2]["input_stage"], 0)
        self.assertEqual(stages[2]["curve"]["first_row"], 0)
        self.assertEqual(stages[3]["curve"]["first_row"], stages[2]["accepted_points"])
        self.assertEqual(stages[3]["curve"]["file"], "branch_current_des.plt")
        self.assertEqual(stages[3]["checkpoint"]["archive"], "end_des.h5")
        self.assertIn("selected_des.vtu", stages[3]["fields"][-1]["files"])
        self.assertEqual((self.root / "selected_des.vtu").read_bytes(), (self.root / outputs["final_vtu"]).read_bytes())

    def test_real_runner_restores_load_line_observables(self):
        import csv
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        header = self.cmd.read_text().split("Solve {")[0].replace(
            'Name="anode" Voltage=0', 'Name="anode" Voltage=0 Resist=1000')
        self.cmd.write_text(header + '''Solve {
            Poisson Coupled {Poisson Electron Hole}
            Quasistationary(InitialStep=.25 MaxStep=.25 Goal{Name="anode" Voltage=.05})
                {Coupled {Poisson Electron Hole}}
            Save(FilePrefix="mid") NewCurrentPrefix="reload_" Load(FilePrefix="mid")
            NewCurrentPrefix="end_"
            Quasistationary(InitialStep=.25 MaxStep=.25 Goal{Name="anode" Voltage=.08})
                {Coupled {Poisson Electron Hole}}
        }''')
        self.assert_exit(0, self.call(str(self.cmd), "--keep-intermediate", env={"VELA_EXAMPLE_RUNNER": runner}))
        outputs = json.loads((self.work / "output_index.json").read_text())["stages"]
        with (self.work / "stage01.csv").open() as stream:
            saved = list(csv.DictReader(stream))[-1]
        with (self.work / "stage02.csv").open() as stream:
            loaded, = list(csv.DictReader(stream))
        with (self.work / "stage03.csv").open() as stream:
            first = next(csv.DictReader(stream))
        meta = vtu_metadata(self.work / outputs[2]["fields"][-1]["source"])
        _, rows = read_plt_document((self.root / "reload_current_des.plt").read_text())
        terminal = rows[0]["anode"]
        self.assertAlmostEqual(float(saved["outer_voltage_V"]), .05)
        self.assertGreater(float(saved["current_total_A_per_um"]), 0)
        self.assertAlmostEqual(float(saved["inner_voltage_V"]) + 1000 * float(saved["current_total_A_per_um"]),
                               .05, delta=1e-7)
        for column, field, key in (("inner_voltage_V", "InnerVoltage_V", "inner_voltage_V"),
                                   ("outer_voltage_V", "OuterVoltage_V", "outer_voltage_V"),
                                   ("current_total_A_per_um", "TotalCurrent_A_per_um", "total_current_A_per_um")):
            expected = float(saved[column])
            self.assertAlmostEqual(float(loaded[column]), expected, delta=1e-12)
            self.assertAlmostEqual(terminal[key], expected, delta=1e-12)
            self.assertAlmostEqual(meta["anode_" + field], expected, delta=1e-12)
        self.assertAlmostEqual(float(first["outer_voltage_V"]), .05, delta=1e-12)
        self.assertAlmostEqual(float(first["inner_voltage_V"]), float(saved["inner_voltage_V"]), delta=1e-7)

    def test_real_runner_synchronized_goals_break_and_restart(self):
        import csv
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        self.cmd.write_text(self.cmd.read_text().split("Solve {")[0] + '''
            Math { ExitOnFailure BreakCriteria { Voltage(Contact="cathode" MinVal=-.009) } }
            Solve {
              Poisson Coupled { Poisson Electron Hole }
              NewCurrentPrefix="both_"
              Quasistationary(InitialStep=.25 MaxStep=.25
                  Goal {Name="anode" Voltage=.04} Goal {Name="cathode" Voltage=-.02}) {
                Coupled { Poisson Electron Hole }
                CurrentPlot(Time=(0;.5;1))
                Plot(FilePrefix="cross" when(Contact="cathode" Voltage=-.009))
              }
              Save(FilePrefix="partial") NewCurrentPrefix="reload_" Load(FilePrefix="partial")
            }''')
        done = self.call(str(self.cmd), "--keep-intermediate", env={"VELA_EXAMPLE_RUNNER": runner})
        self.assert_exit(0, done)
        stages = json.loads((self.work / "run_manifest.json").read_text())["stages"]
        self.assertEqual(stages[1]["termination"], "voltage")
        self.assertFalse(stages[1]["goal_reached"])
        self.assertEqual(stages[1]["accepted_points"], 3)
        self.assertEqual(stages[1]["trigger"]["criterion"], "voltage_min")
        self.assertEqual(stages[1]["reached_voltages_V"], stages[2]["reached_voltages_V"])
        with (self.work / "stage01.csv").open() as stream:
            accepted = list(csv.DictReader(stream))
        for row in accepted:
            self.assertAlmostEqual(float(row["contact_cathode_voltage_V"]), -.5 * float(row["bias_V"]))
        _, rows = read_plt_document((self.root / "both_current_des.plt").read_text())
        self.assertEqual(len(rows), 2)
        field = vtu_metadata(self.root / "cross_des.vtu")
        for name, value in (("anode", .02), ("cathode", -.01)):
            self.assertAlmostEqual(rows[-1][name]["inner_voltage_V"], value)
            self.assertAlmostEqual(field[name + "_InnerVoltage_V"], value)
            self.assertAlmostEqual(stages[2]["reached_voltages_V"][name], value)

    def test_real_runner_current_save_load_chain(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER unavailable")
        text = self.cmd.read_text().replace('Voltage=1}', 'Voltage=0.001}')
        text = text.replace('Coupled {Poisson Electron Hole}\n',
                            'Coupled {Poisson Electron Hole} Save(FilePrefix="eq")\n', 1)
        self.cmd.write_text(text.rstrip()[:-1] + '''
          Set("anode" mode current)
          Quasistationary(Goal {Name="anode" Current=1e-7}) {
            Coupled {Poisson Electron Hole} CurrentPlot(Time=(0;0.5;1)) }
          Load(FilePrefix="eq") }''')
        config = self.root / "numerics.json"
        config.write_text(json.dumps({
            "schema": "vela.sdevice_sidecar.v1", "apply_to": [0, 1, 2], "solver": {"method": "newton"}}))
        done = self.call(str(self.cmd), "--vela-config", str(config), env={"VELA_EXAMPLE_RUNNER": runner})
        self.assert_exit(0, done)
        manifest = json.loads((self.work / "run_manifest.json").read_text())
        self.assertEqual(len(manifest["stages"]), 4)
        self.assertTrue(all(s["goal_reached"] for s in manifest["stages"]))
        self.assertEqual(manifest["stages"][-1]["reached_voltages_V"]["anode"], 0)
        self.assertTrue((self.work / "eq_des.h5").is_file())


if __name__ == "__main__":
    unittest.main()
