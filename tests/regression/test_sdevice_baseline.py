"""The baseline reader must fail closed on missing runs and corrupt artifacts."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_sdevice_baselines import compare
from sdevice_baseline import capture, digest
from compare_sdevice_states import compare as compare_states, compare_recordings, profile_migrations, snapshot


class RecordingTests(unittest.TestCase):
    def test_replay_environment_preserves_thread_layer_and_unset_controls(self):
        from audit_sdevice_matrices import REPLAY_CONTROLS
        from replay_sdevice_matrices import replay_environment
        from unittest.mock import patch
        import os
        controls = dict.fromkeys(REPLAY_CONTROLS)
        controls.update(MKL_THREADING_LAYER="SEQUENTIAL", VELA_LINEAR_THREADS="1")
        with patch.dict(os.environ, {"MKL_DYNAMIC": "TRUE", "MKL_THREADING_LAYER": "GNU"}):
            env = replay_environment(dict(replay_environment=controls))
            self.assertEqual(env["MKL_THREADING_LAYER"], "SEQUENTIAL")
            self.assertEqual(env["VELA_LINEAR_THREADS"], "1")
            self.assertNotIn("MKL_DYNAMIC", env)
            self.assertEqual(os.environ["MKL_THREADING_LAYER"], "GNU")
            self.assertEqual(replay_environment({})["MKL_DYNAMIC"], "TRUE")
            with self.assertRaisesRegex(ValueError, "controls"):
                replay_environment(dict(replay_environment=dict(controls, PATH="invalid")))

    def test_precision_contract_and_rowwise_error_on_unbalanced_system(self):
        from audit_sdevice_matrices import verify
        from decimal import Decimal
        meta = dict(rows=2, nnz=2, coordinates="linear_solver_input", backend="sparselu_long_double",
                    mantissa_bits=53, backend_mantissa_bits=64, precision_mode="promoted")
        path = self.root / "sample.json"
        path.write_text(json.dumps(meta))
        (self.root / "matrix.mtx").write_text(
            "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 1e30\n2 2 1\n")
        (self.root / "vectors.csv").write_text("rhs,direction\n1e30,1\n1,0\n")
        result = verify(self.root)
        self.assertLess(Decimal(result["backward_error"]), Decimal("1e-29"))
        self.assertEqual(Decimal(result["absolute_residual_inf"]), 1)
        self.assertEqual(Decimal(result["componentwise_backward_error"]), 1)
        self.assertEqual(result["worst_row_1based"], 2)
        for override in (dict(backend_mantissa_bits=53), dict(precision_mode="native"),
                         dict(backend="extended_sparselu"), dict(backend="umfpack")):
            path.write_text(json.dumps({**meta, **override}))
            with self.assertRaisesRegex(ValueError, "precision"):
                verify(self.root)

    def test_matrix_sample_backward_error_and_malformed_inputs(self):
        from audit_sdevice_matrices import verify
        from decimal import Decimal
        meta = dict(rows=2, nnz=3, coordinates="linear_solver_input", backend="test", mantissa_bits=64)
        (self.root / "sample.json").write_text(json.dumps(meta))
        matrix = self.root / "matrix.mtx"
        header = "%%MatrixMarket matrix coordinate real general\n2 2 3\n"
        matrix.write_text(header + "1 1 1.000000000000000001\n2 1 -1\n2 2 1\n")
        vectors = self.root / "vectors.csv"
        vectors.write_text("rhs,direction\n1,1\n0,1\n")
        error = Decimal(verify(self.root)["backward_error"])
        self.assertGreater(error, 0)
        self.assertLess(error, Decimal("1e-18"))
        vectors.write_text("rhs,direction\n1,1\n0,3\n")
        self.assertGreater(Decimal(verify(self.root)["backward_error"]), Decimal("0.1"))
        for entries in ("1 1 1\n2 1 1\n2 2 0\n", "1 1 1\n2 2 1\n", "1 1 1\n1 1 1\n2 2 1\n",
                        "1 1 1\n2 1 nan\n2 2 1\n", "1 1 1\n2 1 1\n3 2 1\n"):
            matrix.write_text(header + entries)
            with self.assertRaises(ValueError):
                verify(self.root)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.work = self.root / "sample_vela"
        self.work.mkdir()
        self.inventory = {"tests": [{"name": "sample", "command": ["run", "--launcher", "sd-sim"]},
                                    {"name": "fixture", "command": ["prepare"]}]}
        self.left, self.right = self.root / "before", self.root / "after"
        (self.root / "field.vtu").write_bytes(b"sample")
        for name, payload in {
            "run_manifest": {
                "input_files": {"cmd": {"sha256": "a"}, "grid": {"sha256": "b"}},
                "physical_constants_profile": "sentaurus_u2022_12", "exit_code": 0,
                "stages": [{"index": 0, "runner_exit_code": 0, "accepted_points": 1,
                            "reached_voltages_V": {"a": 0}, "goal_reached": True,
                            "reported_arithmetic_precision": "double"}]},
            "stage_plan": {"outputs": {"final_vtu": "field.vtu"},
                           "stages": [{"kind": "equilibrium", "deck": "stage.json", "csv": "stage00.csv"}]},
            "stage": {"solver": {"method": "newton"}},
            "decisions": [], "mesh_qualification": {},
        }.items():
            (self.work / (name + ".json")).write_text(json.dumps(payload))
        (self.work / "stage00.csv").write_text("bias_V,converged\n0,1\n")
        for root in (self.left, self.right):
            (root / "sample").mkdir(parents=True)
            capture(self.work, root / "sample", "umfpack")

    def measurement_run(self, name, *, value=3e-6, unit="s", point=(0.1, 0.2), missing=False,
                        unavailable=False, accepted_row=1):
        def save(stem, data):
            (self.work / (stem + ".json")).write_text(json.dumps(data))

        manifest = json.loads((self.work / "run_manifest.json").read_text())
        manifest.update(current_plot="current_plot.json", output_index="output_index.json")
        save("run_manifest", manifest)
        plan = json.loads((self.work / "stage_plan.json").read_text())
        plan["stages"][0].update(current_file="run.plt", plt_write="all_accepted_steps")
        save("stage_plan", plan)
        # The first attempt was rejected. Only the second CSV row enters the PLT.
        (self.work / "stage00.csv").write_text("bias_V,converged\n1,0\n0,1\n")
        requests = [{"request": {"data_name": "hLifetime", "operation": "minimum", "coordinates": True}}]
        save("execution_ir", {"current_plot": {"entries": requests}})
        curve = dict(file="run.plt", first_row=0, accepted_indices=[0], t=[0.0])
        save("output_index", {"schema": "vela.output_index.v1", "current_plot": "current_plot.json",
                              "stages": [dict(stage=0, curve=curve, accepted_points=1)]})
        result = dict(status="ok", unit=unit, value=value, point_um=point, node_id=2)
        if unavailable:
            result = {"status": "field_unavailable"}
        sample = dict(accepted_index=0, point_index=accepted_row, t=0.0, values=[result])
        if missing:
            (self.work / "current_plot.json").unlink(missing_ok=True)
        else:
            save("current_plot", {"schema": "vela.current_plot.v1", "requests": requests,
                                  "unavailable": int(unavailable), "stages": [
                                      dict(stage=0, current_file="run.plt", first_row=0, samples=[sample])]})
        root = self.root / name
        (root / "sample").mkdir(parents=True)
        capture(self.work, root / "sample", "umfpack")
        return root

    def test_current_plot_participates_in_numerical_comparison(self):
        reference = self.measurement_run("reference")
        same = self.measurement_run("same")
        self.assertEqual(compare(reference, same, self.inventory)["sample"]["status"], "identical")
        for change in (dict(value=6e-6), dict(unit="ms"), dict(point=(0.3, 0.2)), dict(unavailable=True)):
            with self.subTest(change=change):
                candidate = self.measurement_run(next(iter(change)), **change)
                self.assertEqual(compare(reference, candidate, self.inventory)["sample"]["status"], "changed")

    def test_current_plot_rejects_incomplete_or_invalid_publications(self):
        reference = self.measurement_run("reference")
        for change in (dict(missing=True), dict(value=float("nan")), dict(accepted_row=0),
                       dict(point=(0.1,)), dict(unit="")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                compare(reference, self.measurement_run(next(iter(change)), **change), self.inventory)
        for filename, key, new in (("current_plot", "unavailable", 1),
                                   ("output_index", "current_plot", "other.json"),
                                   ("run_manifest", "current_plot", None),
                                   ("execution_ir", "current_plot", {"entries": []}),
                                   ("baseline", "current_plot", None)):
            candidate = self.measurement_run(filename)
            path, = candidate.glob(f"sample/*/{filename}.json")
            data = json.loads(path.read_text())
            if new is None:
                del data[key]
            else:
                data[key] = new
            path.write_text(json.dumps(data))
            with self.subTest(file=filename), self.assertRaisesRegex(ValueError, "CurrentPlot"):
                compare(reference, candidate, self.inventory)

    def test_current_plot_rejects_reindexed_plt_rows(self):
        root = self.measurement_run("misaligned")
        path, = root.glob("sample/*/output_index.json")
        data = json.loads(path.read_text())
        data["stages"][0]["curve"]["first_row"] = 1
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "CurrentPlot stage"):
            compare(root, root, self.inventory)

    def test_current_plot_checks_selection_even_if_index_and_report_agree(self):
        self.measurement_run("complete")
        for name in ("current_plot", "output_index"):
            path = self.work / (name + ".json")
            data = json.loads(path.read_text())
            stage = data["stages"][0]
            if name == "current_plot":
                stage["samples"].clear()
            else:
                stage["curve"].update(accepted_indices=[], t=[])
            path.write_text(json.dumps(data))
        root = self.root / "empty"
        (root / "sample").mkdir(parents=True)
        capture(self.work, root / "sample", "umfpack")
        with self.assertRaisesRegex(ValueError, "Missing CurrentPlot samples"):
            compare(root, root, self.inventory)

    def test_legacy_capture_without_spatial_requests_reports_coverage(self):
        for root in (self.left, self.right):
            path, = root.glob("sample/*/baseline.json")
            baseline = json.loads(path.read_text())
            del baseline["current_plot"]
            path.write_text(json.dumps(baseline))
        result = compare(self.left, self.right, self.inventory)["sample"]
        self.assertEqual(result["status"], "identical")
        self.assertEqual(result["reference"][0]["current_plot"]["coverage"], "legacy_unverified")

    def test_capture_preserves_optional_model_sources(self):
        names = ("physics_resolution.json", "sti_ialmob_binding.json")
        for name in names:
            (self.work / name).write_text(json.dumps({"source": name}))
        capture(self.work, self.root, "umfpack")
        folder, = self.root.glob("sample_vela-*")
        for name in names:
            self.assertEqual((folder / name).read_bytes(), (self.work / name).read_bytes())

    def test_counts_each_invocation_and_requires_every_registered_case(self):
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "identical")
        capture(self.work, self.right / "sample", "umfpack")
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "changed")
        self.inventory["tests"].append({"name": "extra", "command": ["--launcher", "sd-sim"]})
        self.assertEqual(compare(self.left, self.right, self.inventory)["extra"]["status"], "missing")
        with self.assertRaisesRegex(ValueError, "No sd-sim"):
            compare(self.left, self.right, {"tests": []})

    def test_relocation_requires_matching_bound_content(self):
        def bind(root, checksum):
            directory = next(root.glob("sample/*"))
            path = str(root / "geometry.json")
            binding = {"geometry_file": {"path": path, "sha256": checksum}}
            (directory / "slot_ialmob_binding.json").write_text(json.dumps({"inputs": binding}))
            doc = json.loads((directory / "baseline.json").read_text())
            stage = doc["stages"][0]
            stage["solver"]["mobility"] = {"ialmob": {"geometry_file": path}}
            deck = directory / "stage.json"
            deck.write_text(json.dumps({"solver": stage["solver"]}))
            stage["deck_sha256"] = digest(deck)
            (directory / "baseline.json").write_text(json.dumps(doc))

        for root in (self.left, self.right):
            bind(root, "a" * 64)
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "relocated_inputs")
        bind(self.right, "b" * 64)
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "changed")

    def test_threading_layer_is_reported_separately_from_numerical_results(self):
        roots = [self.root / name for name in ("implicit", "sequential")]
        for root, layer in zip(roots, (None, "SEQUENTIAL")):
            (root / "sample").mkdir(parents=True)
            env = {"VELA_LINEAR_THREADS": "1", "PRIVATE_DATA": "unrelated"}
            if layer:
                env["MKL_THREADING_LAYER"] = layer
            capture(self.work, root / "sample", "pardiso_mkl", environment=env)
        result = compare(*roots, self.inventory)["sample"]
        self.assertEqual(result["status"], "identical")
        self.assertEqual(result["environment"]["status"], "different")
        self.assertEqual(result["environment"]["candidate"][0]["settings"]["MKL_THREADING_LAYER"],
                         "SEQUENTIAL")
        self.assertNotIn("unrelated", json.dumps(result))
        mixed = compare(self.left, roots[0], self.inventory)["sample"]
        self.assertEqual(mixed["environment"]["status"], "incomplete")

    def prepare_migration(self):
        self.request = {"case": "sample", "cmd_sha256": "a" * 64, "profile": "old-v1"}
        for root in (self.left, self.right):
            path = next(root.glob("sample/*/baseline.json"))
            data = json.loads(path.read_text())
            data["inputs"]["cmd"] = self.request["cmd_sha256"]
            if root == self.left:
                data["profile"] = self.request["profile"]
            path.write_text(json.dumps(data))

    def test_migration_requires_an_exact_one_to_one_match(self):
        self.prepare_migration()
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "changed")
        mapping = profile_migrations(self.left, self.right, [self.request])
        self.assertEqual(len(mapping), 1)
        self.assertNotEqual(next(iter(mapping)), next(iter(mapping.values())))
        for requests in ([], [self.request, self.request], [dict(self.request, case="other")],
                         [dict(self.request, cmd_sha256="b" * 64)], [dict(self.request, profile="other")],
                         [self.request, dict(self.request, case="missing")]):
            with self.subTest(requests=requests), self.assertRaises(ValueError):
                profile_migrations(self.left, self.right, requests)
        self.assertEqual(compare(self.left, self.right, self.inventory)["sample"]["status"], "changed")

    def test_migration_rejects_changed_solver_and_extra_recording(self):
        self.prepare_migration()
        path = next(self.right.glob("sample/*/baseline.json"))
        data = json.loads(path.read_text())
        data["linear_solver_override"] = "sparselu"
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "differences"):
            profile_migrations(self.left, self.right, [self.request])
        data["linear_solver_override"] = "umfpack"
        data["stages"][0]["accepted_points"] += 1
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "differences"):
            profile_migrations(self.left, self.right, [self.request])
        data["stages"][0]["accepted_points"] -= 1
        path.write_text(json.dumps(data))
        capture(self.work, self.right / "sample", "umfpack")
        with self.assertRaisesRegex(ValueError, "unexpected"):
            profile_migrations(self.left, self.right, [self.request])

    @unittest.skipUnless(importlib.util.find_spec("h5py"), "optional state comparison requires h5py")
    def test_explicit_migration_preserves_state_checks_and_reports_both_ids(self):
        import h5py

        self.prepare_migration()
        for root in (self.left, self.right):
            path = next(root.glob("sample/*/stage_plan.json"))
            plan = json.loads(path.read_text())
            plan["stages"][0]["output_state"] = "state.h5"
            path.write_text(json.dumps(plan))
            archive = path.with_name("state.h5")
            with h5py.File(archive, "w") as out:
                out.create_dataset("psi", data=[0.2, -0.1])
        output = self.root / "comparison"
        with self.assertRaisesRegex(ValueError, "mismatched command sets"):
            compare_recordings(self.left, self.right, output)
        result = compare_recordings(self.left, self.right, output, migrations=[self.request])
        self.assertEqual(result["state"], 1)
        report = json.loads((output / "profile-migrations.json").read_text())
        self.assertEqual(report["requests"], [self.request])
        change, = report["matched"]
        self.assertNotEqual(change["reference_id"], change["candidate_id"])
        with h5py.File(archive, "r+") as changed:
            changed["psi"][0] = 0.3
        with self.assertRaisesRegex(ValueError, "artifacts differ"):
            compare_recordings(self.left, self.right, self.root / "changed", migrations=[self.request])

    def test_rejects_corrupt_output(self):
        next(self.right.glob("*/*/stage00.csv")).write_text("truncated\n")
        with self.assertRaisesRegex(ValueError, "Invalid csv"):
            compare(self.left, self.right, self.inventory)


@unittest.skipUnless(importlib.util.find_spec("h5py"), "optional state comparison requires h5py")
class StateComparisonTests(unittest.TestCase):
    def setUp(self):
        import h5py

        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.left, self.right, self.output = root / "left", root / "right", root / "results"
        for side in (self.left, self.right):
            run = side / "case" / side.name
            run.mkdir(parents=True)
            (run / "baseline.json").write_text(json.dumps({
                "inputs": {"cmd": "a", "grid": "b"}, "profile": None,
                "linear_solver_override": "umfpack", "exit_code": 0, "stages": [{"index": 0}]}))
            (run / "stage_plan.json").write_text(json.dumps({
                "stages": [{"output_state": "stage00.h5"}]}))
            (run / "run_manifest.json").write_text(side.name)
            with h5py.File(run / "stage00.h5", "w") as archive:
                archive.attrs["path"] = str(run)
                archive.create_dataset("fields/psi", data=[0.1, -0.2], dtype="<f8")
                archive.create_dataset("state_words", data=[2**63], dtype="<u8")
            (run / "stage00_terminal_balance.csv").write_text("balance\n0\n")
            (run / "stage00_runner.log").write_text(
                f"[{side.name}] [info] solve_trace: index=0 iterations=3\n")
        self.run_dir = self.right / "case" / self.right.name

    def test_matches_arrays_and_trace_payload_across_relocations(self):
        result = compare_states(snapshot(self.left, self.left), snapshot(self.right, self.right),
                                self.output)
        self.assertEqual((result["archives"], result["state"], result["csv"]), (1, 2, 1))
        self.assertEqual(result["solve_trace"], 1)

    def test_rejects_one_low_bit_even_with_identical_curves(self):
        import h5py

        with h5py.File(self.run_dir / "stage00.h5", "r+") as archive:
            archive["state_words"][0] = 2**63 + 1
        with self.assertRaisesRegex(ValueError, "artifacts differ"):
            compare_states(snapshot(self.left), snapshot(self.right), self.output)
        self.assertEqual(json.loads((self.output / "summary.json").read_text())["state_different"], 1)

    def test_rejects_missing_diagnostic_and_changed_iteration(self):
        (self.run_dir / "stage00_terminal_balance.csv").unlink()
        (self.run_dir / "stage00_runner.log").write_text("solve_trace: index=0 iterations=4\n")
        with self.assertRaisesRegex(ValueError, "artifacts differ"):
            compare_states(snapshot(self.left, self.left), snapshot(self.right, self.right), self.output)
        summary = json.loads((self.output / "summary.json").read_text())
        self.assertEqual((summary["csv_different"], summary["trace_different"]), (1, 1))

    def test_missing_state_or_empty_recording_cannot_pass(self):
        plan = self.run_dir / "stage_plan.json"
        plan.write_text(json.dumps({"stages": [{"output_state": "missing.h5"}]}))
        with self.assertRaisesRegex(ValueError, "Missing or ambiguous state"):
            snapshot(self.right)
        with self.assertRaisesRegex(ValueError, "No recordings"):
            snapshot(self.output)
