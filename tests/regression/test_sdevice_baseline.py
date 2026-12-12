"""The baseline reader must fail closed on missing runs and corrupt artifacts."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_sdevice_baselines import compare
from sdevice_baseline import capture, digest


class RecordingTests(unittest.TestCase):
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

    def test_rejects_corrupt_output(self):
        next(self.right.glob("*/*/stage00.csv")).write_text("truncated\n")
        with self.assertRaisesRegex(ValueError, "Invalid csv"):
            compare(self.left, self.right, self.inventory)
