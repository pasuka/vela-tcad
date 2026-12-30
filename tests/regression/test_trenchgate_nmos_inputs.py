"""Offline contract tests for the opt-in TrenchGate NMOS reference pack."""
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
import zipfile

from scripts.trenchgate_nmos_inputs import (
    COUNTS, digest, pack_fixtures, restore_fixtures, stage, validate,
)


def make_pack(root):
    for case, count in COUNTS.items():
        data = root / case
        (data / "cmd").mkdir(parents=True)
        deck = "diode.cmd" if case == "diode" else "mos.cmd"
        path = data / "cmd" / deck
        path.write_text("fixture")
        files = {deck: digest(path)}
        for name in (deck[:-4] + ".dat", deck[:-4] + ".grd", f"{case}.par"):
            path = data / "cmd" / name
            path.write_text("material" if name.endswith(".par") else name)
            files[name] = digest(path)
        (data / "command.json").write_text(json.dumps({"args": [deck], "files": files}))
        points = []
        for i in range(1, count + 1):
            path = data / f"point-{i:02d}.npz"
            with zipfile.ZipFile(path, "w") as arrays:
                arrays.writestr("Silicon_1/ids.npy", b"fixture")
            points.append({"bias": i, "sha256": digest(path)})
        (data / "reference.json").write_text(json.dumps(points))
        if case != "bvds":
            (data / "iv.json").write_text(json.dumps([[i, 0] for i in range(count)]))


class InputPackTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.data = self.root / "data"
        make_pack(self.data)

    def test_split_archives_round_trip_and_cache(self):
        fixtures = self.root / "fixtures"
        target = self.root / "private"
        pack_fixtures(self.data, fixtures)
        with tarfile.open(fixtures / "shared-v1.tar.gz") as pack:
            self.assertCountEqual(pack.getnames(), [
                "shared/mos.grd", "shared/mos.dat", "shared/diode.grd",
                "shared/diode.dat", "shared/material.par"])
        for case, count in COUNTS.items():
            with tarfile.open(fixtures / f"{case}-v1.tar.gz") as pack:
                names = pack.getnames()
                self.assertTrue(all(n.startswith(f"data/{case}/") for n in names))
                self.assertFalse(any(n.endswith((".grd", ".dat", ".par")) for n in names))
                self.assertEqual(sum(n.endswith(".npz") for n in names), count)
        restore_fixtures(fixtures, target)
        for path in self.data.rglob("*"):
            if path.is_file():
                self.assertEqual(path.read_bytes(), (target / path.relative_to(self.data)).read_bytes())
        restore_fixtures(fixtures, target)
        (target / "idvg/iv.json").write_text("[]")
        with self.assertRaisesRegex(ValueError, "manifest mismatch"):
            restore_fixtures(fixtures, target)
        self.assertEqual((target / "idvg/iv.json").read_text(), "[]")

    def test_reject_conflicting_shared_parameters(self):
        data = self.data / "idvg"
        path = data / "cmd/idvg.par"
        path.write_text("other parameters")
        command = json.loads((data / "command.json").read_text())
        command["files"][path.name] = digest(path)
        (data / "command.json").write_text(json.dumps(command))
        with self.assertRaisesRegex(ValueError, "Conflicting shared"):
            pack_fixtures(self.data, self.root / "fixtures")

    def test_reject_broken_bundle_before_publication(self):
        fixtures = self.root / "fixtures"
        target = self.root / "private"
        pack_fixtures(self.data, fixtures)
        archive = fixtures / "bvds-v1.tar.gz"
        archive.write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch: bvds"):
            restore_fixtures(fixtures, target)
        self.assertFalse(target.exists())
        archive.unlink()
        with self.assertRaises(FileNotFoundError):
            restore_fixtures(fixtures, target)
        self.assertFalse(target.exists())

    def test_stage_pinned_pack(self):
        archive = self.root / "inputs.tar"
        target = self.root / "private"
        with tarfile.open(archive, "w") as tar:
            tar.add(self.data, arcname="data")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            stage(archive, "0" * 64, target)
        self.assertFalse(target.exists())
        stage(archive, digest(archive), target)
        validate(target)
        with self.assertRaises(FileExistsError):
            stage(archive, digest(archive), target)

    def test_reject_unsafe_archive_entries(self):
        for name in ("../outside", "data/../outside", "data/link"):
            with self.subTest(name=name):
                archive = self.root / "unsafe.tar"
                with tarfile.open(archive, "w") as tar:
                    entry = tarfile.TarInfo(name)
                    if name.endswith("link"):
                        entry.type = tarfile.SYMTYPE
                        entry.linkname = "../outside"
                    tar.addfile(entry)
                with self.assertRaisesRegex(ValueError, "Unsafe archive"):
                    stage(archive, digest(archive), self.root / "private")
                self.assertFalse((self.root / "private").exists())

    def test_preflight_detects_bad_inputs_before_simulating(self):
        for name, content, error in (
            ("idvg/cmd/mos.cmd", "changed", "invalid input"),
            ("idvd/iv.json", "[]", "incomplete IV"),
            ("diode/reference.json", "[]", "bias series"),
            ("bvds/point-47.npz", "changed", "Bad reference digest"),
        ):
            with self.subTest(name=name):
                path = self.data / name
                original = path.read_bytes()
                path.write_text(content)
                with self.assertRaisesRegex(ValueError, error):
                    validate(self.data)
                path.write_bytes(original)
        (self.data / "bvds/point-47.npz").unlink()
        with self.assertRaises(FileNotFoundError):
            validate(self.data)
