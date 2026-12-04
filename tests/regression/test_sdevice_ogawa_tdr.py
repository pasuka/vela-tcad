"""Test native TDR import with a tiny, generated Ogawa/ODC-1 archive."""

import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import unittest

from scripts.vela_sdevice.mesh_import import MeshImportError, import_grid
from scripts.vela_sdevice.materials import default_models_par_path


DATA_BIT = 1 << 63


class Fixture:
    def __init__(self):
        self.data = bytearray(b"Ogawa\xff\x00\x01" + bytes(8))

    def block(self, payload):
        offset = len(self.data)
        self.data += struct.pack("<Q", len(payload)) + payload
        return offset | DATA_BIT

    def group(self, *children):
        offset = len(self.data)
        self.data += struct.pack(f"<Q{len(children)}Q", len(children), *children)
        return offset

    def scalar(self, kind, value):
        return self.group(self.block(struct.pack("<" + kind, value)))

    def string(self, value):
        return self.group(self.block(value.encode("ascii") + b"\0"))

    def array(self, kind, *values):
        payload = struct.pack(f"<{len(values)}{kind}", *values)
        # A single-segment Zstandard frame with one uncompressed block.
        frame = b"\x28\xb5\x2f\xfd\x20" + bytes([len(payload)])
        frame += ((len(payload) << 3) | 1).to_bytes(3, "little") + payload
        return self.group(self.block(struct.pack("<Q", len(payload)) + frame), DATA_BIT)

    def record(self, properties):
        names = [name.encode("ascii") for name in properties]
        table = b"".join(bytes(4) + bytes([len(name)]) + name for name in names)
        return self.group(*properties.values(), self.block(table))

    def object(self, props, children, collection=False):
        table = b""
        refs = []
        if collection:
            table = b"\x02\x00\x00\x00pi\0"
            refs.append(DATA_BIT)
        for name, ref in children.items():
            table += struct.pack("<I", len(name)) + name.encode("ascii") + b"\0"
            refs.append(ref)
        return self.group(self.record(props), *refs, self.block(table))

    def region(self, name, kind, elements, count):
        parts = self.record({"number of elements": self.scalar("i", count),
                             "elements_0": self.array("i", *elements)})
        props = {"name": self.string(name), "type": self.scalar("i", kind),
                 "number of parts": self.scalar("i", 1), "elements_0": parts}
        if kind == 0:
            props.update({"material": self.string("Silicon"), "material type": self.scalar("i", 1)})
        return self.group(self.record(props))

    def dataset(self, name, values, unit="cm^-3"):
        return self.group(self.record({
            "region": self.scalar("i", 0), "name": self.string(name),
            "number of values": self.scalar("Q", len(values)), "location type": self.scalar("i", 0),
            "structure type": self.scalar("i", 0), "value type": self.scalar("i", 2),
            "conversion factor": self.scalar("d", 1.0), "unit:name": self.string(unit),
            "values": self.array("d", *values),
        }))

    def mesh(self):
        doping = (1e15, 1e15, -1e15, -1e15)
        state = self.object({"number of datasets": self.scalar("i", 4)}, {
            "dataset_0": self.dataset("DopingConcentration", doping),
            "dataset_1": self.dataset("PhosphorusActiveConcentration", (1e15, 1e15, 0, 0)),
            "dataset_2": self.dataset("BoronActiveConcentration", (0, 0, 1e15, 1e15)),
            "dataset_3": self.dataset("Log10AbsDopingConcentration", (15, 15, 15, 15), unit="1"),
        })
        geometry = self.object({
            "unit:name": self.string("um"), "unit:significand": self.scalar("d", 1.0),
            "coordname_0": self.string("X"), "coordname_1": self.string("Y"),
            "number of vertices": self.scalar("Q", 4), "number of regions": self.scalar("i", 3),
            "number of states": self.scalar("i", 1), "dimension": self.scalar("i", 2),
            "eta": self.scalar("d", 0), "phi": self.scalar("d", 0),
            "offset": self.array("d", 0, 0, 0),
            "vertex": self.array("d", 0, 0, 1, 0, 1, 1, 0, 1),
        }, {
            "region_0": self.region("R.Si", 0, (2, 0, 1, 2, 2, 0, 2, 3), 2),
            "region_1": self.region("anode", 1, (1, 2, 3), 1),
            "region_2": self.region("cathode", 1, (1, 0, 1), 1),
            "state_0": state,
        })
        collection = self.object({
            "TDR HDF5 version": self.scalar("i", 17), "number of geometries": self.scalar("i", 1),
        }, {"geometry_0": geometry}, collection=True)
        archive = self.group(DATA_BIT, collection, DATA_BIT)
        metadata = self.block(b"compression_filter=ODC-1;encryption_filter=none;version=1.0.0")
        root = self.group(DATA_BIT, DATA_BIT, archive, metadata, DATA_BIT, DATA_BIT)
        struct.pack_into("<Q", self.data, 8, root)
        return self.data


class SDeviceOgawaTdrTest(unittest.TestCase):
    def setUp(self):
        self.importer = os.environ["VELA_SENTAURUS_IMPORT"]
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.tdr = self.directory / "mesh.tdr"
        self.tdr.write_bytes(Fixture().mesh())

    def test_native_and_solver_mesh_exports(self):
        fields = self.directory / "fields.json"
        subprocess.run([self.importer, "--tdr", str(self.tdr), "--field-values-json", str(fields)],
                       capture_output=True, text=True, check=True)
        inventory = json.loads(fields.read_text())
        self.assertEqual(inventory["fields"][0]["raw_values"], [1e15, 1e15, -1e15, -1e15])
        self.assertEqual(inventory["geometry"]["regions"][0]["triangles"], [[0, 1, 2], [0, 2, 3]])
        output = self.directory / "mesh"
        import_grid(self.tdr, output, importer=self.importer)
        mesh = json.loads((output / "mesh.json").read_text())
        self.assertEqual({contact["name"] for contact in mesh["contacts"]}, {"anode", "cathode"})
        self.assertTrue((output / "doping.csv").is_file())

    def test_native_export_matches_hdf5(self):
        snapshot = self.directory / "snapshot.json"
        snapshot.write_text(json.dumps({
            "vertices": [[0, 0], [1, 0], [1, 1], [0, 1]],
            "regions": [
                {"index": 0, "name": "R.Si", "type": 0, "material": "Silicon",
                 "adjacent_regions": [], "triangles": [[0, 1, 2], [0, 2, 3]],
                 "edges": [], "points": []},
                {"index": 1, "name": "anode", "type": 1, "adjacent_regions": [0],
                 "triangles": [], "edges": [[0, 1]], "points": []},
            ],
            "fields": [
                {"name": "ElectrostaticPotential", "region": 0, "unit": "V",
                 "components": 1, "count": 4, "values": [0, 0.25, 0.5, 1]},
                {"name": "ElectricField", "region": 0, "unit": "V/cm",
                 "components": 2, "count": 4, "values": list(range(8))},
            ],
        }), encoding="ascii")
        inventories = []
        for fmt, signature in (("hdf5", b"\x89HDF"), ("ogawa", b"Ogawa")):
            result = self.directory / (fmt + ".tdr")
            decoded = result.with_suffix(".json")
            subprocess.run([self.importer, f"--write-{fmt}-tdr", snapshot, result],
                           capture_output=True, text=True, check=True)
            data = result.read_bytes()
            self.assertTrue(data.startswith(signature))
            if fmt == "ogawa":
                index, = struct.unpack_from("<Q", data, 16)
                size, = struct.unpack_from("<Q", data, index)
                directory = data[index + 8:]
                self.assertEqual(size, len(directory))
                self.assertTrue(directory.startswith(b"22 serialization::archive "))
                self.assertIn(b"region_1", directory)
                self.assertIn(b"dataset_1", directory)
            subprocess.run([self.importer, "--tdr", result, "--field-values-json", decoded],
                           capture_output=True, text=True, check=True)
            inventory = json.loads(decoded.read_text(encoding="utf-8"))
            inventories.append((inventory["geometry"], inventory["fields"]))
        self.assertEqual(*inventories)
        self.assertEqual(inventories[0][1][1]["unit"], "V*cm^-1")
        self.assertEqual(inventories[0][1][1]["raw_values"], list(range(8)))

    def test_rejects_truncated_archive(self):
        self.tdr.write_bytes(self.tdr.read_bytes()[:-1])
        with self.assertRaisesRegex(MeshImportError, r"Ogawa TDR: group exceeds file") as error:
            import_grid(self.tdr, self.directory / "mesh", importer=self.importer)
        self.assertEqual(error.exception.message_id, "E402")

    def test_sd_sim_check_accepts_ogawa_grid(self):
        shutil.copyfile(default_models_par_path(), self.directory / "models.par")
        cmd = self.directory / "device.cmd"
        cmd.write_text(
            'File { Grid="mesh.tdr" Parameter="models.par" }\n'
            'Electrode { { Name="anode" Voltage=0 } { Name="cathode" Voltage=0 } }\n'
            'Solve { Coupled { Poisson } Coupled { Poisson Electron Hole } }\n',
            encoding="ascii",
        )
        completed = subprocess.run([os.environ["VELA_SD_SIM"], "--check", str(cmd)], cwd=self.directory,
                                   capture_output=True, text=True)
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        plan, = self.directory.rglob("stage_plan.json")
        self.assertGreater(len(json.loads(plan.read_text())["stages"]), 0)
