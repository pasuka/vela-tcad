"""WP4 contracts, physical mappings and real-runner smoke checks."""
from __future__ import annotations
from copy import deepcopy
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from vela_sdevice.cmd_parser import parse_cmd_text
from vela_sdevice.deck_emit import (DeckEmitError, EmitOptions, TDR_FIELDS, emit_stage_plan,
                                    expand_times, rebase_stage, v2_key, write_stage_plan)
from vela_sdevice.materials import (active_models_from_ir, default_models_par_path,
                                   emit_materials, write_materials)
from vela_sdevice import schema_validator as sv
from vela_sdevice.orchestrator.configuration import PROFILES, resolve_configuration
from vela_sdevice.orchestrator.pn2d_obtuse import allow_obtuse_reference
from vela_sdevice.deck_emit.strategies import select_voltage_strategies
from vela_sdevice.physics_selection import apply_intrinsic_density_default
from vela_sdevice.orchestrator import (
    _is_slot_idvd_profile, _slot_idvd_ohmic_polarity,
)
from vela_sdevice.orchestrator.slot_ialmob import ialmob_family_coefficients
from vela_sdevice.orchestrator.support import RunError
from sentaurus_parameter_ir import parse_parameter_ir

FIXTURES = REPO / "tests/fixtures/sdevice"
SUPPORTED = [f for f in json.loads((FIXTURES / "fixtures.json").read_text())["fixtures"]
             if f["compare"] == "full"]


def accepted(relative: str, *, path_name: str | None = None) -> dict:
    path = FIXTURES / relative
    text = path.read_text(encoding="utf-8")
    if not re.search(r"Parameter\s*=", text):
        text = re.sub(r"\bFile\s*\{", 'File { Parameter="models.par" ', text, count=1)
    ir = parse_cmd_text(text, path_name=path_name or path.name)
    assert ir["verdict"]["accepted"], ir["errors"]
    return ir


def qualification(ir: dict, materials: tuple = ("Si",)) -> dict:
    return {"schema": "vela.mesh_qualification.v1", "source": {"grid_file": "mesh.grd",
        "format": "dfise", "sha256": "0" * 64}, "dimension": 2,
        "coordinate_unit": {"declared": "um", "applied_scale_to_um": 1.0},
        "bounding_box_um": {"min": [0.0, 0.0], "max": [1.0, 1.0]},
        "nodes": {"count": 4}, "elements": {"count": 2, "by_kind": {"triangle": 2},
            "converted_quadrilaterals": 0},
        "regions": [{"name": "bulk" if m == "Si" else "oxide", "material": m,
                     "source_material": "Silicon" if m == "Si" else "Oxide", "element_count": 2} for m in materials],
        "materials": list(materials),
        "contacts": [{"name": e["name"], "node_count": 2, "edge_count": 1,
                      "adjacent_materials": ["Si"]} for e in ir["electrodes"]],
        "angles": {"max_deg": 90.0, "min_deg": 45.0, "obtuse_element_count": 0, "obtuse_fraction": 0.0},
        "doping": {"file": "doping.csv", "columns": ["node_id", "donors_cm3", "acceptors_cm3"],
            "source_fields": ["DonorConcentration", "AcceptorConcentration"]},
        "outputs": {"mesh_json": "mesh.json", "doping_csv": "doping.csv"},
        "qualification": {"two_dimensional": True, "coordinates_plausible": True,
            "triangles_only": True, "non_obtuse": True,
            "recommended_node_volume_policy": "barycentric", "allow_obtuse": True}}


def material_result(ir: dict, materials: tuple = ("Si",), *, constants_profile="codata2018"):
    return emit_materials(default_models_par_path(), constants_profile=constants_profile,
        active_models=active_models_from_ir(ir),
        temperature_K=ir["physics"]["temperature_K"] or 300.0, mesh_materials=materials,
        allow_lossy=True, effective_models=ir["physics"]["effective"])


def emit(ir: dict, **kwargs):
    report = kwargs.pop("materials_report", None)
    if report is None:
        report = material_result(ir).report
    return emit_stage_plan(ir, mesh_qualification=kwargs.pop("mesh_qualification", qualification(ir)),
        materials_report=report,
        work_dir="device_vela", cmd_basename=ir["source"]["path"],
        cmd_sha256=ir["source"]["sha256"], options=kwargs.pop("options", EmitOptions(allow_lossy=True)), **kwargs)


class InterfaceTests(unittest.TestCase):
    def test_adjacency_uses_edges_and_not_vertex_contacts(self):
        from vela_sdevice.mesh_import import region_interfaces
        regions = [{"id": i, "name": n} for i, n in enumerate(("si", "ox", "point"))]
        cells = [{"node_ids": nodes, "region_id": i}
                 for i, nodes in enumerate(((0, 1, 2), (1, 3, 2), (2, 4, 5)))]
        for order in (cells, list(reversed(cells))):
            self.assertEqual(region_interfaces(order, regions), [{"regions": ["ox", "si"], "edges": 1}])

    def test_reject_ambiguous_interface_ownership(self):
        from vela_sdevice.mesh_import import MeshImportError, region_interfaces
        regions = [{"id": 0, "name": "si"}, {"id": 1, "name": "ox"}]
        cells = [{"node_ids": nodes, "region_id": i}
                 for nodes, i in [((0, 1, 2), 0), ((1, 0, 3), 0), ((0, 1, 4), 1)]]
        self.assertEqual(region_interfaces(cells[:2], regions), [])
        for order in (cells, list(reversed(cells))):
            with self.assertRaisesRegex(MeshImportError, "non-manifold edge"):
                region_interfaces(order, regions)
        for extra in ({"id": 2, "name": "si"}, {"id": 0, "name": "third"}):
            with self.assertRaisesRegex(MeshImportError, "unique region"):
                region_interfaces(cells[1:], regions + [extra])

    def plan(self, scope, par_text=None):
        text = """File { Grid="mesh.grd" Parameter="models.par" }
        Electrode { {Name="a" Voltage=0} {Name="b" Voltage=0} }
        Physics { Mobility(DopingDep) }
        """ + scope + """
        Solve { Coupled {Poisson Electron Hole} }"""
        ir = parse_cmd_text(text, path_name="interface.cmd")
        if not ir["verdict"]["accepted"]:
            raise ValueError(str(ir["errors"]))
        materials = ("Si", "SiO2")
        mesh = qualification(ir, materials)
        mesh["regions"].extend([dict(mesh["regions"][0], name="drift"),
                                dict(mesh["regions"][1], name="spacer")])
        mesh["region_interfaces"] = [{"regions": ["oxide", "bulk"], "edges": 2},
                                     {"regions": ["drift", "spacer"], "edges": 1}]
        report = material_result(ir, materials).report
        if par_text is not None:
            with tempfile.TemporaryDirectory() as tmp:
                par = Path(tmp) / "surface.par"
                par.write_text(par_text)
                report = emit_materials(par, mesh_materials=materials, mesh_regions=mesh["regions"],
                                        active_models=active_models_from_ir(ir), temperature_K=300.0,
                                        effective_models=ir["physics"]["effective"], allow_lossy=True).report
        return emit(ir, mesh_qualification=mesh, materials_report=report)

    def test_scoped_lombardi_parameters(self):
        scope = 'Physics(RegionInterface="bulk/oxide") { Mobility(Enormal) }'
        material = 'MaterialInterface="Silicon/Oxide" {\n EnormalDependence {\n B = 4e7, 9e6\n }\n}\n'
        region = 'RegionInterface="oxide/bulk" {\n EnormalDependence {\n B = 3e7, 8e6\n }\n}\n'
        for par, expected in ((material, (4e5, 9e4)), (material + region, (3e5, 8e4)),
                              (region + material, (3e5, 8e4)),
                              (region + region.replace("3e7", "7e7"), (7e5, 8e4))):
            mu = self.plan(scope, par).decks[0]["solver"]["mobility"]
            self.assertEqual((mu["electron_lombardi"]["B"], mu["hole_lombardi"]["B"]), expected)
        for command, par in ((scope, region.replace("oxide/bulk", "drift/spacer")),
                             (scope, region + region.replace("3e7", "7e7").replace("oxide/bulk", "bulk/oxide")),
                             (scope + ' Physics(RegionInterface="drift/spacer") { Mobility(Enormal) }',
                              material + region)):
            with self.subTest(command=command, par=par), self.assertRaises(DeckEmitError):
                self.plan(command, par)

    def test_charge_and_surface_share_only_adjacent_pairs(self):
        result = self.plan('Physics(MaterialInterface="Oxide/Silicon") { '
                           'Traps((FixedCharge Conc=-2e10)) Mobility(Enormal) }')
        deck = result.decks[0]
        mu = deck["solver"]["mobility"]
        self.assertEqual(mu["model"], "masetti_lombardi")
        self.assertEqual(mu["surface"]["region_pairs"], [["bulk", "oxide"], ["drift", "spacer"]])
        self.assertEqual([row["regions"] for row in deck["interfaces"]],
                         [["oxide", "bulk"], ["spacer", "drift"]])
        self.assertEqual([row["fixed_charge_cm2"] for row in deck["interfaces"]], [-2e10]*2)

    def test_select_one_interface_or_union_independent_of_order(self):
        a = 'Physics(RegionInterface="oxide/bulk") { Mobility(Enormal) }\n'
        b = 'Physics(RegionInterface="drift/spacer") { Mobility(Enormal) }\n'
        def pairs(text):
            return self.plan(text).decks[0]["solver"]["mobility"]["surface"]["region_pairs"]
        self.assertEqual(pairs(a), [["bulk", "oxide"]])
        self.assertEqual(pairs(a+b), pairs(b+a))
        self.assertEqual(pairs(a+a), pairs(a))

    def test_nitride_aliases_match_both_imported_names(self):
        from vela_sdevice.deck_emit.interfaces import InterfaceTable
        mesh = {"regions": [{"name": "body", "material": "Si"},
                            {"name": "a", "material": "Nitride"},
                            {"name": "b", "material": "Si3N4"}],
                "region_interfaces": [{"regions": ["body", n], "edges": 1} for n in ("a", "b")]}
        for alias in ("Nitride", "Si3N4"):
            pairs = InterfaceTable(mesh).resolve({"scope": "MaterialInterface", "target": "Si/" + alias})
            self.assertEqual([r["name"] for _, r in pairs], ["a", "b"])

    def test_interface_rejections(self):
        for pair in ("bulk/spacer", "drift/oxide", "not_a_region/oxide", "bulk/bulk", "bulk"):
            for body in ("Mobility(Enormal)", "Traps(FixedCharge Conc=1e10)"):
                with self.subTest(pair=pair, body=body), self.assertRaises(DeckEmitError):
                    self.plan(f'Physics(RegionInterface="{pair}") {{ {body} }}')
        for bad in ("Mobility(Enormal(IALMob))", "Mobility(DopingDep)", "Mobility(Enormal PhuMob)"):
            with self.assertRaises(ValueError):
                self.plan(f'Physics(RegionInterface="bulk/oxide") {{ {bad} }}')
        with self.assertRaises(ValueError):
            self.plan('Physics { Mobility(Enormal) } Physics(RegionInterface="bulk/oxide") { Mobility(Enormal) }')


class SectionBoundaryTests(unittest.TestCase):
    def test_sti_binding_is_bijective_and_preserves_the_audited_load(self):
        from vela_sdevice.orchestrator.sti_ialmob import sti_terminal_roles, validate_sti_terminals

        roles = {"source": "s", "gate": "g", "drain": "out", "substrate": "b", "Psub": "pb"}
        ir = {"electrodes": [{"name": name, "voltage_V": 0,
                              "attributes": {"resist_ohm_um": 1e12} if name == "out" else {}}
                             for name in reversed(list(roles.values()))],
              "stages": [{"kind": "sweep", "goal": {"contact": "out", "voltage_V": 150}}]}
        profile = {"terminal_roles": roles}
        self.assertEqual(sti_terminal_roles(ir, profile), roles)
        mesh = {"contacts": [{"name": n, "adjacent_materials": ["SiO2" if n == "g" else "Si"]}
                             for n in roles.values()]}
        validate_sti_terminals(profile, mesh)
        with self.assertRaisesRegex(RunError, "duplicate projected terminal"):
            validate_sti_terminals(profile, {"contacts": mesh["contacts"] + mesh["contacts"][:1]})
        with self.assertRaisesRegex(RunError, "projected terminal"):
            validate_sti_terminals({"terminal_roles": dict(roles, gate="s", source="g")}, mesh)
        for bad in ({}, {"terminal_roles": None}, {"terminal_roles": list(roles)},
                    {"terminal_roles": dict(roles, gate=["g"])},
                    {"terminal_roles": dict(roles, gate="s")},
                    {"terminal_roles": dict(roles, source="out", drain="s")}):
            with self.assertRaisesRegex(RunError, "E407"):
                sti_terminal_roles(ir, bad)
        ir["stages"][0]["additional_goals"] = [{"contact": "s", "voltage_V": 1}]
        with self.assertRaisesRegex(RunError, "E407"):
            sti_terminal_roles(ir, profile)

    def test_unverified_ialmob_diagnostics_cannot_be_consumed(self):
        from vela_sdevice.orchestrator.ialmob import qualify_ialmob, require_native_ialmob

        finding = {"severity": "fatal", "id": "E106", "text": "Enormal(IALMob)"}
        warning = {"severity": "warning", "id": "W101", "text": "unrelated"}
        ir = {"errors": [finding, warning], "preprocessor_findings": [],
              "physics": {"effective": [{"key": "Mobility.Enormal", "finding_id": "E106"}]}}
        require_native_ialmob(ir, "expected IALMob")
        result = qualify_ialmob(ir)
        self.assertEqual(result["errors"], [warning])
        self.assertEqual(ir["errors"], [finding, warning])
        for other in (dict(ir, errors=[finding, dict(finding, id="E118")]),
                      dict(ir, errors=[dict(finding, text="Other")]),
                      dict(ir, preprocessor_findings=["unknown"])):
            with self.assertRaisesRegex(RunError, "expected IALMob"):
                require_native_ialmob(other, "expected IALMob")
            with self.assertRaisesRegex(RunError, "E407"):
                qualify_ialmob(other)

    def test_trenchgate_dc_policy_requires_the_complete_box_bundle(self):
        from vela_sdevice.device_policy import trenchgate_dc_policy

        decks = [{"discretization": {"poisson_charge_volume_policy": "material_local_box"},
                  "sweep": {"mode": "iv"}} for _ in range(5)]
        self.assertEqual(trenchgate_dc_policy(decks), "mos")
        self.assertEqual(trenchgate_dc_policy(decks[:3]), "diode")
        with self.assertRaisesRegex(ValueError, "sequence"):
            trenchgate_dc_policy(decks[:4])
        decks[-1]["discretization"].clear()
        with self.assertRaisesRegex(ValueError, "material-local"):
            trenchgate_dc_policy(decks)

    def test_legacy_balance_profiles_bind_actual_contacts_before_fingerprinting(self):
        for profile, names in (("bjt-m0-v1", ["low", "drive", "probe"]),
                               ("transport-idvd-v1", ["g", "s", "b", "d"])):
            options = SimpleNamespace(numerics_profile=profile)
            ir = {"verdict": {"accepted": True}, "electrodes": [{"name": n} for n in names]}
            _, original, _ = resolve_configuration(options)
            data, updated, _ = resolve_configuration(options, ir=ir)
            self.assertEqual(data["sweep"]["diagnostics"]["terminal_balance"]["contacts"], names)
            self.assertNotEqual(updated["effective_sha256"], original["effective_sha256"])
            self.assertEqual(resolve_configuration(options)[1], original)
            ir["electrodes"][-1]["name"] = names[0]
            with self.assertRaisesRegex(ValueError, "distinct"):
                resolve_configuration(options, ir=ir)

    def test_material_and_region_models_use_the_same_si_operator(self):
        source = (REPO / "reference_tcad/singledevice_sentaurus2018/ci_u2022_12/singledevice_idvg.cmd").read_text()
        from vela_sdevice.box_transport import BoxTransport, DGInterface
        from vela_sdevice.physics_selection import bind_physics
        def parse(text):
            ir = parse_cmd_text(text, path_name="scopes.cmd")
            self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
            return ir
        ref = parse(source)
        local = parse(source.replace("  Mobility(", '}\nPhysics(Material="Silicon") {\n  Mobility(')
                      .replace("  Recombination(", '}\nPhysics(Region="body") {\n  Recombination('))
        self.assertEqual(ref["physics"]["effective"], local["physics"]["effective"])
        interface = DGInterface(0.01, 1, 2)
        self.assertEqual(BoxTransport.from_command(local, interface=interface),
                         BoxTransport.from_command(ref, interface=interface))
        regions = [{"name": "body", "material": "Si"}, {"name": "gate", "material": "PolySilicon"}]
        self.assertEqual([s["regions"] for s in bind_physics(local["physics"], regions)], [["body"], ["body"]])
        with self.assertRaisesRegex(ValueError, "uncovered silicon regions: other"):
            bind_physics(local["physics"], regions + [{"name": "other", "material": "Si"}])
        with self.assertRaisesRegex(ValueError, "Region=body"):
            bind_physics(local["physics"], [{"name": "elsewhere", "material": "Si"}])

    def test_standalone_deck_rejects_scopes_or_parameters_from_another_mesh(self):
        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        report = material_result(ir).report
        report["region_parameters"] = [{"material": "Si", "sources": [{"region": "other"}]}]
        with self.assertRaisesRegex(DeckEmitError, "regional PAR inputs"):
            emit(ir, materials_report=report)
        del report["region_parameters"]
        report["effective_models"] = report["effective_models"][:-1]
        with self.assertRaisesRegex(DeckEmitError, "different Physics"):
            emit(ir, materials_report=report)
        ir["physics"]["scoped"] = [{"scope": "Region", "target": "absent", "line": 1,
                                    "models": ir["physics"]["global"]}]
        with self.assertRaisesRegex(DeckEmitError, "Region=absent"):
            emit(ir)

    def test_stage_math_does_not_mutate_the_physics_template(self):
        from vela_sdevice.deck_emit.physics import emit_physics
        from vela_sdevice.deck_emit.math_controls import apply_precision, apply_stage_math

        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        template = emit_physics(ir, material_result(ir).report, [])
        original = deepcopy(template)
        solver = deepcopy(template)
        math_cfg = dict(ir["math"], arithmetic_precision="extended80",
                        aval_derivatives=False, aval_postprocessing=True)
        apply_precision(solver, math_cfg, mixed_population=False)
        apply_stage_math(math_cfg, solver, {}, {}, [], 0)
        self.assertTrue(solver["require_end_to_end_precision"])
        self.assertEqual(solver["impact_ionization"]["model"], original["impact_ionization"]["model"])
        self.assertEqual(solver["impact_ionization"]["source_jacobian"], "frozen")
        self.assertEqual(solver["impact_ionization"]["coupling_mode"], "postprocess_only")
        self.assertEqual(template, original)

    def test_initialization_groups_preserve_original_solve_sequence(self):
        from vela_sdevice.transport_controls import group_stages

        stages = [{"kind": kind, "index": i, "statement_index": i, "outputs": {"plot_files": []},
                   "equations": ["Poisson"] if not i else ["Poisson", "Electron", "Hole"]} for i, kind in
                  enumerate(("initial", "initial", "initial", "sweep", "save", "load"))]
        ordinary = group_stages(stages, split_electron_initialization=False)
        split = group_stages(stages, split_electron_initialization=True)
        # Only the leading Poisson seed can be folded. Run the second carrier solve separately.
        self.assertEqual([len(g) for g in ordinary], [2, 1, 1, 1, 1])
        self.assertEqual([len(g) for g in split], [1] * 6)
        self.assertEqual([s for group in ordinary for s in group], stages)
        ordinary[0][0]["index"] = 99
        self.assertEqual(stages[0]["index"], 0)
        self.assertEqual(split[0][0]["index"], 0)


class SolvePlanTests(unittest.TestCase):
    def command(self, solve, math=""):
        return parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par" Current="iv"}
            Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
            ''' + math + " Solve {" + solve + "}", path_name="arbitrary.cmd")

    def plan(self, solve, math=""):
        ir = self.command(solve, math)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        return emit(ir)

    def test_observable_poisson_and_repeated_coupled_are_separate(self):
        result = self.plan('''Poisson Plot(FilePrefix="electrostatic")
            Coupled { Poisson Electron Hole } Coupled { Hole Electron Poisson }
            Quasistationary(Goal{Name="left" Voltage=-1}) { Poisson }''')
        self.assertEqual([d["solver"]["method"] for d in result.decks],
                         ["poisson_only", "newton", "newton", "poisson_only"])
        self.assertEqual(result.input_stages, {1: 0, 2: 1, 3: 2})
        self.assertEqual(result.stage_plan["stages"][0]["vtu_write"]["after_stage"], ["electrostatic_des.vtu"])
        for equations in ("", "Poisson Poisson", "Poisson Hole", "Electron Hole", "Poisson Electron"):
            with self.subTest(equations=equations), self.assertRaises(DeckEmitError):
                self.plan("Coupled {" + equations + "}")

    def test_sweep_body_must_be_unambiguous(self):
        for body in ("", "Poisson Coupled {Poisson Electron Hole}", 'Poisson Save(FilePrefix="x")',
                     'Poisson NewCurrentPrefix="lost"', 'Poisson Set("left" mode current)'):
            with self.subTest(body=body):
                ir = self.command('Quasistationary(Goal{Name="left" Voltage=1}) {' + body + '}')
                self.assertFalse(ir["verdict"]["accepted"])

    def test_restore_named_state_mode_dependencies_and_outputs(self):
        result = self.plan('''Poisson Coupled { Poisson Electron Hole } Save(FilePrefix="eq")
            Plot(FilePrefix="saved") Set("left" mode current)
            Quasistationary(Goal{Name="left" Current=1e-6}) { Coupled { Poisson Electron Hole } }
            Save(FilePrefix="biased") NewCurrentPrefix="branch_" Load(FilePrefix="eq")
            Quasistationary(Goal{Name="left" Voltage=1}) { Coupled { Poisson Electron Hole } }
            Load(FilePrefix="biased")
            Quasistationary(Goal{Name="right" Voltage=1}) { Coupled { Poisson Electron Hole } }''')
        self.assertEqual(result.input_stages, {1: 0, 2: 0, 3: 2, 4: 1, 5: 4})
        self.assertNotIn("fixed_contact_current", result.decks[3]["sweep"])
        self.assertEqual(result.decks[5]["sweep"]["fixed_contact_current"],
                         {"contact": "left", "value_A_per_um": 1e-6})
        with tempfile.TemporaryDirectory() as root:
            write_stage_plan(Path(root), result)
            stages = json.loads((Path(root) / "solve_resolution.json").read_text())["stages"]
        self.assertEqual(stages[0]["plot"]["after_stage"], ["saved_des.vtu"])
        self.assertEqual(len(stages[0]["commands"]), 2)
        self.assertEqual(stages[4]["input_stage"], 1)
        self.assertEqual(stages[4]["current_file"], "branch_" + stages[0]["current_file"])
        self.assertEqual(stages[4]["current_mode_contacts"], ["left"])

    def test_save_must_not_alias_another_checkpoint(self):
        for first, second in (("eq", "eq"), ("eq", "eq_des.dat"), ("Same", "same")):
            with self.subTest(first=first, second=second), self.assertRaises(DeckEmitError):
                self.plan(f'Poisson Save(FilePrefix="{first}") Poisson Save(FilePrefix="{second}")')
        with self.assertRaisesRegex(DeckEmitError, "overwritten"):
            self.plan('Poisson Save(FilePrefix="stage01_state.sav") Poisson')

    def test_multi_voltage_ramp_and_rebased_step_sizes(self):
        result = self.plan('''Coupled {Poisson Electron Hole}
            Quasistationary(MaxStep=.05 Goal{Name="left" Voltage=0} Goal{Name="right" Voltage=-1})
            { Coupled {Poisson Electron Hole} CurrentPlot(Time=(0;0.5;1)) }''',
            'Math {BreakCriteria {Voltage(Contact="right" MinVal=-0.4) Current(Contact="left" AbsVal=5)}}')
        sweep = result.decks[1]["sweep"]
        self.assertEqual(sweep["contact"], "right")
        self.assertEqual(sweep["initial_step"], .05)
        self.assertEqual(sweep["breakdown"]["voltage_min_V"], -.4)
        self.assertEqual(sweep["breakdown"]["current_abs_A_per_um"], 5)
        updated = rebase_stage(result, 1, {"left": .25, "right": -.5})
        ramp = updated.decks[1]["sweep"]
        self.assertEqual(ramp["contact"], "left")
        self.assertEqual(ramp["initial_step"], .0125)
        self.assertEqual(ramp["voltage_goals"], [{"contact": "right", "start_V": -.5, "stop_V": -1}])
        self.assertEqual(updated.stage_plan["stages"][1]["electrode_voltages_goal_V"], {"left": 0, "right": -1})

    def test_series_resume_keeps_outer_and_inner_voltage_separate(self):
        ir = self.command('''Coupled { Poisson Electron Hole }
            Quasistationary(Goal{Name="left" Voltage=10}) {Coupled {Poisson Electron Hole}}
            Save(FilePrefix="turn") Load(FilePrefix="turn")
            Quasistationary(Goal{Name="left" Voltage=15}) {Coupled {Poisson Electron Hole}}''')
        ir["electrodes"][0]["attributes"]["resist_ohm_um"] = 1e6
        result = rebase_stage(emit(ir), 2, {"left": 3.25}, update_saved_state=True, supply_V=5)
        self.assertEqual(result.stage_plan["stages"][2]["restored_supply_V"], 5)
        load = result.decks[2]["sweep"]
        self.assertEqual(load["start"], 3.25)
        ramp = result.decks[3]["sweep"]
        self.assertEqual(ramp["start"], 5)
        self.assertEqual(ramp["initial_step"], 1)
        self.assertEqual(ramp["external_circuit"]["initial_inner_voltage_V"], 3.25)

    def test_current_hold_after_partial_stop_uses_measured_current(self):
        plan = self.plan('''Coupled { Poisson Electron Hole } Set("left" mode current)
            Quasistationary(Goal{Name="left" Current=1e-5}) {Coupled {Poisson Electron Hole}}
            Save(FilePrefix="turn") Load(FilePrefix="turn")
            Quasistationary(Goal{Name="right" Voltage=.5}) {Coupled {Poisson Electron Hole}}''')
        result = rebase_stage(plan, 2, {"left": .35}, update_saved_state=True, current_A_per_um=2e-6)
        self.assertEqual(result.decks[3]["sweep"]["fixed_contact_current"]["value_A_per_um"], 2e-6)
        self.assertEqual(result.stage_plan["stages"][3]["electrode_voltages_start_V"]["left"], .35)

    def test_invalid_step_goals_and_criteria(self):
        for invalid in ('MinStep=.4 InitialStep=.2', 'Decrement=1', 'Increment=.9', 'MaxStep=0',
                        'Goal{Name="absent" Voltage=-1}'):
            with self.subTest(invalid=invalid), self.assertRaises(DeckEmitError):
                self.plan('Quasistationary(Goal{Name="left" Voltage=1} ' + invalid + ') { Poisson }')
        for bad in ('AbsVal=0', 'MinVal=1 MaxVal=1', ''):
            with self.subTest(bad=bad), self.assertRaises(DeckEmitError):
                self.plan("Poisson", 'Math { BreakCriteria { Voltage(Contact="left" ' + bad + ') } }')


class NumericalStrategyTests(unittest.TestCase):
    def test_frozen_effective_profiles_including_decimal_tokens(self):
        # Effective configurations at 5a1386e5, before factoring the presets.
        expected = {
            "bjt-m1-v1": "76669534b8ac70dd78b82cafcc04b7f633dddcb7aa2f7b95ffd80aa8ff1e58f1",
            "bjt-m0-v1": "8a7860f221d872d1e4e4286d4d300579c78084939a9d3f07d3a33a021e28f5b3",
            "bjt-current-bc-v1": "95adff7c32a9e0775d2a7bfb519f0bbea8bb9f52f3fde0cd0a6556a511368c85",
            "bvmethods-method-v1": "a615827c8173209a23706667de05f76d738f0eec245bb0258dac30afe24f37fb",
            "singledevice-idvg-v1": "d3c3f3f1f217f32c55dbd8b212d1c076900b98572b760b80f2bfef594462c1c0",
            "transport-idvd-v1": "627b8b7ba0cbe30f98ad43d8647ad034384ac2ec178535717f8046d10479567b",
            "transport-dg-idvd-v1": "c8d25fd9324c1a42ff1b09c6f824f493ad2d4c2b7cf25dee7a7518ce00a96de1",
            "transport-idvg-v1": "a877884aa6cb6f198378438edd3857bf0e18504be39f23f35e310c3d6056773a",
            "transport-deep-off-v1": "6ce8f431bea1815a7e3590ac7e65a85020ce238245a01223b3db19507238eeba",
            "transport-dg-idvg-v1": "3d7f2513b54b7a1ca3434b4b9137f5240d06f489515b25d36c55539a0dbf78f7",
            "pn2d-bv-legacy-v1": "107ce016e36d52e94c9fcb4caefccb2e4618ba98019c73bd30721ad9b4b0640b",
            "pn2d-bv-compensated-v1": "3eb47ec45f95ecbbdb1006cec389b0bd9e0ec80668ff548df24e94b9c8719c0a",
            "singledevice-idvg-workbench-v1": "da68f784001ae5791e69ab1d228a950e7d4ad3dde9ecabaac71b136253643f1b"
        }
        self.assertEqual(set(PROFILES), set(expected))
        for name, fingerprint in expected.items():
            with self.subTest(profile=name):
                _, source, _ = resolve_configuration(SimpleNamespace(numerics_profile=name))
                self.assertEqual(source["effective_sha256"], fingerprint)

    def test_tri3_operator_is_independent_of_plot_and_history(self):
        def selected(**kwargs):
            return resolve_configuration(SimpleNamespace(coupled_operator="tri3_qf", **kwargs))

        operator, _, _ = selected()
        self.assertEqual(operator, {"schema": "vela.sdevice_sidecar.v1",
                                    "bvmethods_operator_profile": "bvmethods_tri3_qf"})
        self.assertNotIn("sweep", selected(diagnostic=["solver-history"])[0])
        self.assertNotIn("solver", selected(basic_state_plot=True)[0])
        complete, source, _ = selected(basic_state_plot=True, diagnostic=["solver-history"])
        legacy, archived, _ = resolve_configuration(SimpleNamespace(numerics_profile="bvmethods-method-v1"))
        self.assertEqual(json.dumps(complete), json.dumps(legacy))
        self.assertEqual(source["effective_sha256"], archived["effective_sha256"])
        self.assertNotIn("profile", source)
        complete["sweep"]["vtk_fields"].clear()
        self.assertEqual(selected(basic_state_plot=True)[0]["sweep"], legacy["sweep"])
        with self.assertRaisesRegex(ValueError, "requires"):
            resolve_configuration(SimpleNamespace(basic_state_plot=True))
        for conflict in (dict(pn2d_population=True), dict(slot_reference_deck="grid.json"),
                         dict(numerics_profile="bjt-m1-v1"), dict(vela_config="custom.json")):
            with self.assertRaises(ValueError):
                selected(**conflict)

    def test_reference_measurements_select_controls_without_cmd_names(self):
        from run_reference_u2022_ci import numerics_arguments

        self.assertEqual(numerics_arguments("bjt_m1"), ["--population-linear-defect", "eft"])
        for case in ("bjt_m0", "bjtcurrentbc"):
            self.assertEqual(numerics_arguments(case), ["--bipolar-population", "--population-linear-defect", "eft"])
        for case in ("transportmodels_idvd", "transportmodels_idvg",
                     "transportmodels_dg_idvd", "transportmodels_dg_idvg"):
            self.assertEqual(numerics_arguments(case), ["--mos-box-transport"])
        self.assertEqual(numerics_arguments("transportmodels_idvg", deep_off=True),
                         ["--mos-box-transport", "--compensated-population"])
        with self.assertRaises(ValueError):
            numerics_arguments("transportmodels_dg_idvg", deep_off=True)
        self.assertEqual(numerics_arguments("singledevice_idvg_linear"),
                         ["--mos-box-transport", "--dg-interface", "0.0201099255", "2.596802987", "2.596802987"])
        self.assertEqual(numerics_arguments("schottky_iv"), [])

    def test_calibrated_box_follows_solve_branches_and_matches_original(self):
        from vela_sdevice.orchestrator.configuration import select_transport
        from run_reference_u2022_ci import numerics_arguments

        text = (REPO / "reference_tcad/singledevice_sentaurus2018/ci_u2022_12/singledevice_idvg.cmd").read_text()
        args = numerics_arguments("singledevice_idvg_linear")
        options = SimpleNamespace(mos_box_transport=True, dg_interface=list(map(float, args[2:])))

        def select(cmd):
            return select_transport(options, parse_cmd_text(cmd, path_name="renamed.cmd"))

        box = select(text)
        self.assertEqual(box.active_stages, (0, 1, 2, 4, 5))
        for mode in (None, "outer", "monolithic_box"):
            options.dg_coupling = mode
            old = SimpleNamespace(numerics_profile="singledevice-idvg-v1", dg_coupling=mode)
            selected, provenance, _ = resolve_configuration(options, transport=box)
            legacy, profile, _ = resolve_configuration(old)
            self.assertEqual(provenance["effective_sha256"], profile["effective_sha256"])
            self.assertEqual(selected, legacy)
        renamed = text.replace('"drain"', '"d"').replace('"gate"', '"g"').replace("singledevice_init", "start")
        self.assertEqual(select(renamed).ramps, ("d", "g"))
        first, tail = renamed.split('Load(FilePrefix=')
        self.assertEqual(select(first + "}").active_stages, (0, 1, 2))
        # Reuse the same equilibrium for a third drain bias.
        extra = renamed.rsplit("}", 1)[0] + 'Load(FilePrefix=' + tail.replace("Voltage=1.1", "Voltage=1.6")
        self.assertEqual(select(extra).active_stages, (0, 1, 2, 4, 5, 7, 8))
        options.dg_interface = [-0.1, 1.5, 2.25]
        dg = select(text).controls()["solver"]["electron_quantum_potential"]
        self.assertEqual(dg["sentaurus_interface_insulator_half_jump_offset"], -0.1)
        self.assertEqual(dg["sentaurus_interface_insulator_at_silicon_reaction_weight"], 1.5)
        self.assertEqual(dg["sentaurus_interface_insulator_at_polysilicon_reaction_weight"], 2.25)

    def test_calibration_is_explicit_and_rejects_unqualified_branches(self):
        from vela_sdevice.box_transport import BoxTransport, DGInterface
        from vela_sdevice.orchestrator.configuration import select_transport
        for params in [(1.01, 1, 1), (float("nan"), 1, 1), (0, 0, 1), (0, 1, float("inf"))]:
            with self.assertRaises(ValueError):
                DGInterface(*params)
        source = REPO / "reference_tcad/singledevice_sentaurus2018/ci_u2022_12/singledevice_idvg.cmd"
        text = source.read_text()
        ir = parse_cmd_text(text, path_name=source.name)
        interface = DGInterface(0, 1, 1)
        with self.assertRaisesRegex(ValueError, "--mos-box-transport"):
            select_transport(SimpleNamespace(dg_interface=(0, 1, 1)), ir)
        with self.assertRaises(ValueError):
            BoxTransport.from_command(ir)
        with self.assertRaises(ValueError):
            BoxTransport.from_command(ir, interface=interface, compensated=True)
        for change in (text.replace("Temperature = 300", "Fermi Temperature = 300"),
                       text.replace("TempDependence", ""), text.replace("GradQuasiFermi", "Eparallel"),
                       text.replace('Name="drain" Voltage=1.1', 'Name="source" Voltage=1.1'),
                       text.replace('Load(FilePrefix="singledevice_init")', 'Load(FilePrefix="wrong")')):
            with self.assertRaises(ValueError):
                BoxTransport.from_command(parse_cmd_text(change, path_name=source.name), interface=interface)

    def test_slot_policy_preserves_unrelated_command_findings(self):
        from vela_sdevice.slot_transport import SlotTransport
        keys = ("Mobility.Enormal", "Mobility.HighFieldSaturation", "Recombination.SRH", "Recombination.Auger")
        ir = {"physics": {"effective": [{"key": k, "parameters": {"doping_dependence": True}} for k in keys],
                          "fixed_charges": []}, "electrodes": [{"attributes": {}}],
              "math": {"arithmetic_precision": "extended80"},
              "errors": [{"id": "E118", "section": "Math", "text": s}
                         for s in ("AvalDensGradQF", "ElementVolumeAvalanche", "Other")]}
        fixed = SlotTransport.from_command(ir)
        self.assertTrue(fixed.fixed_bias)
        self.assertEqual(fixed.narrowing, "bennett_wilson")
        self.assertEqual(fixed.for_binding(ir), ir)
        models = ir["physics"]["effective"]
        models.append({"key": "Recombination.Avalanche", "parameters": {"driving_force": "GradQuasiFermi"}})
        branch = SlotTransport.from_command(ir)
        self.assertFalse(branch.fixed_bias)
        self.assertEqual(branch.for_binding(ir)["errors"], ir["errors"][2:])
        self.assertEqual(len(ir["errors"]), 3)
        ir["errors"].pop(0)
        self.assertEqual(SlotTransport.from_command(ir).for_binding(ir), ir)
        ir["math"]["arithmetic_precision"] = "double"
        with self.assertRaisesRegex(ValueError, "precision"):
            SlotTransport.from_command(ir)
        models.append({"key": "EffectiveIntrinsicDensity.OldSlotboom"})
        self.assertEqual(SlotTransport.from_command(ir).narrowing, "old_slotboom")
        models.append({"key": "EffectiveIntrinsicDensity.BennettWilson"})
        with self.assertRaisesRegex(ValueError, "one bandgap"):
            SlotTransport.from_command(ir)

    def test_slot_geometry_and_material_identities_are_independent_of_paths(self):
        from vela_sdevice.orchestrator.slot_ialmob import _input_groups
        keys = ("mesh", "native_grid", "dfise_grid", "geometry_file", "avalanche_geometry_file",
                "transport_couples", "par", "poly_material_par", "material", "doping", "dfise_doping")
        data = {k: {"path": "before/" + k, "sha256": "a" * 64} for k in keys}
        expected = _input_groups(data)
        for key in keys:
            data[key]["path"] = "after/" + key
        self.assertEqual(_input_groups(data), expected)
        for key, group in (("transport_couples", "geometry"), ("material", "material"),
                           ("poly_material_par", "material"), ("dfise_doping", "doping")):
            changed = _input_groups({**data, key: {"sha256": "b" * 64}})
            self.assertEqual([k for k in expected if changed[k] != expected[k]], [group])

    def test_bipolar_controls_follow_boundary_roles_and_cmd_references(self):
        from vela_sdevice.orchestrator.configuration import select_transport

        for folder, file, profile in (("genius_bjt_sentaurus2022", "bjt_m0_des.cmd", "bjt-m0-v1"),
                                      ("bjtcurrentbc_sentaurus2022", "bjtcurrentbc_des.cmd", "bjt-current-bc-v1")):
            text = (REPO / "reference_tcad" / folder / "ci_u2022_12" / file).read_text(encoding="utf-8")
            options = SimpleNamespace(bipolar_population=True, population_linear_defect="eft")
            ir = parse_cmd_text(text, path_name="bipolar.cmd")
            transport = select_transport(options, ir)
            active, source, _ = resolve_configuration(options, transport=transport)
            old, prior, _ = resolve_configuration(SimpleNamespace(numerics_profile=profile))
            self.assertEqual(source["effective_sha256"], prior["effective_sha256"])
            self.assertEqual(json.dumps(active), json.dumps(old))
            renamed = text.replace("emitter", "low").replace("base", "drive").replace("collector", "readout")
            other = parse_cmd_text(renamed, path_name="device.cmd")
            other["math"].update(digits=6, err_ref_hole_cm3=4e8)
            selected = select_transport(SimpleNamespace(bipolar_population=True), other)
            self.assertEqual(set(selected.contacts), {"drive", "low", "readout"})
            mesh = {"materials": ["Si"], "contacts": [{"name": n} for n in reversed(selected.contacts)]}
            selected.validate_mesh(mesh)
            mesh["materials"].append("SiO2")
            with self.assertRaisesRegex(ValueError, "silicon"):
                selected.validate_mesh(mesh)
            settings = selected.controls()
            self.assertEqual(settings["solver"]["population_linear_defect"], "mp100")
            self.assertEqual(settings["solver"]["population_update_convergence"],
                             {"digits": 6, "electron_reference_cm3": 1e7, "hole_reference_cm3": 4e8})
            if transport.current:
                self.assertIn("voltage_to_current", settings["sweep"])
                other["stages"][-1]["current_mode_contacts"] = ["low"]
                with self.assertRaisesRegex(ValueError, "hold the first"):
                    select_transport(options, other)
            else:
                balance = settings["sweep"]["diagnostics"]["terminal_balance"]
                self.assertEqual(balance["contacts"], list(selected.contacts))
            ir["physics"]["effective"].append({"key": "Fermi", "parameters": {}})
            with self.assertRaisesRegex(ValueError, "Boltzmann"):
                select_transport(options, ir)

    def test_box_transport_resolves_cmd_equations_and_terminal_roles(self):
        from vela_sdevice.box_transport import BoxTransport

        root = REPO / "reference_tcad/transportmodels_sentaurus2022/ci_u2022_12"
        for file_id, compensated, profile in (
                (12, False, "transport-idvd-v1"), (13, False, "transport-dg-idvd-v1"),
                (6, False, "transport-idvg-v1"), (7, False, "transport-dg-idvg-v1"),
                (6, True, "transport-deep-off-v1")):
            text = (root / f"pp{file_id}_des.cmd").read_text(encoding="utf-8")
            box = BoxTransport.from_command(parse_cmd_text(text, path_name="mos.cmd"), compensated=compensated)
            for coupling in (None, "outer", "monolithic_box") if box.quantum else (None,):
                selected, source, _ = resolve_configuration(
                    SimpleNamespace(mos_box_transport=True, dg_coupling=coupling), transport=box)
                legacy, previous, _ = resolve_configuration(SimpleNamespace(numerics_profile=profile,
                                                                            dg_coupling=coupling))
                self.assertEqual(source["effective_sha256"], previous["effective_sha256"])
                self.assertEqual(json.dumps(selected), json.dumps(legacy))
                self.assertNotIn("profile", source)
            renamed = text.replace('"gate"', '"control"').replace('"drain"', '"output"')
            other = BoxTransport.from_command(parse_cmd_text(renamed, path_name="x.cmd"), compensated=compensated)
            self.assertIn("control", other.contacts)
            self.assertEqual(other.ramps[0], "output")
            mesh = {"materials": ["Si", "SiO2", "PolySilicon"],
                    "contacts": [{"name": n, "adjacent_materials": ["PolySilicon" if n == "control" else "Si"]}
                                 for n in reversed(other.contacts)]}
            other.validate_mesh(mesh)
            controls = other.controls()
            balance = controls["sweep"]["diagnostics"]["terminal_balance"]
            self.assertEqual(balance["contacts"], list(other.contacts))
            self.assertEqual(controls["solver"], box.controls()["solver"])
            for c in mesh["contacts"]:
                c["adjacent_materials"] = ["PolySilicon" if c["name"] == "output" else "Si"]
            with self.assertRaisesRegex(ValueError, "polysilicon gate"):
                other.validate_mesh(mesh)

    def test_box_transport_does_not_guess_physics_or_compensation(self):
        from vela_sdevice.box_transport import BoxTransport

        root = REPO / "reference_tcad/transportmodels_sentaurus2022/ci_u2022_12"
        def command(n):
            return parse_cmd_text((root / f"pp{n}_des.cmd").read_text(encoding="utf-8"), path_name="mos.cmd")

        for n in (7, 12, 13):
            with self.assertRaisesRegex(ValueError, "classical gate sweep"):
                BoxTransport.from_command(command(n), compensated=True)
        ir = command(6)
        ir["stages"][-1]["goal"] = ir["stages"][-2]["goal"]
        with self.assertRaisesRegex(ValueError, "voltage goals"):
            BoxTransport.from_command(ir)
        ir = command(7)
        ir["stages"][-1]["equations"].remove("eQuantumPotential")
        with self.assertRaisesRegex(ValueError, "equation sets"):
            BoxTransport.from_command(ir)
        ir = command(6)
        ir["physics"]["effective"] = [m for m in ir["physics"]["effective"] if m["key"] != "Fermi"]
        with self.assertRaisesRegex(ValueError, "Fermi"):
            BoxTransport.from_command(ir)
        with self.assertRaisesRegex(ValueError, "density-gradient"):
            resolve_configuration(SimpleNamespace(mos_box_transport=True, dg_coupling="outer"),
                                  transport=BoxTransport.from_command(command(6)))

    def test_dg_controls_are_local_to_one_invocation(self):
        options = SimpleNamespace(numerics_profile="transport-dg-idvg-v1", dg_coupling="monolithic_box")
        changed, _, _ = resolve_configuration(options)
        options.dg_coupling = "outer"
        original, _, _ = resolve_configuration(options)
        self.assertEqual(changed["solver"]["electron_quantum_potential"]["coupling_mode"], "monolithic_box")
        self.assertNotIn("coupling_mode", original["solver"]["electron_quantum_potential"])
        self.assertNotIn("electron_quantum_potential", json.loads(PROFILES["transport-idvg-v1"])["solver"])

    def test_population_selection_requires_supported_physics_and_voltage_control(self):
        sweep = {"kind": "sweep", "goal": {"voltage_V": 1, "contact": "renamed"},
                 "equations": ["Poisson", "Electron", "Hole"]}
        ir = {"stages": [sweep], "electrodes": [], "math": {"rel_err_control": True, "aval_derivatives": False}}
        solver = {"mobility": {"model": "constant"}, "impact_ionization": {"model": "none"},
                  "recombination": ["srh"]}
        contacts = [{"name": "renamed", "type": "schottky"}, {"name": "bulk", "type": "ohmic"}]

        def selection():
            return select_voltage_strategies(
                ir, solver, {"materials": ["Si"]}, contacts, set(), interface_parallel_hfs=False,
                two_terminal=False, slot_context=None, sidecar=None).population

        self.assertEqual(selection(), "thermionic silicon diode")
        sweep["current_mode_contacts"] = ["bulk"]
        self.assertIsNone(selection())
        sweep["current_mode_contacts"] = []
        solver["recombination"].append("auger")
        self.assertIsNone(selection())

    def test_obtuse_reference_does_not_allow_solver_overrides(self):
        args = ("double", "sentaurus_u2022_12", None, "auto", [])
        self.assertTrue(allow_obtuse_reference(*args, {"stage_vtk_bias_points": {"1": [-1]}}))
        self.assertFalse(allow_obtuse_reference(*args, {"solver": {}}))
        self.assertFalse(allow_obtuse_reference("extended80", *args[1:], None))


class DeckEmitterTests(unittest.TestCase):
    def test_process_diode_populations_and_piecewise_current_plot(self):
        text = """
            File { Grid="device.grd" Parameter="models.par" }
            Electrode { { Name="a" Voltage=0 } { Name="b" Voltage=0 } }
            Physics { Mobility(DopingDependence HighFieldSaturation(GradQuasiFermi)) }
            Math { Iterations=12 RHSmax=1e20 RHSFactor=1e20 NotDamped=20 }
            Solve {
              Poisson
              Quasistationary(Goal {Name="a" Voltage=0}) { Coupled { Poisson Electron Hole } }
              Quasistationary(Goal {Name="a" Voltage=5}) {
                Coupled { Poisson Electron Hole }
                CurrentPlot(Time=(Range=(0 0.5) Intervals=20; Range=(0.5 0.75) Intervals=20;
                                  Range=(0.75 1) Intervals=10))
              }
            }
        """
        strict = parse_cmd_text(text, path_name="device.cmd")
        self.assertIn("E118", strict["verdict"]["fatal_ids"])
        ir = parse_cmd_text(text, path_name="device.cmd", record_unmapped_rhs=True)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual([(item["keyword"], item["value"], item["finding_id"]) for item in ir["math"]["ignored"]],
                         [("RHSmax", "1e20", "W102"), ("RHSFactor", "1e20", "W102")])
        for malformed in ("RHSmax=-1", "RHSFactor=0", "RHSFactor=1e999"):
            self.assertFalse(parse_cmd_text(text.replace("RHSmax=1e20", malformed),
                                            path_name="invalid.cmd", record_unmapped_rhs=True)["verdict"]["accepted"])
        materials = ("Si", "Gas")
        mesh = qualification(ir, materials)
        plan = emit(ir, mesh_qualification=mesh, materials_report=material_result(ir, materials).report,
                    options=EmitOptions(two_terminal_population=True))
        self.assertEqual(plan.decks[0]["sweep"]["initialization"], {"mode": "poisson_block", "poisson_max_iter": 12})
        for deck in plan.decks:
            self.assertEqual(deck["mesh_geometry"]["cell_box_policy"], "average_intersection")
            self.assertEqual(deck["mesh_geometry"]["poisson_permittivity_policy"], "cell_material")
            self.assertEqual(deck["discretization"]["poisson_charge_volume_policy"], "material_local_box")
            self.assertEqual(deck["solver"]["recombination_volume_policy"], "material_local_box")
            mobility = deck["solver"]["mobility"]
            self.assertEqual(mobility["high_field_gradient_discretization"], "element_box_vertex")
            self.assertTrue(mobility["jacobian_field_derivatives"])
            self.assertEqual(mobility["edge_averaging"], "element_box")
            self.assertEqual(deck["solver"]["region_resolved_interface_assembly"]["transport_edge_geometry"],
                             "element_box")
        times = plan.stage_plan["stages"][-1]["plt_write"]
        expected = [i/40 for i in range(21)] + [i/80 for i in range(41, 61)] + [i/40 for i in range(31, 41)]
        self.assertEqual(len(times), len(expected))
        for t, ref in zip(times, expected):
            self.assertAlmostEqual(t, ref)

    def test_local_current_break_only_applies_to_its_sweep(self):
        text = """
            File { Grid="device.grd" Parameter="models.par" }
            Electrode { { Name="a" Voltage=0 Resistance=1e8 } { Name="b" Voltage=0 } }
            Solve {
              Coupled { Poisson Electron Hole }
              Quasistationary(Goal {Name="a" Voltage=1}) {Coupled { Poisson Electron Hole }}
              Quasistationary(Goal {Name="a" Voltage=5}
                BreakCriteria {Current(Contact="a" Absval=1e-7)}) { Coupled { Poisson Electron Hole } }
            }
        """
        ir = parse_cmd_text(text, path_name="device.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        start, first, last = emit(ir).decks
        for earlier in (start, first):
            self.assertNotIn("breakdown", earlier["sweep"])
        self.assertEqual(last["sweep"]["breakdown"], {"current_contact": "a", "current_abs_A_per_um": 1e-7})
        self.assertEqual(last["sweep"]["external_circuit"]["resistance_ohm_um"], 1e8)
        wide = text.replace("Solve {", "Physics { AreaFactor=5e5 } Solve {")
        wide = wide.replace("Absval=1e-7", "Absval=1e-4").replace("Resistance=1e8", "Resistance=1e13")
        plan = emit(parse_cmd_text(wide, path_name="wide.cmd"))
        stop = plan.decks[-1]["sweep"]
        self.assertEqual(plan.stage_plan["outputs"]["area_factor"], 5e5)
        self.assertEqual(stop["breakdown"]["current_abs_A_per_um"], 2e-10)
        self.assertEqual(stop["external_circuit"]["resistance_ohm_um"], 1e13)
        with self.assertRaises(DeckEmitError):
            emit(parse_cmd_text(text.replace('Contact="a"', 'Contact="unknown"'), path_name="bad.cmd"))

    def test_global_area_factor_scales_only_voltage_controlled_plt(self):
        base = '''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { AreaFactor=1e5 Recombination(SRH) }
            Solve {Coupled {Poisson}
              Quasistationary(Goal {Name="a" Voltage=1}) {Coupled {Poisson Electron Hole}}}'''
        ir = parse_cmd_text(base, path_name="area.cmd")
        result = emit(ir)
        self.assertEqual(result.stage_plan["outputs"]["area_factor"], 1e5)
        self.assertEqual(result.decks[-1]["sweep"]["stop"], 1)
        incompatible = parse_cmd_text(base.replace('Name="a" Voltage=1', 'Name="a" Current=1'),
                                      path_name="area.cmd")
        with self.assertRaisesRegex(DeckEmitError, "AreaFactor requires"):
            emit(incompatible)

    def test_auto_orientation_binds_distinct_native_families_and_decimal_literals(self):
        with tempfile.TemporaryDirectory() as directory:
            par = Path(directory) / "orientations.par"
            blocks = []
            for label, electron in (("", "1e5"), ('"100"', "9.00e5"),
                                    ('"110"', "9.000000000000001e5"), ('"111"', "1.4e6")):
                blocks.append(f"""IALMob {label} {{
                    EnormMinimum = 0
                    me_over_m0 = 1
                    mh_over_m0 = 1.258
                    B = {electron}, 8.1e5
                }}""")
            def parse(blocks):
                par.write_text('Material="Silicon" {\n' + '\n'.join(blocks) + '\n}', encoding="utf-8")
                return parse_parameter_ir(par)
            native = parse(blocks)
            oriented = ialmob_family_coefficients(native, True)
            self.assertEqual({family: data["B"] for family, data in oriented["electron"].items()},
                             {"100": "9.00e5", "110": "9.000000000000001e5", "111": "1.4e6"})
            self.assertEqual(oriented["hole"]["110"], {"B": "8.1e5", "mass": "1.258", "other_mass": "1"})
            unqualified = ialmob_family_coefficients(native, False)
            self.assertEqual({data["B"] for data in unqualified["electron"].values()}, {"1e5"})
            with self.assertRaisesRegex(RunError, 'IALMob "111"'):
                ialmob_family_coefficients(parse(blocks[:-1]), True)

    def test_population_seed_preserves_the_qualified_three_command_group(self):
        from vela_sdevice.deck_emit.execution import execution_groups
        text = """File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Solve { Coupled(Iterations=1000 LineSearchDamping=1e-8) {Poisson}
                Coupled {Poisson Electron} Coupled {Poisson Electron Hole} }"""
        def groups(script, qualified):
            ir = parse_cmd_text(script, path_name="seed.cmd")
            self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
            return execution_groups(ir["stages"], split_electron_initialization=False,
                                    quantum=False, population_seed=qualified)

        initial, = groups(text, True)
        self.assertEqual([s["index"] for s in initial], [0, 1, 2])
        self.assertEqual(initial[-1]["equations"], ["Poisson", "Electron", "Hole"])
        with self.assertRaisesRegex(DeckEmitError, "unsupported equation set"):
            groups(text, False)
        for directive in ('Save(FilePrefix="mid")', 'Plot(FilePrefix="snapshot")'):
            with self.assertRaisesRegex(DeckEmitError, "unsupported equation set"):
                groups(text.replace("Coupled {Poisson Electron}", directive + " Coupled {Poisson Electron}"), True)

    def test_unbound_density_gradient_avalanche_fails_stage_emission(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Recombination(Avalanche) }
            Math { AvalDensGradQF }
            Solve { Coupled {Poisson Electron Hole}
                Quasistationary(Goal {Name="c" Voltage=0.01}) {Coupled {Poisson Electron Hole}} }''',
            path_name="density_gradient.cmd", native_sti_avalanche=True)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        with self.assertRaisesRegex(DeckEmitError, "requires a bound IALMob density-gradient"):
            emit(ir)

    def test_sti_extended80_plan_keeps_decimal_metal_and_transport_inputs(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="drain" Voltage=0} {Name="source" Voltage=0} }
            Physics { Mobility(PhuMob Enormal HighFieldSaturation) Recombination(Avalanche) }
            Math { ExtendedPrecision RelErrControl Digits=5 ElementVolumeAvalanche
                RefDens_eGradQuasiFermi_EparallelToInterface_HFS=1.000000000000000001e14
                RefDens_hGradQuasiFermi_EparallelToInterface_HFS=2e14 }
            Solve { Coupled(Iterations=50) {Poisson} Coupled {Poisson Electron} Coupled {Poisson Electron Hole}
                Quasistationary(Goal {Name="drain" Voltage=0.001}) {Coupled {Poisson Electron Hole}} }''',
            path_name="sti_extended.cmd", native_sti_avalanche=True)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "solver": {
            "state_variables": "potential_density", "primary_variable_coordinates": "unit",
            "quasi_fermi_reference": "none", "quasi_fermi_update_limit_V": 0,
            "continuity_row_scaling": {"enabled": False}, "normalization": {"reference_concentration_cm3": "auto"}}}
        with tempfile.TemporaryDirectory() as directory:
            parameter = Path(directory) / "phumob.par"
            parameter.write_text('Material = "Silicon" {\n PhuMob {\n mumax_As = 1417\n }\n}\n', encoding="utf-8")
            report = emit_materials(parameter, active_models=active_models_from_ir(ir),
                                    effective_models=ir["physics"]["effective"],
                                    mesh_materials=("Si",), temperature_K=300.0).report
        result = emit(ir, materials_report=report, sidecar=sidecar,
                      metal_reduction={"terminals": ["drain"], "blocking_contacts": [{
            "name": "__ideal_metal_0", "terminal": "drain", "work_function_eV": 4.2,
            "decimal_work_function_eV": "4.200000000000000001"}]})
        self.assertEqual(len(result.decks), 2)
        for stage in result.decks:
            solver, controls = stage["solver"], stage["decimal_stage_controls"]
            self.assertEqual(solver["extended80_stage_profile"], "sti_population_bv_v1")
            self.assertNotIn("poisson_charge_volume_policy", stage.get("discretization", {}))
            self.assertEqual(solver["carrier_statistics"]["model"], "boltzmann")
            self.assertEqual(solver["global_continuity_closure"]["mode"], "enforce")
            self.assertEqual(solver["carrier_row_convergence"]["mode"], "enforce")
            self.assertEqual(controls["metal_work_functions_eV"]["__ideal_metal_0"], "4.200000000000000001")
            self.assertEqual(controls["solver"]["slot_source_coefficients"][
                "mobility.electron_interface_hfs_ref_density_cm3"], "100000000000000.0001")

    def test_phumob_element_avalanche_and_interface_hfs_are_emitted(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Mobility(PhuMob Enormal HighFieldSaturation) Recombination(Avalanche) }
            Math { ElementVolumeAvalanche Extrapolate
                RefDens_eGradQuasiFermi_EparallelToInterface_HFS=1e14
                RefDens_hGradQuasiFermi_EparallelToInterface_HFS=2e14 }
            Solve { Coupled {Poisson Electron Hole}
                Quasistationary(Goal {Name="c" Voltage=0.01}) {Coupled {Poisson Electron Hole}} }''',
            path_name="element_bv.cmd", native_sti_avalanche=True)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertFalse(ir["math"]["ignored"])
        with tempfile.TemporaryDirectory() as directory:
            parameter = Path(directory) / "phumob.par"
            parameter.write_text('Material = "Silicon" {\n PhuMob {\n mumax_As = 1417\n }\n}\n',
                                 encoding="utf-8")
            report = emit_materials(parameter, active_models=active_models_from_ir(ir),
                                    effective_models=ir["physics"]["effective"],
                                    mesh_materials=("Si",), temperature_K=300.0).report
        deck = emit(ir, materials_report=report).decks[1]
        self.assertEqual(deck["solver"]["method"], "newton")
        self.assertEqual(deck["solver"]["mobility"]["electron_interface_hfs_ref_density_cm3"], 1e14)
        self.assertEqual(deck["solver"]["mobility"]["hole_interface_hfs_ref_density_cm3"], 2e14)
        self.assertEqual(deck["solver"]["impact_ionization"]["source_volume_policy"], "clipped_element_voronoi")
        self.assertEqual(deck["mesh_geometry"]["poisson_permittivity_policy"], "cell_material")
        predictor = deck["sweep"]["continuation"]["predictor"]
        self.assertEqual(predictor, {"mode": "linear", "retry_from_accepted_on_failure": True})

        sidecar = {"schema": "vela.sdevice_sidecar.v1", "sweep": {"continuation": {"predictor": {
            "mode": "boltzmann_log_secant", "max_extrapolation_ratio": 1.6}}}}
        stages = emit(ir, materials_report=report, sidecar=sidecar).decks
        self.assertNotIn("continuation", stages[0]["sweep"])
        expected = deepcopy(deck)
        expected["sweep"]["continuation"]["predictor"].update(
            mode="boltzmann_log_secant", max_extrapolation_ratio=1.6)
        self.assertEqual(stages[1], expected)

    def test_enormal_par_coefficients_reach_each_carrier(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Mobility(Enormal) }
            Solve { Coupled {Poisson Electron Hole} }''', path_name="surface.cmd")
        with tempfile.TemporaryDirectory() as tmp:
            par = Path(tmp) / "surface.par"
            par.write_text('''Material="Silicon" {
                EnormalDependence {
                    B = 4e7, 9e6
                    N1 = 2e12, 3e11
                    delta = 3e14, 2e14
                    eta = 5e30, 2e30
                    l_crit = 2e-6, 4e-6
                    a_sr = 0.5, 0.25
                }
            }''', encoding="utf-8")
            report = emit_materials(par, active_models=active_models_from_ir(ir),
                                    effective_models=ir["physics"]["effective"],
                                    mesh_materials=("Si",), temperature_K=300.0).report
        mobility = emit(ir, materials_report=report).decks[0]["solver"]["mobility"]
        self.assertEqual(mobility["model"], "constant_lombardi")
        electron = mobility["electron_lombardi"]
        hole = mobility["hole_lombardi"]
        self.assertEqual((electron["B"], hole["B"]), (4e5, 9e4))
        self.assertEqual((electron["N1"], hole["N1"]), (2e18, 3e17))
        self.assertAlmostEqual(electron["eta"] / 5e32, 1.0)
        self.assertAlmostEqual(hole["critical_length_m"] / 4e-8, 1.0)
        self.assertEqual((electron["delta"], hole["delta"]), (3e10, 2e10))
        self.assertNotIn("roughness_factor", electron)
        self.assertNotIn("roughness_factor", hole)

    def test_equipotential_metal_boundary_tracks_physical_terminal_at_stage_rebase(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="drain" Voltage=0} {Name="source" Voltage=0} }
            Solve { Coupled {Poisson Electron Hole}
              Quasistationary(Goal {Name="drain" Voltage=1}) {Coupled {Poisson Electron Hole}} }''',
            path_name="ideal_metal.cmd")
        result = emit(ir, metal_reduction={"terminals": ["drain"], "blocking_contacts": [
            {"name": "__ideal_metal_0", "terminal": "drain", "work_function_eV": 4.2}]})
        rebased = rebase_stage(result, 1, {"drain": 0.25})
        alias, = [c for c in rebased.decks[1]["contacts"] if c["name"] == "__ideal_metal_0"]
        self.assertEqual(alias["type"], "metal_gate")
        self.assertEqual(alias["bias_from"], "drain")
        self.assertEqual(alias["bias"], 0.25)
        self.assertEqual([e["name"] for e in rebased.stage_plan["electrodes"]], ["drain", "source"])
        self.assertEqual(rebased.decks[1]["solver"]["contact_boundary_reconstruction"], "legacy_node_local")
        self.assertEqual(rebased.decks[0]["solver"]["method"], "newton")

    def test_equilibrium_seed_is_resolved_only_for_initial_coupled_stage(self):
        ir = parse_cmd_text('''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="drain" Voltage=0} {Name="source" Voltage=0} }
            Solve { Coupled {Poisson} Coupled {Poisson Electron Hole}
              Quasistationary(Goal {Name="drain" Voltage=1}) {Coupled {Poisson Electron Hole}} }''',
            path_name="seed.cmd")
        release = emit(ir, options=EmitOptions(allow_lossy=True, equilibrium_seed="equilibrium_seed.h5"))
        self.assertEqual(release.decks[0]["sweep"]["initial_state_file"], "equilibrium_seed.h5")
        self.assertNotIn("initialization", release.decks[0]["sweep"])
        self.assertEqual(release.decks[0]["solver"]["method"], "newton")
        self.assertTrue(release.decks[0]["solver"]["warm_start"])
        self.assertEqual(release.decks[1]["sweep"]["initial_state_file"], "stage00_state.h5")

    def test_element_box_vertex_is_an_explicit_masetti_gradqf_profile(self):
        text = '''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Mobility(DopingDep HighFieldSaturation) }
            Solve {Coupled {Poisson Electron Hole}}'''
        ir = parse_cmd_text(text, path_name="element_box.cmd")
        sidecar = {"schema": "vela.sdevice_sidecar.v1",
                   "high_field_gradient_discretization": "element_box_vertex",
                   "solver": {"mobility": {"edge_averaging": "element_box"}}}
        baseline = emit(ir).decks[0]["solver"]["mobility"]
        fitted = emit(ir, sidecar=sidecar).decks[0]["solver"]["mobility"]
        self.assertEqual(fitted, {**baseline, "edge_averaging": "element_box",
                                  "high_field_gradient_discretization": "element_box_vertex"})
        self.assert_error("E409", emit, ir, sidecar={**sidecar, "solver": {}})
        inactive = parse_cmd_text(text.replace(" HighFieldSaturation", ""), path_name="low_field.cmd")
        self.assert_error("E409", emit, inactive, sidecar=sidecar)

    def test_electron_box_partial_layer_requires_constant_field_and_cell_geometry(self):
        text = '''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Mobility(ConstantMobility HighFieldSaturation(GradQuasiFermi)) }
            Solve {Coupled {Poisson Electron Hole}}'''
        ir = parse_cmd_text(text, path_name="electron_box.cmd")
        controls = {"schema": "vela.sdevice_sidecar.v1",
                    "high_field_gradient_discretization": "electron_box_partial_layer",
                    "mesh_geometry": {"poisson_permittivity_policy": "cell_material"}}
        baseline = emit(ir).decks[0]["solver"]["mobility"]
        active = emit(ir, sidecar=controls).decks[0]["solver"]["mobility"]
        self.assertEqual(active, {**baseline, "high_field_gradient_discretization": "electron_box_partial_layer"})
        self.assert_error("E409", emit, ir, sidecar={**controls, "mesh_geometry": {
            "poisson_permittivity_policy": "legacy_average"}})
        other = parse_cmd_text(text.replace("ConstantMobility", "DopingDep"), path_name="masetti.cmd")
        self.assert_error("E409", emit, other, sidecar=controls)
        solver = dict(method="newton", state_variables="potential_density", primary_variable_coordinates="unit",
                      quasi_fermi_reference="none", quasi_fermi_update_limit_V=0., line_search=False,
                      mobility={"jacobian_field_derivatives": True}, population_derivative_recovery="after_protection")
        solver["recombination_volume_policy"] = "material_local_box"
        solver["continuity_row_scaling"] = {"enabled": False}
        d5 = {**controls, "high_field_gradient_discretization": "box_partial_layer",
              "solver": solver, "sentaurus_step_control": True,
              "sweep": {"doping_well_current": True, "continuation": {"predictor": {
                  "retry_from_accepted_on_failure": True, "stabilize_population_extrapolation": True}}}}
        deck = emit(ir, sidecar=d5).decks[0]
        self.assertTrue(deck["sweep"]["doping_well_current"])
        self.assertEqual(deck["solver"]["mobility"]["high_field_gradient_discretization"], "box_partial_layer")
        self.assertEqual(deck["solver"]["recombination_volume_policy"], "material_local_box")
        self.assertNotIn("continuation", deck["sweep"])
        ramp = text.replace("Solve {Coupled {Poisson Electron Hole}}",
                            "Math { Extrapolate } Solve { Coupled {Poisson Electron Hole} "
                            "Quasistationary(Goal {Name=\"a\" Voltage=1}) {Coupled {Poisson Electron Hole}} }")
        sweep = emit(parse_cmd_text(ramp, path_name="box.cmd"), sidecar=d5).decks[-1]["sweep"]
        self.assertEqual(sweep["continuation"]["predictor"],
                         {"mode": "linear", "retry_from_accepted_on_failure": True,
                          "stabilize_population_extrapolation": True})
        self.assertEqual(sweep["step_growth_mode"], "newton_iterations")
        self.assertEqual(deck["solver"]["population_derivative_recovery"], "after_protection")
        for invalid in ({"line_search": True}, {"primary_variable_coordinates": "physical"},
                        {"mobility": {"jacobian_field_derivatives": False}},
                        {"population_update": {"protection": "fraction_to_boundary"}}):
            self.assert_error("E409", emit, ir, sidecar={**d5, "solver": {**solver, **invalid}})

    def test_contact_electric_field_fallback_requires_gradqf_high_field_mobility(self):
        text = '''File {Grid="mesh.grd" Parameter="models.par"}
            Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
            Physics { Mobility(DopingDep DRIVE) } Solve {Coupled {Poisson Electron Hole}}'''
        sidecar = {"schema": "vela.sdevice_sidecar.v1",
                   "solver": {"mobility": {"contact_electric_field_fallback": True}}}
        gradqf = parse_cmd_text(text.replace("DRIVE", "HighFieldSaturation"), path_name="contact.cmd")
        default = emit(gradqf).decks[0]["solver"]["mobility"]
        self.assertFalse(default.get("contact_electric_field_fallback", False))
        corrected = emit(gradqf, sidecar=sidecar).decks[0]["solver"]["mobility"]
        self.assertTrue(corrected["contact_electric_field_fallback"])
        self.assertEqual(corrected["high_field_driving_force"], "quasi_fermi_gradient")
        for unsupported in ("", "HighFieldSaturation(ElectricField)"):
            with self.subTest(unsupported=unsupported):
                ir = parse_cmd_text(text.replace("DRIVE", unsupported), path_name="contact.cmd")
                with self.assertRaisesRegex(DeckEmitError, "requires active high-field GradQF mobility"):
                    emit(ir, sidecar=sidecar)
    def test_auger_generation_is_explicit_in_generated_deck(self):
        path = FIXTURES / "pn2d" / "pn2d_0v_des.cmd"
        template = """File { Grid="mesh.grd" Parameter="device.par" }
Electrode { { Name="anode" Voltage=0 } { Name="cathode" Voltage=0 } }
Physics { Recombination(AUGER) }
Solve { Coupled { Poisson Electron Hole } }
"""
        for spelling, expected in (("Auger", False), ("Auger(WithGeneration)", True)):
            with self.subTest(spelling=spelling):
                ir = parse_cmd_text(template.replace("AUGER", spelling), path_name=path.name)
                self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
                solver = emit(ir).decks[0]["solver"]
                self.assertIn("auger", solver["recombination"])
                self.assertIs(solver["auger_with_generation"], expected)

    def test_slot_fermi_default_is_resolved_before_material_projection(self):
        ir = {"physics": {"effective": [{"key": key} for key in
              ("Fermi", "Mobility.PhuMob", "Mobility.Enormal", "Mobility.HighFieldSaturation",
               "Recombination.SRH", "Recombination.Auger", "Recombination.Avalanche")]},
              "electrodes": [{"name": name} for name in ("source", "gate", "drain", "substrate")]}
        mesh = {"materials": ["Si", "PolySilicon", "SiO2"], "contacts": [
            {"name": e["name"], "adjacent_materials": ["PolySilicon" if e["name"] == "gate" else "Si"]}
            for e in ir["electrodes"]] + [{"name": "passive", "adjacent_materials": ["SiO2"]}]}
        explicit = deepcopy(ir)
        explicit["physics"]["effective"].append(
            {"key": "EffectiveIntrinsicDensity.NoBandGapNarrowing"})
        self.assertFalse(apply_intrinsic_density_default(explicit, slot_phumob=True))
        self.assertFalse(apply_intrinsic_density_default(ir, slot_phumob=False))
        self.assertFalse(_is_slot_idvd_profile(ir, {"materials": ["Si"]}))
        self.assertTrue(_is_slot_idvd_profile(ir, mesh))
        idsat = deepcopy(ir)
        idsat["physics"]["effective"] = [
            model for model in idsat["physics"]["effective"]
            if model["key"] != "Recombination.Avalanche"]
        idsat["stages"] = [{"goal": {"contact": contact, "voltage_V": value}}
                           for contact, value in (("drain", 20), ("gate", 5))]
        self.assertTrue(_is_slot_idvd_profile(idsat, mesh))
        for extra in ({"additional_goals": [{"contact": "source", "voltage_V": 0.1}]},
                      {"current_mode_contacts": ["source"]},
                      {"goal": {"contact": "unknown", "voltage_V": 20}}):
            other = deepcopy(idsat)
            other["stages"][0].update(extra)
            self.assertFalse(_is_slot_idvd_profile(other, mesh))
        self.assertFalse(_is_slot_idvd_profile(ir, dict(mesh, contacts=mesh["contacts"] * 2)))
        # A silicon terminal can even be named "gate". Only the poly contact controls the gate.
        aliases = {"source": "gate", "substrate": "body", "gate": "ctrl", "drain": "output"}
        renamed_mesh = deepcopy(mesh)
        for contact in renamed_mesh["contacts"]:
            contact["name"] = aliases.get(contact["name"], contact["name"])
        for original in (ir, idsat):
            renamed = deepcopy(original)
            for electrode in renamed["electrodes"]:
                electrode["name"] = aliases[electrode["name"]]
            for stage in renamed.get("stages", []):
                stage["goal"]["contact"] = aliases[stage["goal"]["contact"]]
            self.assertTrue(_is_slot_idvd_profile(renamed, renamed_mesh))
            self.assertTrue(apply_intrinsic_density_default(renamed, slot_phumob=True))
            self.assertFalse(apply_intrinsic_density_default(renamed, slot_phumob=True))
            self.assertFalse(_is_slot_idvd_profile(renamed, mesh))
            for layers in (["PolySilicon"], ["Si", "PolySilicon"], []):
                ambiguous = deepcopy(renamed_mesh)
                ambiguous["contacts"][0]["adjacent_materials"] = layers
                self.assertFalse(_is_slot_idvd_profile(renamed, ambiguous))
        idsat["stages"].reverse()
        self.assertFalse(_is_slot_idvd_profile(idsat, mesh))
        no_fermi_correction = deepcopy(ir)
        no_fermi_correction["physics"]["effective"].append({"key": "EffectiveIntrinsicDensity.NoFermi"})
        self.assertTrue(apply_intrinsic_density_default(no_fermi_correction, slot_phumob=True))
        self.assertIn("NoFermi", active_models_from_ir(no_fermi_correction))
        self.assertTrue(apply_intrinsic_density_default(ir, slot_phumob=True))
        self.assertIn("BennettWilson", active_models_from_ir(ir))
        self.assertFalse(apply_intrinsic_density_default(ir, slot_phumob=True))

    def test_slot_extended80_idvd_uses_concentration_stages(self):
        ir = parse_cmd_text("""
File { Grid="mesh.grd" Parameter="device.par" }
Electrode { { Name="source" Voltage=0 } { Name="drain" Voltage=0 }
            { Name="gate" Voltage=0 } { Name="substrate" Voltage=0 } }
Physics {
    Fermi
    Mobility(Phumob HighFieldSaturation Enormal(Lombardi))
    Recombination(SRH(DopingDep) Auger Avalanche(GradQuasiFermi))
}
Math { ExtendedPrecision Extrapolate RelErrControl Digits=5 Iterations=25 NotDamped=25 }
Solve {
    Coupled(Iterations=100) { Poisson }
    Coupled { Poisson Electron Hole }
    Quasistationary(InitialStep=0.001 MinStep=1e-8 MaxStep=0.01 Goal { Name="gate" Voltage=5 }) {
        Coupled { Poisson Electron Hole }
    }
    Save(FilePrefix="gate5")
    Load(FilePrefix="gate5")
    Quasistationary(InitialStep=0.0001 MinStep=1e-12 MaxStep=0.02 Goal { Name="drain" Voltage=60 }) {
        Coupled { Poisson Electron Hole }
    }
}
""", path_name="device_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        mesh = qualification(ir, ("Si", "PolySilicon", "SiO2"))
        next(c for c in mesh["contacts"] if c["name"] == "gate")["adjacent_materials"] = ["PolySilicon"]
        mesh["angles"].update(obtuse_element_count=1, obtuse_fraction=0.5, max_deg=110)
        mesh["qualification"]["non_obtuse"] = False
        self.assertTrue(_is_slot_idvd_profile(ir, mesh))
        defaults = apply_intrinsic_density_default(ir, slot_phumob=True)
        # The stage contract is independent of material-library coverage in this fixture.
        report = {"schema": "vela.sdevice_materials_report.v1", "temperature_K": 300,
                  "solver_parameters": [{
                      "section": "PhuMob", "parameter": "f_CW",
                      "target": "solver.mobility.phumob.conwell_weisskopf_factor",
                      "value_par": 2.459, "decimal_par": "2.459000000000000001",
                  }], "slot_idvd_population_coordinates": True}
        result = emit(ir, mesh_qualification=mesh, materials_report=report)
        self.assertEqual(len(result.decks), 4)
        from vela_sdevice.deck_emit.physics_resolution import physics_resolution
        trace = physics_resolution(result, defaults)
        origins = {item["key"]: item["origin"] for item in trace["models"]}
        self.assertEqual(origins["EffectiveIntrinsicDensity.BennettWilson"], "slot_phumob_default")
        self.assertEqual(origins["Mobility.PhuMob"], "cmd")
        self.assertEqual(trace["terminal_roles"], {"gate": "gate"})
        self.assertEqual([row["projection"] for row in trace["stages"]], ["slot_phumob"] * 4)
        for deck in result.decks:
            solver = deck["solver"]
            self.assertEqual(solver["state_variables"], "potential_density")
            self.assertEqual(solver["carrier_statistics"]["transport"], "effective_band_sg")
            self.assertEqual(solver["carrier_statistics"]["model"], "fermi_dirac_joyce_dixon")
            self.assertEqual(solver["extended80_stage_profile"], "slot_population_phumob_fixed_bias_v1")
            self.assertEqual(solver["contact_boundary_reconstruction"], "legacy_node_local")
            self.assertEqual(solver["normalization"]["reference_concentration_cm3"], "auto")
            self.assertEqual(solver["bandgap_narrowing"],
                             {"model": "bennett_wilson", "fermi_statistics_correction": True})
            self.assertEqual(deck["mesh_geometry"]["cell_box_policy"], "average_intersection")
            self.assertEqual(deck["discretization"]["poisson_charge_volume_policy"], "material_local_box")
            operands = deck["decimal_stage_controls"]["solver"]["slot_source_coefficients"]
            self.assertEqual(operands["mobility.phumob.conwell_weisskopf_factor"], "2.459000000000000001")
        self.assertNotIn("quasi_fermi_update_limit_V", result.decks[1]["solver"])
        self.assertEqual(result.decks[2]["solver"]["method"], "frozen_state")
        self.assertEqual(result.decks[2]["sweep"]["contact"], "gate")
        self.assertEqual(result.decks[2]["decimal_stage_controls"]["sweep"]["start"], "5")
        self.assertEqual(result.decks[3]["sweep"]["step"], 60)
        self.assertFalse(result.decks[3]["solver"]["line_search"])
        self.assertEqual(result.decks[3]["decimal_stage_controls"]["sweep"]["initial_step"], "0.0060")
        result.decks[2]["solver"]["contact_boundary_reconstruction"] = "dominant_signed_contact_mean"
        with tempfile.TemporaryDirectory() as directory:
            self.assert_error("E406", write_stage_plan, Path(directory), result)

    def test_slot_idvd_ohmic_doping_audit_uses_exact_net_signs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            (path / "mesh.json").write_text(json.dumps({"contacts": [
                {"name": "source", "node_ids": [0, 1, 2]},
                {"name": "unused", "node_ids": [3]},
            ]}), encoding="utf-8")
            (path / "doping.csv").write_text(
                "node_id,donors_cm3,acceptors_cm3\n"
                "0,100000000000000000001,1e20\n1,1e20,100000000000000000001\n2,1e20,1e20\n",
                encoding="utf-8")
            self.assertEqual(_slot_idvd_ohmic_polarity(path, [{"name": "source", "type": "ohmic"}]),
                             {"source": {"positive": 1, "negative": 1, "zero": 1}})

    def test_phumob_cmd_and_materials_emit_solver_units(self):
        ir = parse_cmd_text("""
File { Grid="mesh.grd" Parameter="device.par" }
Electrode { { Name="source" Voltage=0 } { Name="drain" Voltage=0 } }
Physics (Material="Silicon") {
    Mobility(Phumob HighFieldSaturation Enormal(Lombardi))
    Recombination(Auger)
}
Math { Iterations=20 }
Solve { Coupled { Poisson Electron Hole } }
""", path_name="device_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertIn("PhuMob", active_models_from_ir(ir))
        with tempfile.TemporaryDirectory() as directory:
            par = Path(directory) / "device.par"
            par.write_text("""
Material="Silicon" {
    PhuMob {
        mumax_As = 1417
        n_ref_As = 1.0e17
        alpha1_g_k = -0.007
        alpha1_g_m = -1.5952
    }
    Auger {
        A = 6.7e-32, 7.2e-32
        B = 2.45e-31, 4.5e-33
        C = -2.2e-32, 2.63e-32
        H = 3.46667, 8.25688
        N0 = 1e18, 2e18
    }
}
""", encoding="utf-8")
            report = emit_materials(par, active_models=active_models_from_ir(ir),
                                    temperature_K=300, mesh_materials=["Si"],
                                    effective_models=ir["physics"]["effective"]).report
        solver = emit(ir, materials_report=report).decks[0]["solver"]
        mobility = solver["mobility"]
        self.assertEqual("phumob_field_lombardi", mobility["model"])
        self.assertEqual(1417.0, mobility["phumob"]["electron_arsenic"]["mu_max_cm2_V_s"])
        self.assertEqual(1.0e17, mobility["phumob"]["electron_arsenic"]["n_ref_cm3"])
        self.assertEqual(0.007, mobility["phumob"]["g_alpha_prime"])
        silicon = report["materials"][0]
        meyer = next(row for row in silicon["parameters"] if row["parameter"] == "alpha1_g_m")
        self.assertEqual("inactive", meyer["status"])
        self.assertEqual({
            "electron": {"enhancement": 3.46667, "reference_density_cm3": 1e18},
            "hole": {"enhancement": 8.25688, "reference_density_cm3": 2e18},
        }, solver["auger_density_dependence"])

    def test_interface_parallel_high_field_emits_element_transport(self):
        ir = parse_cmd_text("""
File { Grid="mesh.grd" Parameter="device.par" }
Electrode { { Name="source" Voltage=0 } { Name="drain" Voltage=0 } }
Physics (Material="Silicon") {
    Mobility(PhuMob HighFieldSaturation(EparallelToInterface) Enormal)
    Recombination(Avalanche(GradQuasiFermi))
}
Math { Iterations=20
    RefDens_eGradQuasiFermi_EParallelToInterface=1e12
    RefDens_hGradQuasiFermi_EParallelToInterface_HFS=1e12
}
Solve { Coupled { Poisson Electron Hole } }
""", path_name="device_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual(ir["math"]["grad_qf_interface_hfs_reference_cm3"],
                         {"electron": 1e12, "hole": 1e12})
        with tempfile.TemporaryDirectory() as directory:
            par = Path(directory) / "device.par"
            par.write_text("""
Material="Silicon" {
    PhuMob {
        mumax_As = 1417
        n_ref_As = 1e17
    }
}
""", encoding="utf-8")
            report = emit_materials(par, active_models=active_models_from_ir(ir),
                                    temperature_K=300, mesh_materials=["Si", "SiO2"],
                                    allow_lossy=True, effective_models=ir["physics"]["effective"]).report
        deck = emit(ir, mesh_qualification=qualification(ir, ("Si", "SiO2")), materials_report=report).decks[0]
        solver = deck["solver"]
        self.assertEqual(solver["mobility"]["high_field_driving_force"],
                         "electric_field_parallel_to_interface")
        ir["math"]["interface_hfs_ref_density_cm3"] = ir["math"].pop("grad_qf_interface_hfs_reference_cm3")
        projected = emit(ir, mesh_qualification=qualification(ir, ("Si", "SiO2")),
                         materials_report=report).decks[0]
        self.assertEqual(solver["mobility"], projected["solver"]["mobility"])
        self.assertEqual(solver["mobility"]["edge_averaging"], "element_box_phumob")
        self.assertEqual(solver["region_resolved_interface_assembly"]["transport_edge_geometry"],
                         "element_box")
        self.assertEqual(deck["mesh_geometry"]["cell_box_policy"], "average_intersection")
        self.assertEqual(deck["discretization"]["poisson_charge_volume_policy"], "material_local_box")
        self.assertEqual(solver["impact_ionization"]["driving_force"], "quasi_fermi_gradient")

    def test_igbt_bank_rose_has_an_independent_electron_initialization(self):
        cmd = """
File { Grid="mesh.grd" Parameter="models.par" }
Electrode {
    { Name="collector" Voltage=0 }
    { Name="emitter" Voltage=0 }
    { Name="gate" Voltage=0 Barrier=-0.5 }
}
Physics { EffectiveIntrinsicDensity(OldSlotboom) }
Physics (Material="Silicon") {
    Mobility(PhuMob HighFieldSaturation(EparallelToInterface) Enormal)
}
Math { Iterations=12 NotDamped=50 Digits=6 }
Solve {
    Coupled { Poisson }
    Coupled(Iterations=100 LineSearchDamping=1e-4) { Poisson Electron }
    Coupled { Poisson Electron Hole }
    Save(FilePrefix="zero")
    Load(FilePrefix="zero")
    Quasistationary(Goal { Name="collector" Voltage=0.1 }) {
        Coupled { Poisson Electron Hole }
    }
}
"""
        ir = parse_cmd_text(cmd, path_name="device_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        with tempfile.TemporaryDirectory() as directory:
            par = Path(directory) / "models.par"
            par.write_text("""
Material="Silicon" {
    Bandgap {
        Chi0 = 4.05
        Eg0 = 1.16964
        alpha = 4.73e-4
        beta = 636
        Tpar = 0
    }
    PhuMob {
        mumax_As = 1417
        n_ref_As = 1e17
    }
}
""", encoding="utf-8")
            report = emit_materials(par, active_models=active_models_from_ir(ir),
                                    temperature_K=300, mesh_materials=["Si", "SiO2"],
                                    allow_lossy=True, effective_models=ir["physics"]["effective"]).report
        result = emit(ir, mesh_qualification=qualification(ir, ("Si", "SiO2")), materials_report=report)
        poisson, reduced, full, restored, sweep = result.decks
        for deck in result.decks:
            self.assertEqual(deck["discretization"]["poisson_charge_volume_policy"], "material_local_box")
        self.assertEqual(poisson["solver"]["method"], "poisson_only")
        self.assertEqual(poisson["sweep"]["initialization"],
                         {"mode": "poisson_block", "poisson_max_iter": 12})
        self.assertEqual(reduced["solver"]["max_iter"], 100)
        self.assertTrue(reduced["solver"]["poisson_electron_initialization"])
        paired = deepcopy(reduced)
        paired["solver"]["impact_ionization"] = {
            "model": "van_overstraeten", "driving_force": "quasi_fermi_gradient",
            "current_approximation": "phumob_element_sg_best_vertex", "source_jacobian": "local_ad"}
        schema = sv.load_schema(REPO / "configs/schema/vela-simulation.schema.json")
        sv.validate(schema, paired)
        paired["solver"]["poisson_electron_initialization"] = False
        self.assertFalse(sv.is_valid(schema, paired))
        paired["solver"]["poisson_electron_initialization"] = True
        paired["solver"]["impact_ionization"]["source_jacobian"] = "frozen"
        self.assertFalse(sv.is_valid(schema, paired))
        self.assertEqual(reduced["solver"]["bank_rose"],
                         {"enabled": True, "not_damped": 50, "min_damping": 1e-4})
        self.assertEqual(reduced["sweep"]["bias_points"], [0.0])
        for preceding, following in zip(result.decks, result.decks[1:]):
            self.assertEqual(preceding["sweep"]["write_state_file"],
                             following["sweep"]["initial_state_file"])
        self.assertFalse(poisson["solver"]["line_search"])
        for deck in (full, sweep):
            self.assertEqual(deck["solver"]["method"], "newton")
            self.assertEqual(deck["solver"]["max_iter"], 12)
            self.assertEqual(deck["solver"]["population_linear_defect"], "eft")
            self.assertEqual(deck["solver"]["contact_boundary_reconstruction"], "legacy_node_local")
            self.assertAlmostEqual(deck["solver"]["bandgap_narrowing"]["sentaurus_sg_affinity_eV"],
                                   4.0727403846153845)
            self.assertNotIn("poisson_electron_initialization", deck["solver"])
            self.assertNotIn("bank_rose", deck["solver"])
            self.assertFalse(deck["solver"]["line_search"])
        self.assertEqual(restored["solver"]["method"], "frozen_state")
        self.assertEqual(restored["solver"]["state_variables"], "potential_density")
        self.assertEqual(restored["solver"]["primary_variable_coordinates"], "unit")
        self.assertEqual(restored["solver"]["coupled_operator"], "legacy")
        self.assertEqual(restored["sweep"]["initial_state_file"], "zero_des.h5")

        default_math = cmd.replace(" NotDamped=50", "").replace(
            "Iterations=100 LineSearchDamping=1e-4", "Iterations=100 NotDamped=50 LineSearchDamping=1e-4")
        global_damping = cmd.replace("NotDamped=50 Digits=6", "NotDamped=50 Digits=6 LineSearchDamping=0.25")
        sweep_coupled = "        Coupled { Poisson Electron Hole }"
        for name, source, effective, expected in (
                ("default", default_math, [1.0, 1000], False),
                ("global", global_damping, [0.25, 50], True),
                ("local full step", global_damping.replace(
                    sweep_coupled, "        Coupled(LineSearchDamping=1 NotDamped=12) { Poisson Electron Hole }"),
                 [1.0, 12], False),
                ("local damping", cmd.replace(
                    sweep_coupled, "        Coupled(LineSearchDamping=0.125) { Poisson Electron Hole }"),
                 [0.125, 50], True)):
            with self.subTest(damping=name):
                parsed = parse_cmd_text(source, path_name="device_des.cmd")
                self.assertTrue(parsed["verdict"]["accepted"], parsed["errors"])
                emitted = emit(parsed, mesh_qualification=qualification(parsed, ("Si", "SiO2")),
                               materials_report=report)
                self.assertEqual(emitted.decks[1]["solver"]["bank_rose"], reduced["solver"]["bank_rose"])
                self.assertIs(emitted.decks[-1]["solver"]["line_search"], expected)
                self.assertNotIn("bank_rose", emitted.decks[-1]["solver"])
                decisions = [d["value"] for d in emitted.decisions
                             if d.get("stage") == 4 and d["keyword"] == "LineSearchDamping/NotDamped"]
                self.assertEqual(decisions, [effective])

    def test_projected_gate_breakdown_retains_the_independent_electron_stage(self):
        ir = parse_cmd_text("""
            File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="drain" Voltage=0 Resist=1e13} {Name="source" Voltage=0}
                        {Name="gate" Voltage=0} }
            Math { NotDamped=50 }
            Solve { Coupled { Poisson }
                    Coupled(Iterations=100 LineSearchDamping=1e-4) { Poisson Electron }
                    Coupled { Poisson Electron Hole }
                    Quasistationary(Goal {Name="drain" Voltage=10000}
                                    BreakCriteria {Current (Contact="drain" Absval=1e-4)})
                        { Coupled { Poisson Electron Hole } } }
        """, path_name="projected.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        solver = {"impact_ionization": {"model": "van_overstraeten",
                                       "driving_force": "quasi_fermi_gradient"},
                  "bandgap_narrowing": {"model": "old_slotboom"}}
        contacts = [{"type": "ohmic", "name": k} for k in ("drain", "source", "gate")]
        contacts.append({"type": "metal_gate", "name": "projected", "bias_from": "source"})

        def select(gates=("gate",)):
            return select_voltage_strategies(
                ir, solver, qualification(ir, ("Si", "SiO2", "Si")), contacts, {"drain"},
                interface_parallel_hfs=True, two_terminal=False, slot_context=None,
                sidecar=None, semiconductor_gates=gates)

        self.assertTrue(select().split_electron)
        self.assertTrue(select().igbt_breakdown)
        self.assertFalse(select().bvmethods)
        self.assertFalse(select(()).split_electron)
        self.assertFalse(select(("missing",)).igbt_breakdown)
        self.assertFalse(select(("gate", "gate")).igbt_breakdown)
        for target in ("gate", "missing", "projected"):
            contacts[-1]["bias_from"] = target
            self.assertFalse(select().igbt_breakdown)
        contacts[-1]["bias_from"] = "source"
        ir["stages"][-1]["additional_goals"] = [{"contact": "source", "voltage_V": 1}]
        self.assertFalse(select().igbt_breakdown)
        del ir["stages"][-1]["additional_goals"]
        contacts.reverse()
        self.assertTrue(select().igbt_breakdown)
        solver["impact_ionization"]["driving_force"] = "electric_field"
        self.assertFalse(select().split_electron)
        self.assertFalse(select().igbt_breakdown)

    def test_igbt_bv_cmd_selects_coupled_load_line_and_current_stop(self):
        from run_trenchgate_igbt_ci import stage_inputs

        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            cmd = folder / stage_inputs("bv", folder)
            ir = parse_cmd_text(cmd.read_text(encoding="utf-8"), path_name=cmd.name)
            self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
            materials = ("Si", "SiO2", "Gas")
            result = emit_materials(folder / "control.par", active_models=active_models_from_ir(ir),
                                    temperature_K=300, mesh_materials=list(materials),
                                    allow_lossy=True, effective_models=ir["physics"]["effective"])
            plan = emit(ir, mesh_qualification=qualification(ir, materials), materials_report=result.report)
        self.assertIsNone(plan.stage_plan["inputs"]["sidecar"])
        initialization, bv = plan.decks
        self.assertEqual(initialization["sweep"]["initialization"]["mode"], "poisson_block")
        self.assertEqual(initialization["solver"]["state_variables"], "potential_density")
        sweep = bv["sweep"]
        self.assertEqual(sweep["initial_state_file"], initialization["sweep"]["write_state_file"])
        self.assertTrue(sweep["doping_well_current"])
        self.assertEqual(sweep["breakdown"], {"current_contact": "collector", "current_abs_A_per_um": 1e-9})
        circuit = sweep["external_circuit"]
        self.assertEqual(circuit["solver"], "coupled_newton")
        self.assertEqual(circuit["resistance_ohm_um"], 1e12)
        self.assertEqual(circuit["coupled_line_search_mode"], "full_step")
        self.assertEqual(circuit["load_line_convergence_mode"], "report")
        self.assertEqual(bv["solver"]["impact_ionization"]["sg_bernoulli_reference_density_cm3"], "material_ni")

    def test_population_secant_requires_a_compatible_forward_parent(self):
        path = REPO / "reference_tcad/pn2d_sentaurus2018/source/pn2d_iv_sdevice.cmd"
        header = path.read_text().replace("File {", 'File { Parameter="models.par"', 1).rsplit("Quasistationary", 1)[0]

        def ramp(v):
            return ('Quasistationary(InitialStep=0.5 MinStep=1e-8 MaxStep=0.5 '
                    f'Goal {{Name="Anode" Voltage={v}}}) {{ Coupled {{Poisson Electron Hole}} }}\n')

        def compile_path(body, compensated=False):
            ir = parse_cmd_text(header + body + "}", path_name="sample.cmd")
            return emit(ir, options=EmitOptions(two_terminal_population=True, compensated_population=compensated))

        segment = ramp(.04) + ramp(.08)
        result = compile_path(segment)
        secant = result.decks[1]["sweep"]["write_secant_file"]
        self.assertEqual(result.decks[2]["sweep"]["resume_secant_file"], secant)
        partial = rebase_stage(result, 2, {"Anode": .03, "Cathode": 0}, update_saved_state=True)
        for other in (partial, compile_path(segment, True), compile_path(ramp(.04) + ramp(.02))):
            self.assertNotIn("write_secant_file", other.decks[1]["sweep"])
            self.assertNotIn("resume_secant_file", other.decks[2]["sweep"])
        branch = compile_path(ramp(.04) + 'Save(FilePrefix="mid")' + ramp(.02) + 'Load(FilePrefix="mid")' + ramp(.08))
        saved = branch.decks[1]["sweep"]
        self.assertEqual(saved["write_secant_file"], saved["write_state_file"] + ".secant.h5")
        self.assertNotIn("resume_secant_file", branch.decks[2]["sweep"])
        self.assertEqual(branch.decks[-1]["sweep"]["resume_secant_file"], saved["write_secant_file"])

    def test_pn2d_population_uses_original_physics_and_quasistationary_controls(self):
        root = REPO / "reference_tcad/pn2d_sentaurus2018"
        paths = sorted(root.rglob("*_sdevice.cmd"))
        self.assertEqual(len(paths), 19)
        for path in paths:
            with self.subTest(cmd=str(path.relative_to(root))):
                text = path.read_text(encoding="utf-8")
                if path.parent.name == "source":
                    text = text.replace("File {", 'File { Parameter="models.par"', 1)
                ir = parse_cmd_text(text, path_name=path.name)
                sidecar_path = path.with_suffix(".vela.json")
                sidecar = json.loads(sidecar_path.read_text()) if sidecar_path.exists() else None
                baseline = emit(ir, sidecar=sidecar)
                candidate = emit(ir, sidecar=sidecar, options=EmitOptions(pn2d_population=True))
                for old, new in zip(baseline.decks, candidate.decks, strict=True):
                    if ir["math"].get("arithmetic_precision") == "extended80":
                        self.assertTrue(old["solver"]["require_end_to_end_precision"])
                        self.assertEqual(new["solver"]["arithmetic_precision"], "extended80")
                        self.assertFalse(new["solver"].get("require_end_to_end_precision", False))
                    self.assertEqual(new["solver"]["state_variables"], "potential_density")
                    self.assertEqual(new["solver"]["method"], "newton")
                    self.assertEqual(new["solver"]["primary_variable_coordinates"], "unit")
                    self.assertEqual(new["solver"]["population_stopping_rule"], "native_approx")
                    self.assertEqual(new["solver"]["population_update_convergence"]["digits"], ir["math"]["digits"])
                    self.assertFalse(new["solver"]["line_search"])
                    for key in ("carrier_row_convergence", "global_continuity_closure"):
                        self.assertEqual(new["solver"][key]["mode"], "report")
                    for key in ("mobility", "recombination", "bandgap_narrowing", "impact_ionization"):
                        self.assertEqual(old["solver"].get(key), new["solver"].get(key))
                    self.assertEqual(old["mesh_geometry"], new["mesh_geometry"])
                    prior, sweep = old["sweep"], new["sweep"]
                    for key in ("start", "stop", "initial_step", "min_step", "max_step", "growth_factor",
                                "shrink_factor", "vtk_bias_points"):
                        self.assertEqual(prior.get(key), sweep.get(key))
                    if sweep["start"] != sweep["stop"]:
                        self.assertEqual(sweep["step"], sweep["stop"] - sweep["start"])
                        self.assertEqual(sweep["step_growth_mode"], "newton_iterations")
                        self.assertTrue(sweep["stop_below_minimum_step"])
                        self.assertTrue(sweep["preserve_step_after_output_clip"])
                        self.assertNotIn("predictor", sweep)
                        self.assertEqual(sweep["continuation"]["predictor"]["mode"],
                                         "linear" if ir["math"]["extrapolate"] else "none")

    def test_explicit_mixed_precision_matches_legacy_without_bypassing_mesh_gates(self):
        legacy = EmitOptions(pn2d_population=True, compensated_population=True)
        generic = EmitOptions(two_terminal_population=True, compensated_population=True, allow_mixed_extended80=True)
        source = REPO / "reference_tcad/pn2d_sentaurus2018/source/pn2d_bv_sdevice.cmd"
        cmd = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par"', 1)
        cmd = cmd.replace("Math {", "Math { ExtendedPrecision(80)", 1)
        ir = parse_cmd_text(cmd, path_name=source.name)
        strict = emit(ir)
        self.assertTrue(all(deck["solver"]["require_end_to_end_precision"] for deck in strict.decks))
        expected = emit(ir, options=legacy)
        actual = emit(ir, options=generic)
        self.assertEqual(actual.decks, expected.decks)
        for deck in actual.decks:
            solver = deck["solver"]
            self.assertTrue(solver["compensated_population_state"])
            self.assertEqual(solver["arithmetic_precision"], "extended80")
            self.assertNotIn("require_end_to_end_precision", solver)
        renamed = parse_cmd_text(cmd.replace("Anode", "top").replace("Cathode", "bottom"), path_name="other.cmd")
        with self.assertRaisesRegex(DeckEmitError, "Anode and Cathode"):
            emit(renamed, options=legacy)
        self.assertEqual(json.loads(json.dumps(expected.decks).replace("Anode", "top")
                                    .replace("Cathode", "bottom")), emit(renamed, options=generic).decks)
        mesh = qualification(renamed)
        mesh["qualification"]["non_obtuse"] = False
        mesh["angles"].update(max_deg=100, obtuse_element_count=1, obtuse_fraction=0.5)
        with self.assertRaisesRegex(DeckEmitError, "non-obtuse"):
            emit(renamed, options=generic, mesh_qualification=mesh)

    def test_two_terminal_population_preserves_signed_sweeps_with_renamed_electrodes(self):
        generic = EmitOptions(two_terminal_population=True, compensated_population=True)
        legacy = EmitOptions(pn2d_population=True, compensated_population=True)
        for mode in ("iv", "bv"):
            path = REPO / f"reference_tcad/pn2d_sentaurus2018/source/pn2d_{mode}_sdevice.cmd"
            text = path.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par"', 1)
            ir = parse_cmd_text(text, path_name=path.name)
            expected = emit(ir, options=legacy)
            self.assertEqual(expected.decks, emit(ir, options=generic).decks)
            renamed = text.replace("Anode", "top").replace("Cathode", "bottom")
            other = parse_cmd_text(renamed, path_name="sample.cmd")
            with self.assertRaisesRegex(DeckEmitError, "Anode and Cathode"):
                emit(other, options=legacy)
            result = emit(other, options=generic)
            self.assertTrue(any(d["keyword"] == "--two-terminal-population" for d in result.decisions))
            self.assertEqual(json.loads(json.dumps(expected.decks).replace("Anode", "top")
                                        .replace("Cathode", "bottom")), result.decks)
            if mode == "bv":
                obtuse = qualification(other)
                obtuse["qualification"]["non_obtuse"] = False
                obtuse["angles"].update(max_deg=100, obtuse_element_count=1, obtuse_fraction=0.5)
                with self.assertRaisesRegex(DeckEmitError, "non-obtuse"):
                    emit(other, options=generic, mesh_qualification=obtuse)

    def test_two_terminal_population_checks_boundaries_precision_and_overrides(self):
        from vela_sdevice.deck_emit.strategies import supports_two_terminal_population

        contacts = [{"type": "ohmic", "name": name} for name in ["a", "b"]]
        def eligible(pair=contacts, *, materials=("Si",), solver=None, current=False, sweep=None):
            return supports_two_terminal_population(pair, {"materials": materials}, solver or {},
                                                     "sweep", current, sweep or {})
        self.assertTrue(eligible())
        self.assertFalse(eligible(contacts * 2))
        self.assertFalse(eligible([contacts[0]] * 2))
        self.assertFalse(eligible([contacts[0], {"type": "schottky", "name": "b"}]))
        self.assertFalse(eligible(materials=("Si", "SiO2")))
        self.assertFalse(eligible(solver={"electron_quantum_potential": {"enabled": True}}))
        self.assertFalse(eligible(solver={"carrier_statistics": {"model": "fermi_dirac"}}))
        self.assertFalse(eligible(current=True))
        self.assertFalse(eligible(sweep={"external_circuit": {}}))
        source = REPO / "reference_tcad/pn2d_sentaurus2018/source/pn2d_iv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par"', 1)
        ir = parse_cmd_text(text, path_name=source.name)
        options = EmitOptions(two_terminal_population=True)
        with self.assertRaisesRegex(DeckEmitError, "field snapshots only"):
            emit(ir, options=options, sidecar=json.loads(PROFILES["bjt-m1-v1"]))
        with self.assertRaisesRegex(DeckEmitError, "double precision"):
            extended = text.replace("Math {", "Math { ExtendedPrecision(80)", 1)
            emit(parse_cmd_text(extended, path_name=source.name), options=options)

    def test_pn2d_population_without_extrapolate_disables_voltage_predictor(self):
        source = REPO / "reference_tcad/pn2d_sentaurus2018/source/pn2d_bv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par"', 1)
        ir = parse_cmd_text(text.replace("  Extrapolate", ""), path_name=source.name)
        self.assertFalse(ir["math"]["extrapolate"])
        result = emit(ir, options=EmitOptions(pn2d_population=True))
        self.assertEqual(result.decks[-1]["sweep"]["continuation"]["predictor"]["mode"], "none")
        self.assertFalse(any(deck["solver"].get("compensated_population_state") for deck in result.decks))
        compensated = emit(ir, options=EmitOptions(pn2d_population=True, compensated_population=True))
        self.assertTrue(all(deck["solver"]["compensated_population_state"] for deck in compensated.decks))
        from vela_sdevice.deck_emit.math_resolution import math_resolution
        plain = math_resolution(result)["stages"][-1]
        report = math_resolution(compensated)["stages"][-1]
        self.assertEqual(plain["stopping"]["update_role"], "native_approx")
        self.assertTrue(report["solver"]["compensated_population_state"])
        self.assertEqual(report["stopping"]["update_role"], "compensated_population_residual")
        self.assertEqual(report["stopping"]["operands"]["digits"]["configured"], ir["math"]["digits"])

    def test_pn2d_bv_derives_the_complete_non_obtuse_bundle(self):
        source = REPO / "reference_tcad/pn2d_sentaurus2018/source/pn2d_bv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par"', 1)
        ir = parse_cmd_text(text, path_name=source.name)
        options = EmitOptions(pn2d_population=True, compensated_population=True)
        sidecar = json.loads((REPO / "configs/pn2d_bv_compensated.vela.json").read_bytes())
        archived = emit(ir, options=options, sidecar=sidecar)
        derived = emit(ir, options=options)
        self.assertEqual(derived.decks, archived.decks)
        self.assertEqual(derived.decks[-1]["mesh_geometry"]["node_volume_policy"], "mixed_voronoi")
        self.assertEqual(derived.decks[-1]["solver"]["impact_ionization"]["source_mapping_mode"],
                         "element_vertex_box_measure")

        obtuse = qualification(ir)
        obtuse["qualification"]["non_obtuse"] = False
        obtuse["angles"].update(max_deg=100, obtuse_element_count=1, obtuse_fraction=0.5)
        with self.assertRaisesRegex(DeckEmitError, "Compensated PN2D avalanche requires a non-obtuse mesh"):
            emit(ir, options=options, mesh_qualification=obtuse)

    def test_standard_sweep_extrapolation_honors_the_stage_override(self):
        source = FIXTURES / "pn2d_sentaurus2018/pn2d_iv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par" ', 1)
        for global_setting, local_setting, expected in (
            ("Extrapolate", "", "linear"),
            ("Extrapolate", "-Extrapolate", "none"),
            ("-Extrapolate", "Extrapolate", "linear"),
            ("-Extrapolate", "", "none"),
        ):
            with self.subTest(global_setting=global_setting, local_setting=local_setting):
                cmd = text.replace("  Extrapolate", f"  {global_setting}", 1)
                cmd = cmd.replace("Quasistationary(", f"Quasistationary( {local_setting}", 1)
                ir = parse_cmd_text(cmd, path_name=source.name)
                initial, sweep = (deck["sweep"] for deck in emit(ir).decks)
                self.assertNotIn("continuation", initial)
                self.assertNotIn("predictor", sweep)
                self.assertEqual(sweep["continuation"]["predictor"]["mode"], expected)
    def test_math_grad_qf_contact_field_is_applied_to_each_solve_stage(self):
        source = FIXTURES / "pn2d_sentaurus2018/pn2d_iv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par" ', 1)
        setting = "ComputeGradQuasiFermiAtContacts = UseQuasiFermi"
        ir = parse_cmd_text(text.replace("Math {", f"Math {{\n{setting}", 1), path_name=source.name)
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual(ir["math"]["grad_qf_contact_field"], "quasi_fermi_gradient")
        sv.validate(sv.load_schema(REPO / "schemas/vela.sentaurus_execution_ir.v2.schema.json"), ir)
        self.assertTrue(all(deck["solver"]["grad_qf_contact_field"] == "quasi_fermi_gradient"
                            for deck in emit(ir).decks))
        invalid = parse_cmd_text(text.replace("Math {", "Math {\nComputeGradQuasiFermiAtContacts = Invalid", 1),
                                 path_name=source.name)
        self.assertFalse(invalid["verdict"]["accepted"])

    def test_extended80_voltage_controls_use_source_operands(self):
        from decimal import Decimal
        stop = "1.000000000000000000867361737988403547205962240695953369140625"
        resistance = "1000000000000.0000001"
        cmd = f'''File {{ Grid="mesh.grd" Parameter="models.par" }}
            Electrode {{ {{Name="left" Voltage=1 Resist={resistance}}} {{Name="right" Voltage=0}} }}
            Physics {{ Temperature=300.000000000000028 }}
            Math {{ ExtendedPrecision }}
            Solve {{ Coupled {{Poisson Electron Hole}}
              Quasistationary(InitialStep=.25 MinStep=.125 MaxStep=.5 Goal {{Name="left" Voltage={stop}}})
                {{Coupled {{Poisson Electron Hole}}}} }}'''
        wide = emit(parse_cmd_text(cmd, path_name="control.cmd"))
        legacy = emit(parse_cmd_text(cmd.replace("ExtendedPrecision", "-ExtendedPrecision"), path_name="control.cmd"))
        self.assertEqual("sweep", wide.stage_plan["stages"][1]["kind"])
        self.assertEqual("equilibrium", legacy.stage_plan["stages"][1]["kind"])
        self.assertNotIn("decimal_stage_controls", legacy.decks[1])
        source = wide.decks[1]["decimal_stage_controls"]
        self.assertEqual("1", source["contacts"]["left"])
        self.assertEqual(stop, source["sweep"]["stop"])
        self.assertEqual(resistance, source["sweep"]["resistance_ohm_um"])
        self.assertEqual("300.000000000000028", source["solver"]["temperature_K"])
        self.assertEqual(2. ** -62, wide.decks[1]["sweep"]["initial_step"])
        self.assertEqual(Decimal(2. ** -62), Decimal(source["sweep"]["initial_step"]))
        self.assertNotEqual(Decimal("0.1"), Decimal(rebase_stage(wide, 1, {"left": 0.1})
            .decks[1]["decimal_stage_controls"]["contacts"]["left"]))

    def test_extended80_time_checkpoints_do_not_deduplicate_in_binary64(self):
        from decimal import Decimal
        low = "0.5"
        high = "0.500000000000000000867361737988403547205962240695953369140625"
        cmd = f'''File {{ Grid="mesh.grd" Parameter="models.par" }}
            Electrode {{ {{Name="left" Voltage=0}} {{Name="right" Voltage=0}} }}
            Plot {{ Potential ElectricField/Vector }}
            Math {{ ExtendedPrecision }}
            Solve {{ Coupled {{Poisson Electron Hole}}
              Quasistationary(Goal {{Name="left" Voltage=2}})
              {{ Coupled {{Poisson Electron Hole}}
                 Plot(FilePrefix="probe" Time=({low}; {high}))
                 CurrentPlot(Time=(Range=({low} {high}) Intervals=2)) }} }}'''
        wide = emit(parse_cmd_text(cmd, path_name="checkpoints.cmd"))
        for deck in wide.decks:
            self.assertIn("ElectrostaticPotential", deck["sweep"]["vtk_fields"])
            self.assertIn("ElectricField/Vector", deck["sweep"]["vtk_fields"])
        wide_sweep = wide.decks[1]["decimal_stage_controls"]["sweep"]
        points = [Decimal(value) for value in wide_sweep["vtk_bias_points"]]
        self.assertEqual(points[0], 1)
        self.assertEqual(points[1], Decimal("1.000000000000000000867361737988403547205962240695953369140625"))
        self.assertEqual(points[2], Decimal("1.00000000000000000173472347597680709441192448139190673828125"))
        self.assertEqual(wide.decks[1]["sweep"]["vtk_bias_points"], [1.0, 1.0, 1.0])
        self.assertEqual(wide.decks[0]["decimal_stage_controls"]["sweep"]["bias_points"], ["0"])
        rebased = rebase_stage(wide, 1, {"left": 1.0}).decks[1]["decimal_stage_controls"]["sweep"]
        self.assertEqual(Decimal(rebased["vtk_bias_points"][0]), Decimal("1.5"))
        self.assertLess(Decimal(rebased["vtk_bias_points"][0]), Decimal(rebased["vtk_bias_points"][2]))
        legacy = emit(parse_cmd_text(cmd.replace("ExtendedPrecision", "-ExtendedPrecision"), path_name="checkpoints.cmd"))
        self.assertEqual(legacy.decks[1]["sweep"]["vtk_bias_points"], [1.0])

    def test_math_extended_precision_is_applied_to_each_solve_stage(self):
        source = FIXTURES / "pn2d_sentaurus2018/pn2d_iv_sdevice.cmd"
        text = source.read_text(encoding="utf-8").replace("File {", 'File { Parameter="models.par" ', 1)
        for setting, expected in (("", "double"), ("-ExtendedPrecision", "double"),
                                  ("ExtendedPrecision", "extended80"),
                                  ("eXtEnDeDpReCiSiOn(80)", "extended80")):
            with self.subTest(setting=setting):
                ir = parse_cmd_text(text.replace("Math {", f"Math {{\n{setting}", 1),
                                    path_name=source.name)
                self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
                sv.validate(sv.load_schema(REPO / "schemas/vela.sentaurus_execution_ir.v2.schema.json"), ir)
                self.assertFalse(any("extendedprecision" in item["keyword"].lower()
                                     for item in ir["math"]["ignored"]))
                result = emit(ir)
                decks = result.decks
                self.assertGreater(len(decks), 1)
                self.assertTrue(all(deck["solver"].get("arithmetic_precision", "double") == expected
                                    for deck in decks))
                self.assertTrue(all(deck["solver"].get("require_end_to_end_precision", False)
                                    == (expected == "extended80") for deck in decks))
                rebased = rebase_stage(result, 1, result.stage_plan["stages"][0]["electrode_voltages_goal_V"])
                self.assertEqual([d["solver"].get("require_end_to_end_precision", False) for d in decks],
                                 [d["solver"].get("require_end_to_end_precision", False) for d in rebased.decks])
        for setting in ("ExtendedPrecision(128)", "ExtendedPrecision(256)", "ExtendedPrecision()",
                        "-ExtendedPrecision(80)", "ExtendedPrecision=80", "ExtendedPrecision{80}",
                        "ExtendedPrecision -ExtendedPrecision"):
            with self.subTest(setting=setting):
                ir = parse_cmd_text(text.replace("Math {", f"Math {{\n{setting}", 1),
                                    path_name=source.name)
                self.assertFalse(ir["verdict"]["accepted"])
                self.assertIn("ExtendedPrecision", str(ir["errors"]))

    def test_old_slotboom_fermi_correction_and_explicit_nofermi(self):
        for fermi in (False, True):
            for nofermi in (False, True):
                for reverse in (False, True):
                    models = ["EffectiveIntrinsicDensity(OldSlotboom" +
                              (" NoFermi" if nofermi else "") + ")"]
                    if fermi:
                        models.append("Fermi")
                    if reverse:
                        models.reverse()
                    text = '''File {Grid="mesh.tdr" Parameter="models.par"}
                        Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
                        Physics { MODELS } Solve {Coupled {Poisson Electron Hole}}'''
                    ir = parse_cmd_text(text.replace("MODELS", "\n".join(models)), path_name="control.cmd")
                    self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
                    solver = emit(ir).decks[0]["solver"]
                    self.assertEqual(solver["bandgap_narrowing"].get("fermi_statistics_correction", False),
                                     fermi and not nofermi)
                    self.assertEqual("fermi_statistics_correction" in solver["bandgap_narrowing"],
                                     fermi or nofermi)
                    self.assertEqual(solver.get("carrier_statistics", {}).get("model"),
                                     "fermi_dirac" if fermi else None)
                    self.assertEqual(solver["bandgap_narrowing"]["model"], "old_slotboom")

    def test_bennett_par_overrides_solver_defaults_in_cm3(self):
        text = """File {Grid="mesh.grd" Parameter="models.par"}
                   Electrode { {Name="a" Voltage=0} {Name="c" Voltage=0} }
                   Physics { EffectiveIntrinsicDensity(BennettWilson) }
                   Solve { Coupled { Poisson Electron Hole } }"""
        ir = parse_cmd_text(text, path_name="bgn.cmd")
        with tempfile.TemporaryDirectory() as folder:
            par = Path(folder) / "models.par"
            par.write_text("Bennett\n{\n Ebgn = 0.0092\n Nref = 4.113e18\n}\n",
                           encoding="utf-8")
            report = emit_materials(par, active_models=active_models_from_ir(ir),
                                    temperature_K=300, mesh_materials=["Si"]).report
        solver = emit(ir, materials_report=report).decks[0]["solver"]
        self.assertEqual(solver["bandgap_narrowing"], {
            "model": "bennett_wilson", "coefficient_eV": 0.0092,
            "reference_doping_cm3": 4.113e18,
        })
        self.assertNotIn("carrier_statistics", solver)

    def test_resistor_qs_emits_adaptive_outer_continuation(self):
        ir = accepted("bvmethods_sentaurus2018/external_resistor_sdevice.cmd")
        result = emit(ir, mesh_qualification=qualification(ir, ("Si", "SiO2")),
                      materials_report=material_result(ir, ("Si", "SiO2")).report)
        sweep = result.decks[1]["sweep"]
        self.assertTrue(sweep["boundary_control"]["adaptive_outer_continuation"])
        self.assertAlmostEqual(sweep["initial_step"], 0.01)
        self.assertAlmostEqual(sweep["min_step"], 1e-5)
        self.assertAlmostEqual(sweep["max_step"], 2500)

    def test_resistor_qs_coupled_sidecar_uses_newton_step_control(self):
        ir = parse_cmd_text('''
            File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="collector" Voltage=0 Resist=1e12} {Name="emitter" Voltage=0} }
            Solve { Coupled { Poisson Electron Hole }
                    Quasistationary(InitialStep=0.01 MinStep=1e-6 MaxStep=0.1
                                    Goal {Name="collector" Voltage=1})
                        { Coupled { Poisson Electron Hole } } }
        ''', path_name="resistor.cmd")
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "sentaurus_step_control": True,
                   "solver": {"method": "newton", "state_variables": "potential_density",
                              "primary_variable_coordinates": "unit",
                              "quasi_fermi_reference": "none", "quasi_fermi_update_limit_V": 0.0,
                              "continuity_row_scaling": {"enabled": False}},
                   "sweep": {"external_circuit": {
                       "solver": "coupled_newton", "coupled_linear_solver": "direct_bordered",
                       "coupled_extended_precision_fallback": True,
                       "coupled_preserve_contact_potential": True,
                       "coupled_current": "direct",
                   }}}
        result = emit(ir, sidecar=sidecar, mesh_qualification=qualification(ir, ("Si", "SiO2")),
                      materials_report=material_result(ir, ("Si", "SiO2")).report)
        sweep = result.decks[1]["sweep"]
        self.assertEqual(sweep["external_circuit"]["solver"], "coupled_newton")
        self.assertTrue(sweep["external_circuit"]["coupled_extended_precision_fallback"])
        self.assertTrue(sweep["external_circuit"]["coupled_preserve_contact_potential"])
        self.assertEqual(sweep["external_circuit"]["coupled_current"], "direct")
        self.assertNotIn("external_circuit", result.decks[0]["sweep"])
        sidecar["sweep"]["external_circuit"]["coupled_current"] = "invalid"
        self.assert_error("E409", emit, ir, sidecar=sidecar,
                          mesh_qualification=qualification(ir, ("Si", "SiO2")),
                          materials_report=material_result(ir, ("Si", "SiO2")).report)
        self.assertEqual(sweep["step_growth_mode"], "newton_iterations")
        self.assertNotIn("adaptive_outer_continuation", sweep.get("boundary_control", {}))

    def setUp(self):
        self.ir = accepted("pn2d_sentaurus2018/pn2d_iv_sdevice.cmd")

    def assert_error(self, identifier, function, *args, **kwargs):
        with self.assertRaises(DeckEmitError) as caught:
            function(*args, **kwargs)
        self.assertEqual(caught.exception.message_id, identifier)

    def test_compatibility_profile_follows_material_report_into_every_deck(self):
        ir = accepted("pn2d_sentaurus2018/pn2d_iv_sdevice.cmd")
        native = emit_materials(default_models_par_path(), active_models=active_models_from_ir(ir),
            temperature_K=300, mesh_materials=["Si"], allow_lossy=True,
            constants_profile="sentaurus_u2022_12")
        result = emit(ir, materials_report=native.report)
        self.assertTrue(result.decks)
        self.assertTrue(all(d["physical_constants_profile"] == "sentaurus_u2022_12" for d in result.decks))
        self.assertTrue(all("physical_constants_profile" not in d for d in emit(ir).decks))

    def test_cmd_filename_does_not_select_a_numerical_strategy(self):
        for fixture in SUPPORTED:
            with self.subTest(deck=fixture["deck"]):
                original = accepted(fixture["deck"])
                renamed = accepted(fixture["deck"], path_name="unrelated_device.cmd")
                materials = ("Si", "SiO2") if fixture["case"] == "bvmethods_sentaurus2018" else ("Si",)

                def generate(ir):
                    return emit(ir, mesh_qualification=qualification(ir, materials),
                                materials_report=material_result(ir, materials).report)

                before, after = generate(original), generate(renamed)
                self.assertNotEqual(before.stage_plan["cmd"]["path"], after.stage_plan["cmd"]["path"])
                self.assertEqual(before.stage_plan["cmd"]["sha256"], after.stage_plan["cmd"]["sha256"])
                self.assertEqual(before.decks, after.decks)

    def test_accepted_fixture_goldens_and_full_schema_validation(self):
        try:
            import jsonschema
        except ImportError:
            jsonschema = None
        schema = json.loads((REPO / "configs/schema/vela-simulation.schema.json").read_text())
        for fixture in SUPPORTED:
            with self.subTest(deck=fixture["deck"]):
                ir = accepted(fixture["deck"])
                materials = ("Si", "SiO2") if fixture["case"] == "bvmethods_sentaurus2018" else ("Si",)
                result = emit(ir, mesh_qualification=qualification(ir, materials),
                              materials_report=material_result(ir, materials).report)
                folder = FIXTURES / Path(fixture["deck"]).with_suffix("")
                self.assertEqual(result.stage_plan, json.loads((folder / "expected_stage_plan.json").read_text()))
                if jsonschema is not None:
                    jsonschema.Draft202012Validator(sv.load_schema(REPO / "schemas/vela.stage_plan.v1.schema.json")).validate(result.stage_plan)
                for i, deck in enumerate(result.decks):
                    self.assertEqual(deck, json.loads((folder / f"expected_stage{i:02d}.json").read_text()))
                    sv.validate(schema, deck)
                    if jsonschema is not None:
                        jsonschema.Draft202012Validator(schema).validate(deck)

    def test_high_field_gradient_sidecar_changes_only_numerical_recovery(self):
        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        baseline = emit(ir)
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "apply_to": [1],
                   "high_field_gradient_discretization": "transport_cell_vector"}
        result = emit(ir, sidecar=sidecar)
        self.assertEqual(result.decks[0], baseline.decks[0])
        expected = deepcopy(baseline.decks[1])
        expected["solver"]["mobility"]["high_field_gradient_discretization"] = "transport_cell_vector"
        self.assertEqual(result.decks[1], expected)
        self.assertIn("solver.mobility.high_field_gradient_discretization",
                      result.stage_plan["stages"][1]["sidecar_overrides"])
        self.assert_error("E409", emit, self.ir, sidecar={**sidecar, "high_field_gradient_discretization": "invalid"})
        inactive = accepted("pn2d_sentaurus2018/pn2d_0v_sdevice.cmd")
        self.assert_error("E409", emit, inactive, sidecar={**sidecar, "apply_to": []})

    def test_time_voltage_conversion_and_reverse_sweep(self):
        ir = deepcopy(self.ir)
        ir["stages"][-1]["outputs"]["plot_files"][0]["time"]["intervals"] = 400
        result = emit(ir)
        sweep = result.decks[-1]["sweep"]
        self.assertEqual(sweep["max_step"], 0.25)
        self.assertEqual(sweep["initial_step"], 0.01)
        self.assertEqual(sweep["shrink_factor"], 0.5)
        self.assertEqual(len(sweep["vtk_bias_points"]), 401)
        self.assertEqual(sweep["vtk_bias_points"][0], 0)
        self.assertEqual(sweep["vtk_bias_points"][-1], 10)
        ir["stages"][-1]["goal"]["voltage_V"] = -10
        reverse = emit(ir).decks[-1]["sweep"]
        self.assertEqual(reverse["step"], -10)
        self.assertEqual(reverse["vtk_bias_points"][-1], -10)
        self.assertEqual(reverse["max_step"], 0.25)

    def test_stage_vtk_selection_preserves_cmd_landing_points(self):
        baseline = emit(self.ir)
        sidecar = {"schema": "vela.sdevice_sidecar.v1",
                   "stage_vtk_bias_points": {"0": [], "1": [.2, 10.]}}
        result = emit(self.ir, sidecar=sidecar)
        self.assertEqual(result.decks[0]["sweep"]["vtk_bias_points"], [])
        self.assertFalse(result.decks[0]["sweep"]["write_vtk"])
        self.assertFalse(result.stage_plan["stages"][1]["vtu_write"]["per_accepted_step"])
        expected = deepcopy(baseline.decks[1]["sweep"])
        expected["required_bias_points"] = expected["vtk_bias_points"]
        expected.update(write_vtk=False, vtk_bias_points=[.2, 10.])
        self.assertEqual(result.decks[1]["sweep"], expected)
        self.assertEqual(result.stage_plan["stages"][1]["required_t"],
                         baseline.stage_plan["stages"][1]["required_t"])
        self.assert_error("E409", emit, self.ir,
                          sidecar={**sidecar, "stage_vtk_bias_points": {"1": [.123]}})
        self.assert_error("E409", emit, self.ir,
                          sidecar={**sidecar, "stage_vtk_bias_points": {"2": [0.]}})
    def test_quasistationary_max_step_does_not_create_landings(self):
        for precision in ("double", "extended80"):
            for extrapolate in (False, True):
                with self.subTest(precision=precision, extrapolate=extrapolate):
                    ir = deepcopy(self.ir)
                    ir["math"].update(arithmetic_precision=precision, extrapolate=extrapolate)
                    ir["stages"][-1]["outputs"].update(plot_files=[], current_plot_times=None)
                    for target in (10, -10):
                        ir["stages"][-1]["goal"]["voltage_V"] = target
                        sweep = emit(ir).decks[-1]["sweep"]
                        self.assertEqual(sweep["step"], target)
                        self.assertEqual(sweep["max_step"], 0.25)
                        self.assertEqual(sweep["initial_step"], 0.01)
                        self.assertEqual(sweep["continuation"]["predictor"]["mode"],
                                         "linear" if extrapolate else "none")
                        self.assertEqual(sweep["vtk_bias_points"], [])

    def test_implicit_coupled_operator_for_density_sidecar_is_explicit_in_decks(self):
        path = REPO / "reference_tcad/transportmodels_sentaurus2022/ci_u2022_12/pp12_des.cmd"
        ir = parse_cmd_text(path.read_text(encoding="utf-8"), path_name=path.name)
        sidecar = json.loads(path.with_suffix(".vela.json").read_text(encoding="utf-8"))
        for deck in emit(ir, sidecar=sidecar).decks:
            self.assertEqual(deck["solver"]["coupled_operator"], "legacy")
            self.assertEqual(deck["solver"]["carrier_statistics"]["model"], "fermi_dirac")

    def test_partial_currentplot_interval_adds_only_requested_landings(self):
        ir = deepcopy(self.ir)
        ir["stages"][-1]["outputs"].update(
            plot_files=[], current_plot_times={"range": [0.2, 0.8], "intervals": 3})
        result = emit(ir)
        sweep = result.decks[-1]["sweep"]
        self.assertEqual(sweep["step"], 10)
        self.assertEqual(sweep["max_step"], 0.25)
        self.assertEqual(len(sweep["vtk_bias_points"]), 4)
        for actual, expected in zip(sweep["vtk_bias_points"], (2, 4, 6, 8)):
            self.assertAlmostEqual(actual, expected)

    def test_voltage_plot_does_not_insert_solver_landings(self):
        ir = deepcopy(self.ir)
        stage = ir["stages"][-1]
        contact = stage["goal"]["contact"]
        stage["outputs"].update(current_plot_times=None, plot_files=[{
            "file_prefix": "crossing", "time": None, "no_overwrite": True,
            "sentaurus_pattern": "crossing_NNNN_des.tdr", "vela_pattern": "crossing_NNNN_des.vtu",
            "when": {"contact": contact, "voltage_V": 4.2},
        }])
        result = emit(ir)
        last = result.stage_plan["stages"][-1]
        self.assertEqual(last["required_t"], [])
        self.assertEqual(last["vtu_write"]["voltage_events"], [
            {"contact": contact, "voltage_V": 4.2, "ascending": True, "file": "crossing_0000_des.vtu"}])
        plot = stage["outputs"]["plot_files"][0]
        plot["file_prefix"] = "../crossing"
        self.assert_error("E407", emit, ir)
        plot["file_prefix"] = "crossing"
        stage["outputs"]["plot_files"][0]["when"]["contact"] = "missing"
        self.assert_error("E407", emit, ir)

    def test_initial_stage_merge_and_state_chain(self):
        result = emit(self.ir)
        self.assertEqual(len(result.decks), 2)
        stages = result.stage_plan["stages"]
        self.assertEqual(stages[0]["kind"], "equilibrium")
        self.assertIsNone(stages[0]["input_state"])
        self.assertEqual(result.decks[0]["sweep"]["initialization"],
                         {"mode": "poisson_block", "poisson_max_iter": 100})
        self.assertEqual(result.decks[0]["solver"]["method"], "newton")
        self.assertTrue(result.decks[0]["solver"]["warm_start"])
        self.assertEqual(stages[1]["input_state"], stages[0]["output_state"])
        self.assertNotIn("initialization", result.decks[1]["sweep"])

    def test_merged_poisson_preserves_its_own_iteration_budget(self):
        ir = deepcopy(self.ir)
        ir["stages"][0]["iterations"] = 7
        ir["stages"][1]["iterations"] = None
        ir["math"]["iterations"] = 13
        result = emit(ir)
        self.assertEqual(result.decks[0]["sweep"]["initialization"]["poisson_max_iter"], 7)
        self.assertEqual(result.decks[0]["solver"]["max_iter"], 13)
        ir["stages"][0]["iterations"] = None
        self.assertEqual(emit(ir).decks[0]["sweep"]["initialization"]["poisson_max_iter"], 13)

    def test_multistage_rebase_updates_later_contacts_and_step_sizes(self):
        ir = accepted("genius_bjt_sentaurus2022/bjt_m0_des.cmd")
        result = emit(ir)
        stages = result.stage_plan["stages"]
        self.assertEqual(stages[2]["electrode_voltages_start_V"], stages[1]["electrode_voltages_goal_V"])
        rebased = rebase_stage(result, 2, {"collector": 3.2, "base": .65})
        self.assertEqual(rebased.stage_plan["stages"][2]["sweep"]["start_V"], 3.2)
        self.assertAlmostEqual(rebased.decks[2]["sweep"]["max_step"], .01)
        self.assertLess(rebased.decks[2]["sweep"]["step"], 0)
        self.assertEqual(rebased.decks[2]["contacts"][1]["bias"], .65)
        self.assertEqual(result.stage_plan["stages"][2]["sweep"]["start_V"], 0)

    def test_global_plot_indices_and_currentplot_required_union(self):
        ir = deepcopy(self.ir)
        second = deepcopy(ir["stages"][-1])
        second.update(index=3, depends_on=[2])
        second["goal"]["voltage_V"] = 20
        second["outputs"]["current_plot_times"] = {"range": [0, 1], "intervals": 400}
        ir["stages"].append(second)
        result = emit(ir)
        last = result.stage_plan["stages"][-1]
        self.assertEqual(last["vtu_write"]["series"][0]["global_index_start"], 201)
        self.assertEqual(len(last["plt_write"]), 401)
        self.assertEqual(len(last["required_t"]), 401)
        self.assertEqual(result.decks[-1]["sweep"]["step"], .025)

    def test_zero_span_and_time_errors(self):
        ir = deepcopy(self.ir)
        ir["stages"][-1]["goal"]["voltage_V"] = 0
        result = emit(ir)
        self.assertEqual(result.decks[-1]["sweep"]["bias_points"], [0])
        self.assertTrue(any(d.get("message_id") == "W211" for d in result.decisions))
        self.assert_error("E407", expand_times, {"list": [1.01]})
        self.assert_error("E407", expand_times, {"range": [1, 0], "intervals": 2})
        self.assert_error("E407", expand_times, {"list": [float("nan")]})

    def test_sidecar_whitelist_deep_merge_and_stage_selection(self):
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "apply_to": [1],
                   "solver": {"max_iter": 120, "normalization": {"reference_concentration_cm3": 1e16}},
                   "stage_newton_reltol": {"1": 1.15e-10},
                   "sweep": {"diagnostics": {"newton_history": {"enabled": True}}}}
        result = emit(self.ir, sidecar=sidecar)
        baseline = emit(self.ir)
        self.assertEqual(result.decks[0]["solver"]["max_iter"], 100)
        self.assertEqual(result.decks[0]["solver"], baseline.decks[0]["solver"])
        self.assertEqual(result.decks[1]["solver"]["max_iter"], 120)
        self.assertEqual(result.decks[1]["solver"]["reltol"], 1.15e-10)
        overrides = result.stage_plan["stages"][1]["sidecar_overrides"]
        self.assertIn("solver.max_iter", overrides)
        self.assertIn("solver.reltol", overrides)
        for invalid in ({"0": 1e-10}, {"99": 1e-10}, {"1": 0}, {"01": 1e-10}):
            self.assert_error("E409", emit, self.ir, sidecar={**sidecar, "stage_newton_reltol": invalid})
        for bad in ({"contacts": []}, {"solver": {"mobility": {"model": "constant"}}},
                    {"sweep": {"diagnostics": {}, "stop": 7}}, {"solver": {"tau_n_s": 1e-7}},
                    {"solver": {"max_iter": 0}}, {"apply_to": [9]}):
            self.assert_error("E409", emit, self.ir, sidecar={"schema": "vela.sdevice_sidecar.v1", **bad})

    def test_density_gradient_controls_require_cmd_activation_and_keep_poisson_budget(self):
        path = REPO / "reference_tcad/transportmodels_sentaurus2022/ci_u2022_12/pp13_des.cmd"
        ir = parse_cmd_text(path.read_text(encoding="utf-8"), path_name=path.name)
        sidecar = json.loads(path.with_suffix(".vela.json").read_text(encoding="utf-8"))
        quantum = sidecar["solver"]["electron_quantum_potential"]
        quantum.update(damping=1.0, sentaurus_interface_insulator_half_jump_offset=0.02,
                       sentaurus_interface_insulator_at_silicon_reaction_weight=2.6,
                       sentaurus_interface_insulator_at_polysilicon_reaction_weight=2.6)
        result = emit(ir, sidecar=sidecar)
        for before, after in zip(emit(ir).decks, result.decks, strict=True):
            self.assertTrue(before["solver"]["electron_quantum_potential"]["enabled"])
            self.assertEqual(after["solver"]["electron_quantum_potential"],
                             {**before["solver"]["electron_quantum_potential"], **quantum})
        self.assertEqual(result.decks[0]["sweep"]["initialization"],
                         {"mode": "poisson_block", "poisson_max_iter": 100})
        self.assertEqual(result.decks[0]["solver"]["max_iter"], sidecar["solver"]["max_iter"])
        self.assertEqual(result.decks[1]["sweep"]["initial_state_file"],
                         result.stage_plan["stages"][0]["output_state"])
        self.assert_error("E409", emit, self.ir, sidecar=sidecar)
        for forbidden in ({"enabled": False}, {"gamma": 8.0}, {"include_insulators": False},
                          {"damping": 0.0}, {"damping": 1.01},
                          {"sentaurus_interface_insulator_at_silicon_reaction_weight": 0.0}):
            invalid = deepcopy(sidecar)
            invalid["solver"]["electron_quantum_potential"].update(forbidden)
            self.assert_error("E409", emit, ir, sidecar=invalid)

    def test_monolithic_dg_sidecar_preserves_coordinates_and_cmd_controls(self):
        path = REPO / "reference_tcad/transportmodels_sentaurus2022/ci_u2022_12/pp13_des.cmd"
        ir = parse_cmd_text(path.read_text(encoding="utf-8"), path_name=path.name)
        sidecar = json.loads(path.with_suffix(".vela.json").read_text(encoding="utf-8"))
        baseline = emit(ir, sidecar=sidecar)
        sidecar["solver"]["electron_quantum_potential"]["coupling_mode"] = "monolithic_box"
        for coordinates in ("potential_quasi_fermi", "potential_density"):
            with self.subTest(coordinates=coordinates):
                variant = deepcopy(sidecar)
                solver = variant["solver"]
                solver["state_variables"] = coordinates
                if coordinates == "potential_density":
                    self.assert_error("E409", emit, ir, sidecar=variant)
                    solver.update(primary_variable_coordinates="unit", quasi_fermi_reference="none",
                                  quasi_fermi_update_limit_V=0.0, compensated_population_state=True)
                coupled = emit(ir, sidecar=variant)
                from vela_sdevice.deck_emit.math_resolution import math_resolution
                self.assertEqual(math_resolution(coupled)["stages"][-1]["stopping"]["update_role"],
                                 "four_field_residual")
                for old_stage, new_stage, deck in zip(baseline.stage_plan["stages"],
                                                     coupled.stage_plan["stages"], coupled.decks, strict=True):
                    self.assertEqual(new_stage.get("sweep"), old_stage.get("sweep"))
                    out = deck["solver"]
                    self.assertEqual(out["state_variables"], coordinates)
                    self.assertEqual(out["quasi_fermi_reference"], solver["quasi_fermi_reference"])
                    self.assertEqual(out["electron_quantum_potential"]["coupling_mode"], "monolithic_box")

    def test_mixed_voronoi_accepts_right_angles_and_rejects_obtuse_mesh(self):
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "mesh_geometry": {"node_volume_policy": "mixed_voronoi"}}
        mesh = qualification(self.ir)
        result = emit(self.ir, sidecar=sidecar, mesh_qualification=mesh)
        self.assertTrue(result.decks[0]["mesh_geometry"]["require_non_obtuse"])
        mesh["angles"]["max_deg"] = 90.01
        mesh["angles"]["obtuse_element_count"] = 1
        mesh["qualification"]["non_obtuse"] = False
        self.assert_error("E408", emit, self.ir, sidecar=sidecar, mesh_qualification=mesh)

    def test_explicit_avalanche_profile_is_atomic_and_preserves_physics(self):
        from generate_pn2d_config import BV_CONFIGURATION_PROFILES
        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        baseline = emit(ir)
        for name, bundle in BV_CONFIGURATION_PROFILES.items():
            sidecar = {"schema": "vela.sdevice_sidecar.v1", "avalanche_current_support_profile": name}
            result = emit(ir, sidecar=sidecar)
            for before, after in zip(baseline.decks, result.decks):
                self.assertEqual(after["mesh_geometry"], bundle["mesh_geometry"])
                for key, value in bundle["impact_ionization"].items():
                    self.assertEqual(after["solver"]["impact_ionization"][key], value)
                self.assertEqual(before["solver"]["impact_ionization"]["electron_a_low_cm_inv"],
                                 after["solver"]["impact_ionization"]["electron_a_low_cm_inv"])
                self.assertEqual(before["solver"]["mobility"], after["solver"]["mobility"])
                self.assertEqual(before["sweep"]["stop"], after["sweep"]["stop"])
            self.assert_error("E409", emit, ir, sidecar={**sidecar, "mesh_geometry": {
                "node_volume_policy": "barycentric" if name == "element_edge_sg_gss_laux" else "mixed_voronoi"}})
        self.assert_error("E409", emit, self.ir, sidecar={"schema": "vela.sdevice_sidecar.v1",
                          "avalanche_current_support_profile": "element_edge_sg_gss_laux"})

    def test_profile_geometry_and_diagnostics_are_local_to_each_emission(self):
        from generate_pn2d_config import BV_CONFIGURATION_PROFILES
        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        name = "element_edge_sg_gss_laux"
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "avalanche_current_support_profile": name}
        baseline = deepcopy(BV_CONFIGURATION_PROFILES)
        first = emit(ir, sidecar=sidecar)
        first.decks[0]["mesh_geometry"]["require_non_obtuse"] = False
        first.decks[0]["solver"]["impact_ionization"]["source_mapping_mode"] = "edited"
        second = emit(ir, sidecar=sidecar)
        for deck in second.decks:
            self.assertTrue(deck["mesh_geometry"]["require_non_obtuse"])
            self.assertEqual(deck["mesh_geometry"]["node_volume_policy"], "mixed_voronoi")
            self.assertEqual(deck["solver"]["impact_ionization"]["source_mapping_mode"],
                             "element_vertex_box_measure")
        self.assertEqual(BV_CONFIGURATION_PROFILES, baseline)
        self.assertEqual(set(baseline), {name, "legacy_cell_reconstructed"})

    def test_gate_barrier_workfunction_and_material(self):
        ir = deepcopy(self.ir)
        ir["electrodes"][0]["attributes"] = {"barrier_V": .55}
        self.assertEqual(emit(ir).decks[0]["contacts"][0]["work_function_eV"], .55)
        # Eg(0) contact reference, with the independently exported 300 K
        # OldSlotboom DOS ratio (2026-10-23 native material audit).
        vt = 1.380649e-23 * 300. / 1.602176634e-19
        reference_eV = 4.05 + .5*1.16964 + .5*vt*math.log(
            2.8582520073866568e19 / 3.104628932474839e19)
        ir["electrodes"][0]["attributes"] = {"workfunction_eV": reference_eV}
        self.assertAlmostEqual(emit(ir).decks[0]["contacts"][0]["work_function_eV"], 0, delta=1e-9)
        ir["electrodes"][0]["attributes"] = {"workfunction_eV": 4.611003610676079}
        self.assertAlmostEqual(emit(ir).decks[0]["contacts"][0]["work_function_eV"],
                               4.611003610676079 - reference_eV, delta=1e-9)
        ir["electrodes"][0]["attributes"] = {"workfunction_eV": 4.6228018936}
        self.assertAlmostEqual(emit(ir).decks[0]["contacts"][0]["work_function_eV"],
                               4.6228018936 - reference_eV, delta=1e-9)
        report = material_result(ir).report
        report["electrodes"].append({"material": "Gold", "work_function_eV": 5.1})
        ir["electrodes"][0]["attributes"] = {"material": "Gold"}
        self.assertAlmostEqual(emit(ir, materials_report=report).decks[0]["contacts"][0]["work_function_eV"], 5.1 - reference_eV, delta=1e-9)
        self.assert_error("E407", emit, ir)

    def test_schottky_uses_absolute_workfunction_and_newton(self):
        ir = accepted("schottky_charon_sentaurus2018/schottky_n_des.cmd")
        result = emit(ir)
        attr = next(e["attributes"] for e in ir["electrodes"] if e["attributes"].get("schottky"))
        contact = next(c for c in result.decks[0]["contacts"] if c["type"] == "schottky")
        self.assertEqual(contact["work_function_eV"], attr["workfunction_eV"])
        self.assertEqual(result.decks[0]["solver"]["method"], "newton")
        self.assert_error("E407", emit, ir, sidecar={"schema": "vela.sdevice_sidecar.v1", "solver": {"method": "gummel"}})

    def test_classical_schottky_voltage_sweep_derives_population_coordinates(self):
        path = (REPO / "reference_tcad" / "schottky_charon_sentaurus2018"
                / "ci_u2022_12" / "schottky_n_des.cmd")
        text = path.read_text(encoding="utf-8").replace("anode", "left").replace("cathode", "right")
        result = emit(parse_cmd_text(text, path_name="renamed.cmd"))
        for deck in result.decks:
            solver = deck["solver"]
            self.assertEqual(solver["primary_variable_coordinates"], "unit")
            self.assertEqual(solver["population_stopping_rule"], "native_approx")
            self.assertEqual(solver["population_update_convergence"],
                             {"digits": 6, "electron_reference_cm3": 1e8, "hole_reference_cm3": 1e8})
            self.assertNotIn("reltol", solver)
        self.assertEqual(result.decks[-1]["sweep"]["step_growth_mode"], "newton_iterations")
        circuit_text = text.replace('Name="left" Voltage=0.0', 'Name="left" Voltage=0.0 Resist=10')
        circuit = emit(parse_cmd_text(circuit_text, path_name="renamed.cmd")).decks[-1]
        self.assertNotEqual(circuit["solver"].get("primary_variable_coordinates"), "unit")

    def test_schottky_bank_rose_uses_effective_carrier_stage_controls(self):
        path = (REPO / "reference_tcad" / "schottky_charon_sentaurus2018"
                / "ci_u2022_12" / "schottky_n_des.cmd")
        text = path.read_text(encoding="utf-8").replace("NotDamped=100", "NotDamped=50")
        for local in (None, 0, 100):
            with self.subTest(local=local):
                command = text if local is None else text.replace(
                    "Coupled(Iterations=100) { Poisson Electron Hole }",
                    f"Coupled(Iterations=100 NotDamped={local}) {{ Poisson Electron Hole }}")
                ir = parse_cmd_text(command, path_name=path.name)
                result = emit(ir)
                self.assertEqual(result.decks[0]["sweep"]["initialization"]["poisson_max_iter"], 100)
                self.assertNotIn("bank_rose", result.decks[1]["solver"])
                solver = result.decks[0]["solver"]
                if local == 100:
                    self.assertNotIn("bank_rose", solver)
                else:
                    self.assertEqual(solver["bank_rose"], {"enabled": True, "not_damped": 50 if local is None else local})
                    self.assertFalse(solver["line_search"])
                    self.assertEqual(solver["primary_variable_coordinates"], "unit")

        conflict = text.replace("Coupled(Iterations=100) { Poisson Electron Hole }",
                                "Coupled(Iterations=100 LineSearchDamping=0.1) { Poisson Electron Hole }")
        self.assert_error("E120", emit, parse_cmd_text(conflict, path_name=path.name))
        circuit = text.replace('Name="anode" Voltage=0.0', 'Name="anode" Voltage=0.0 Resist=10')
        self.assert_error("E120", emit, parse_cmd_text(circuit, path_name=path.name))

    def test_fermi_bipolar_voltage_sweep_derives_classical_auger(self):
        path = (REPO / "reference_tcad" / "genius_bjt_sentaurus2022"
                / "ci_u2022_12" / "bjt_m1_des.cmd")
        text = path.read_text(encoding="utf-8").replace("emitter", "one").replace(
            "base", "two").replace("collector", "three")
        result = emit(parse_cmd_text(text, path_name="renamed.cmd"))
        for deck in result.decks:
            solver = deck["solver"]
            self.assertEqual(solver["primary_variable_coordinates"], "unit")
            self.assertEqual(solver["auger_excess_product"], "classical_np")
            self.assertFalse(solver["auger_with_generation"])
            self.assertNotIn("population_linear_defect", solver)
            self.assertEqual(solver["population_update_convergence"],
                             {"digits": 5, "electron_reference_cm3": 1e7, "hole_reference_cm3": 1e7})

    def test_linear_defect_option_is_independent_of_device_and_profile(self):
        path = REPO / "reference_tcad/genius_bjt_sentaurus2022/ci_u2022_12/bjt_m1_des.cmd"
        text = path.read_text(encoding="utf-8").replace("emitter", "left").replace(
            "base", "center").replace("collector", "right")
        ir = parse_cmd_text(text, path_name="sample.cmd")
        original = emit(ir)
        legacy = emit(ir, sidecar=json.loads(PROFILES["bjt-m1-v1"]))
        for value in ("eft", "mp100"):
            selected = emit(ir, options=EmitOptions(allow_lossy=True, population_linear_defect=value))
            choices = [d for d in selected.decisions if d["keyword"] == "--population-linear-defect"]
            self.assertEqual([d["stage"] for d in choices], list(range(len(original.decks))))
            if value == "eft":
                self.assertEqual(json.dumps(selected.decks), json.dumps(legacy.decks))
            for before, after in zip(original.decks, selected.decks, strict=True):
                self.assertEqual(after["solver"].pop("population_linear_defect"), value)
                self.assertEqual(before, after)
        with self.assertRaisesRegex(DeckEmitError, "qualified obtuse"):
            emit(ir, options=EmitOptions(allow_lossy=True, population_linear_defect="eft",
                                         pn2d_obtuse_qualification="obtuse_delaunay"))
        with self.assertRaisesRegex(DeckEmitError, "conflicts"):
            emit(ir, options=EmitOptions(allow_lossy=True, population_linear_defect="mp100"),
                 sidecar=json.loads(PROFILES["bjt-m1-v1"]))

    def test_linear_defect_requires_compatible_stages_and_preserves_initialization(self):
        from vela_sdevice.deck_emit.math_controls import apply_population_linear_defect

        def stage(method="newton", **controls):
            solver = dict(method=method, state_variables="potential_density", primary_variable_coordinates="unit")
            solver.update(controls)
            return SimpleNamespace(index=2, deck={"solver": solver}, decisions=[])

        for mismatch in ({"state_variables": "potential_quasi_fermi"}, {"method": "gummel"},
                         {"primary_variable_coordinates": "physical"}, {"coupled_operator": "bvmethods_tri3_qf"}):
            with self.assertRaisesRegex(DeckEmitError, "stage 2"):
                apply_population_linear_defect(stage(**mismatch), "eft")
        for method in ("poisson_only", "frozen_state"):
            initial = stage(method)
            self.assertFalse(apply_population_linear_defect(initial, "eft"))
            self.assertNotIn("population_linear_defect", initial.deck["solver"])
            self.assertFalse(initial.decisions)

    def test_population_math_tracks_actual_metric_and_unmapped_rhs(self):
        from vela_sdevice.deck_emit.math_resolution import math_resolution
        path = (REPO / "reference_tcad" / "schottky_charon_sentaurus2018"
                / "ci_u2022_12" / "schottky_n_des.cmd")
        text = path.read_text() + "\nMath { Digits=7 ErrRef(Poisson)=0.03 RHSMin=1e-18 }"
        ir = parse_cmd_text(text, path_name="test.cmd")
        plan = emit(ir)
        record = math_resolution(plan)["stages"][-1]
        metric = plan.decks[-1]["solver"]["population_update_convergence"]
        self.assertEqual(metric["digits"], 7)
        self.assertEqual(metric["potential_reference_V"], 0.03)
        self.assertEqual(record["stopping"]["update_role"], "native_approx")
        self.assertFalse(record["stopping"]["native_equivalence"])
        self.assertEqual(record["stopping"]["operands"]["digits"]["configured"], 7)
        self.assertEqual(record["stopping"]["rhs_min"]["requests"][0]["value"], "1e-18")
        self.assertFalse(record["stopping"]["rhs_min"]["mapped"])
        changed = emit(parse_cmd_text(text.replace("1e-18", "1e-10"), path_name="test.cmd"))
        self.assertEqual(plan.decks, changed.decks)

    def test_math_resolution_preserves_groups_and_rebased_decks(self):
        from vela_sdevice.deck_emit.math_resolution import math_resolution
        ir = accepted("genius_bjt_sentaurus2022/bjt_m0_des.cmd")
        ir["stages"][0]["iterations"] = 8
        ir["stages"][1]["iterations"] = 15
        plan = emit(ir)
        traced = math_resolution(plan)["stages"]
        self.assertEqual(traced[0]["origins"]["iterations"], "Solve")
        self.assertEqual(traced[0]["requested"]["iterations"], 15)
        self.assertEqual(traced[0]["sweep"]["initialization"]["poisson_max_iter"], 8)
        self.assertEqual([s["index"] for s in traced[0]["solve"]], [0, 1])
        rebased = rebase_stage(plan, 2, {"collector": 3.2, "base": .65})
        for row, deck in zip(math_resolution(rebased)["stages"], rebased.decks, strict=True):
            self.assertEqual(row["solver"]["max_iter"], deck["solver"]["max_iter"])
            self.assertEqual(row["solver"]["method"], deck["solver"]["method"])
        self.assertEqual(math_resolution(plan)["stages"], traced)

    def test_bvmethods_coupled_metric_includes_poisson_and_respects_overrides(self):
        from run_bvmethods_ci import DECK, FAMILY, execution_deck
        from vela_sdevice.deck_emit.math_resolution import math_resolution

        source = FAMILY / "source" / DECK
        cmd = execution_deck(source.read_text()).replace("Math {", "Math { Digits=7 ErrRef(Poisson)=0.04 ")
        ir = parse_cmd_text(cmd, path_name=source.name)
        materials = ("Si", "SiO2")
        inputs = {"mesh_qualification": qualification(ir, materials),
                  "materials_report": material_result(ir, materials).report}
        row = math_resolution(emit(ir, **inputs))["stages"][-1]
        self.assertEqual(row["stopping"]["metric_path"], "sweep.external_circuit.coupled_update_convergence")
        metric = row["external_circuit"]["coupled_update_convergence"]
        self.assertEqual(metric["potential_reference_V"], 0.04)
        self.assertEqual(metric["digits"], 7)
        self.assertEqual(row["external_circuit"]["max_iterations"], 20)
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "bvmethods_operator_profile": "bvmethods_tri3_qf",
                   "apply_to": [1], "sweep": {"external_circuit": {
                       "coupled_update_convergence": {"mode": "report", "digits": 6}}}}
        result = emit(ir, **inputs, sidecar=sidecar)
        actual = math_resolution(result)["stages"][-1]["stopping"]["operands"]["digits"]
        self.assertEqual(actual["requested"], 7)
        self.assertEqual(actual["configured"], 6)
        self.assertEqual(actual["status"], "overridden")

    def test_bvmethods_voltage_rule_matches_the_frozen_sidecar(self):
        from run_bvmethods_ci import DECK, FAMILY, execution_deck

        source = FAMILY / "source" / DECK
        ir = parse_cmd_text(execution_deck(source.read_text(encoding="utf-8")), path_name=source.name)
        materials = ("Si", "SiO2")
        inputs = {"mesh_qualification": qualification(ir, materials),
                  "materials_report": material_result(ir, materials).report}
        frozen = json.loads(source.with_suffix(".vela.json").read_bytes())
        baseline = emit(ir, **inputs, sidecar=frozen)
        derived = emit(ir, **inputs, options=EmitOptions(allow_lossy=True, diagnostics=("solver-history",)))
        self.assertEqual(baseline.decks, derived.decks)
        self.assertEqual(derived.decks[-1]["solver"]["coupled_operator"], "bvmethods_tri3_qf")
        self.assertTrue(derived.decks[-1]["solver"]["diagnostic_history"])

    def test_material_units_and_math_heuristics(self):
        ir = accepted("pn2d_sentaurus2018/pn2d_bv_sdevice.cmd")
        report = material_result(ir).report
        result = emit(ir, materials_report=report)
        for row in report["solver_parameters"]:
            if row["section"] == "Auger" and row["parameter"] != "A+B(T/300)+C(T/300)^2":
                continue
            node = result.decks[-1]
            for key in v2_key(row["target"]).split("."):
                node = node[key]
            expected = row["value_si"] if row["target"].startswith("solver.band_to_band.") else row["value_par"]
            self.assertAlmostEqual(node / expected, 1) if expected else self.assertEqual(node, 0)
        self.assertNotIn("reltol", result.decks[0]["solver"])
        self.assertTrue(any(d["keyword"] == "digits" for d in result.decisions))
        self.assertEqual(v2_key("solver.mobility.electron_mumin1_m2_V_s"), "solver.mobility.electron_mumin1_cm2_V_s")
        self.assertEqual(v2_key("solver.band_to_band.a_m_inv"), "solver.band_to_band.a_m_inv")

    def test_rejected_and_unsupported_ir_are_fail_closed(self):
        ir = deepcopy(self.ir)
        ir["verdict"] = {"accepted": False, "exit_code": 1, "fatal_ids": ["E106"]}
        self.assert_error("E106", emit, ir)
        ir = deepcopy(self.ir)
        ir["physics"]["effective"][0].update(status="unsupported", finding_id="E106", vela=None)
        self.assert_error("E106", emit, ir)

    def test_input_purity_and_unknown_electrode(self):
        ir = deepcopy(self.ir)
        mesh = qualification(ir)
        report = material_result(ir).report
        before = deepcopy((ir, mesh, report))
        emit(ir, mesh_qualification=mesh, materials_report=report)
        self.assertEqual((ir, mesh, report), before)
        mesh["contacts"] = mesh["contacts"][1:]
        self.assert_error("E401", emit, ir, mesh_qualification=mesh, materials_report=report)

    def test_current_plot_validates_regions_and_respects_explicit_fields(self):
        ir = deepcopy(self.ir)
        req = {"data_name": "eLifetime", "component": "scalar", "operation": "average",
               "scope": "region", "target": "missing"}
        ir["current_plot"]["entries"] = [{"text": "eLifetime(Average(Region=bulk))", "line": 2,
                                         "finding_id": None, "request": req}]
        self.assert_error("E407", emit, ir)
        req["target"] = "bulk"
        ir["plot"] = {"explicit": False, "fields": []}
        self.assertIn("eLifetime", emit(ir).decks[-1]["sweep"]["vtk_fields"])
        ir["plot"] = {"explicit": True, "fields": [
            {"name": "Potential", "data_name": "ElectrostaticPotential", "component": "scalar", "line": 1}]}
        self.assertEqual(emit(ir).decks[-1]["sweep"]["vtk_fields"], ["ElectrostaticPotential"])

    def test_explicit_plot_does_not_expand_an_empty_selection_to_all_fields(self):
        ir = deepcopy(self.ir)
        ir["plot"] = {"explicit": True, "fields": []}
        self.assert_error("E407", emit, ir)
        ir["plot"]["fields"].append(
            {"name": "Potential", "data_name": "ElectrostaticPotential", "component": "element", "line": 1})
        for deck in emit(ir).decks:
            self.assertEqual(deck["sweep"]["vtk_fields"], ["ElectrostaticPotential/Element"])

    def test_options_default_controls_and_explicit_plot_fields(self):
        ir = deepcopy(self.ir)
        ir["plot"]["explicit"] = True
        ir["plot"]["fields"] = [
            {"name": "ElectricField", "data_name": "ElectricField", "component": "vector", "line": 1},
            {"name": "UnmappedQuantity", "data_name": None, "component": "scalar", "line": 2},
        ]
        ir["stages"][-1]["t_control"] = dict.fromkeys(
            ("initial_step", "min_step", "max_step", "increment", "decrement")) | {"do_zero": True}
        result = emit(ir, options=EmitOptions(threads=3, exit_on_failure=True,
                                              plot_final_only=True, vtu_binary=True))
        self.assertEqual(result.stage_plan["threads"], 3)
        self.assertTrue(result.stage_plan["exit_on_failure"])
        self.assertFalse(result.stage_plan["stages"][1]["vtu_write"]["per_accepted_step"])
        sweep = result.decks[1]["sweep"]
        self.assertEqual(sweep["vtk_fields"], ["ElectricField/Vector"])
        self.assertTrue(sweep["vtk_binary"])
        self.assertEqual(sweep["initial_step"], 1)
        self.assertEqual(sweep["min_step"], .01)
        self.assertEqual(sweep["max_step"], 10)

    def test_requested_diagnostics_survive_stage_rebase(self):
        original = emit(self.ir, options=EmitOptions(diagnostics=(
            "terminal-balance", "continuity-balance", "transport",
        )))
        voltages = original.stage_plan["stages"][1]["electrode_voltages_start_V"]
        rebased = rebase_stage(original, 1, voltages)
        for result in (original, rebased):
            deck = result.decks[1]
            contacts = [contact["name"] for contact in deck["contacts"]]
            self.assertEqual(deck["sweep"]["diagnostics"], {
                "terminal_balance": {"enabled": True, "contacts": contacts},
                "continuity_balance": {"enabled": True, "contacts": contacts},
                "transport": {"enabled": True},
            })

    def test_material_lifetimes_auger_and_si_band_to_band(self):
        ir = deepcopy(self.ir)
        report = material_result(ir).report
        row = {"material": "Si", "section": "Auger", "parameter": "A+B(T/300)+C(T/300)^2",
               "target": "solver.auger_cn_m6_per_s", "value_si": 2.9e-43,
               "value_par": 2.9e-31, "status": "frozen_at_temperature"}
        report["solver_parameters"].append(row)
        report["solver_parameters"].append({**row, "section": "Band2Band", "parameter": "A",
            "target": "solver.band_to_band.a_e2", "value_si": 1.9e15, "value_par": 1.9e9})
        solver = emit(ir, materials_report=report).decks[0]["solver"]
        self.assertAlmostEqual(solver["auger_cn_cm6_per_s"] / 2.9e-31, 1)
        self.assertEqual(solver["band_to_band"]["a_e2"], 1.9e15)
        self.assertEqual(solver["tau_n_s"], solver["srh_doping_dependence"]["electron"]["tau_max_s"])
        self.assertEqual(solver["tau_p_s"], solver["srh_doping_dependence"]["hole"]["tau_max_s"])

    def test_srh_parameter_declarations_do_not_enable_doping_dependence(self):
        for option, enabled in (("", False), ("(DopingDependence)", True)):
            with self.subTest(option=option):
                ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
                    Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
                    Physics { Recombination(SRH''' + option + ''') }
                    Solve { Coupled {Poisson Electron Hole} }''', path_name="srh.cmd")
                solver = emit(ir).decks[0]["solver"]
                self.assertFalse(solver["contact_boundary_minority_electron_relaxation"])
                self.assertEqual(solver["srh_doping_dependence"]["enabled"], enabled)
                self.assertEqual(solver["tau_n_s"], 1e-5)
                self.assertEqual(solver["tau_p_s"], 3e-6)

    def test_drift_diffusion_driving_force_defaults_and_explicit_override(self):
        for force, expected in (("", "quasi_fermi_gradient"), ("(ElectricField)", "electric_field")):
            ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
                Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
                Physics { Mobility(DopingDependence HighFieldSaturation''' + force + ''')
                  Recombination(Avalanche(VanOverstraeten ''' + ("ElectricField" if force else "") + ''')) }
                Solve { Coupled {Poisson Electron Hole} }''', path_name="force.cmd")
            solver = emit(ir).decks[0]["solver"]
            self.assertEqual(solver["mobility"]["high_field_driving_force"], expected)
            self.assertEqual(solver["impact_ionization"]["driving_force"], expected)
            self.assertEqual(solver["impact_ionization"]["generation"], "current_density")
            self.assertEqual(solver["impact_ionization"]["current_approximation"], "density_gradient")

    def test_coupled_continuation_preserves_state_and_resolves_tiny_currents(self):
        result = emit(self.ir)
        self.assertEqual(result.decks[0]["solver"]["method"], "newton")
        for deck in result.decks[1:]:
            self.assertEqual(deck["solver"]["method"], "newton")
            self.assertTrue(deck["solver"]["warm_start"])
            self.assertEqual(deck["solver"]["quasi_fermi_reference"], "contact_majority")
            self.assertEqual(deck["solver"]["carrier_row_convergence"]["min_newton_max_iter"],
                             deck["solver"]["max_iter"])

    def test_save_load_restores_voltages_and_rebase_preserves_snapshot(self):
        ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
            Solve { Coupled {Poisson Electron Hole} Save(FilePrefix="eq")
              Quasistationary(Goal {Name="left" Voltage=0.1}) {Coupled {Poisson Electron Hole}}
              Load(FilePrefix="eq")
              Quasistationary(Goal {Name="left" Voltage=0.2}) {Coupled {Poisson Electron Hole}} }''', path_name="save.cmd")
        result = emit(ir)
        self.assertEqual(result.stage_plan["stages"][0]["output_state"], "eq_des.h5")
        self.assertEqual(result.stage_plan["stages"][2]["input_state"], "eq_des.h5")
        self.assertEqual(result.decks[2]["solver"]["method"], "frozen_state")
        self.assert_error("E409", emit, ir, sidecar={"schema": "vela.sdevice_sidecar.v1",
                                                    "stage_newton_reltol": {"2": 1e-10}})
        rebased = rebase_stage(result, 1, {"left": .02})
        self.assertEqual(rebased.stage_plan["stages"][3]["sweep"]["start_V"], 0)
        ir["solve"]["statements"][3]["file_prefix"] = "absent"
        self.assert_error("E407", emit, ir)

    def test_bound_slot_stage_keeps_population_coordinates_and_native_resistor_budget(self):
        ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0 Resist=1e12} {Name="right" Voltage=0} }
            Math { ExtendedPrecision Extrapolate }
            Solve { Load(FilePrefix="eq")
              Quasistationary(Goal {Name="left" Voltage=0.1})
                {Coupled(Iterations=17) {Poisson Electron Hole}} }''', path_name="bound.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        solver = emit(self.ir).decks[0]["solver"]
        solver["state_variables"] = "potential_density"
        reference = {"solver": solver,
                     "scaling": {"mode": "unit_scaling"},
                     "node_doping_decimal_input": True,
                     "discretization": {"poisson_charge_volume_policy": "material_local_box"},
                     "sweep": {"external_circuit": {"mode": "series_resistor", "solver": "coupled_newton",
                         "resistance_ohm_um": 1e12, "max_iterations": 99,
                         "coupled_state_predictor": "constant"}}}
        context = {"reference": reference, "load_states": {"eq": "slot_input_00.h5"}}
        result = emit(ir, slot_context=context)
        self.assertEqual(result.decks[0]["sweep"]["initial_state_file"], "slot_input_00.h5")
        self.assertEqual(result.decks[0]["solver"]["method"], "frozen_state")
        deck = result.decks[1]
        self.assertEqual(deck["discretization"], reference["discretization"])
        self.assertEqual(deck["solver"]["state_variables"], "potential_density")
        self.assertEqual(deck["solver"]["arithmetic_precision"], "extended80")
        self.assertTrue(deck["solver"]["require_end_to_end_precision"])
        self.assertTrue(deck["node_doping_decimal_input"])
        self.assertEqual(deck["sweep"]["external_circuit"]["max_iterations"], 17)
        self.assertEqual(deck["sweep"]["external_circuit"]["coupled_state_predictor"], "constant")
        self.assertNotIn("continuation", deck["sweep"])
        self.assertNotIn("quasi_fermi_reference", deck["solver"])

    def test_bound_slot_uses_the_independent_clipped_avalanche_geometry(self):
        cmd = '''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
            Physics { Recombination(Avalanche) }
            Math { AvalDensGradQF ElementVolumeAvalanche }
            Solve { Coupled {Poisson Electron Hole} }'''
        ir = parse_cmd_text(cmd, path_name="density_gradient.cmd", native_sti_avalanche=True)
        solver = emit(self.ir).decks[0]["solver"]
        solver["impact_ionization"].update(model="van_overstraeten",
            current_approximation="ialmob_element_density_grad_qf")
        context = {"reference": {"solver": solver, "scaling": {"mode": "unit_scaling"}},
                   "load_states": {}, "avalanche_volume_policy": "clipped_element_voronoi"}
        emitted = emit(ir, slot_context=context)
        impact = emitted.decks[0]["solver"]["impact_ionization"]
        self.assertEqual(impact["current_approximation"], "ialmob_element_density_grad_qf")
        self.assertEqual(impact["source_volume_policy"], "clipped_element_voronoi")
        with self.assertRaisesRegex(DeckEmitError, "disagrees with the bound IALMob source geometry"):
            emit(ir, slot_context={**context, "avalanche_volume_policy": None})

    def test_slot_extended80_equilibrium_uses_cmd_update_references(self):
        cmd = '''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0 Resist=1e12} {Name="right" Voltage=0} }
            Math { ExtendedPrecision RelErrControl Digits=7
                   ErrRef(Poisson)=0.030000000000000000001 ErrRef(Electron)=1e9 ErrRef(Hole)=2e10 }
            Solve { Coupled(Iterations=60) {Poisson}
                    Coupled(Iterations=20) {Poisson Electron Hole}
                    Quasistationary(Goal {Name="left" Voltage=0.1})
                      {Coupled(Iterations=17) {Poisson Electron Hole}} }'''
        solver = emit(self.ir).decks[0]["solver"]
        solver.update(state_variables="potential_density", population_stopping_rule="native_approx")
        circuit = {"mode": "series_resistor", "solver": "coupled_newton", "resistance_ohm_um": 1e12}
        context = {"reference": {"solver": solver, "scaling": {"mode": "unit_scaling"},
                                 "sweep": {"external_circuit": circuit}}, "load_states": {}}
        ir = parse_cmd_text(cmd, path_name="equilibrium.cmd")
        result = emit(ir, slot_context=context)
        from vela_sdevice.deck_emit.math_resolution import math_resolution
        self.assertEqual(math_resolution(result)["stages"][0]["stopping"]["update_role"],
                         "extended80_update")
        self.assertEqual(result.decks[0]["sweep"]["initialization"],
                         {"mode": "poisson_block", "poisson_max_iter": 60})
        self.assertEqual(result.decks[0]["solver"]["population_update_convergence"],
                         {"digits": 7, "potential_reference_V": 0.03,
                          "electron_reference_cm3": 1e9, "hole_reference_cm3": 2e10})
        controls = result.decks[0]["decimal_stage_controls"]["solver"]["population_update_convergence"]
        self.assertEqual(controls["potential_reference_V"], "0.030000000000000000001")
        self.assertEqual(result.decks[1]["sweep"]["external_circuit"]["max_iterations"], 17)
        self.assertEqual(result.decks[1]["sweep"]["initial_state_file"], "stage00_state.h5")
        ir = parse_cmd_text(cmd.replace(" RelErrControl", " -RelErrControl"), path_name="equilibrium.cmd")
        self.assert_error("E407", emit, ir, slot_context=context)

    def test_fixed_charge_units_and_scopes(self):
        ir = deepcopy(self.ir)
        ir["physics"]["fixed_charges"] = [
            {"scope": "Region", "target": "bulk", "line": 1, "conc_cm3": 2e15},
            {"scope": "MaterialInterface", "target": "Silicon/Oxide", "line": 1, "conc_cm2": -2e10}]
        result = emit(ir, mesh_qualification=qualification(ir, ("Si", "SiO2")),
                      materials_report=material_result(ir, ("Si", "SiO2")).report)
        self.assertEqual(result.decks[0]["regions"], [{"name": "bulk", "fixed_charge_cm3": 2e15}])
        self.assertEqual(result.decks[0]["interfaces"], [{"regions": ["bulk", "oxide"], "fixed_charge_cm2": -2e10}])

    def test_cpp_catalogue_and_schema_unique_items(self):
        cpp = (REPO / "src/io/VtuWriter.cpp").read_text()
        block = cpp.split("static const std::vector<TdrFieldSpec> catalogue = {")[1].split("};")[0]
        self.assertEqual(tuple(re.findall(r'\{"([A-Za-z0-9]+)"', block)), TDR_FIELDS)
        schema = {"$defs": {"names": {"type": "array", "uniqueItems": True}}, "$ref": "#/$defs/names"}
        self.assertTrue(sv.is_valid(schema, [1, True]))
        self.assertFalse(sv.is_valid(schema, [1, 1.0]))
        self.assertFalse(sv.is_valid(schema, [{"a": 1}, {"a": 1}]))

    def test_voltage_sweep_holds_explicit_current_until_set_voltage(self):
        text = """
File { Grid="mesh.grd" Parameter="models.par" }
Electrode { {Name="base" Voltage=0} {Name="collector" Voltage=0} }
Solve {
  Coupled {Poisson Electron Hole}
  Set("base" mode current)
  Quasistationary(Goal{Name="base" Current=1e-8}) {Coupled{Poisson Electron Hole}}
  Quasistationary(Goal{Name="collector" Voltage=1}) {Coupled{Poisson Electron Hole}}
  Set("base" mode voltage)
  Quasistationary(Goal{Name="collector" Voltage=2}) {Coupled{Poisson Electron Hole}}
}
"""
        ir = parse_cmd_text(text, path_name="held_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "sweep": {
            "voltage_to_current": {"max_inner_voltage_step_V": 0.01}}}
        result = emit(ir, sidecar=sidecar)
        self.assertEqual(result.decks[1]["sweep"]["voltage_to_current"]["max_inner_voltage_step_V"], 0.01)
        self.assertNotIn("voltage_to_current", result.decks[2]["sweep"])
        target = {"contact": "base", "value_A_per_um": 1e-8}
        self.assertEqual(result.decks[2]["sweep"]["fixed_contact_current"], target)
        self.assertEqual(result.stage_plan["stages"][2]["fixed_contact_current"], target)
        self.assertNotIn("fixed_contact_current", result.decks[3]["sweep"])

    def test_signed_current_goal_and_missing_initial_current(self):
        ir = deepcopy(self.ir)
        stage = ir["stages"][-1]
        stage["goal"] = {"contact": "Anode", "current_A_per_um": -1e-7}
        stage["current_mode_contacts"] = ["Anode"]
        stage["outputs"]["plot_files"] = []
        result = emit(ir)
        control = result.decks[-1]["sweep"]["voltage_to_current"]
        self.assertEqual(control["current_points_A_per_um"], [1e-7])
        self.assertEqual(control["current_direction"], -1)
        self.assertEqual(result.stage_plan["stages"][-1]["sweep"]["stop_current_A_per_um"], -1e-7)
        stage["outputs"]["current_plot_times"] = {"list": [0, 1]}
        self.assert_error("E407", emit, ir)

    def test_malformed_input_has_a_numbered_error(self):
        self.assert_error("E407", emit_stage_plan, {}, mesh_qualification={}, materials_report={},
                          work_dir="device_vela", cmd_basename="bad.cmd", cmd_sha256="0" * 64)
        report = material_result(self.ir).report
        del report["solver_parameters"]
        self.assert_error("E407", emit, self.ir, materials_report=report)

    def test_writer_and_cli_roundtrip(self):
        result = emit(self.ir)
        with tempfile.TemporaryDirectory(prefix="vela-stage-plan-") as temp:
            root = Path(temp)
            write_stage_plan(root, result)
            self.assertEqual(json.loads((root / "stage_plan.json").read_text()), result.stage_plan)
            for name, data in (("ir", self.ir), ("mesh", qualification(self.ir)), ("report", material_result(self.ir).report)):
                (root / f"{name}.json").write_text(json.dumps(data))
            env = dict(os.environ, PYTHONPATH=str(REPO / "scripts"))
            done = subprocess.run([sys.executable, "-m", "vela_sdevice.deck_emit", "--ir", str(root / "ir.json"),
                "--mesh-qualification", str(root / "mesh.json"), "--materials-report", str(root / "report.json"),
                "--out", str(root / "cli"), "--allow-lossy"], cwd=REPO, env=env, capture_output=True, text=True)
            self.assertEqual(done.returncode, 0, done.stderr)
            self.assertEqual(json.loads((root / "cli/stage_plan.json").read_text()), result.stage_plan)


class RunnerSmokeTests(unittest.TestCase):
    @staticmethod
    def runner_materials(runner, ir):
        done = subprocess.run([str(Path(runner).resolve()), "--physical-constants"],
                              capture_output=True, text=True, check=True, timeout=10)
        return material_result(ir, constants_profile=json.loads(done.stdout)["profile"])

    def test_lightly_doped_pn_junction_preserves_terminal_current_in_population_mode(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER is not available")
        runner = Path(runner).resolve()
        fixture = REPO / "tests/fixtures/pn2d_bv_rejected_transition"
        ir = parse_cmd_text('''File {Grid="pn2d_msh.tdr" Parameter="models.par"}
            Electrode {{Name="Anode" Voltage=0} {Name="Cathode" Voltage=0}}
            Physics {Mobility(DopingDependence) Recombination(SRH)}
            Math {RelErrControl Digits=7 ErrRef(Poisson)=0.03 ErrRef(Electron)=1e10 ErrRef(Hole)=2e10 NotDamped=100}
            Solve {Coupled(Iterations=100) {Poisson} Coupled(Iterations=100) {Poisson Electron Hole}
              Quasistationary(InitialStep=0.25 MinStep=1e-4 MaxStep=0.5 Increment=1.5 Decrement=2
                             Goal {Name="Anode" Voltage=0.08}) {Coupled {Poisson Electron Hole}}}''',
            path_name="pn2d_short.cmd")
        materials = self.runner_materials(runner, ir)
        endpoints = []
        traces = []
        with tempfile.TemporaryDirectory(prefix="vela-pn2d-population-") as temp:
            for trial, digits in enumerate((None, 7, 7, 3)):
                population = digits is not None
                root = Path(temp) / str(trial)
                root.mkdir()
                (root / "mesh.json").write_bytes((fixture / "mesh.json").read_bytes())
                # A portable, lightly doped PN control on the existing Tri3
                # geometry. Full reference IV/BV retain their original doping.
                with (fixture / "doping.csv").open(newline="") as source, (root / "doping.csv").open("w", newline="") as target:
                    rows = csv.DictReader(source)
                    writer = csv.DictWriter(target, fieldnames=rows.fieldnames)
                    writer.writeheader()
                    for row in rows:
                        for key in ("donors_cm3", "acceptors_cm3"):
                            row[key] = float(row[key]) * 0.01
                        writer.writerow(row)
                request = deepcopy(ir)
                if population:
                    request["math"]["digits"] = digits
                result = emit(request, materials_report=materials.report,
                              options=EmitOptions(pn2d_population=population, plot_final_only=True))
                if population:
                    self.assertEqual(result.decks[-1]["solver"]["population_update_convergence"], {
                        "digits": digits, "potential_reference_V": 0.03,
                        "electron_reference_cm3": 1e10, "hole_reference_cm3": 2e10,
                    })
                write_materials(root, materials)
                write_stage_plan(root, result)
                for stage in result.stage_plan["stages"]:
                    done = subprocess.run([str(runner), "--config", stage["deck"], "--log", "off"],
                                          cwd=root, capture_output=True, text=True, timeout=120)
                    self.assertEqual(done.returncode, 0, f"population={population} {done.stdout}{done.stderr}")
                with (root / stage["csv"]).open(newline="") as stream:
                    rows = list(csv.DictReader(stream))
                self.assertAlmostEqual(float(rows[-1]["bias_V"]), 0.08, delta=1e-12)
                self.assertTrue(all(row["converged"] == "1" for row in rows))
                if population:
                    self.assertTrue(all(row["newton_convergence_reason"] == "native_approx_update" for row in rows))
                current = float(rows[-1]["current_total_A_per_um"])
                self.assertTrue(math.isfinite(current) and current != 0.0)
                endpoints.append(current)
                if population:
                    traces.append([(row["bias_V"], row["newton_convergence_reason"],
                                    int(row["iterations"])) for row in rows])
        self.assertAlmostEqual(endpoints[1] / endpoints[0], 1.0, delta=0.01)
        self.assertEqual(traces[0], traces[1])
        self.assertLess(sum(r[2] for r in traces[2]), sum(r[2] for r in traces[0]))

    def test_biased_p_contact_pins_minority_quasi_fermi_and_density(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER is not available")
        ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
            Physics { Recombination(SRH Avalanche(Eparallel)) }
            Plot { eDensity hDensity eQuasiFermi hQuasiFermi }
            Solve { Coupled {Poisson Electron Hole}
              Quasistationary(Goal {Name="left" Voltage=0.2}) {Coupled {Poisson Electron Hole}} }''',
            path_name="ohmic.cmd")
        materials = self.runner_materials(runner, ir)
        result = emit(ir, materials_report=materials.report)
        for deck in result.decks:
            self.assertEqual(deck["solver"]["impact_ionization"]["driving_force"], "eparallel")
        mesh = {"nodes": [{"id": i, "x": x, "y": y} for i, (x, y) in
                          enumerate(((0, 0), (1, 0), (1, 1), (0, 1)))],
            "triangles": [{"id": 0, "region_id": 0, "node_ids": [0, 1, 2]},
                          {"id": 1, "region_id": 0, "node_ids": [0, 2, 3]}],
            "regions": [{"id": 0, "name": "bulk", "material": "Si", "cell_ids": [0, 1]}],
            "contacts": [{"id": 0, "name": "left", "region_id": 0, "node_ids": [0, 3], "edge_node_ids": [[0, 3]]},
                         {"id": 1, "name": "right", "region_id": 0, "node_ids": [1, 2], "edge_node_ids": [[1, 2]]}]}
        with tempfile.TemporaryDirectory(prefix="vela-ohmic-contact-") as temp:
            root = Path(temp)
            (root / "mesh.json").write_text(json.dumps(mesh))
            (root / "doping.csv").write_text("node_id,donors_cm3,acceptors_cm3\n" +
                                           "".join(f"{i},0,1e17\n" for i in range(4)))
            write_materials(root, materials)
            write_stage_plan(root, result)
            for stage in result.stage_plan["stages"]:
                done = subprocess.run([str(Path(runner).resolve()), "--config", stage["deck"], "--log", "off"],
                                      cwd=root, capture_output=True, text=True, timeout=60)
                self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
            import xml.etree.ElementTree as ET
            from sdevice_acceptance import array_values, vtu_metadata
            final = next(p for p in root.glob("stage01*.vtu") if abs(vtu_metadata(p)["Bias_V"] - .2) < 1e-9)
            fields = {v.attrib["Name"]: array_values(v) for v in ET.parse(final).findall(".//PointData/DataArray")}
            for name in ("eQuasiFermiPotential", "hQuasiFermiPotential"):
                for node in (0, 3):
                    self.assertEqual(len(fields[name][node]), 1)
                    self.assertAlmostEqual(fields[name][node][0], .2, delta=1e-12)
            for name in ("eDensity", "hDensity"):
                self.assertEqual(len(fields[name][0]), 1)
                self.assertEqual(len(fields[name][1]), 1)
                self.assertAlmostEqual(fields[name][0][0] / fields[name][1][0], 1., delta=1e-10)

    def test_equilibrium_voltage_and_current_goals_with_state_chain(self):
        runner = os.environ.get("VELA_EXAMPLE_RUNNER")
        if not runner or not Path(runner).is_file():
            self.skipTest("VELA_EXAMPLE_RUNNER is not available")
        ir = parse_cmd_text('''File { Grid="mesh.grd" Parameter="models.par" }
            Electrode { {Name="left" Voltage=0} {Name="right" Voltage=0} }
            Solve { Coupled {Poisson} Coupled {Poisson Electron Hole} Save(FilePrefix="eq")
              Quasistationary(InitialStep=0.1 MaxStep=0.25 Goal {Name="left" Voltage=0.001}) {
                Coupled {Poisson Electron Hole}}
              Set("left" mode current)
              Quasistationary(Goal {Name="left" Current=1e-7}) {Coupled {Poisson Electron Hole}}
              Load(FilePrefix="eq") }''', path_name="smoke.cmd")
        materials = self.runner_materials(runner, ir)
        result = emit(ir, materials_report=materials.report,
                      sidecar={"schema": "vela.sdevice_sidecar.v1", "apply_to": [0, 1, 2], "solver": {"method": "newton"}})
        with tempfile.TemporaryDirectory(prefix="vela-stage-chain-") as temp:
            root = Path(temp)
            mesh = {"nodes": [{"id": 0, "x": 0, "y": 0}, {"id": 1, "x": 1, "y": 0},
                              {"id": 2, "x": 1, "y": 1}, {"id": 3, "x": 0, "y": 1}],
                    "triangles": [{"id": 0, "region_id": 0, "node_ids": [0, 1, 2]},
                                  {"id": 1, "region_id": 0, "node_ids": [0, 2, 3]}],
                    "regions": [{"id": 0, "name": "bulk", "material": "Si", "cell_ids": [0, 1]}],
                    "contacts": [{"id": 0, "name": "left", "region_id": 0, "node_ids": [0, 3], "edge_node_ids": [[0, 3]]},
                                 {"id": 1, "name": "right", "region_id": 0, "node_ids": [1, 2], "edge_node_ids": [[1, 2]]}]}
            (root / "mesh.json").write_text(json.dumps(mesh))
            (root / "doping.csv").write_text("node_id,donors_cm3,acceptors_cm3\n" + "".join(f"{i},1e15,0\n" for i in range(4)))
            write_materials(root, materials)
            write_stage_plan(root, result)
            for stage in result.stage_plan["stages"]:
                done = subprocess.run([str(Path(runner).resolve()), "--config", stage["deck"], "--log", "off"],
                                      cwd=root, capture_output=True, text=True, timeout=120)
                self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
                self.assertTrue((root / stage["output_state"]).is_file())
                with (root / stage["csv"]).open() as stream:
                    rows = list(csv.DictReader(stream))
                self.assertGreater(len(rows), 0)
                self.assertTrue(any(root.glob("*.vtu")))
                if stage.get("sweep", {}).get("mode") == "current":
                    self.assertAlmostEqual(float(rows[-1]["contact_left_total_A_per_um"]), 1e-7, delta=5e-10)


if __name__ == "__main__":
    unittest.main()
