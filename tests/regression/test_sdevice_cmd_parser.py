"""WP1 regression tests: SDevice cmd parser -> execution IR v2.

* every fixture in tests/fixtures/sdevice/fixtures.json reproduces its golden
  (full JSON equality or findings-only comparison, see fixtures.json);
* one injected deck per fail-closed class of plan section 4.7 with the expected
  message id and line;
* property tests (comment stripping, keyword case, BOM/CRLF invariance);
* every produced IR validates against the C1 schema; the CLI exit code equals
  ``verdict.exit_code``.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from vela_sdevice import schema_validator as sv  # noqa: E402
from vela_sdevice.cmd_parser import catalogue, parse_cmd_file, parse_cmd_text  # noqa: E402
from vela_sdevice.cmd_parser.lexer import strip_comments  # noqa: E402

FIXTURES = REPO / "tests" / "fixtures" / "sdevice"
SCHEMA = sv.load_schema(REPO / "schemas" / "vela.sentaurus_execution_ir.v2.schema.json")
WORKFLOW_DOC = REPO / "docs" / "sentaurus_sdevice_workflow.md"
CATALOGUE_ROW = re.compile(r"^\| (?P<id>[WE][1-8]\d{2}) \| (?P<severity>warning|fatal) \| (?P<exit>[0-8]|\u2014) \| `(?P<template>[^`]*)` \|")

BASE_DECK = """File {{
  Grid = "x_msh.tdr"
  Parameter = "models.par"
}}
Electrode {{
  {{ Name="a" Voltage=0.0 }}
  {{ Name="c" Voltage=0.0 }}
}}
Physics {{
  {physics}
}}
Math {{ Iterations=20 }}
Solve {{
  Coupled {{ Poisson }}
  {solve}
}}
"""


def deck(physics: str = "Recombination(SRH)", solve: str = "", extra: str = "") -> str:
    return BASE_DECK.format(physics=physics, solve=solve) + extra


def json_diff(actual, expected, path="$", out=None):
    out = [] if out is None else out
    if isinstance(actual, dict) and isinstance(expected, dict):
        for key in sorted(set(actual) | set(expected)):
            if key not in actual:
                out.append(f"{path}.{key}: missing (golden={json.dumps(expected[key])[:100]})")
            elif key not in expected:
                out.append(f"{path}.{key}: unexpected (parser={json.dumps(actual[key])[:100]})")
            else:
                json_diff(actual[key], expected[key], f"{path}.{key}", out)
    elif isinstance(actual, list) and isinstance(expected, list):
        if len(actual) != len(expected):
            out.append(f"{path}: length parser={len(actual)} golden={len(expected)}")
        for index, (a, e) in enumerate(zip(actual, expected)):
            json_diff(a, e, f"{path}[{index}]", out)
    elif actual != expected or type(actual) is bool and type(expected) is not bool:
        out.append(f"{path}: parser={json.dumps(actual)[:120]} golden={json.dumps(expected)[:120]}")
    return out


class GoldenFixtureTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.index = json.loads((FIXTURES / "fixtures.json").read_text(encoding="utf-8"))

    def test_every_fixture_matches_its_golden(self) -> None:
        for entry in self.index["fixtures"]:
            with self.subTest(deck=entry["deck"]):
                ir = parse_cmd_file(FIXTURES / entry["deck"])
                golden = json.loads((FIXTURES / entry["golden"]).read_text(encoding="utf-8"))
                self.assertEqual([], sv.collect_errors(SCHEMA, ir), "IR does not validate against C1")
                self.assertEqual(entry["expected_exit_code"], ir["verdict"]["exit_code"])
                if entry["compare"] == "full":
                    diff = json_diff(ir, golden)
                else:
                    diff = json_diff(ir["verdict"], golden["verdict"], "$.verdict")
                    for key in ("preprocessor_findings", "errors"):
                        if key in golden:
                            mine = [{k: f[k] for k in ("id", "line", "text")} for f in ir[key]]
                            diff += json_diff(mine, golden[key], f"$.{key}")
                self.assertEqual([], diff, "\n".join(diff))

    def test_findings_use_catalogue_templates(self) -> None:
        rows = {}
        for line in WORKFLOW_DOC.read_text(encoding="utf-8").splitlines():
            match = CATALOGUE_ROW.match(line)
            if match:
                rows[match["id"]] = match
        for message_id, (severity, template) in catalogue.TEMPLATES.items():
            self.assertIn(message_id, rows, f"{message_id} missing from docs/sentaurus_sdevice_workflow.md")
            self.assertEqual(rows[message_id]["severity"], severity, message_id)
            self.assertEqual(rows[message_id]["template"], template, message_id)


class FailClosedTest(unittest.TestCase):
    def findings(self, text: str, path_name: str = "case_des.cmd") -> dict:
        return parse_cmd_text(text, path_name=path_name)

    def test_avalanche_density_gradient_is_typed(self):
        for keyword, expected in (("AvalDensGradQF", True), ("-AvalDensGradQF", False)):
            with self.subTest(keyword=keyword):
                ir = parse_cmd_text(deck().replace("Iterations=20", keyword),
                                    path_name="sti.cmd", native_sti_avalanche=True)
                self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
                self.assertIs(ir["math"]["avalanche_density_grad_qf"], expected)
                self.assertEqual([], ir["math"]["ignored"])
                self.assertEqual([], sv.collect_errors(SCHEMA, ir))
        for invalid in ("AvalDensGradQF=1", "AvalDensGradQF(On)", "AvalDensGradQF -AvalDensGradQF"):
            with self.subTest(invalid=invalid):
                ir = parse_cmd_text(deck().replace("Iterations=20", invalid),
                                    path_name="sti.cmd", native_sti_avalanche=True)
                self.assertFalse(ir["verdict"]["accepted"])
                self.assertIn("E104", ir["verdict"]["fatal_ids"])

    def assert_fatal(self, ir: dict, message_id: str, line: int, text_fragment: str = "") -> None:
        pool = ir["preprocessor_findings"] + ir["errors"]
        matches = [f for f in pool if f["id"] == message_id]
        self.assertTrue(matches, f"{message_id} not reported; got {[f['id'] for f in pool]}")
        self.assertIn(line, [f["line"] for f in matches], f"{message_id} lines {[f['line'] for f in matches]}")
        if text_fragment:
            self.assertTrue(any(text_fragment in f["text"] for f in matches), [f["text"] for f in matches])
        self.assertFalse(ir["verdict"]["accepted"])
        self.assertIn(message_id, ir["verdict"]["fatal_ids"])
        self.assertEqual([], sv.collect_errors(SCHEMA, ir))

    def test_voltage_plot_condition_is_retained_without_time_schedule(self):
        deck = """File { Grid="device.tdr" Parameter="device.par" }
Electrode { { Name="drain" Voltage=0 } }
Solve { Quasistationary(Goal {Name="drain" Voltage=10}) {
  Coupled { Poisson Electron Hole }
  Plot(FilePrefix="checkpoint" when(Contact="drain" Voltage=3.25) NoOverwrite)
} }"""
        ir = parse_cmd_text(deck, path_name="device.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        plot = ir["stages"][0]["outputs"]["plot_files"][0]
        self.assertEqual(plot["when"], {"contact": "drain", "voltage_V": 3.25})
        self.assertIsNone(plot["time"])
        self.assertEqual(plot["vela_pattern"], "checkpoint_NNNN_des.vtu")
        for invalid in ("Contact=drain", "Contact=drain Voltage=3.25 Voltage=5",
                        "Contact=drain Time=3.25"):
            with self.subTest(invalid=invalid):
                rejected = parse_cmd_text(deck.replace('Contact="drain" Voltage=3.25', invalid),
                                          path_name="device.cmd")
                self.assertIn("E104", rejected["verdict"]["fatal_ids"])

    def test_preprocessor_directive_E101(self) -> None:
        ir = self.findings("#if @Vg@ > 0\n" + deck())
        self.assert_fatal(ir, "E101", 1, "#if")
        self.assert_fatal(ir, "E102", 1, "@Vg@")
        self.assertEqual(1, ir["verdict"]["exit_code"])
        self.assertEqual("rejected", ir["analysis"]["kind"])

    def test_tcl_block_E103(self) -> None:
        ir = self.findings(deck(extra='!( set x 1 )!\n'))
        self.assert_fatal(ir, "E103", 17)

    def test_syntax_error_E104(self) -> None:
        ir = self.findings('File { Grid = "x.tdr" Parameter="m.par" }\nElectrode { { Name="a" Voltage=0 }\nSolve { Coupled { Poisson } }\n')
        self.assertTrue(any(f["id"] == "E104" for f in ir["errors"]), ir["errors"])
        self.assertEqual(1, ir["verdict"]["exit_code"])

    def test_unsupported_section_E105(self) -> None:
        ir = self.findings(deck(extra='Thermode {\n  { Name="a" Temperature=300 }\n}\nSystem {\n  Vsource_pset v1 (a 0) { dc = 0 }\n}\n'))
        self.assertIn("W116", [warning["id"] for warning in ir["warnings"]])
        self.assert_fatal(ir, "E105", 20, "System")

    def test_isothermal_thermode_and_global_area_factor(self) -> None:
        boundary = 'Thermode {{Name="a" Temperature=300 SurfaceResistance=5e-4}}\n'
        ir = self.findings(deck(physics="Recombination(SRH) AreaFactor=1e5", extra=boundary))
        self.assertTrue(ir["verdict"]["accepted"])
        self.assertEqual(ir["physics"]["area_factor"], 1e5)
        self.assertIn("W116", [warning["id"] for warning in ir["warnings"]])
        active = self.findings(deck(physics="Thermodynamic", extra=boundary))
        self.assertIn("E106", active["verdict"]["fatal_ids"])

    def test_unsupported_math_controls_fail_closed(self) -> None:
        for keyword in ("AvalDensGradQF", "ElementVolumeAvalanche", "AvalFlatElementExclusion",
                        "Cylindrical", "Traps", "CurrentWeighting", "RhsAndUpdateConvergence",
                        "CheckRhsAfterUpdate", "UnknownMathOption"):
            with self.subTest(keyword=keyword):
                ir = self.findings(deck() + f"Math {{ {keyword} }}\n")
                self.assert_fatal(ir, "E118", 17, keyword)

    def test_slot_thread_count_spelling_and_solver_diagnostic(self) -> None:
        ir = self.findings(deck() + "Math { Number_Of_Threads=5 PrintLinearSolver }\n")
        self.assertTrue(ir["verdict"]["accepted"])
        self.assertEqual(5, ir["math"]["number_of_threads"])
        self.assertTrue(ir["math"]["print_linear_solver"])
        self.assertNotIn("W102", [warning["id"] for warning in ir["warnings"]])
        disabled = self.findings(deck() + "Math { PrintLinearSolver -PrintLinearSolver }")
        self.assertFalse(disabled["math"]["print_linear_solver"])
        self.assertIn("E104", self.findings(deck() + "Math { PrintLinearSolver=1 }")["verdict"]["fatal_ids"])

    def test_grouped_unsupported_math_retains_full_spelling(self) -> None:
        ir = self.findings(deck() + "Math { AvalDensGradQF() }\n")
        self.assert_fatal(ir, "E118", 17, "AvalDensGradQF()")

    def test_direct_solver_threads_and_timing_are_distinct_from_assembly(self):
        ir = self.findings(deck() + "Math { Number_Of_Solver_Threads=4 WallClock -WallClock }")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual([], sv.collect_errors(SCHEMA, ir))
        self.assertEqual(ir["math"]["number_of_solver_threads"], 4)
        self.assertFalse(ir["math"]["wall_clock"])
        self.assertNotIn("W102", [w["id"] for w in ir["warnings"] if "Solver_Threads" in w["text"]])
        unsupported = self.findings(deck() + "Math { NumberOfSolverThreads=8 }")
        self.assertNotIn("number_of_solver_threads", unsupported["math"])
        self.assertIn("W102", [w["id"] for w in unsupported["warnings"]])

    def test_math_operands_reject_invalid_values_without_exceptions(self):
        for field in ("Digits", "Digits=2.5", "Digits=-1", "Digits=16", "Digits=1e400",
                      "-Digits=5", "Iterations=0", "NumberOfThreads=-1", "RhsMin=1e400",
                      "NumberOfSolverThreads=0", "NumberOfSolverThreads=1.5", "WallClock=1",
                      "ErrRef(Poisson)=0", "ErrRef(Electron)=-1", "ErrRef(Hole)=1e400",
                      "ErrRef(Electron Hole)=1", "ErrRef(Hole)", "RelErrControl=0",
                      "AvalDerivatives=0", "Extrapolate=0", "LineSearchDamping", "NotDamped=-2"):
            with self.subTest(field=field):
                result = self.findings(deck() + "Math {" + field + "}")
                self.assertIn("E104", result["verdict"]["fatal_ids"])
                json.dumps(result, allow_nan=False)
        self.assertIn("E118", self.findings(deck() + "Math { RHSMax=1e4 }")["verdict"]["fatal_ids"])
        self.assertIn("E104", self.findings(deck().replace("Coupled {", "Coupled(Iterations=0) {"))
                      ["verdict"]["fatal_ids"])

    def test_math_sources_do_not_change_the_execution_ir(self):
        text = deck() + "Math {Digits=6.0 ErrRef(Poisson)=0.03 -AvalDerivatives RHSMin=1e-20}"
        sources = []
        result = parse_cmd_text(text, path_name="case_des.cmd", math_sources=sources)
        self.assertEqual(result, self.findings(text))
        self.assertTrue(result["verdict"]["accepted"])
        self.assertIs(type(result["math"]["digits"]), int)
        self.assertEqual(sources[-3]["text"], "ErrRef(Poisson)=0.03")
        self.assertEqual(sources[-1]["line"], 17)

    def test_rhs_min_is_recorded_as_an_unmapped_stopping_rule(self) -> None:
        ir = self.findings(deck() + "Math { RHSMin=1e-20 }\n")
        self.assertTrue(ir["verdict"]["accepted"])
        self.assertEqual("1e-20", ir["math"]["ignored"][-1]["value"])
        self.assertIn("W115", [warning["id"] for warning in ir["warnings"]])

    def test_dc_rhs_controls_require_explicit_compatible_emission(self):
        from types import SimpleNamespace
        from vela_sdevice.deck_emit.math_controls import apply_population_rhs_controls, DeckEmitError

        ir = parse_cmd_text(deck() + "Math { RHSMin=1e-20 RhsMinFactor=1e-6 RhsAndUpdateConvergence "
                           "CheckRhsAfterUpdate RhsMax=1e7 RhsMaxQ=1e8 RhsFactor=2 UpdateIncrease=4 UpdateMax=5 }",
                           path_name="controls.cmd", population_rhs_controls=True)
        self.assertTrue(ir["verdict"]["accepted"])
        solver = {"method": "newton", "coupled_operator": "bvmethods_tri3_qf"}
        stage = SimpleNamespace(deck={"solver": solver}, decisions=[], index=0)
        self.assertTrue(apply_population_rhs_controls(stage, ir["math"]))
        self.assertEqual(solver["population_rhs_convergence"], {
            "rhs_min": 1e-20, "rhs_min_factor": 1e-6, "rhs_and_update_convergence": True,
            "check_rhs_after_update": True, "rhs_max_q": 1e8, "rhs_factor": 2.,
            "update_increase": 4., "update_max": 5.})
        self.assertEqual(len(stage.decisions), 1)
        with self.assertRaises(DeckEmitError):
            apply_population_rhs_controls(stage, ir["math"])
        stage.deck = {"solver": {"method": "newton"}}
        with self.assertRaises(DeckEmitError):
            apply_population_rhs_controls(stage, ir["math"])

    def test_unknown_coupled_option_is_rejected(self) -> None:
        text = deck().replace("Coupled {", "Coupled(CheckRhsAfterUpdate) {")
        ir = self.findings(text)
        self.assertFalse(ir["verdict"]["accepted"])
        self.assertIn("E119", ir["verdict"]["fatal_ids"])

    def test_bank_rose_damping_requires_explicit_supported_settings(self) -> None:
        text = deck().replace("Iterations=20", "Iterations=20 NotDamped=19").replace(
            "Coupled { Poisson }", "Coupled { Poisson Electron Hole }")
        self.assert_fatal(self.findings(text), "E120", 14, "Coupled")
        overridden = text.replace("Coupled {", "Coupled(Iterations=19) {")
        self.assertTrue(self.findings(overridden)["verdict"]["accepted"])
        stage_override = text.replace("Coupled {", "Coupled(NotDamped=20) {")
        self.assertTrue(self.findings(stage_override)["verdict"]["accepted"])

    def test_unsupported_physics_E106(self) -> None:
        ir = self.findings(deck(physics="Mobility(DopingDep IALMob)\n  Thermodynamic\n  Traps((Donor Level EnergyMid=0 Conc=1e15))"))
        self.assert_fatal(ir, "E106", 10, "IALMob")
        self.assert_fatal(ir, "E106", 11, "Thermodynamic")
        self.assert_fatal(ir, "E106", 12)
        keys = {m["key"]: m for m in ir["physics"]["effective"]}
        self.assertEqual("unsupported", keys["Mobility.IALMob"]["status"])
        self.assertEqual("E106", keys["Mobility.IALMob"]["finding_id"])

    def test_unknown_physics_token_E107(self) -> None:
        ir = self.findings(deck(physics="Mobility(DopingDep ENORMAL_MODEL)\n  FooBar"))
        self.assert_fatal(ir, "E107", 10, "ENORMAL_MODEL")
        self.assert_fatal(ir, "E107", 11, "FooBar")

    def test_unsupported_electrode_attribute_E108(self) -> None:
        text = deck().replace('{ Name="a" Voltage=0.0 }', '{ Name="a" Voltage=0.0 Charge=1e-12 Poisson=Neumann AreaFactor=2 }')
        ir = self.findings(text)
        self.assert_fatal(ir, "E108", 6, "Charge")
        self.assert_fatal(ir, "E108", 6, "Poisson=Neumann")
        self.assert_fatal(ir, "E108", 6, "AreaFactor=2")

    def test_unsupported_solve_statement_E109(self) -> None:
        ir = self.findings(deck(solve='System("rm x.plt")\n  Transient(InitialTime=0 FinalTime=1) { Coupled { Poisson Electron Hole } }\n  Unset("a")'))
        self.assert_fatal(ir, "E109", 15, 'System("rm x.plt")')
        self.assert_fatal(ir, "E109", 16, "Transient")
        self.assert_fatal(ir, "E109", 17, "Unset")
        self.assertEqual(["unsupported"] * 3, [s["kind"] for s in ir["solve"]["statements"][1:]])

    def test_goal_forms_E110(self) -> None:
        two_goals = 'Quasistationary(InitialStep=0.1 Goal{Name="a" Voltage=1} Goal{Name="c" Voltage=1}) { Coupled { Poisson Electron Hole } }'
        ir = self.findings(deck(solve=two_goals.replace('Name="a"', 'Name="c"')))
        self.assert_fatal(ir, "E110", 15, 'Goal{Name="c"')
        ir = self.findings(deck(solve=two_goals.replace('Name="c" Voltage=', 'Name="c" Current=')))
        self.assert_fatal(ir, "E110", 15, 'Goal{Name="c"')
        ir = self.findings(deck(solve='Quasistationary(Goal{Model="DeviceTemperature" Parameter="Temperature" Value=400}) { Coupled { Poisson } }'))
        self.assert_fatal(ir, "E110", 15, "Model=")

    def test_unknown_electrode_attribute_E111(self) -> None:
        ir = self.findings(deck().replace('{ Name="c" Voltage=0.0 }', '{ Name="c" Voltage=0.0 Wibble=3 }'))
        self.assert_fatal(ir, "E111", 7, "Wibble")

    def test_file_keyword_E112_and_W107(self) -> None:
        text = deck().replace('Parameter = "models.par"', 'Parameter = "models.par"\n  MobilityDoping = "m.tdr"\n  NewtonPlot = "np"')
        ir = self.findings(text)
        self.assert_fatal(ir, "E112", 4, "MobilityDoping")
        self.assertEqual([("W107", 5)], [(w["id"], w["line"]) for w in ir["warnings"] if w["id"] == "W107"])
        self.assertEqual([{"keyword": "NewtonPlot", "value": "np", "line": 5, "finding_id": "W107"}], ir["files"]["ignored"])

    def test_complementary_scoped_blocks_and_temperature_guard(self):
        text = deck(physics="") + ('Physics(Material="Silicon") { Mobility(DopingDep) }\n'
                                   'Physics(Material="Si") { Recombination(SRH) }\n')
        ir = parse_cmd_text(text, path_name="split.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual([m["key"] for m in ir["physics"]["effective"]],
                         ["Mobility.DopingDependence", "Recombination.SRH"])
        warm = text + 'Physics { Temperature=350 }'
        for value, accepted in (("350.0", True), ("300", False), ("350.000000000000001", False)):
            parsed = parse_cmd_text(warm + f'Physics(Region="body") {{ Temperature={value} }}',
                                    path_name="temperature.cmd")
            self.assertEqual(parsed["verdict"]["accepted"], accepted, parsed["errors"])
        for value in ("0", "-1", "1e999"):
            parsed = parse_cmd_text(text + f'Physics {{ Temperature={value} }}', path_name="invalid.cmd")
            self.assertFalse(parsed["verdict"]["accepted"])
        for block in ('Physics(Region="body") { Temperature=350 }',
                      'Physics(Material="Si") { Recombination(SRH(DopingDep)) }'):
            bad = parse_cmd_text(text + block, path_name="conflict.cmd")
            self.assertIn("E113", bad["verdict"]["fatal_ids"])
        for selector in ('Material="Si" Region="cap"', 'Region=""'):
            bad = parse_cmd_text(text + f'Physics({selector}) {{ Mobility(DopingDep) }}', path_name="bad.cmd")
            self.assertFalse(bad["verdict"]["accepted"])

    def test_inconsistent_scoped_physics_E113(self) -> None:
        text = deck() + 'Physics(Material="Silicon") { Mobility(DopingDep) }\nPhysics(Material="Germanium") { Mobility(DopingDep Enormal) }\n'
        ir = self.findings(text)
        self.assert_fatal(ir, "E113", 18, 'Physics(Material="Germanium")')
        self.assertEqual(2, len(ir["physics"]["scoped"]))

    def test_grid_extension_E114(self) -> None:
        ir = self.findings(deck().replace('Grid = "x_msh.tdr"', 'Grid = "x.grd2"'))
        self.assert_fatal(ir, "E114", 2, "x.grd2")
        self.assertEqual("unknown", ir["files"]["grid"]["kind"])

    def test_undecodable_E115(self) -> None:
        with tempfile.TemporaryDirectory(dir=REPO / "build" if (REPO / "build").is_dir() else None) as tmp:
            path = Path(tmp) / "bad_des.cmd"
            path.write_bytes(b"\xff\xfe\x00\x81 File {")
            ir = parse_cmd_file(path)
        self.assertEqual(["E115"], ir["verdict"]["fatal_ids"])
        self.assertEqual([], sv.collect_errors(SCHEMA, ir))

    def test_unsupported_equation_E116(self) -> None:
        ir = self.findings(deck(solve="Coupled { Poisson Electron Hole Temperature }"))
        self.assert_fatal(ir, "E116", 15, "Temperature")

    def test_regexp_electrode_E117(self) -> None:
        ir = self.findings(deck().replace('{ Name="c" Voltage=0.0 }', '{ Name=Regexp("c.*") Voltage=0.0 }'))
        self.assert_fatal(ir, "E117", 7, "Regexp")

    def test_missing_parameter_E301_exit_3(self) -> None:
        ir = self.findings(deck().replace('  Parameter = "models.par"\n', ""))
        self.assert_fatal(ir, "E301", 1, "File {")
        self.assertEqual(3, ir["verdict"]["exit_code"])
        self.assertIsNone(ir["files"]["parameter"])

    def test_exit_code_prefers_input_fatal_over_missing_declaration(self) -> None:
        ir = self.findings(deck(physics="Thermodynamic").replace('  Parameter = "models.par"\n', ""))
        self.assertEqual(["E301", "E106"], ir["verdict"]["fatal_ids"])  # first-occurrence order
        self.assertEqual(1, ir["verdict"]["exit_code"])


class NamingAndMappingTest(unittest.TestCase):
    def test_contact_velocities_are_only_applied_to_schottky(self):
        for suffix, expected in (("", ["W117", "W117"]), (" Schottky Barrier=.25", [])):
            text = deck().replace('Name="a"', 'Name="a" eRecVelocity=1e5 hRecVelocity=5e4' + suffix)
            ir = parse_cmd_text(text, path_name="ohmic.cmd")
            self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
            self.assertEqual([w["id"] for w in ir["warnings"] if w["section"] == "Electrode"], expected)
            self.assertEqual(ir["electrodes"][0]["attributes"]["h_rec_velocity_cm_s"], 5e4)

    def test_spatial_current_plot_multiple_blocks_and_scopes(self):
        ir = parse_cmd_text(deck(extra="""
CurrentPlot { ElectricField/Vector((1e-2 0.025)) AvalancheGeneration(Integrate(Semiconductor)) }
CurrentPlot { ImpactIonization(Maximum(Semiconductor Coordinates)) Potential(Average(Region="left"))
              eDensity(Minimum(Material="Silicon")) hDensity(Integrate()) }
"""), path_name="plot.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual([], sv.collect_errors(SCHEMA, ir))
        entries = ir["current_plot"]["entries"]
        self.assertFalse(any(e["finding_id"] for e in entries))
        req = [e["request"] for e in entries]
        self.assertEqual([r["operation"] for r in req],
                         ["sample", "integrate", "maximum", "average", "minimum", "integrate"])
        self.assertEqual(req[0]["point_um"], [0.01, 0.025])
        self.assertEqual(req[0]["component"], "vector")
        self.assertEqual(req[2]["data_name"], "AvalancheGeneration")
        self.assertTrue(req[2]["coordinates"])
        self.assertEqual(req[3]["target"], "left")
        self.assertEqual(req[4]["target"], "Silicon")
        self.assertEqual(req[5]["scope"], "all")
        del req[3]["target"]
        self.assertTrue(sv.collect_errors(SCHEMA, ir))
        bad = parse_cmd_text(deck(extra="CurrentPlot { Potential((1e999 0)) }"), path_name="bad.cmd")
        self.assertFalse(bad["verdict"]["accepted"])

    def test_top_level_current_plot_diagnoses_every_ignored_request(self):
        ir = parse_cmd_text(deck(extra="CurrentPlot { eDensity ProbeUnknown Potential((0 0 0)) "
                                       "eDensity(Maximum(Insulator)) }"), path_name="plot.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        expected = ["W118", "W118", "W105", "W106"]
        self.assertEqual([e["finding_id"] for e in ir["current_plot"]["entries"]], expected)
        self.assertEqual([w["id"] for w in ir["warnings"] if w["section"] == "CurrentPlot"], expected)

    def test_new_current_file_uses_native_filename_prefix(self):
        alias = 'NewCurrentFile="IDVG(LIN)_"'
        sweep = 'Quasistationary(Goal { Name="a" Voltage=1 }) { Coupled { Poisson Electron Hole } }'
        parsed = parse_cmd_text(deck(solve=f"{alias}\n{sweep}"), path_name="test.cmd")
        canonical = parse_cmd_text(deck(solve=f"{alias.replace('NewCurrentFile', 'NewCurrentPrefix')}\n{sweep}"),
                                   path_name="test.cmd")
        self.assertTrue(parsed["verdict"]["accepted"])
        self.assertEqual(parsed["solve"], canonical["solve"])

    def test_file_name_completion_rules(self) -> None:
        ir = parse_cmd_text(deck().replace('Grid = "x_msh.tdr"', 'Grid = "x_msh"\n  Current = "iv"\n  Plot = "dev"\n  Output = "run.log"'),
                            path_name="case_des.cmd")
        files = ir["files"]
        self.assertEqual(("x_msh.tdr", "tdr"), (files["grid"]["resolved"], files["grid"]["kind"]))
        self.assertEqual("iv_des.plt", files["current"]["resolved"])
        self.assertEqual(("dev_des.tdr", "dev_des.vtu"), (files["plot"]["resolved"], files["plot"]["vela"]))
        self.assertEqual("run.log_des.log", files["output"]["resolved"])
        defaults = parse_cmd_text(deck(), path_name="case_des.cmd")["files"]
        self.assertEqual("case_des.plt", defaults["current"]["resolved"])
        self.assertEqual("case_des.tdr", defaults["plot"]["resolved"])
        self.assertEqual("output_des.log", defaults["output"]["resolved"])
        self.assertEqual("x.grd", parse_cmd_text(deck().replace("x_msh.tdr", "x.grd"), path_name="c.cmd")["files"]["grid"]["resolved"])
        self.assertEqual("dfise", parse_cmd_text(deck().replace("x_msh.tdr", "x.grd"), path_name="c.cmd")["files"]["grid"]["kind"])

    def test_set_mode_current_and_current_goal(self) -> None:
        solve = 'Quasistationary(InitialStep=0.1 Goal{Name="a" Voltage=1}) { Coupled { Poisson Electron Hole } }\n' \
                '  Set("a" mode current)\n' \
                '  Quasistationary(InitialStep=0.1 Goal{Name="a" Current=1e-4}) { Coupled { Poisson Electron Hole } }'
        ir = parse_cmd_text(deck(solve=solve), path_name="c_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        stages = ir["stages"]
        self.assertEqual(["initial", "sweep", "sweep"], [s["kind"] for s in stages])
        self.assertNotIn("current_mode_contacts", stages[1])
        self.assertEqual(["a"], stages[2]["current_mode_contacts"])
        self.assertEqual({"contact": "a", "current_A_per_um": 0.0001}, stages[2]["goal"])
        self.assertEqual("multi_stage", ir["analysis"]["kind"])

    def test_scoped_physics_union_and_fixed_charge(self) -> None:
        text = deck(physics="Recombination(SRH)") + \
            'Physics(Material="Silicon") { Mobility(DopingDep) }\n' \
            'Physics(MaterialInterface="Silicon/Oxide") { Traps(Conc=1e11 FixedCharge) }\n' \
            'Physics(Material="Oxide") { Traps((FixedCharge SpatialShape=Uniform Conc=1e16)) }\n'
        ir = parse_cmd_text(text, path_name="c_des.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        self.assertEqual(["Mobility.DopingDependence", "Recombination.SRH"], [m["key"] for m in ir["physics"]["effective"]])
        self.assertEqual([{"scope": "MaterialInterface", "target": "Silicon/Oxide", "line": 18, "conc_cm2": 1e11},
                          {"scope": "Material", "target": "Oxide", "line": 19, "conc_cm3": 1e16}],
                         ir["physics"]["fixed_charges"])


class PropertyTest(unittest.TestCase):
    def test_math_plot_explicit_applies_in_either_section_order(self) -> None:
        prefix = deck().replace("Math {", "Math { PlotExplicit", 1)
        for text in (prefix + "\nPlot { Potential }\n", "Plot { Potential }\n" + prefix):
            ir = parse_cmd_text(text, path_name="explicit.cmd")
            self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
            self.assertTrue(ir["plot"]["explicit"])
            self.assertEqual(["ElectrostaticPotential"], [field["data_name"] for field in ir["plot"]["fields"]])
            self.assertFalse(any(w["id"] in ("W101", "W108") for w in ir["warnings"]), ir["warnings"])

    def test_plot_explicit_is_rejected_in_plot_section(self) -> None:
        text = deck() + "\nPlot { PlotExplicit Potential }\n"
        ir = parse_cmd_text(text, path_name="misplaced_plot_explicit.cmd")
        self.assertIn("E104", ir["verdict"]["fatal_ids"])

    def test_nofermi_is_preserved_without_disabling_fermi_statistics(self) -> None:
        ir = parse_cmd_text(deck(physics="Fermi EffectiveIntrinsicDensity(OldSlotboom NoFermi)"),
                            path_name="control.cmd")
        self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
        models = {m["key"]: m for m in ir["physics"]["effective"]}
        self.assertEqual(models["Fermi"]["vela"], "solver.carrier_statistics.model=fermi_dirac")
        self.assertEqual(models["EffectiveIntrinsicDensity.NoFermi"]["vela"],
                         "solver.bandgap_narrowing.fermi_statistics_correction=false")

    def test_bennett_wilson_nested_default_and_off(self) -> None:
        for setting, name in (
                ("BandGapNarrowing", "BennettWilson"),
                ("BandGapNarrowing(BennettWilson)", "BennettWilson"),
                ("BennettWilson", "BennettWilson"),
                ("NoBandGapNarrowing", "NoBandGapNarrowing")):
            with self.subTest(setting=setting):
                ir = parse_cmd_text(deck(physics=f"EffectiveIntrinsicDensity({setting})"), path_name="bgn.cmd")
                self.assertTrue(ir["verdict"]["accepted"], ir["errors"])
                self.assertIn("EffectiveIntrinsicDensity." + name,
                              {item["key"] for item in ir["physics"]["effective"]})
        bad = parse_cmd_text(deck(physics="EffectiveIntrinsicDensity(BennettWilson NoBandGapNarrowing)"),
                             path_name="bgn.cmd")
        self.assertIn("E113", bad["verdict"]["fatal_ids"])

    def test_region_dependent_nofermi_is_rejected_by_global_solver_contract(self) -> None:
        text = deck(physics="Fermi EffectiveIntrinsicDensity(OldSlotboom)")
        text += '\nPhysics(Material="Silicon") {EffectiveIntrinsicDensity(NoFermi)}\n'
        text += '\nPhysics(Material="PolySilicon") {}\n'
        ir = parse_cmd_text(text, path_name="control.cmd")
        self.assertIn("E113", [e["id"] for e in ir["errors"]])

    def test_comment_stripping_protects_quoted_text(self) -> None:
        text = 'File { Grid = "a*b#c.tdr" } * trailing\n# whole line\nPlot { eCurrent/Vector }\n'
        stripped = strip_comments(text)
        self.assertIn('"a*b#c.tdr"', stripped)
        self.assertNotIn("trailing", stripped)
        self.assertNotIn("whole line", stripped)
        self.assertIn("eCurrent/Vector", stripped)
        self.assertEqual(len(text), len(stripped))

    def test_keyword_case_variants_give_same_effective_set(self) -> None:
        a = parse_cmd_text(deck(physics="Mobility(DopingDep HighFieldsaturation(GradQuasiFermi))\n  Recombination(SRH(DopingDep))"), path_name="c_des.cmd")
        b = parse_cmd_text(deck(physics="Mobility(DopingDependence HighFieldSaturation(GradQuasiFermi))\n  Recombination(SRH(DopingDependence))"), path_name="c_des.cmd")
        self.assertEqual(a["physics"]["effective"], b["physics"]["effective"])
        lower = parse_cmd_text(deck().replace("Iterations=20", "iterations=20 notdamped=5"), path_name="c_des.cmd")
        self.assertEqual(20, lower["math"]["iterations"])
        self.assertEqual(5, lower["math"]["not_damped"])

    def test_bom_and_crlf_variants_are_invariant(self) -> None:
        path = FIXTURES / "pn2d_sentaurus2018" / "pn2d_iv_sdevice.cmd"
        text = path.read_bytes().decode("utf-8-sig").replace("\r\n", "\n")
        reference = json.dumps(parse_cmd_text(text, path_name=path.name), sort_keys=True)
        crlf = json.dumps(parse_cmd_text(text.replace("\n", "\r\n"), path_name=path.name), sort_keys=True)
        bom = json.dumps(parse_cmd_text("\ufeff" + text, path_name=path.name), sort_keys=True)
        self.assertEqual(reference, crlf)
        self.assertEqual(reference, bom)

    def test_section_order_does_not_matter(self) -> None:
        text = deck()
        blocks = ['File {\n  Grid = "x_msh.tdr"\n  Parameter = "models.par"\n}',
                  'Electrode {\n  { Name="a" Voltage=0.0 }\n  { Name="c" Voltage=0.0 }\n}',
                  'Physics {\n  Recombination(SRH)\n}', 'Math { Iterations=20 }',
                  'Solve {\n  Coupled { Poisson }\n  \n}']
        self.assertEqual(text, "\n".join(blocks) + "\n")
        reordered = "\n".join(reversed(blocks)) + "\n"
        a = parse_cmd_text(text, path_name="c_des.cmd")
        b = parse_cmd_text(reordered, path_name="c_des.cmd")
        for key in ("files", "electrodes", "physics", "math", "analysis"):
            strip = json.dumps(a[key], sort_keys=True)
            strip_b = json.dumps(b[key], sort_keys=True)
            self.assertEqual(re.sub(r'"line": \d+', "", strip), re.sub(r'"line": \d+', "", strip_b), key)


class CliTest(unittest.TestCase):
    def test_module_exit_code_equals_verdict(self) -> None:
        cases = [("pn2d_sentaurus2018/pn2d_0v_sdevice.cmd", 3), ("bvmethods_sentaurus2018/aba_poisson_sdevice.cmd", 0),
                 ("singledevice_sentaurus2018/singledevice_sdevice.cmd", 1)]
        env = {"PYTHONPATH": str(REPO / "scripts"), "PYTHONIOENCODING": "utf-8"}
        import os
        env = {**os.environ, **env}
        for rel, expected in cases:
            with self.subTest(deck=rel):
                proc = subprocess.run([sys.executable, "-m", "vela_sdevice.cmd_parser", str(FIXTURES / rel)],
                                      capture_output=True, text=True, encoding="utf-8", env=env, cwd=str(REPO))
                self.assertEqual(expected, proc.returncode, proc.stderr)
                ir = json.loads(proc.stdout)
                self.assertEqual(expected, ir["verdict"]["exit_code"])

    def test_missing_deck_exits_3(self) -> None:
        import os
        env = {**os.environ, "PYTHONPATH": str(REPO / "scripts")}
        proc = subprocess.run([sys.executable, "-m", "vela_sdevice.cmd_parser", str(FIXTURES / "nope_des.cmd")],
                              capture_output=True, text=True, env=env, cwd=str(REPO))
        self.assertEqual(3, proc.returncode)
        self.assertIn("E305", proc.stderr)


if __name__ == "__main__":
    unittest.main()
