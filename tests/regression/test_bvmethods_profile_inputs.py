import copy
import tempfile
import importlib.util
from pathlib import Path
import unittest

p=Path(__file__).resolve().parents[2]/"scripts/run_bvmethods_profile_regression.py"
spec=importlib.util.spec_from_file_location("bv_profile",p)
module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class DensityComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location(
            "density_comparison", p.parent / "validation" / "compare_bvmethods_density.py")
        cls.tool = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.tool)

    def test_reordered_density_columns_and_wrong_iteration(self):
        native = [dict(row=i, block=b, node=j, var_before=v) for i, (b, j, v) in
                  enumerate([(0, 1, 4.), (1, -1, 0.), (2, 1, 2.), (0, 0, 1.), (3, 1, 3.)], 1)]
        vela = [dict(index=i, packed=v) for i, v in
                enumerate([1., 4., 0., 2.9648702e10, 0., 4.4473053e10])]
        self.assertEqual(self.tool.map_rows(native, vela, 2)[0], [1, -1, 3, 0, 5])
        native[2]["var_before"] += 1e-5
        with self.assertRaisesRegex(ValueError, "pre-update"):
            self.tool.map_rows(native, vela, 2)
        native[2]["var_before"] = 2.
        native[-1]["node"] = 0
        with self.assertRaisesRegex(ValueError, "supports"):
            self.tool.map_rows(native, vela, 2)

    def test_native_closure_includes_circuit_column(self):
        native = [dict(direction=2, rhs_before=7), dict(direction=3, rhs_before=3)]
        matrix = {(0, 0): 2, (0, -1): 1, (-1, -1): 1}
        self.assertEqual(self.tool.linear_defect(native, [0, -1], matrix), 0.)
        native[0]["rhs_before"] = 4
        with self.assertRaisesRegex(ValueError, "pairing"):
            self.tool.linear_defect(native, [0, -1], matrix)

    def test_flux_orientation_and_stale_terms(self):
        terms = [dict(node_id=0), dict(node_id=1)]
        for name in ("electron", "hole"):
            terms[0].update({name + "_continuity_active": 0, name + "_flux": 5})
            for key, value in dict(continuity_active=1, residual=-2, gauge=0,
                                   recombination=3, impact=-1, boundary=1).items():
                terms[1][name + "_" + key] = value
        vectors = [dict(rhs=2) for _ in range(6)]
        balance = self.tool.closure(terms, vectors, {0, 1, 3, 5}, 2)
        self.assertEqual(balance["electron"]["balance_defect"], 0.)
        self.assertEqual(balance["hole"]["relative_mismatch"], 0.5)
        vectors[5]["rhs"] = -2
        with self.assertRaisesRegex(ValueError, "solved terms"):
            self.tool.closure(terms, vectors, {0, 1, 3, 5}, 2)

    def test_pp5_drain_rhs_includes_load_mismatch(self):
        t = self.tool
        amp = 1.602192e-19*t.NATIVE_CM3*1e-4
        row = dict(var_before=0.002/t.VT, rhs_before=2e-10/amp)
        mat = {(-1, -1): t.VT/(1e7*amp)}
        inner, current, _ = t.drain_row([row], [-1], mat, 0.01)
        self.assertAlmostEqual(inner, 0.002)
        self.assertAlmostEqual(current, 6e-10, delta=1e-24)
        with self.assertRaisesRegex(ValueError, "resistance"):
            t.drain_row([row], [-1], {(-1, -1): 1.}, 0.01)

    def test_edge_orientation_and_missing_support(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.audit_density_current import compare_edges, check_edges

        edges = [dict(cell=0, node0=i, node1=(i+1) % 3, carrier=k, flux=i+1, flux_A_per_um=i+1)
                 for k in ("electron", "hole") for i in range(3)]
        terms = [dict(node_id=i, electron_flux=f, hole_flux=f, electron_flux_abs_sum=a,
                      hole_flux_abs_sum=a) for i, (f, a) in enumerate([(-2, 4), (1, 3), (1, 5)])]
        self.assertEqual(check_edges(edges, terms, 1.)["cells"], 1)
        with self.assertRaisesRegex(ValueError, "cycle"):
            check_edges(edges[:-1], terms, 1.)
        for value in (0, -1, 2):
            with self.assertRaisesRegex(ValueError, "A/um"):
                check_edges([dict(edges[0], flux_A_per_um=value), *edges[1:]], terms, 1.)
        with self.assertRaisesRegex(ValueError, "scale"):
            check_edges(edges, terms, -1.)
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "diff.csv"
            reverse = [dict(e, node0=e["node1"], node1=e["node0"], flux_A_per_um=-e["flux"]) for e in edges]
            with self.assertRaisesRegex(ValueError, "support"):
                compare_edges(reverse[:-1], edges, target)
            mesh = [dict(e, cell="") for e in edges]
            for invalid in (edges * 2, mesh * 2, edges + reverse, edges + mesh):
                with self.assertRaisesRegex(ValueError, "duplicate"):
                    compare_edges(invalid, edges, target)
            zero = [dict(e, node0=3, node1=4, flux=0, flux_A_per_um=0) for e in mesh[::3]]
            with self.assertRaisesRegex(ValueError, "support"):
                compare_edges(mesh + zero, mesh, target)
            self.assertEqual(compare_edges(reverse, edges, target)["l1_A_per_um"], 0.)

    def test_union_includes_one_sided_nonzeros(self):
        stats = self.tool.stats([(4., 4., 0, 0), (2., 0., 0, 1), (0., -1., 1, 0)])
        self.assertEqual((stats["native_only"], stats["vela_only"]), (1, 1))
        self.assertEqual(stats["relative_l1"], 0.5)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.mtx"
            path.write_text("%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 1\n1 1 2\n")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                self.tool.matrix(path, [0, 1])


class FrozenPopulationTests(unittest.TestCase):
    def test_compensated_zero_scale_requires_an_inactive_identity_row(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.capture_density_baseline import inspect_system
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix = "%%MatrixMarket matrix coordinate real general\n3 3 3\n1 1 2\n2 2 1\n3 3 1\n"
            vectors = ("index,rhs,packed,potential_V,electrons_m3,holes_m3,state_low,column_scale\n"
                       "0,0,1,1,0,0,0,0.025\n1,0,0,1,0,0,0,0\n2,0,0,1,0,0,0,0\n")

            def check(m, v):
                (root / "physical.mtx").write_text(m)
                (root / "vectors.csv").write_text(v)
                return inspect_system(root, 1, compensated=True)

            self.assertEqual(check(matrix, vectors)["rows"], 3)
            for m, v in ((matrix.replace("2 2 1", "2 1 1"), vectors),
                         (matrix, vectors.replace(",1,0,0,0,", ",1,5,0,0,")),
                         (matrix, vectors.replace("\n1,0,", "\n1,1,")),
                         (matrix, vectors.replace("0.025", "0"))):
                with self.assertRaises(ValueError):
                    check(m, v)

    def test_compensated_point_distinguishes_equilibrium_and_driven_checks(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from run_mos_sdevice_ci import check_compensated_point
            solver = dict(carrier_row_convergence={"mode": "enforce"},
                          global_continuity_closure={"mode": "enforce"})
            point = dict(bias_V="0", converged="1", newton_convergence_reason="compensated_population_residual",
                         carrier_row_violations="0", carrier_row_max_ratio="1e-5",
                         global_continuity_closure_satisfied="1")
            for carrier in ("electron", "hole"):
                point[f"global_{carrier}_continuity_closure_qualified"] = "0"
                point[f"global_{carrier}_continuity_closure_criterion"] = "absolute"
                point[f"global_{carrier}_absolute_mismatch"] = "1e-26"
            self.assertEqual(check_compensated_point(point, solver, True)["criterion"], "absolute")
            for change in (dict(carrier_row_violations="85"), dict(global_continuity_closure_satisfied="0"),
                           dict(carrier_row_max_ratio="1.01"), dict(carrier_row_max_ratio="nan"),
                           dict(global_hole_continuity_closure_criterion="relative")):
                with self.assertRaises(ValueError):
                    check_compensated_point(dict(point, **change), solver, True)
            # Zero gate voltage with a biased drain still requires relative closure.
            with self.assertRaises(ValueError):
                check_compensated_point(point, solver, False)

    def test_simplemos_replay_requires_drain_bias_and_connected_state(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from run_mos_sdevice_ci import check_simplemos_stage

        cfg = dict(solver=dict(state_variables="potential_density", primary_variable_coordinates="unit",
                               mobility=dict(model="phumob_field_lombardi")),
                   contacts=[dict(name=c, bias=.05 if c == "drain" else 0.)
                             for c in ("drain", "source", "gate", "substrate")],
                   sweep=dict(contact="gate", start=0., stop=2.5, initial_state_file="drain.h5"))
        check_simplemos_stage(cfg, 2, 2.5, "drain.h5")
        for change in (dict(contact="drain"), dict(stop=.15), dict(initial_state_file="zero.h5")):
            with self.assertRaises(ValueError):
                check_simplemos_stage(dict(cfg, sweep={**cfg["sweep"], **change}), 2, 2.5, "drain.h5")
        cfg["contacts"][0]["bias"] = 0.
        with self.assertRaises(ValueError):
            check_simplemos_stage(cfg, 2, 2.5, "drain.h5")

    def test_full_gate_curve_checks_intermediate_steps_and_low_current_sign(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from run_mos_sdevice_ci import full_gate_curve

        def row(v, current):
            return dict(bias_contact="gate", bias_V=v, contact_drain_total_A_per_um=current,
                        contact_source_total_A_per_um=-current, contact_gate_total_A_per_um=0.,
                        contact_substrate_total_A_per_um=0.)

        targets = [(0., 2.e-15), (.05, 8.e-15), (.1, 3.e-14)]
        a, b, c = [row(*t) for t in targets]
        extra = row(.025, 4.e-15)
        result = full_gate_curve([a, extra, b, c], targets)
        self.assertEqual([r["gate_V"] for r in result["points"]], [0., .05, .1])
        for bad in ([a, c], [a, b], [a, b, b, c], [a, b, c, extra],
                    [a, b, row(.05 + 1.e-12, 8.e-15), c],
                    [a, dict(b, bias_contact="drain"), c], [a, row(.05, -8.e-15), c],
                    [a, dict(extra, contact_source_total_A_per_um=0.), b, c],
                    [a, row(.025, float("nan")), b, c], [a, b, row(.1, 3.1e-14)]):
            with self.subTest(points=bad), self.assertRaises(ValueError):
                full_gate_curve(bad, targets)

    def test_replay_policy_separates_absolute_pass_from_failed_closure(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.assess_density_replay import assess

        solver = dict(state_variables="potential_density", primary_variable_coordinates="unit",
                      carrier_row_convergence={"mode": "report"},
                      global_continuity_closure={"mode": "report"})
        zero = dict(bias_V="0", converged="1", carrier_row_violations="0",
                    global_continuity_closure_satisfied="1",
                    global_electron_continuity_closure_qualified="0",
                    global_hole_continuity_closure_qualified="0")
        self.assertFalse(assess(solver, [zero])["replay_indicated"])
        local = dict(zero, bias_V="0.05", carrier_row_violations="1")
        leak = dict(zero, bias_V="0.1", global_continuity_closure_satisfied="0")
        result = assess(solver, [zero, local, leak])
        self.assertEqual(result["first_failure"]["index"], 1)
        self.assertEqual(result["failed_points"], 2)
        self.assertEqual(result["absolute_only_passes"], 1)
        self.assertTrue(assess(solver, [leak])["replay_indicated"])
        for bad in ([], [dict(zero, converged="0")], [dict(zero, carrier_row_violations="")],
                    [dict(zero, global_continuity_closure_satisfied="")]):
            with self.assertRaises(ValueError):
                assess(solver, bad)
        with self.assertRaises(ValueError):
            assess(dict(solver, compensated_population_state=True), [zero])

    def test_replay_stage_requires_ordered_bias_and_matching_contact(self):
        import csv
        import json
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.assess_density_replay import assess_stage

        solver = dict(state_variables="potential_density", primary_variable_coordinates="unit",
                      carrier_row_convergence={"mode": "report"},
                      global_continuity_closure={"mode": "report"})
        point = dict(bias_V=0, bias_contact="anode", converged=1, carrier_row_violations=0,
                     global_continuity_closure_satisfied=1,
                     global_electron_continuity_closure_qualified=1,
                     global_hole_continuity_closure_qualified=1)
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "stage.json"
            sweep = dict(start=0., stop=-1., contact="anode")
            deck.write_text(json.dumps(dict(sweep=sweep, solver=solver, output_csv="iv.csv")))

            def run(biases, contact="anode"):
                with (deck.parent / "iv.csv").open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=point.keys())
                    writer.writeheader()
                    for v in biases:
                        writer.writerow(dict(point, bias_V=v, bias_contact=contact))
                return assess_stage(deck)

            self.assertFalse(run([0., -.25, -1.])["replay_indicated"])
            for values in ([0., 0., -1.], [0., -.5, -.3, -1.], [0., -.9]):
                with self.assertRaises(ValueError):
                    run(values)
            with self.assertRaises(ValueError):
                run([0., -1.], "cathode")

    def test_continuity_needs_both_physical_checks(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.capture_density_baseline import convergence
        solver = dict(carrier_row_convergence={"mode": "report"},
                      global_continuity_closure={"mode": "report"})
        point = dict(converged="1", carrier_row_violations="0", global_continuity_closure_satisfied="1",
                     global_electron_continuity_closure_qualified="1",
                     global_hole_continuity_closure_qualified="1")
        self.assertTrue(convergence(point, solver)["continuity_passed"])
        for changes in (dict(carrier_row_violations="1"), dict(global_continuity_closure_satisfied="0")):
            state = convergence(dict(point, **changes), solver)
            self.assertTrue(state["accepted"])
            self.assertIs(state["continuity_passed"], False)
        missing = dict(point, global_hole_continuity_closure_qualified="0")
        self.assertIsNone(convergence(missing, solver)["continuity_passed"])
        failed = dict(missing, global_continuity_closure_satisfied="0")
        self.assertIs(convergence(failed, solver)["continuity_passed"], False)
        solver["global_continuity_closure"]["mode"] = "off"
        self.assertIsNone(convergence(point, solver)["continuity_passed"])
        with self.assertRaises(ValueError):
            convergence(dict(point, carrier_row_violations="-1"), solver)

    @unittest.skipUnless(importlib.util.find_spec("scipy"), "Optional SuperLU audit requires SciPy")
    def test_primal_step_on_unequilibrated_nonsymmetric_system(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.audit_density_current import primal_step
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            matrix = "%%MatrixMarket matrix coordinate real general\n2 2 3\n1 1 1e-20\n1 2 2e-20\n2 2 1e12\n"
            (path / "physical.mtx").write_text(matrix)
            (path / "vectors.csv").write_text("rhs\n5e-20\n2e12\n")
            step, error = primal_step(path)
            self.assertAlmostEqual(step[0], 1.)
            self.assertAlmostEqual(step[1], 2.)
            self.assertLess(error, 1e-14)
            (path / "physical.mtx").write_text(matrix.replace("1 1 1e-20", "1 1 0"))
            with self.assertRaisesRegex(ValueError, "scaling"):
                primal_step(path)

    def test_current_sign_and_independent_linear_response(self):
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.audit_density_current import port_response
        # The terminal current is I = -2 + 3*x + y, evaluated at zero.
        # The independent Newton step (2, -1) gives a positive current of 3.
        delta = dict(poisson=1., electron=4., hole=0.)
        r = port_response(-1., -2., delta, [3., 1.], [2., -1.])
        self.assertEqual((r["raw_A_per_um"], r["operator_A_per_um"], r["primal_A_per_um"]), (-1., -2., 3.))
        self.assertTrue(r["sign_changed"])
        self.assertEqual(port_response(0., 0., {}, [], [])["primal_adjoint_relative_gap"], 0.)
        with self.assertRaisesRegex(ValueError, "disagree"):
            port_response(-1., -2., delta, [3., 1.], [-2., 1.])
        with self.assertRaises(ValueError):
            port_response(-1., -2., delta, [3., 1.], [2.])
        with self.assertRaises(ValueError):
            port_response(float("nan"), -2., delta, [], None)

    def test_frozen_provenance_and_terminal_coverage(self):
        import json
        import sys
        from unittest.mock import patch
        with patch.object(sys, "path", [str(p.parent), *sys.path]):
            from validation.capture_density_baseline import digest, terminal_point, verify_probe, convergence
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "terminal.csv"
            for content in ("bias_V,converged\n0,1\n", "bias_V,converged\n1,1,0\n",
                            "bias_V,converged,bias_V\n1,1,1\n"):
                path.write_text(content)
                with self.assertRaises(ValueError):
                    terminal_point(path, {"stop": 1.})
            self.assertIsNone(convergence({}, {})["continuity_passed"])
            identity = dict(configuration_sha256="cfg", inputs={"node_doping_file": "doping"},
                            state_sha256="state", mesh_sha256="mesh")
            for name in ("physical.mtx", "vectors.csv", "port.csv", "port.json", "edges.csv"):
                (root / name).write_text(name)
            artifacts = {k: digest(root / k) for k in ("physical.mtx", "vectors.csv")}
            (root / "binding.json").write_text(json.dumps(dict(identity=identity, artifacts=artifacts)))
            binding = dict(identity=identity, csv_sha256=digest(root / "port.csv"),
                           config_file_sha256=digest(root / "port.json"), edges_sha256=digest(root / "edges.csv"))
            def verify(**changes):
                (root / "port.log").write_text(json.dumps(dict(binding=dict(binding, **changes))))
                return verify_probe(root, root / "port", root / "edges.csv")
            self.assertEqual(verify()["binding"], binding)
            for key in identity:
                with self.subTest(key=key), self.assertRaises(ValueError):
                    verify(identity={**identity, key: "other"})
            for name in (*artifacts, "port.csv", "port.json", "edges.csv"):
                (root / name).write_text("other")
                with self.subTest(name=name), self.assertRaises(ValueError):
                    verify()
                (root / name).write_text(name)

    def test_reject_incomplete_or_misaligned_device_system(self):
        spec = importlib.util.spec_from_file_location(
            "capture_density", p.parent / "validation" / "capture_density_baseline.py")
        capture = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(capture)
        matrix = ("%%MatrixMarket matrix coordinate real general\n"
                  "3 3 3\n1 1 2\n2 2 1\n3 3 1\n")
        table = ("index,rhs,packed,potential_V,electrons_m3,holes_m3\n"
                 "0,-2,1,0.4,1e20,3e13\n1,4,2,0.4,1e20,3e13\n2,-6,1,0.4,1e20,3e13\n")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            def inspect(m=matrix, t=table):
                (folder / "physical.mtx").write_text(m)
                (folder / "vectors.csv").write_text(t)
                return capture.inspect_system(folder, 1)
            self.assertEqual(inspect()["rhs_inf_by_block"], [2., 4., 6.])
            paired = table.splitlines()
            paired[0] += ",state_low,column_scale"
            for i in range(1, len(paired)):
                paired[i] += ",1e-20,1"
            for scale in ("1", "0"):
                paired[1] = paired[1].rsplit(",", 1)[0] + "," + scale
                (folder / "vectors.csv").write_text("\n".join(paired))
                if scale == "1":
                    self.assertEqual(capture.inspect_system(folder, 1, compensated=True)["rows"], 3)
                else:
                    with self.assertRaises(ValueError):
                        capture.inspect_system(folder, 1, compensated=True)
            with self.assertRaises(ValueError):
                inspect(m=matrix.replace("3 3 1", "2 3 1"))
            with self.assertRaises(ValueError):
                inspect(t=table.replace("2,-6", "2,nan"))
            with self.assertRaises(ValueError):
                inspect(t=table.replace("1e20", "2e20", 1))


class ProfileManifestTests(unittest.TestCase):
    def manifest(self):
        z=[0.]*2600
        return {"config":"case.json","frames":[{"label":"base","inner_V":0.,"outer_V":0.,"psi_V":z,"fn_V":z,"fp_V":z}],"outer_targets_V":[0.,.01,.1]}
    def test_physical_potentials_only(self):
        m=self.manifest();module.validate_manifest(m)
        for key in ["cached_current","primitive_fields","native_jacobian"]:
            a=copy.deepcopy(m);a[key]="oracle.json"
            with self.assertRaises(ValueError):module.validate_manifest(a)
            a=copy.deepcopy(m);a["frames"][0][key]=[1.]
            with self.assertRaises(ValueError):module.validate_manifest(a)
    def test_checkpoint_shape_and_finiteness(self):
        for bad in ["shape","nonfinite","targets"]:
            a=copy.deepcopy(self.manifest())
            if bad=="shape":a["frames"][0]["fp_V"]=[0.]
            if bad=="nonfinite":a["frames"][0]["psi_V"][0]=float("nan")
            if bad=="targets":a["outer_targets_V"]=[0.,.01,.001]
            with self.assertRaises(ValueError):module.validate_manifest(a)
    def test_incomplete_newton_run_is_not_success(self):
        m=self.manifest();s={"operator":"bvmethods_tri3_qf","frames":[{"label":"base","dimension":7801,"ledger_residual_difference_Linf":0.}],"sweep":[]}
        with self.assertRaises(ValueError):module.validate_summary(s,m)
        s["sweep"]=[{"outer_V":x,"converged":True,"inner_V":x,"current_A_per_um":0.,"equation_inf":1e-10,"load_V":0.,"trace":[{"alpha":1.},{"alpha":1.}]}for x in m["outer_targets_V"]]
        module.validate_summary(s,m)
        s["sweep"][1]["converged"]=False
        with self.assertRaises(ValueError):module.validate_summary(s,m)

if __name__=="__main__":unittest.main()
