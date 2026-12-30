import unittest
import xml.etree.ElementTree as ET

from scripts.ctest_coverage import complete, summarize
from scripts.run_ctest_tier import partition, REQUIRED, TIERS


class TierTests(unittest.TestCase):
    @staticmethod
    def entry(name, *tiers):
        return {"name": name, "command": ["runner"], "properties": [
            {"name": "LABELS", "value": ["sdevice", *tiers]}]}

    def setUp(self):
        self.daily = [self.entry(name, tier) for tier in TIERS[:2] for name in REQUIRED[tier]]

    def test_daily_and_full_are_cumulative(self):
        tests = self.daily + [self.entry("shared name", "smoke")] * 2
        tests.append(self.entry("templates_ldmos_d5_idvd_sdevice", "full"))
        groups = partition(tests, TIERS[:2])
        self.assertEqual(groups["smoke"].count("shared name"), 2)
        with self.assertRaisesRegex(ValueError, "Missing full"):
            partition(tests, TIERS)
        full = self.daily + [self.entry(name, "full") for name in REQUIRED["full"]]
        self.assertEqual(len(partition(full, TIERS)["full"]), 15)

    def test_invalid_or_missing_registrations(self):
        for labels in ([], ["standard", "full"]):
            with self.assertRaisesRegex(ValueError, "expected one tier"):
                partition(self.daily + [self.entry("x", *labels)], TIERS[:2])
        with self.assertRaisesRegex(ValueError, "Expected full"):
            partition(self.daily + [self.entry("slot_ldmos_idvd_sdevice", "standard")], TIERS[:2])
        with self.assertRaisesRegex(ValueError, "Missing standard"):
            partition([t for t in self.daily if t["name"] != "isothermal_mos_sdevice"], TIERS[:2])

    def test_cross_tier_dependencies(self):
        test = self.entry("new case", "standard")
        deps = {"name": "DEPENDS", "value": ["pn2d_ci_stage"]}
        test["properties"].append(deps)
        partition(self.daily + [test], TIERS[:2])
        deps["value"].append("sti_ldmos_bv_input")
        with self.assertRaisesRegex(ValueError, "Unselected dependency"):
            partition(self.daily + [test], TIERS[:2])

    def test_disabled_or_unbuilt_cases_are_not_coverage(self):
        test = self.entry("native test", "smoke")
        test["properties"].append({"name": "DISABLED", "value": True})
        with self.assertRaisesRegex(ValueError, "Unavailable"):
            partition(self.daily + [test], TIERS[:1])
        test = self.entry("unbuilt", "smoke")
        del test["command"]
        with self.assertRaisesRegex(ValueError, "Unavailable"):
            partition(self.daily + [test], TIERS[:1])


class CoverageTests(unittest.TestCase):
    def test_reordered_duplicates(self):
        xml = ET.fromstring('<testsuite><testcase name="A"/><testcase name="B"/>'
                            '<testcase name="A"/></testsuite>')
        report = summarize(["A", "A", "B"], xml)
        self.assertTrue(complete(report))
        self.assertEqual(report["count"], 3)
        mismatch = summarize(["A", "B", "B"], xml)
        self.assertFalse(complete(mismatch))
        self.assertEqual(mismatch["missing"], {"B": 1})
        self.assertEqual(mismatch["unexpected"], {"A": 1})

    def test_later_pass_does_not_hide_failure_or_skip(self):
        for tag in ("failure", "error", "skipped"):
            with self.subTest(tag=tag):
                xml = ET.fromstring(f'<testsuite><testcase name="A"><{tag}/></testcase>'
                                    '<testcase name="A"/></testsuite>')
                report = summarize(["A", "A"], xml)
                self.assertFalse(complete(report))
                self.assertEqual(report["skips" if tag == "skipped" else "failures"], ["A"])

    def test_empty_inventory_is_not_success(self):
        self.assertFalse(complete(summarize([], ET.fromstring("<testsuite/>"))))
