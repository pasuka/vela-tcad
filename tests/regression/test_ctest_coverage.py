import unittest
import xml.etree.ElementTree as ET

from scripts.ctest_coverage import complete, summarize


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
