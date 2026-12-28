"""Fictional precision checks and integrity checks on the published aggregate."""
from decimal import Decimal as D
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks import perfusion as p


def measured(name="Alpha", fn="50.0"):
    return [name, "", "", "", fn, "0.500", "0.050", "10", "25", "test", "S 5 s"]


def derived(name="Alpha"):
    return [name, "1.00", "0.00", "5.00E−03", "1.00E−02", "−2.301", "−2.00"]


class Arithmetic(unittest.TestCase):
    def test_last_printed_digit(self):
        self.assertEqual(p.printed("1.2E−04"), (D("0.000115"), D("0.000125")))
        self.assertEqual(p.printed("1.20E-04"), (D("0.0001195"), D("0.0001205")))
        self.assertEqual(p.printed("5E+2"), (D(450), D(550)))
        self.assertTrue(p.overlaps(p.printed("1.0"), p.printed("1.1")))
        self.assertFalse(p.overlaps(p.printed("1.0"), p.printed("1.10")))
        self.assertTrue(p.agrees_log(p.printed("1E-02"), "-2.00"))
        self.assertFalse(p.agrees_log(p.printed("1.000E-02"), "-2.01"))
        for x in ["", ".1", "-2", "0", "2e10000", "1E-9999", "nan", "inf", "1.2mg", "<1"]:
            with self.assertRaises(ValueError, msg=x):
                p.printed(x)

    def test_computation_and_unit_control(self):
        d = p.evaluate([measured()], [derived()])
        self.assertEqual(len(d["checks"]), 9)
        for name, check in d["checks"].items():
            self.assertEqual(check["compatible"], int(name != "cvAssumingSE"), name)
            self.assertEqual(check["assessed"], 1)
        shifted = derived()
        shifted[4] = "1.00"
        c = p.evaluate([measured()], [shifted])["checks"]
        for name in ("logPo", "PoToPoS", "neutralPc"):
            self.assertEqual(c[name]["review"], 1)
        self.assertEqual(c["PcToPcS"]["compatible"], 1)
        self.assertEqual(c["neutralPcS"]["compatible"], 1)

    def test_sampling_assumptions(self):
        row = measured()
        row[6] = "0.010"
        c = p.evaluate([row], [derived()])["checks"]
        self.assertEqual(c["cvAssumingSE"]["compatible"], 1)
        self.assertEqual(c["cvAssumingSD"]["review"], 1)
        for i, bad in [(4, "101"), (5, "0"), (8, "1"), (8, "+25"), (10, "U 10 s")]:
            row = measured()
            row[i] = bad
            with self.assertRaises(ValueError):
                p.evaluate([row], [derived()])

    def test_unlinked_percentages_are_checked_before_name_matching(self):
        for invalid in ("101", "0", "bad"):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                p.evaluate([measured("A", invalid)], [derived("Alias-A")])
        d = p.evaluate([measured("A", "")], [derived("Alias-A")])
        self.assertEqual((d["table2"], d["table3"], d["missingLink"]), (1, 1, 1))
        self.assertEqual((d["absentNeutral"], d["linkedWithoutNeutral"]), (1, 0))
        self.assertEqual(d["checks"]["neutralPcS"]["unassessed"], 1)

    def test_missing_and_identity(self):
        a = [measured("A"), measured("B", ""), measured("C")]
        b = [derived("c"), derived("B"), derived("Alias-A")]
        d = p.evaluate(a, b)
        self.assertEqual(d, p.evaluate(a[::-1], b[::-1]))
        self.assertEqual((d["namesExact"], d["namesCasefolded"]), (1, 2))
        self.assertEqual((d["missingLink"], d["linkedWithoutNeutral"]), (1, 1))
        self.assertEqual(d["checks"]["neutralPcS"],
                         dict(compatible=1, review=0, assessed=1, unassessed=2))
        self.assertEqual(d["checks"]["PcToPcS"]["unassessed"], 1)
        self.assertEqual(d["checks"]["logPo"]["compatible"], 3)
        self.assertEqual(d["jointChecks"]["incompleteWithoutFlag"], 2)
        b[1][4] = "1.00"
        joint = p.evaluate(a, b)["jointChecks"]
        self.assertEqual(joint["incompleteWithFlag"], 1)
        self.assertEqual(joint["incompleteWithoutFlag"], 1)
        self.assertEqual(joint["completeCompatible"], 1)
        for bad in [[], [measured("")], [measured("a"), measured("A")], [measured()[:-1]]]:
            with self.assertRaises(ValueError):
                p.evaluate(bad, b)
        with self.assertRaises(ValueError):
            p.evaluate(a, b + [derived("C")])


class Evidence(unittest.TestCase):
    def test_pinned_sources_and_holds(self):
        d = json.loads((ROOT / "benchmarks/perfusion-0104.json").read_text())
        self.assertEqual(d["doi"], p.DOI)
        self.assertEqual(d["sources"], {k: dict(sha256=h, source=s) for k, (h, s) in p.SOURCES.items()})
        self.assertEqual(d["primary"], "0.24")
        self.assertIn("little evidence of active efflux", d["interpretation"])
        self.assertNotIn("low-efflux", d["interpretation"])
        notes = d["comparatorReview"]
        self.assertEqual(len({s["url"] for s in notes}), len(p.COMPARATORS))
        self.assertTrue(all(s["matchedReplicationVerified"] is False and s["evidence"] for s in notes))
        self.assertEqual([(s["label"], s["url"], s["evidence"], s["reason"]) for s in notes], p.COMPARATORS)
        self.assertEqual(d["units"], "mL/s/g")
        for key in ("admittedForTraining", "admittedForValidation", "independentReplicationsVerified"):
            self.assertEqual(d[key], 0)
        self.assertEqual((d["table2"], d["table3"], d["table5Rows"]), (78, 78, 26))
        self.assertEqual((d["namesExact"], d["namesCasefolded"], d["absentNeutral"]), (75, 77, 2))
        c = d["jointChecks"]
        self.assertEqual([c[k] for k in ("completeCompatible", "completeWithFlag",
                                         "incompleteWithoutFlag", "incompleteWithFlag")], [67, 8, 2, 1])
        self.assertEqual(sum(d["fluids"].values()), d["table2"])
        self.assertEqual(sum(d["table7HalfTimeSource"].values()), 16)
        expected = dict(neutralPcS=(68, 7, 3), neutralPc=(69, 6, 3), PcToPcS=(75, 2, 1),
                        PoToPoS=(77, 1, 0), logPc=(78, 0, 0), logPo=(77, 1, 0),
                        logPoS=(78, 0, 0), cvAssumingSD=(68, 10, 0), cvAssumingSE=(0, 78, 0))
        self.assertEqual(expected.keys(), d["checks"].keys())
        for key, (ok, review, missing) in expected.items():
            self.assertEqual(d["checks"][key], dict(compatible=ok, review=review,
                             unassessed=missing, assessed=ok + review))
            self.assertEqual(ok + review + missing, 78)
        self.assertEqual(d["missingLink"] + d["linkedWithoutNeutral"],
                         d["checks"]["neutralPcS"]["unassessed"])

    def test_reject_source_changes(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            source = root / "11650849.xml"
            with self.assertRaisesRegex(ValueError, "Missing"):
                p.audit(root)
            source.write_text("<altered/>")
            with self.assertRaisesRegex(ValueError, "changed bytes"):
                p.audit(root)
            source.rename(root / "other.xml")
            source.symlink_to(root / "other.xml")
            with self.assertRaisesRegex(ValueError, "linked"):
                p.audit(root)

    def test_pdf_correspondence_and_column_drift(self):
        t = ET.Element("table")
        header = ET.SubElement(ET.SubElement(t, "thead"), "tr")
        for title in p.COLUMNS[3]:
            ET.SubElement(header, "th").text = title
        body = ET.SubElement(t, "tbody")
        rows = [derived(f"Test-{i}") for i in range(78)]
        for r in rows:
            tr = ET.SubElement(body, "tr")
            for cell in r:
                ET.SubElement(tr, "td").text = cell
        pages = "\n".join("  ".join(r) for r in rows).replace("Test-", "Test‑")
        self.assertEqual(p.extract(t, 3, pages), rows)
        for bad in [pages + "\n" + pages, pages.replace("1.00  0.00", "1.000  .00", 1), ""]:
            with self.assertRaisesRegex(ValueError, "PDF"):
                p.extract(t, 3, bad)
        header[1].text = "PoS (mL/min/g)"
        with self.assertRaisesRegex(ValueError, "unit"):
            p.extract(t, 3, pages)


if __name__ == "__main__":
    unittest.main()
