"""Offline bookkeeping checks with invented IDs and scores. No model imports."""
import io
import unittest
from zipfile import ZipFile

from benchmarks.bbb_reporting import Ledger, binary, decision, paired, pampa_reasons, spreadsheet, table


class Accounting(unittest.TestCase):
    def test_strict_rows_and_labels(self):
        for raw in ("x,x\na,b\n", "x\na,b\n", "y\nb\n", "x,y\na\n"):
            with self.assertRaises(ValueError):
                list(table(io.StringIO(raw), ",", ["x"]))
        self.assertEqual(list(table(io.StringIO("x,y\n1,2\n"), ",", ["y"])),
                         [(1, {"x": "1", "y": "2"})])
        for value in ("?", "", "NA", "BBB", "BBB−"):
            with self.assertRaises(ValueError):
                binary(value, ("BBB-", "BBB+"))
        self.assertEqual(binary("BBB-", ("BBB-", "BBB+")), 0)
        self.assertEqual(binary("1"), 1)

    def test_spreadsheet_requires_literal_unique_source_cells(self):
        def load(cells):
            buf = io.BytesIO()
            with ZipFile(buf, "w") as z:
                z.writestr("xl/sharedStrings.xml", "<sst><si><t>Sample</t></si></sst>")
                z.writestr("xl/worksheets/sheet2.xml", f'<sheet><row r="4">{cells}</row></sheet>')
            return list(spreadsheet(buf, 2))
        cell = '<c r="D4" t="s"><v>0</v></c>'
        self.assertEqual(load(cell+'<c r="E4"><v>1</v></c>'),
                         [("4", {"D": "Sample", "E": "1"})])
        for malformed in (cell+cell, cell.replace("D4","D3"), cell.replace(">0<",">-1<"),
                          '<c r="F4"><f>1+0</f><v>1</v></c>'):
            with self.assertRaises(ValueError):
                load(malformed)

    def test_qc_reasons_and_identity(self):
        self.assertEqual(pampa_reasons("Low", "QC'ed NCATS"), [])
        self.assertEqual(pampa_reasons("High", ""), ["failedQC"])
        self.assertEqual(pampa_reasons("No fit", "QC'ed NCATS"), ["ineligiblePhenotype"])
        self.assertEqual(pampa_reasons("?", "?"), ["ineligiblePhenotype", "failedQC"])
        ledger = Ledger({"x": dict(sha256="a"*64, terms="synthetic")})
        def add(i, task="bbb"):
            return ledger.observe("x", "S", i, task, {"id": i}, study=f"study{i}")
        for i, key, value in [(1, "A", 0), (2, "A", 0), (3, "B", 1), (4, "B", 0)]:
            ledger.candidate(add(i), key, value, "parent", "group")
        ledger.exclude(add(5, "pampa"), *pampa_reasons("?", "fail"))
        ledger.exclude(add(6, "bcrp"), "missingLabel")
        ledger.candidate(add(6, "pgp"), "C", 1, "p", "g")
        for i, y in enumerate([0, -0.1, float("nan"), float("inf")], 7):
            self.assertFalse(ledger.candidate(add(i, "kpuu"), "X", y, "p", "g"))
        with self.assertRaises(ValueError):
            add(1)
        result = ledger.resolve()
        self.assertEqual(result["physicalRecords"], 10)
        self.assertEqual(result["totals"], {"included": 2, "duplicate": 1, "excluded": 6, "conflict": 2})
        a, b, c, d = result["observations"][:4]
        self.assertNotEqual(a["sourceStudy"], b["sourceStudy"])
        self.assertEqual(a["id"], b["representative"])
        self.assertIsNone(c["representative"])
        self.assertIsNone(d["representative"])
        self.assertEqual(a["rights"], "synthetic")
        add(99)
        with self.assertRaises(ValueError):
            ledger.resolve()

    def test_decision_precedence(self):
        rule = dict(negative=.35, positive=.70, similarity=.22)
        self.assertEqual(decision(None, -1, rule), (2, "featureFailure"))
        self.assertEqual(decision(.8, .21999, rule), (2, "lowSimilarity"))
        self.assertEqual(decision(.6999, .22, rule), (2, "intermediateScore"))
        self.assertEqual(decision(.35, .22, rule), (0, None))
        self.assertEqual(decision(.70, .22, rule), (1, None))
        for invalid in (-1, float("nan"), 1.1):
            with self.assertRaises(ValueError):
                decision(invalid, .5, rule)

    def test_all_transitions_and_margins(self):
        roster, old, new = [], [], []
        for y in (0, 1):
            for i in range(3):
                for j in range(3):
                    row = (str(len(roster)), y, "group")
                    roster.append(row)
                    for rows, k in [(old, i), (new, j)]:
                        rows.append((*row, k, "lowSimilarity" if k == 2 else None))
        report = paired(roster, old, new[::-1])
        for key in ("truePositiveClass", "trueNegativeClass"):
            self.assertEqual(report[key], [[1]*3]*3)
        m = report["baseline"]
        self.assertEqual(m["calledSpecificity"]["rate"], .5)
        self.assertEqual(m["eligibleFPR"]["rate"], 1/3)
        self.assertEqual(m["reasons"], {"lowSimilarity": 6})
        same = paired(roster, old, old, (m, m))
        self.assertNotEqual(same["truePositiveClass"], report["truePositiveClass"])
        with self.assertRaises(ValueError):
            paired(roster, old, new, (m, dict(m, fp=2)))

    def test_unavailable_or_ambiguous_pairing(self):
        r = [("id", 0, "g")]
        calls = [(*r[0], 2, "featureFailure")]
        m = paired(r, calls, calls)["baseline"]
        self.assertIsNone(m["eligibleRecall"]["rate"])
        self.assertIsNone(m["calledSpecificity"]["rate"])
        self.assertEqual(m["coverage"]["rate"], 0)
        for rows in [[], calls*2, [("id", 1, "g", 1, None)], [("id", 0, "h", 1, None)],
                     [("extra", 0, "g", 0, None)], [(*r[0], 2, None)],
                     [(*r[0], 2, "unspecified")], [(*r[0], 0, "lowSimilarity")]]:
            with self.assertRaises(ValueError):
                paired(r, calls, rows)
        with self.assertRaises(ValueError):
            paired(r, [], [])
