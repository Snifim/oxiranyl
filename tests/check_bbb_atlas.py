"""Synthetic controls and public aggregates only. Run from the repository root."""
from decimal import Decimal as D
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks import bbb_atlas as a


class Atlas(unittest.TestCase):
    def test_manifest_rejects_other_files_before_reading(self):
        valid = json.loads(a.SOURCES.read_text())
        with tempfile.TemporaryDirectory() as folder, patch.object(a, "verified") as reader:
            path = Path(folder) / "synthetic.json"
            for change in ("extra", "../other", "/absolute", "missing"):
                doc = dict(valid, files=dict(valid["files"]))
                if change == "missing":
                    del doc["files"]["bbb.csv"]
                else:
                    doc["files"][change] = {}
                path.write_text(json.dumps(doc))
                with patch.object(a, "SOURCES", path), self.assertRaises(ValueError):
                    a.inputs(Path(folder))
                reader.assert_not_called()

    def test_digest_and_link(self):
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "a"
            source.write_bytes(b"invented")
            checksum = sha256(source.read_bytes()).hexdigest()
            self.assertEqual(a.verified(source, checksum), b"invented")
            with self.assertRaises(ValueError):
                a.verified(source, "0" * 64)
            if sys.platform != "win32":
                link = Path(folder) / "link"
                link.symlink_to(source)
                with self.assertRaises(ValueError):
                    a.verified(link, checksum)

    def test_screen_is_not_a_concentration(self):
        for raw, call in [("9.99", False), ("10", None), (">10", True), ("<10", False),
                          (">8", None), ("<11", None), ("N/F", None), ("10.01", True)]:
            self.assertIs(a.threshold_call(*a.permeability(raw), 10), call)
        for value in ("-10", ">=10", "10 mg", "nan", "", "Inf"):
            with self.assertRaises(ValueError):
                a.permeability(value)
        with self.assertRaises(ValueError):
            a.membrane({}, "BBB label")

    def test_publication_and_sample_keys(self):
        with self.assertRaises(ValueError):
            a.unique([dict(id=1), dict(id=1)], "id")
        self.assertFalse(a.grouping([None, None], lambda x: x))
        def sample(g, call):
            return dict(graph=g, label=call, call=call)
        x = [sample("a", True), sample("b", True), sample("b", True), sample("c", None)]
        y = [sample("a", False), sample("b", True), sample("c", True), sample("s.t", False)]
        self.assertEqual(a.compare_brain(x, y)["comparisons"],
                         dict(nonUnique=1, oppositeSides=1, ambiguous=1))
        self.assertEqual(a.brain_subset(x, y)["firstDisposition"],
                         dict(above10=1, conflicting=1, ambiguous=1, multicomponent=1))
        self.assertEqual(a.compare_brain(x, y)["independentLabsVerified"], 0)

    def test_overlapping_review_flags(self):
        counts = a.family_counts([("f", True), ("f", False), ("g", False), ("h", True)],
                                 {"f"}, {"f", "g"})
        self.assertEqual(counts["mixedSides"], 1)
        self.assertEqual(counts["developmentLinked"], 2)
        self.assertEqual(counts["containsExcluded"], 3)
        self.assertEqual(counts["outsideBothFlags"], {"above10": 1, "below10": 0, "graphs": 1, "families": 1})

    def test_protocol_and_source_repeats(self):
        def record(g, ref, er):
            return dict(graph=g, source=ref, er=D(er), arithmetic=False)
        rates = a.repeated_rates([record("a", "ref", "1"), record("a", "ref", "3"),
                                  record("b", "A", "2.5"), record("b", "B", "2.49")])
        self.assertEqual((rates["repeatedGraphs"], rates["multiSourceGraphs"], rates["spansStudyCutoff"]),
                         (2, 1, 1))
        group = [dict(graph="a", document=k, strain=None, method=m) for k, m in
                 [("a", "WT"), ("b", "P-gp knock out")]]
        self.assertEqual(a.context_flags(group), {"missingStrain": 1, "geneticPerturbation": 1})

    def test_ratio_and_column_integrity(self):
        self.assertEqual(len(a.ratio_columns("dose 1 2.0 ± 0.1 (5) 0.5 (1) c")), 2)
        for bad in ("<0.5 (1)", "-0.5 (1)", "> 0.5 (1)", "b", ""):
            with self.assertRaises(ValueError):
                a.ratio_columns(f"dose 1 {bad} 0.11 (1) 0.07 (1)")
        self.assertEqual(a.agreement(D("0.1"), D("0.10")), "Exact")
        self.assertEqual(a.agreement(D("0.1"), D("0.15")), "WithinHalfStep")
        self.assertEqual(a.agreement(D("0.1"), D("0.1501")), "Review")

    def test_arms_are_distinct(self):
        for wt, ko, expected in (("0.201", "0.301", "WT"), ("0.301", "0.201", "KO"),
                                 ("0.2005", "0.2011", "both"), ("0.302", "0.202", "neither")):
            self.assertEqual(a.genotype_match(D("0.201"), D(wt), D(ko)), expected)
        a.bound_correct(D("0.6"), D("0.4"), D("0.2"), D("0.3"))
        for plasma, brain in [("0", "0.2"), ("0.2", "0.4"), ("0.4", "1.2")]:
            with self.assertRaises(ValueError):
                a.bound_correct(D("0.6"), D(plasma), D(brain), D("0.3"))

    def test_sheet_formula_and_columns(self):
        def read(formula, value):
            data = io.BytesIO()
            with ZipFile(data, "w") as book:
                book.writestr("xl/sharedStrings.xml", "<sst/>")
                book.writestr("xl/worksheets/sheet3.xml",
                              f'<x><row r="2"><c r="D2"><f>{formula}</f><v>{value}</v></c>'
                              '<c r="AD2"><f>1+2</f><v>3</v></c></row></x>')
            return a.worksheet(data.getvalue(), 3, "ADE")
        self.assertEqual(read("4/2", 2)[2], {"D": "2", "literalRatio": True})
        for expr, v in [("4/2", 3), ("4/0", 0), ("2+2", 4), ("A1/B1", 2)]:
            with self.assertRaises(ValueError):
                read(expr, v)

    def test_aggregate_reconciliation(self):
        report = json.loads(Path("benchmarks/bbb-atlas.json").read_text())
        self.assertEqual(report["primary"], "0.24")
        self.assertEqual(report["admittedForTraining"] + report["admittedForIndependentValidation"], 0)
        self.assertEqual(report["sources"], sha256(a.SOURCES.read_bytes()).hexdigest())
        self.assertEqual(report["ledger"], json.loads(a.LEDGER.read_text())["ledger"])
        self.assertEqual(report["legacyInputs"], {k: json.loads(a.PINNED.read_text())[k]["sha256"]
                                                  for k in a.LEGACY})
        self.assertEqual(set(json.loads(a.SOURCES.read_text())["files"]), a.FILES)
        for r in report["membrane"].values():
            self.assertEqual(sum(r["rawRelation"].values()), r["rows"])
            self.assertEqual(sum(r["categories"].values()), r["rows"])
            self.assertEqual(r["thresholdMismatches"], 0)
        self.assertEqual(report["brainLipidReviewOnly"]["uniqueGraphs"], 1040)
        self.assertEqual(sum(report["brainLipidReviewOnly"]["firstDisposition"].values()), 1040)
        self.assertEqual(report["sameProgramOverlap"]["shared"], 6)
        sr = report["brainLipidReviewOnly"]["structureReview"]
        self.assertEqual(sum(sr["screen"].values()), 1001)
        self.assertEqual(sr["screen"]["screened"], sr["passedGraphs"]["graphs"])
        self.assertEqual(sr["passedGraphs"]["families"], 455)
        self.assertEqual(report["friden"]["numericPairs"], 41)
        self.assertEqual(sum(report["friden"]["smallerReportedN"].values()), 41)
        self.assertEqual(report["friden"]["morales"]["unbound"], {"exact": 23})
        self.assertEqual(report["ratGenotypes"]["comparisons"]["WT"], 28)
        self.assertEqual(report["ratGenotypes"]["comparisons"]["KO"], 0)
        self.assertEqual(report["ratGenotypes"]["strictIdentityComparisons"], {"WT": 10})
        self.assertEqual(report["ratGenotypes"]["admitted"], 0)
        self.assertEqual(report["chembl"]["Rattus norvegicus unbound"]["multiDocumentGraphs"], 17)
        for k, counts in report["sharedGraphs"].items():
            self.assertTrue(all(k < other and value >= 0 for other, value in counts.items()))


if __name__ == "__main__":
    unittest.main()
