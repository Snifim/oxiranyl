"""Offline synthetic and aggregate controls. No RDKit, datasets or network required."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks import exposure_papers as paper


def example():
    row = dict(document="doc", compound="cmp", source="1", record="2", doi="paper",
               pubmed="3", species="mouse", strain="x", disposition="withhold",
               method_screen="samePointConditions")
    record = dict(document_chembl_id="doc", molecule_chembl_id="cmp", src_id=1,
                  record_id=2, compound_key="(+)-mock")
    activities = {}
    for i, role in enumerate(("total", "unbound"), 4):
        activities[i] = dict(activity=i, record=2, document="doc", source=1, doi="paper",
                             pubmed=3, species="mouse", strain="x", molecule="cmp",
                             endpoint=role, assay=f"test{i}", qualifier="=", units=None,
                             status="screened", identityReview="screened", training=False,
                             structure="test", value="0.40")
        for name, value in dict(dose_mg_kg="2.5", route="iv", minutes="5", time_type="point",
                                assay=f"test{i}", activity=str(i)).items():
            row[role + "_" + name] = value
    return row, record, activities


class Tables(unittest.TestCase):
    def test_rounding_preserves_precision_and_direction(self):
        self.assertEqual(paper.agreement("0.400", "0.4"), "exact")
        self.assertEqual(paper.agreement("0.355", "0.36"), "rounded")
        self.assertEqual(paper.agreement("0.355", "0.35"), "different")
        self.assertEqual(paper.agreement("0.36", "0.355"), "different")
        self.assertEqual(paper.agreement(None, "0.355"), "unresolved")
        self.assertEqual(paper.pair_status("rounded", "unresolved"), "unresolved")
        with self.assertRaises(ValueError):
            paper.pair_status("exact", "typo")
        for bad in ("NaN", 4, "0", "<0.2", "-1", "1e-7", True):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                paper.bounds(bad)

    def test_precision_intervals(self):
        self.assertEqual(paper.bounds("0.80"), (Fraction(795, 1000), Fraction(805, 1000)))
        self.assertTrue(paper.overlap(paper.bounds("0.81"), paper.bounds("0.80")))
        self.assertFalse(paper.overlap(paper.bounds("0.82"), paper.bounds("0.80")))
        self.assertTrue(paper.overlap(paper.bounds("0.82"), paper.bounds("0.8")))
        lo, hi = paper.quotient("2", "5", "3")
        self.assertEqual((lo, hi), (Fraction(15, 22), Fraction(35, 18)))

    def test_arithmetic_strata(self):
        result = paper.arithmetic("b", ["0.50", "2.00", "50.0", "50.0", "0.30", "0.60"])
        self.assertEqual(result, dict(sameSpeciesBinding=False, reportedFreeConcentrations=True,
                                      jointMouseTable=False))
        values = ["1.00", "0.50", "20.0", "10.0", "0.20", "0.10", "100", "100"]
        mixed = paper.arithmetic("e", values)
        self.assertNotIn("sameSpeciesBinding", mixed)
        self.assertTrue(all(mixed.values()))
        self.assertEqual(paper.arithmetic("c", ["0.10", None]), {})
        for bad in (["1", "2", "1.01", "1"], ["1", "2"], ["1", None, "1", "1"]):
            with self.assertRaises(ValueError):
                paper.arithmetic("d", bad)

    def test_rejects_duplicate_fields_and_incomplete_crosswalk(self):
        _, record, _ = example()
        meta = dict(total_count=1, offset=0, next=None, previous=None)
        data = dict(page_meta=meta, compound_records=[record])
        self.assertEqual(paper.record_index(json.dumps(data), "doc"), {2: record})
        for corrupt in (json.dumps(data).replace('"src_id": 1', '"src_id": 2, "src_id": 1'),
                        json.dumps(dict(data, page_meta=dict(meta, next="more"))),
                        json.dumps(dict(data, page_meta=dict(meta, total_count=2),
                                        compound_records=[record, record]))):
            with self.assertRaises(ValueError):
                paper.record_index(corrupt, "doc")

    def test_identity_block_scope(self):
        a = ["", "Compound,VU Numbers,SMILES"] + [f"{i},VU{i},test" for i in range(36)]
        c = ",".join(["Compound", "", "SMILE"] + [""] * 5 + ["[Brain]/[Plasma]"]
                     + [""] * 5 + ["Kpuu"])
        def parse(block):
            blobs = {"a-ident.csv": "\n".join(block + [",,", "1,other,table"]).encode(),
                     "c-ident.csv": (c + "\n1,x,test\n2,x,test\n2,x,test\n").encode()}
            return paper.supplements(blobs, {"c": {"1": []}})
        self.assertEqual(len(parse(a)["a"]), 36)
        for bad in ("1,broken,test", "1,VU1,test"):
            with self.assertRaises(ValueError):
                parse(a[:-1] + [bad])

    def test_swaps_and_incomplete_identity(self):
        row, rec, activities = example()
        self.assertEqual(paper.match(row, rec, activities)[0]["activity"], 4)
        for change in (dict(total_activity="5", unbound_activity="4"),
                       dict(strain="other"), dict(compound="other"), dict(source="2")):
            with self.assertRaises(ValueError):
                paper.match(dict(row, **change), rec, activities)
        for change in (dict(qualifier="<"), dict(units="nM"), dict(training=True),
                       dict(structure=None), dict(structure="  ")):
            with self.assertRaises(ValueError):
                paper.match(row, rec, {i: dict(r, **change) for i, r in activities.items()})

    def test_no_substitution_by_magnitude_or_time(self):
        row, rec, activities = example()
        pair = paper.match(row, rec, activities)
        data = {"e": {"(+)-mock": ["0.40", "0.40", "1", "1", "1", "1", "1", "1"]}}
        for change in (dict(unbound_time_type="window"), dict(total_minutes="6"),
                       dict(total_route="po"), dict(unbound_dose_mg_kg="25")):
            with self.assertRaises(ValueError):
                paper.examine("e", dict(row, **change), rec, pair, data, {}, None)
        with self.assertRaises(KeyError):
            paper.examine("e", row, dict(rec, compound_key="(-)-mock"), pair, data, {}, None)
        result = paper.examine("e", row, rec, pair, data, {}, None)
        self.assertEqual((result["pair"], result["disposition"]), ("exact", "withhold"))
        self.assertNotIn("label", json.dumps(paper.summarize([result])))

    def test_transcription_drift(self):
        input_bytes = b'{"test":["0.90"]}'
        expected = sha256(input_bytes).hexdigest()
        self.assertEqual(paper.transcription(input_bytes + b" \n", expected)["test"], ["0.90"])
        for changed in (b'{"test":["0.9"]}', b'{"test":[],"test":["0.90"]}'):
            with self.assertRaises(ValueError):
                paper.transcription(changed, expected)

    def test_fails_before_publication(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(paper, "audit") as audit:
            dest = Path(tmp) / "output"
            audit.side_effect = ValueError("identity mismatch")
            with self.assertRaises(ValueError):
                paper.main(None, None, None, dest)
            self.assertEqual(list(Path(tmp).iterdir()), [])
            dest.mkdir()
            with self.assertRaises(ValueError):
                paper.main(None, None, None, dest)
            self.assertEqual(audit.call_count, 1)

    def test_published_accounting(self):
        root = paper.ROOT
        paper.pinned(root / "docs/roadmap-exposure-papers.md", paper.SPEC)
        sources = json.loads(paper.pinned(root / "benchmarks/exposure-paper-sources.json", paper.SOURCES))
        report = json.loads((root / "benchmarks/exposure-papers-0103.json").read_bytes())
        self.assertEqual(len(sources["files"]), 17)
        self.assertFalse(report["independentValidation"])
        self.assertEqual(report["trainingAdmissions"], 0)
        for key in ("sources", "ledger", "queue", "plan", "transcription"):
            field = {"transcription": "TABLES", "plan": "SPEC"}.get(key, key.upper())
            self.assertEqual(report[key], getattr(paper, field))
        overall = report["aggregate"]
        self.assertEqual(overall["pair"], {"exact": 17, "rounded": 1, "unresolved": 1})
        self.assertEqual(overall["disposition"], {"withhold": 19})
        self.assertEqual(overall["structure"], {"match": 10, "unavailable": 9})
        self.assertEqual(set(report["papers"]), set(paper.GROUPS))
        for k, count in paper.GROUPS.items():
            section = report["papers"][k]
            self.assertEqual(section["groups"], count)
            for field in ("doi", "document"):
                self.assertEqual(section[field], sources["papers"][k][field])
            for field in ("pair", "total", "unbound", "structure", "disposition", "context"):
                self.assertEqual(sum(section[field].values()), count)
        for name, counts in overall["arithmetic"].items():
            self.assertEqual(counts["compatible"] + counts["disjoint"], counts["examined"])
            for key in counts:
                self.assertEqual(counts[key], sum(p["arithmetic"].get(name, {}).get(key, 0)
                                                  for p in report["papers"].values()))
        self.assertEqual(overall["arithmetic"]["sameSpeciesBinding"]["examined"], 13)
        mouse = report["papers"]["b"]["arithmetic"]
        self.assertEqual(mouse["jointMouseTable"]["compatible"], 2)
        self.assertEqual(mouse["reportedFreeConcentrations"]["compatible"], 5)
        self.assertNotIn("sameSpeciesBinding", report["papers"]["e"]["arithmetic"])


if __name__ == "__main__":
    unittest.main()
