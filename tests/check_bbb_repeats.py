"""Offline, invented provenance records and a pinned aggregate. No inference."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks import bbb_repeats as repeats
from benchmarks import endpoint_intake as intake


def citation(n, author, review=False):
    return dict(source="MED", pmid=str(n), id=str(n), doi=f"10.000/{n}",
                pubTypeList={"pubType": ["Review" if review else "Journal Article"]},
                authorList={"author": [{"fullName": author}]})


def metadata():
    return dict(hitCount=3, resultList={"result": [
        citation(1, "Investigator A"), citation(2, "Investigator B"),
        citation(3, "investigator  A", review=True)]})


def record(n, value, aid="mock"):
    return dict(pubmed=n, document=str(n), doi=f"10.000/{n}", assay=aid, value=str(value))


class Repeats(unittest.TestCase):
    def test_paper_pairs_ignore_extra_observations(self):
        group = [record(1, 2), record(2, 3), record(2, 2), record(3, 5)]
        audit = repeats.summarize([group], metadata())
        self.assertEqual(audit, repeats.summarize([list(reversed(group))], metadata()))
        self.assertEqual(audit["graphComparisons"], 3)
        self.assertEqual(audit["firstFlag"], dict(primaryReviewNeeded=1, review=2))
        self.assertEqual(audit["overlappingFlags"]["sharedAuthor"], 1)
        self.assertEqual(audit["overlappingFlags"]["sharedReportedValue"], 1)
        self.assertEqual(audit["overlappingFlags"]["multipleRows"], 2)
        group[0]["assay"] = repeats.HOLD
        self.assertEqual(repeats.summarize([group], metadata())["firstFlag"], dict(heldAssay=1, review=2))

    def test_flags_do_not_split_a_publication_pair(self):
        meta = metadata()
        meta["resultList"]["result"].pop()
        meta["hitCount"] = 2
        rows = [[record(1, 1), record(2, 2)], [record(1, 2, repeats.HOLD), record(2, 2)]]
        d = repeats.summarize(rows, meta)
        self.assertEqual((d["publicationPairs"], d["graphComparisons"]), (1, 2))
        self.assertEqual(d["firstFlag"], dict(heldAssay=1, primaryReviewNeeded=1))
        for bad in ("-1", "NaN", "Infinity"):
            with self.assertRaisesRegex(ValueError, "measurement"):
                repeats.summarize([[record(1, bad), record(2, 1)]], meta)
        for row in rows:
            row[1]["doi"] = row[0]["doi"]
        meta["resultList"]["result"][1]["doi"] = rows[0][0]["doi"]
        with self.assertRaisesRegex(ValueError, "shared DOI"):
            repeats.summarize(rows, meta)

    def test_publication_mismatch(self):
        for field, value in [("doi", "wrong"), ("pmid", "2"), ("source", "OTHER"), ("id", "3")]:
            meta = metadata()
            meta["resultList"]["result"][0][field] = value
            with self.assertRaises(ValueError):
                repeats.summarize([[record(n, n) for n in range(1, 4)]], meta)
        with self.assertRaises(ValueError):
            repeats.summarize([[record(n, n) for n in range(1, 4)]], dict(metadata(), hitCount=4))

    def test_archived_counts(self):
        d = json.loads(Path("benchmarks/bbb-rat-repeats.json").read_text())
        self.assertEqual(d["metadataDigest"], repeats.PAPERS)
        self.assertEqual(d["ledger"], json.loads(repeats.LEDGER.read_text())["ledger"])
        self.assertEqual([d[k] for k in ("graphs", "documents", "publicationPairs", "graphComparisons")],
                         [17, 19, 18, 23])
        self.assertEqual(d["activityRecords"], 40)
        self.assertEqual(len({tuple(sorted(p["pmid"])) for p in d["pairs"]}), 18)
        self.assertEqual(len({k for p in d["pairs"] for k in p["pmid"]}), 19)
        self.assertEqual(d["overlappingFlags"], dict(review=10, heldAssay=7, sharedAuthor=7,
                                                       multipleRows=4, sharedReportedValue=5))
        self.assertEqual(d["firstFlag"], dict(review=10, heldAssay=6, sharedAuthor=6, primaryReviewNeeded=1))
        for status, n in d["firstFlag"].items():
            self.assertEqual(sum(p["graphs"] for p in d["pairs"] if p["firstFlag"] == status), n)
        self.assertEqual(d["admitted"], 0)
        self.assertEqual(d["independentReplicationVerified"], 0)
        self.assertEqual(sum(x["graphs"] for x in d["pairs"]), 23)
        self.assertEqual(sum(x["sharedReportedValue"] for x in d["pairs"]), 5)
        self.assertEqual([x["pmid"] for x in d["pairs"] if x["firstFlag"] == "primaryReviewNeeded"],
                         [["19764786", "31732255"]])

    def test_qualifiers_and_column_mapping(self):
        for v in ["N/A", "n/a", " N/a "]:
            self.assertFalse(repeats.reported_cv(v))
        for bad in ["", "NO", "NaN", "-1", "Infinity", "<0.1"]:
            with self.assertRaises(ValueError):
                repeats.reported_cv(bad)
        smi = [["Compounds", "SMILES Code"]] + [[str(i), "x"] for i in range(1, 57)]
        frac = [["Compounds", "%CV Plasma fu", "%CV Brain fu"]]
        conc = [["Compounds", "% CV Brain Concentration", "% CV Plasma Concentration"]]
        for k in range(1, 57):
            frac.append([str(k), "12", "n/a" if k == 3 else "0"])
            conc.insert(1, [str(k), "N/A" if k == 4 else "5", "1"])
        idx, fields = repeats.cv_index(smi, frac, conc)
        self.assertEqual(idx.keys() - fields["brainFraction"], {"3"})
        self.assertEqual(idx.keys() - fields["brainConcentration"], {"4"})
        self.assertEqual(len(set.intersection(*fields.values())), 54)
        with self.assertRaisesRegex(ValueError, "index"):
            repeats.cv_index(smi, frac, conc[:-1] + [conc[1]])
        conc[0][1] = conc[0][2]
        with self.assertRaisesRegex(ValueError, "header"):
            repeats.cv_index(smi, frac, conc)

    def test_public_supplement_summary(self):
        d = json.loads(Path("benchmarks/bbb-rat-repeats.json").read_text())["orozco"]
        self.assertEqual(d["sha256"], repeats.OROZCO)
        self.assertEqual(d["numericalCVs"], dict(brainConcentration=36, brainFraction=53,
                                                  plasmaConcentration=56, plasmaFraction=56))
        self.assertEqual([d[k] for k in ("reportedCompounds", "databasePointValues", "exactGraphs",
                                         "allFourCVs", "exactGraphsWithAllFourCVs",
                                         "missingBrainConcentrationCVs", "matchedMissingBrainConcentrationCVs")],
                         [56, 56, 52, 35, 33, 20, 18])
        self.assertEqual(d["comparisonIndex"], 55)
        self.assertIs(d["comparisonHasBrainConcentrationCV"], False)
        for field, v in (("assay", "CHEMBL4376721"), ("pmid", 31732255),
                         ("study", "doi:10.1016/j.ejmech.2019.111813")):
            rows = intake.invented("unbound")
            rows[0][field] = v
            self.assertEqual(intake.partition(rows)[1], {"quantificationReview": 1})

    def test_source_flags_precede_selection(self):
        for changes in [dict(assay=" ChEmBL4823491 "), dict(document="CHEMBL4823245"),
                        dict(study="https://doi.org/10.1021/acs.jmedchem.0c02011.s002"),
                        dict(pubmed=33619967), dict(assay="CHEMBL:4823491", genotype="WT")]:
            for i in (0, 4, 8):
                rows = intake.invented("unbound")
                rows[i].update(changes)
                parts, excluded, _ = intake.partition(iter(rows))
                self.assertEqual(excluded, {"genotypeReview": 1})
                self.assertFalse(any(rows[i] in rr for rr in parts.values()))
        rows = intake.invented("PAMPA")
        for row in rows:
            row.update(assay=repeats.HOLD)
        with self.assertRaisesRegex(ValueError, "No eligible"):
            intake.partition(rows)

    def test_membrane_and_protocol(self):
        for identifier in ("AID:1845228", "AID 1508612", "https://pubchem.ncbi.nlm.nih.gov/bioassay/1845228"):
            rows = intake.invented("PAMPA")
            rows[0].update(assay=identifier, membrane="brain-lipid")
            self.assertEqual(intake.partition(rows)[1], dict(membraneReview=1))
        for field, value in (("pmid", 38108064), ("pubmed", "40032960"), ("aid", 1508612),
                             ("doi", "10.3389/fphar.2023.1291246")):
            rows = intake.invented("PAMPA")
            rows[0][field] = value
            self.assertEqual(intake.partition(rows)[1], dict(membraneReview=1))
        for key, value in (("membrane", "GI"), ("membrane", "generic"), ("protocol", "different"),
                           ("assay", "NA"), ("assay", "CHEMBLoops"), ("sampleSet", None)):
            rows = intake.invented("PAMPA")
            rows[0][key] = value
            with self.assertRaises(ValueError):
                intake.partition(rows)
        for field in ("dose", "strain", "genotype", "method"):
            rows = intake.invented("unbound")
            rows[1][field] = "other"
            with self.assertRaises(ValueError):
                intake.partition(rows)

    def test_linkage_precedes_holds(self):
        rows = intake.invented("unbound")
        self.assertEqual(intake.partition(rows), intake.partition(iter(rows)))
        for key, first, last in (("experiment", "DOI:10.999/EX", "https://doi.org/10.999/ex"),
                                 ("assay", "AID 123", "https://pubchem.ncbi.nlm.nih.gov/bioassay/123/"),
                                 ("assay", "CHEMBL123", "chembl:123")):
            cases = intake.invented("unbound")
            cases[0][key], cases[-1][key] = first, last
            with self.assertRaisesRegex(ValueError, "cross partitions"):
                intake.partition(cases)
        for key in intake.ORIGINS:
            bridge = dict(rows[8], id="bridge", split="excluded", **{key: rows[0][key]})
            with self.assertRaisesRegex(ValueError, "cross partitions"):
                intake.partition(rows + [bridge])
        rows[1].update(assay=repeats.HOLD, experiment=rows[8]["experiment"], sampleSet=rows[0]["sampleSet"])
        with self.assertRaisesRegex(ValueError, "cross partitions"):
            intake.partition(reversed(rows))


if __name__ == "__main__":
    unittest.main()
