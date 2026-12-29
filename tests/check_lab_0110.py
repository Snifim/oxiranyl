"""Opt-in offline Mac controls. Only invented projects and committed aggregates."""
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the app interpreter with -I -B")
sys.path.insert(0, str(Path(sys.executable).resolve().parents[3] / "properties"))
if "--source" in sys.argv:
    sys.argv.remove("--source")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chemflow import campaign, projects, research


class Project(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.p = projects.dispatch(dict(op="practice", name="Invented"), self.root)["current"]
        self.ref = self.p["assays"][0]["id"]

    def compare(self, indices, with_reference=True):
        p = self.p
        ids = [p["states"][i]["id"] for i in indices]
        response = projects.dispatch(dict(op="series_report", project=p["id"], rev=p["rev"],
                                     states=ids, reference=self.ref if with_reference else ""), self.root)
        report = response["series"]
        self.assertEqual([row["state"] for row in report["states"]], ids)
        self.assertEqual(report["rev"], p["rev"])
        return report["contrast"]

    def test_order_and_scope(self):
        a = self.compare([0, 1])
        b = self.compare([1, 0])
        self.assertEqual(a["scope"], "compound")
        self.assertAlmostEqual(a["activity"]["delta"], math.log10(3))
        self.assertEqual(a["activity"]["delta"], -b["activity"]["delta"])
        self.assertEqual(a["activity"]["ids"], b["activity"]["ids"][::-1])
        self.assertTrue(a["descriptors"])
        for x, y in zip(a["descriptors"], b["descriptors"], strict=True):
            self.assertEqual(x["delta"], -y["delta"])
        self.assertIsNone(self.compare([0, 1], False)["activity"])
        self.assertIsNone(self.compare([0, 4])["activity"])
        self.assertRaises(ValueError, self.compare, [1, 2])

    def test_unselected_duplicate_before_censoring(self):
        p = self.p
        for assay in p["assays"]:
            assay["row"]["scope"] = "state"
        left, right, extra = p["states"][:3]
        extra["canonical"] = left["canonical"]
        graphs = {s["id"]: s["canonical"] for s in p["states"]}
        row = p["assays"][4]["row"]
        self.assertEqual(row["state"], extra["id"])
        row["qualifier"] = "<"

        def ordered():
            sar = research.series(p, self.ref, "clogp", "", graphs=graphs)
            pair = [dict(state=s["id"], assays=campaign.assays(p,s),
                         **{k:s[k] for k in ("canonical","compound","properties","warnings")})
                    for s in (left,right)]
            return [campaign.contrast(side, sar) for side in (pair, pair[::-1])]

        for blocked in ordered():
            self.assertIsNone(blocked["activity"])
            self.assertTrue(blocked["reasons"])
        row["assay"] = "Different protocol"
        a, b = ordered()
        self.assertAlmostEqual(a["activity"]["delta"], math.log10(3))
        self.assertEqual(b["activity"]["delta"], -a["activity"]["delta"])
        p["assays"][2]["row"]["qualifier"] = ">"
        self.assertIsNone(ordered()[0]["activity"])


class CommittedComparison(unittest.TestCase):
    def test_manifest_and_transitions(self):
        doc = json.loads(Path("benchmarks/paired-0110.json").read_bytes())
        for key, name in [("plan","docs/bbb-0110-plan.md"),("controls","benchmarks/representation-0103.json")]:
            self.assertEqual(doc[key], hashlib.sha256(Path(name).read_bytes()).hexdigest())
        self.assertFalse(doc["promoted"] or doc["independent"])
        self.assertEqual((doc["primary"],doc["groups"],doc["n"],doc["draws"]),("0.24",108,132,10000))
        self.assertFalse(doc["missingDirectionFolds"])
        cases = doc["comparisons"]
        self.assertEqual(set(cases), {"bits","raw","descriptors"})
        for entry in cases.values():
            self.assertEqual(entry["candidate"],cases["bits"]["candidate"])
            self.assertEqual(entry["rosterSHA256"],cases["bits"]["rosterSHA256"])
            for key, count, names in [("trueNegativeClass",18,("tn","fp")),
                                      ("truePositiveClass",114,("fn","tp"))]:
                matrix = entry[key]
                self.assertEqual(sum(map(sum,matrix)),count)
                for label, rows in [("baseline",matrix),("candidate",zip(*matrix,strict=True))]:
                    record = entry[label]
                    expected = [record[n] for n in names]
                    self.assertEqual(list(map(sum,rows)),expected+[count-sum(expected)])
        self.assertEqual(cases["bits"]["trueNegativeClass"][1],[0,2,3])
        self.assertEqual(cases["bits"]["candidate"]["fp"],3)
        self.assertIn("unproven FPR gain vs bits",doc["failed"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
