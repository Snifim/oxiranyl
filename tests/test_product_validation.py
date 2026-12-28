"""Pure arithmetic controls, no chemistry runtime."""
import copy
import json
from pathlib import Path
import unittest

from benchmarks.pose_audit import panel

ROOT=Path(__file__).resolve().parents[1]

class TestPanel(unittest.TestCase):
    def setUp(self):
        folder=ROOT/'examples/validation'
        self.plan=json.loads((folder/'plan.json').read_bytes())
        self.pred=json.loads((folder/'ranked.json').read_bytes())
        self.case=self.plan['cases'][0]
        self.plan['rescore']=dict(method="synthetic",version="1",units="points",order="lower")
        for poses in self.pred["Synthetic A"].values():
            for row in poses:
                row["alternateScore"]=-row["rank"]

    def test_frozen_coordinates_and_missing_run(self):
        before=copy.deepcopy(self.pred)
        report=panel(self.plan,self.pred)
        self.assertEqual(self.pred,before)
        self.assertEqual(report["cases"][0]["outcomes"], dict(first=1,anyRank=2,
            lowerOnly=1,noReturnedPass=0,missing=1,planned=3,rescoredFirst=2,ties=0))
        self.pred["Synthetic A"]["2"][1]["alternateScore"]=-1
        o=panel(self.plan,self.pred)["cases"][0]["outcomes"]
        self.assertEqual((o["ties"],o["rescoredFirst"]),(1,1))
        del self.pred["Synthetic A"]["2"][1]["alternateScore"]
        with self.assertRaises(ValueError):
            panel(self.plan,self.pred)

    def test_held_reference_and_anchor(self):
        self.plan['chemistry']='covalent'
        self.case.update(topologyReviewed=True,fixed=[0])
        self.case["product"]=dict(state="fixed-product",anchors=["a"],
            **dict.fromkeys(("topology","parameters","density","atomMap","independentReview"),"a"*64))
        for group in self.pred["Synthetic A"].values():
            for p in group:
                p.update(linkage=True,productTopology="a"*64)
                p["xyz"][0]=[0,0,0]
        r=panel(self.plan,self.pred)["cases"][0]
        self.assertTrue(r["evidenceDeclared"])
        self.assertEqual(r["evaluatedAtoms"],1)
        self.assertIsNone(r["runs"][0]["leader"]["errors"][0])
        for k,v in (("family","CP-17"),("family","8P0T"),("family","X5C"),("fixed",[])):
            with self.subTest(k=k,v=v), self.assertRaises(ValueError):
                panel(dict(self.plan,cases=[dict(self.case,**{k:v})]), self.pred)
        self.pred["Synthetic A"]["1"][0]["xyz"][0][0]=.01
        with self.assertRaisesRegex(ValueError,'anchor moved'):
            panel(self.plan,self.pred)
        del self.case["product"]["parameters"]
        with self.assertRaisesRegex(ValueError,'evidence hash'):
            panel(self.plan,self.pred)

    def test_held_parser_reference(self):
        for key in ("family","frame","pdb","accession","source"):
            with self.assertRaisesRegex(ValueError,"9SDR"):
                panel(dict(self.plan,cases=[dict(self.case,**{key:"pdb:9sdr"})]),self.pred)

    def test_chemistry_hold_has_no_override(self):
        evidence=json.loads((ROOT/"benchmarks/cp17-identity.json").read_text())
        self.assertFalse(evidence["searchAllowed"])
        self.assertFalse(evidence["promotion"])
        self.assertEqual(len(evidence["assemblyCopies"]),4)
        self.assertEqual(evidence["element"],"C")
        self.assertEqual(set(evidence["C46"]),{"C45","H40","H41","H42"})
        self.assertEqual(evidence["observed"],dict(C=45,N=6,O=6))
        self.assertEqual(evidence["expected"],dict(C=44,N=6,O=7))

    def test_rerank_fixture(self):
        from benchmarks.pose_audit import evaluate
        f=ROOT/'examples/validation'
        data=evaluate((f/'rerank.json').read_bytes(),(f/'rerank.sha256').read_text().strip(),
                      (f/'rerank-poses.json').read_bytes())
        row=data["cases"][0]["outcomes"]
        self.assertEqual((row['first'],row['rescoredFirst'],row['anyRank'],row['missing']),(1,2,2,1))

class PairedRecovery(unittest.TestCase):
    def setUp(self):
        folder=ROOT/"examples/validation"
        self.plan=json.loads((folder/"rerank.json").read_text())
        self.pool=json.loads((folder/"rerank-poses.json").read_text())

    def test_ambiguous_identifiers(self):
        del self.plan["poolSHA256"]
        for key in ("settings","engine"):
            with self.assertRaises(ValueError):
                panel(dict(self.plan,**{key:" "}),self.pool)
        for k,v in [("atoms",["a"," b"]),("frame"," "),("contacts",[" "])]:
            case=dict(self.plan["cases"][0],**{k:v})
            with self.assertRaises(ValueError):
                panel(dict(self.plan,cases=[case]),{})
        seed=self.pool["Synthetic A"]["2"]
        seed[0]["id"]="p"
        for other in (None," p","p"):
            seed[1]["id"]=other
            with self.assertRaisesRegex(ValueError,"pose identities"):
                panel(self.plan,self.pool)
        seed[1]["id"]="q"
        run=panel(self.plan,self.pool)["cases"][0]["runs"][1]
        self.assertEqual((run["leader"]["poseID"],run["alternate"]["poseID"]),("p","q"))

    def test_pool_identity_and_scoring_failure(self):
        d=panel(self.plan,self.pool)
        m=d["comparison"]
        self.assertEqual((d["recovered"],d["sampledRecovered"],m["gained"],m["lost"],d["missingRuns"]),(0,1,1,0,1))
        self.assertTrue(d["poolMatched"])
        seed=self.pool["Synthetic A"]["2"]
        seed[1].pop("alternateScore")
        seed[1]["alternateFailure"]="timeout"
        d=panel(self.plan,self.pool)
        self.assertEqual((d["comparison"]["alternateRecovered"],d["comparison"]["scoringFailures"],d["sampledRecovered"]),(0,1,1))
        self.assertIsNone(d["cases"][0]["runs"][1]["rescoredRank"])
        for key,value in (("alternateScore",2),("alternateFailure","other"),("xyz",[[1,1,1],[2,2,2]])):
            changed=copy.deepcopy(self.pool)
            changed["Synthetic A"]["2"][1][key]=value
            with self.assertRaises(ValueError):
                panel(self.plan,changed)
        seed.pop()
        with self.assertRaisesRegex(ValueError,"pose pool"):
            panel(self.plan,self.pool)

    def test_missing_and_overlap(self):
        del self.plan["poolSHA256"]
        d=panel(self.plan,{})
        self.assertEqual((d["missingRuns"],d["comparison"]["neither"]),(3,1))
        self.assertFalse(d["poolMatched"])
        self.plan["development"]["family"]=[" example "]
        with self.assertRaises(ValueError):
            panel(self.plan,{})

    def test_cluster_preserving_difference(self):
        from benchmarks.pose_audit import comparison
        rows=[dict(family=str(i),passed=True,alternatePass=False,runs=[]) for i in range(10)]
        self.assertEqual(comparison(rows)["familyDelta95"],[-1,-1])
        self.assertIsNone(comparison(rows[:-1])["familyDelta95"])
        rows.extend([dict(rows[0],alternatePass=True,passed=False)]*10)
        d=comparison(rows)
        self.assertEqual((d["families"],d["gained"],d["lost"],d["delta"]),(10,10,10,0))
        self.assertEqual(d,comparison(rows[::-1]))
