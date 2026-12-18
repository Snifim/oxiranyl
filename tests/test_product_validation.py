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
