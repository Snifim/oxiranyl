"""Opt-in offline 0.24 checks. No docking, dynamics, fitting or dataset evaluation."""
import json
import unittest
from pathlib import Path

import numpy as np

from chemflow import local_bbb
from chemflow.dynamics import contact_detail as detail


class InteractionTests(unittest.TestCase):
    def test_boundaries_are_inclusive_and_similarity_takes_precedence(self):
        rules = json.loads(Path("benchmarks/mac-bbb-024.json").read_text())["rule"]
        call = lambda s, sim=1.: local_bbb.decision(s, sim, rules)[0]
        self.assertEqual(call(.45), "Likely BBB−")
        self.assertEqual(call(.45001), "Uncertain")
        self.assertEqual(call(.69999), "Uncertain")
        self.assertEqual(call(.70, rules["similarity"]), "Likely BBB+")
        self.assertEqual(call(1., rules["similarity"]-.001), "Uncertain")
        self.assertEqual(call(0., 0.), "Uncertain")
        with self.assertRaises(ValueError):
            call(float("nan"))

    def test_substitution_and_image_exclusion(self):
        initial = np.array([[0.,0.,0.],[1.,0.,0.],[3.,0.,0.]])
        moved = np.array([[0.,0.,0.],[0.,1.,0.],[4.,0.,0.]])
        frames = np.array([initial, moved, initial])
        for order, split, expected in [([0,1,2], 2, [3,3,4,4]), ([2,0,1], 1, [3,4,3,4])]:
            hits = detail.freeze([order.index(i) for i in range(3)],split,initial[order],
                                 frames[:,order],dict(image=[], jumps=[2]),0)
            self.assertEqual([v[0] for v in hits[1]],expected)
            self.assertEqual([v[3] for v in hits[1]],[True,False,False,False])
            self.assertIsNone(hits[2])
        self.assertIsNone(detail.geometry(initial[0],initial[0],initial[2]))

    def test_carbon_geometry_needs_explicit_h_and_angle(self):
        atoms = [dict(id="A:1:CB",element="C",residue="ALA"),
                 dict(id="A:1:HB",element="H"),dict(id="Lig:1:O1",element="O")]
        g = dict(atoms=atoms,split=2,bonds=[[0,1]])
        frames = np.array([[[0.,0.,0.],[h,0.,0.],[3.4,0.,0.]] for h in [1.,-1.,1.,1.]])
        row = dict(image=[2])
        q = dict(backbone=[], side=[0])
        detail.screens(q,g,frames,row)
        self.assertEqual(row["screens"]["mixed"],[True,True,None,True])
        self.assertEqual(row["screens"]["cho"],[True,False,None,True])
        self.assertEqual(row["changes"]["cho"],[1])
        g["bonds"] = []
        detail.screens(q,g,frames,row)
        self.assertNotIn("cho",row["screens"])
        self.assertNotIn("pi",row["screens"])

    def test_imatinib_map_preserves_physical_topology(self):
        from chemflow.dynamics import abl
        data = abl.load()
        graph = json.loads(Path("chemflow/imatinib-graph.json").read_text())
        pose = data["poses"][0]
        atoms = [dict(element=e, depositedName=name) for e,name in zip(graph["atoms"],data["ccdNames"],strict=True)]
        g = dict(example="1IEP",atoms=atoms,split=0,bonds=[b for b in data["orders"] if max(b[:2])<37],
                 poseEvidence=dict(score=pose["score"]),source=dict(packageSHA256=abl.RESOURCE,
                 cifSHA256=data["archive"],ligandSHA256=data["ligandSHA"],run=pose["run"],rank=pose["rank"]))
        before = json.dumps(g)
        result = {}
        detail.annotate(g,result)
        self.assertIn(1.5, result["displayOrders"])
        self.assertEqual(len(result["ligandLabels"]),37)
        self.assertEqual(json.dumps(g), before)
        g["atoms"][1]["depositedName"] = g["atoms"][0]["depositedName"]
        with self.assertRaises(ValueError):
            detail.annotate(g,{})


if __name__=="__main__":
    unittest.main()
