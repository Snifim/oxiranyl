"""Opt-in public 1IEP and synthetic controls. Requires explicit approval, no network."""
import base64
import json
import math
from pathlib import Path
import unittest

import numpy as np

from chemflow.dynamics import abl, refinement
from chemflow.dynamics.analysis import geometry
from chemflow.dynamics.complexes import pair_terms


def read(name):
    return json.loads(Path("native/data",name+".json").read_text())


def mapping(run=1,rank=1):
    model=read("abl")
    labels=read("labels")["1iep"]
    saved=read("docking")["results"]
    rows=[]
    for atoms,j in zip(model["rows"],labels["indices"],strict=True):
        layout=labels["layouts"][j]
        for i,symbol in enumerate(atoms[2]):
            rows.append(dict(id=f"A:{atoms[1]}:{layout[i+1]}",element=symbol,ligand=False,
                             residue=layout[0],xyz=[.001*k for k in atoms[3+i*3:6+i*3]]))
    xyz=saved["runs"][run-1]["poses"][rank-1]["xyz"]
    for i,symbol in enumerate(saved["atoms"]):
        rows.append(dict(id=f"Lig:1:{symbol}{i+1}",element=symbol,ligand=True,residue="LIG",xyz=xyz[i]))
    return dict(op="open",kind="abl",v=1,seq=1,sid="local",run=run,rank=rank,confirmed=True,
                mapping=rows,source=labels["archive"])


class ABL(unittest.TestCase):
    def test_all_saved_poses(self):
        data=abl.load()
        self.assertEqual(len(data["poses"]),26)
        # Build the system once, then check all other pose coordinates against
        # the same pinned map and bonded graph without starting a calculation.
        doc,(_,info)=abl.open_abl(mapping())
        g=doc["topology"]
        self.assertEqual(g["split"],4411)
        self.assertAlmostEqual(sum(info["partialCharges_e"][4411:]),1.,places=6)
        self.assertEqual(g["atoms"][-70]["id"],"A:498:OXT")
        self.assertTrue(g["atoms"][-70]["modeled"])
        self.assertEqual(g["atoms"][4411+34]["id"],"Lig:1:N35")
        self.assertIn(4411+34,g["additionalAcceptors"])
        self.assertNotIn(4411+16,g["additionalAcceptors"])
        for p in data["poses"]:
            entry=mapping(p["run"],p["rank"])
            np.testing.assert_allclose(p["xyz"][:37],[a["xyz"] for a in entry["mapping"][-37:]],atol=.00001)
            for a,b,_ in g["bonds"]:
                if a>=4411:
                    self.assertTrue(.4<math.dist(p["xyz"][a-4411],p["xyz"][b-4411])<3)

    def test_mismatches_stop(self):
        for base in (dict(rank=100),dict(run=0),dict(confirmed=False)):
            self.assertRaises(ValueError,abl.open_abl,dict(mapping(),**base))
        job=mapping()
        job["mapping"][-1]["xyz"][1]+=.25
        self.assertRaisesRegex(ValueError,"coordinates",abl.open_abl,job)
        job=mapping()
        job["mapping"][0]["element"]="O"
        self.assertRaisesRegex(ValueError,"identity",abl.open_abl,job)

    def test_explicit_hydrogen_switch(self):
        # A nitrogen only qualifies with the curated acceptor designation.
        atoms=[["A:1:N","N","A:1"],["A:1:H","H","A:1"],["L:1:N","N","L:1"]]
        x=np.array([[[0.,0.,0.],[1.,0.,0.],p] for p in ([3.,0.,0.],[1.,2.2,0.],[3.,0.,0.])])
        self.assertFalse(geometry(x,atoms,[[0,1]],[2])[1])
        hits=geometry(x,atoms,[[0,1]],[2],include_frames=True,acceptor_indices=[2])[1]
        self.assertEqual(hits[0]["activeFrames"],[0,2])

    def test_release_dynamics_and_archive(self):
        session=refinement.Session()
        doc=session.accept(mapping())
        n=doc["topology"]["split"]
        req=dict(v=1,sid="local",confirmed=True,mode="pocket",mobile=[],revision=doc["revision"],
                 ids=list(range(n,len(doc["xyz"]))),k=0,delta=[0.,0.,0.])
        start=session.accept(dict(req,op="minimize",seq=2,base=doc["original"]))
        self.assertTrue(start["converged"])
        self.assertLess(start["total"],start["initial"])
        md=dict(req,op="md",seq=3,base=start["frame"],steps=100,temperature=298,seed=42)
        result=session.accept(md)
        self.assertEqual(result["steps"],100)
        self.assertEqual(result["events"][-1]["simulationStep"],100)
        self.assertEqual(result["samples"][-1]["step"],100)
        samples=np.stack([np.frombuffer(base64.b64decode(f["positions"]),dtype="<f4").reshape(-1,3)
                          for f in result["samples"]])
        self.assertAlmostEqual(result["trace"][0],start["total"],delta=.05)
        self.assertTrue(np.any(samples[0,n:]!=samples[-1,n:]))
        self.assertTrue(np.any(samples[0,:n]!=samples[-1,:n]))
        stats=result["statistics"]
        self.assertEqual(sum(stats["potential"]["counts"]),len(samples))
        self.assertAlmostEqual(stats["potential"]["mean"],np.mean(result["trace"]))
        self.assertAlmostEqual(stats["potential"]["sd"],np.std(result["trace"]))
        self.assertEqual(stats["ligandRMSD"][0],0.)
        self.assertEqual(len(stats["atomicRMSF"]),4480)
        self.assertGreater(stats["atomicRMSF"][n],0.)
        for i in [0,-1]:
            terms=pair_terms(session.engine.ctx,doc,samples[i].astype(float))
            np.testing.assert_allclose(stats["pairSeries"]["A:318"][i],terms["A:318"],rtol=1e-6)
        self.assertTrue(result["occupancy"]["hydrogen"])
        for row in result["occupancy"]["hydrogen"]:
            on=np.zeros(len(samples),dtype=int)
            on[row["activeFrames"]]=1
            self.assertEqual(int(on.sum()),row["count"])
            self.assertEqual((np.diff(on)>0).sum(),row["entries"])
            self.assertEqual((np.diff(on)<0).sum(),row["exits"])
        replicate=session.accept(dict(md,seq=4,seed=43))
        self.assertNotEqual(replicate["frame"],result["frame"])
        # Exercise older checkpoints which contained null viewer keys.
        record=dict(schema="oxiranyl-branches/1",kind="amber",document=dict(doc,replay=None,branches=None),
                    revision=doc["revision"],original=doc["original"],selected=3,
                    nodes=[dict(parent=p,result=r) for p,r in [(0,start),(1,result),(1,replicate)]],exportedBy={})
        saved=json.dumps(record,separators=(",",":"))
        self.assertLess(len(saved),15500000)
        session=refinement.Session()
        reply=session.accept(dict(op="replay",v=1,sid="local",seq=1,record=json.loads(saved)))
        self.assertEqual(reply["branches"][-1]["result"]["frame"],replicate["frame"])
        self.assertIsNone(session.engine)
        result["statistics"]["atomicRMSF"][1]+=1.
        self.assertRaisesRegex(ValueError,"Changed checkpoint",refinement.Session().accept,
                              dict(op="replay",v=1,sid="local",seq=1,record=record))


if __name__=="__main__":
    unittest.main(verbosity=2)
