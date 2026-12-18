"""Explicit synthetic OpenMM checks only. Excluded from routine test discovery."""
from copy import deepcopy
import io
import json
import unittest
from unittest.mock import patch

import numpy as np

from chemflow.dynamics import refinement as lab


class Refinement(unittest.TestCase):
    def begin(self, kind="thiols"):
        self.worker=lab.Session()
        self.open=dict(v=1,seq=1,sid="demo",op="open",kind=kind)
        self.model=self.worker.accept(self.open)
        self.command=dict(v=1,sid="demo",op="minimize",seq=2,
                          revision=self.model["revision"],base=self.model["original"],
                          ids=[42],k=2000,delta=[.6,-.3,0],mode="side",confirmed=True)

    def test_graphs_and_units(self):
        self.begin()
        for name,n in [("thiols",56),("disulfide",54)]:
            doc=lab.fixture(name)
            graph=doc["topology"]
            self.assertEqual(len(set(a['id'] for a in graph['atoms'])),n)
            self.assertEqual(len(doc["xyz"]),n)
            self.assertEqual(graph["units"],"angstrom")
            self.assertEqual(sum(a["charge"] for a in graph["atoms"]),0)
            self.assertEqual(doc["revision"],lab.digest(graph))
            self.assertEqual(len([1 for a,b,_ in graph["bonds"] if (a<n//2)!=(b<n//2)]),int(n==54))
        self.assertNotEqual(lab.fixture("disulfide")["revision"],self.model["revision"])
        self.assertRaises(ValueError,lab.fixture,"8P0T")

    def test_minimize_release_and_context(self):
        self.begin()
        before=deepcopy(self.model)
        r=self.worker.accept(self.command)
        ctx=self.worker.engine.ctx
        self.assertEqual(self.model,before)
        self.assertLess(r["total"],r["initial"])
        self.assertAlmostEqual(r["total"],r["tug"]+r["boundary"]+r["physical"],places=2)
        self.assertEqual(r["converged"],r["rms"]<=5.)
        self.assertGreater(r['tug'],0)
        xyz=np.array(r["xyz"])
        self.assertGreater(np.linalg.norm(xyz[:28]-np.array(before["xyz"])[:28]),.01)
        self.assertEqual(r["frame"],lab.digest(r["xyz"]))
        r2=self.worker.accept(dict(self.command,seq=3,base=r["frame"],k=0))
        self.assertIs(ctx,self.worker.engine.ctx)
        self.assertEqual(r2["start"],r["xyz"])
        self.assertEqual([e["k"] for e in r2["events"]],[2000,0])
        self.assertEqual(r2["events"][1]["base"],r2["events"][0]["frame"])
        self.assertIsNone(r2["events"][0]["simulationStep"])
        self.assertAlmostEqual(r2["tug"],0)
        self.assertAlmostEqual(np.linalg.norm(r2["pull"]),0)
        self.assertLessEqual(r2["total"],r2["initial"]+1e-4)
        self.assertLess(r2["iterations"],1501)
        self.assertRaises(ValueError,lab.check_geometry,before,xyz*np.nan)
        xyz[0]+=5.
        self.assertRaises(ValueError,lab.check_geometry,before,xyz)

    def test_pull_numerical_gradient_and_cap(self):
        self.begin()
        self.worker.accept(self.command)
        ctx=self.worker.engine.ctx
        p=np.array(self.model["xyz"])*.1
        from openmm import unit
        for dx in (0.,.3):
            p[42,0]=dx
            ctx.setPositions(p)
            force=ctx.getState(getForces=True,groups=4).getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole/unit.nanometer)[42]
            self.assertLessEqual(np.linalg.norm(force),200.00001)
            energies=[]
            for offset in (-1e-5,1e-5):
                q=p.copy()
                q[42,0]+=offset
                ctx.setPositions(q)
                energies.append(lab.energy(ctx,4))
            self.assertAlmostEqual(force[0],(energies[0]-energies[1])/2e-5,delta=.01)

    def test_closed_product(self):
        self.begin("disulfide")
        with self.assertRaises(ValueError):
            self.worker.accept(self.command)
        self.begin("disulfide")
        result=self.worker.accept(dict(self.command,op="scan"))
        self.assertEqual(result["evaluated"],72)
        self.assertIsNone(result["reference"])
        self.assertFalse(result["promotion"])
        scores=[r["total"] for r in result["poses"]]
        self.assertEqual(scores,sorted(scores))
        for row in result['poses']:
            a=np.array(row["xyz"])
            np.testing.assert_allclose(a[:27],self.model["xyz"][:27],atol=1e-8)
            self.assertAlmostEqual(np.linalg.norm(a[14]-a[41]),2.038)
        record=dict(schema='oxiranyl-refinement/1',kind='disulfide',result=result,
                    revision=self.model['revision'],original=self.model['original'],exportedBy={})
        with patch.object(lab,"build",side_effect=AssertionError):
            saved=lab.Session().accept(dict(self.open,op="replay",record=deepcopy(record)))
            self.assertEqual(result,saved['replay'])
            record["result"]["poses"][0]["xyz"][0][0]+=1
            self.assertRaises(ValueError,lab.Session().accept,dict(self.open,op="replay",record=record))

    def test_protocol_rejections(self):
        for override in (dict(confirmed=False),dict(sid="old"),dict(v=2),dict(seq=1),
                         dict(revision="old"),dict(base="old"),dict(op="scan")):
            self.begin()
            with self.assertRaises(ValueError):
                self.worker.accept({**self.command,**override})
            self.assertIsNone(self.worker.engine)
        output=io.BytesIO()
        lab.serve(io.BytesIO(b"X"*(lab.LIMIT+1)),output)
        self.assertFalse(output.getvalue())
        lab.serve(io.BytesIO((json.dumps(self.open)+"\n"+json.dumps(self.open)+"\n").encode()),output)
        a,b=map(json.loads,output.getvalue().splitlines())
        self.assertEqual(a["seq"],1)
        self.assertIn("error",b)
        self.begin()
        engine=lab.Relax(self.model)
        for override in (dict(k=4001),dict(ids=[0]),dict(delta=[3,0,0]),
                         dict(ids=[42,42]),dict(delta=[float('nan'),0,0])):
            with self.assertRaises(ValueError):
                engine.minimize(self.model["xyz"],{**self.command,**override})

if __name__=="__main__":
    unittest.main(verbosity=2)
