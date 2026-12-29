"""Invented fixtures for the frozen same-component comparison. Isolated Mac runtime only."""
from pathlib import Path
import json
import sys
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the isolated Mac runtime")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
import nearby_0152 as analysis
sys.path.insert(0, str(ROOT/"tests"))
import check_lab_0151 as old
from chemflow import pocket_search as ps, site_inspection as si
from chemflow.mac_study import process
import numpy as np
from scipy.spatial import cKDTree


def control():
    request = dict(old.sphere([(2., "HOH", " ", 1., 42)]), compareNearby=True)
    return request, process(request)


class Test(unittest.TestCase):
    def test_unchanged_peak_and_gate(self):
        job, result = control()
        legacy = process(dict(job, compareNearby=False))
        self.assertEqual(legacy, {k:result[k] for k in legacy})
        self.assertEqual(result["comparisonSHA256"], si.seal(result["comparison"]))
        p = result["candidates"][0]
        r = result["comparison"]["rows"][0]
        self.assertTrue(p["sourceBlocked"])
        self.assertEqual(r["identity"],p["identity"])
        self.assertEqual(r["point"]["center"], [-2,0,0])
        self.assertEqual(float(r["point"]["sourceClearance"]), 4.)
        model = process(dict(job, action="study_structure"))
        for point in (p["center"],r["point"]["center"]):
            with self.assertRaises(ValueError):
                ps.verify(model,job,dict(portable=True, anchor=0, cavityID=p["identity"]),point)

    def test_excluded_and_failed_ranks(self):
        for atoms in ([(2.,"HOH","A",1.,5)], [(2.,"HOH"," ",.5,5)],
                      [(2.,"LIG"," ",1.,5),(1.,"HOH"," ",1.,7)]):
            r = process(dict(old.sphere(atoms),compareNearby=True))["comparison"]["rows"][0]
            self.assertEqual((r["status"],r["point"],r["considered"]),("excluded",None,0))
        peak, water = dict(rank=0, identity="k", center=[0,0,0]), dict(waterReview=True)
        q = dict(center=[2,0,0],pairs=11,liningOK=True,side=16,radiusMilli=4000)
        def run(x, qs):
            atoms=[([x,0,0], "atom")]
            return ps.compare_points(peak,water,qs,cKDTree([a[0] for a in atoms]),atoms)
        failed = run(-1.249,[q,dict(q,side=34),dict(q,liningOK=False)])
        self.assertEqual(failed["counts"],dict(size=1,lining=1,obstructed=1,passing=0))
        self.assertEqual(failed["status"],"no-clear-point")
        self.assertEqual(run(-1.25,[q])["point"]["center"],[2,0,0])
        rows = [q,dict(q,center=[0,2,0]),dict(q,center=[0,0,2],pairs=10),
                dict(q,center=[-2,0,0],radiusMilli=3999),dict(q,center=[0,0,4],pairs=13)]
        for order in (rows,rows[::-1]):
            self.assertEqual(run(10,order)["point"]["center"],[0,2,0])

    def test_component_and_shift_boundary(self):
        point=np.array([0,0,0])
        members=np.array([[0,0,0],[2000,0,0],[4000,0,0],[6000,0,0],[4000,2000,0]])
        tree=cKDTree([[0,4000,0],[0,-4000,0],[0,0,4000]])
        rows=ps.local_points(point,members,np.ones(8),np.ones(8),point,(4,2,1),tree,[1,2,3])
        self.assertEqual([r["center"] for r in rows],[[2,0,0],[4,0,0]])
        self.assertTrue(all(r["liningOK"] for r in rows))

    def test_distinguish_size_and_reranking(self):
        ligand = np.array([[0.,7.,0.],[0.,-7.,0.]])
        v=dict(variant="invented", sites=[
            dict(rank=1, center=[0,0,0], side=16, clear=False,
                 nearby=dict(point=dict(center=[2,0,0],side=18))),
            dict(rank=2, center=[8,0,0], side=20, clear=True, nearby=dict(point=None))])
        row=analysis.score_copy(v,ligand)
        self.assertEqual((row["before"]["first"]["rank"],row["after"]["first"]["rank"]),(2,1))
        s=row["shifts"][0]
        self.assertEqual([s[k]["success"] for k in ("peak","shiftedFixedSide","peakNewSide","shifted")],
                         [False,False,True,True])


if __name__=="__main__":
    if "--wire" in sys.argv:
        job, response=control()
        print(json.dumps(dict(input=job["coordinates"],response=response)))
    else:
        unittest.main()
