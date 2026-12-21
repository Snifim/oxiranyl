"""Opt-in, offline restart and explicit solvent checks. Never part of routine discovery."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys
import unittest

import numpy as np

from chemflow.dynamics import solvent_runs as runs
from chemflow.dynamics import solvent_analysis as analysis


def example():
    return dict(model="helix", run=1, rank=1, temperatures=[298,350], seed=42,
                replicates=2,salt=150,equil=25,steps=50,intervals=5)


class Paused(Exception):
    pass


class Controls(unittest.TestCase):
    def test_guardrails(self):
        for invalid in (dict(model="8P0T"),dict(temperatures=[298,298]),dict(temperatures=[0]),
                        dict(steps=24),dict(salt=-1),dict(steps=99999999),dict(seed=True)):
            with self.assertRaises(ValueError):
                runs.plan_for(dict(example(),**invalid))
        with self.assertRaises(ValueError):
            runs.load(Path("."),"..")

    def test_replicate_statistics(self):
        rows=[dict(temperature=t,seed=s,means=dict(rmsd=x))
              for t,s,x in [(298,42,.086),(298,43,.104),(350,42,.093),(350,43,.113)]]
        a,b=analysis.compare(rows)
        self.assertAlmostEqual(a["values"]["rmsd"]["mean"],.095)
        self.assertAlmostEqual(b["delta"]["rmsd"]["mean"],.008)
        self.assertAlmostEqual(b["delta"]["rmsd"]["sd"],np.std([.007,.009],ddof=1))
        self.assertEqual(analysis.compare(rows[:1])[0]["values"]["rmsd"]["sd"],None)
        self.assertRaises(ValueError,analysis.compare,rows+rows)

    def test_periodic_image_and_alignment(self):
        from chemflow.dynamics.refinement import fixture
        doc=fixture("helix")
        a=analysis.Analyzer(doc)
        x=np.array(doc["xyz"])
        # Translate the synthetic peptide into contact to exercise image handling.
        i,j=a.rec[0],a.lig[0]
        x[a.n:] += x[i] - x[j] + np.array([3.,0.,0.])
        initial,_=a.measure(x,64.)
        self.assertTrue(initial["contacts"])
        x[a.n:]+=np.array([64.,-64.,0.])
        other,_=a.measure(x,64.)
        self.assertAlmostEqual(other["rmsd"],initial["rmsd"])
        for k,row in initial["contacts"].items():
            self.assertAlmostEqual(row["distance"],other["contacts"][k]["distance"])
            self.assertEqual(row["hb"],other["contacts"][k]["hb"])

    def test_pause_reopen_and_integrity(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            key=runs.start(root,example())
            def pause(p):
                if p["leg"]==0 and p["step"]==50:
                    raise Paused
            self.assertRaises(Paused,runs.execute,root,key,pause)
            self.assertEqual(runs.catalog(root)[0]["step"],50)
            out=runs.execute(root,key,lambda p:None)
            self.assertEqual(len(out["runs"]),4)
            self.assertEqual(len(out["summary"]),2)
            self.assertEqual(out["summary"][1]["pairs"],2)
            self.assertEqual(out["info"]["sodium"],out["info"]["chloride"])
            self.assertGreater(out["info"]["water"],0)
            self.assertLess(abs(out["info"]["charge"]),1e-5)
            self.assertEqual({r["phase"] for r in out["log"]},{"NVT","NPT"})
            for row in out["runs"]:
                self.assertEqual(len(row["traces"]["ps"]),6)
                self.assertAlmostEqual(row["traces"]["ps"][-1],.05)
                self.assertTrue(np.all(np.isfinite(row["traces"]["bar"])))
                self.assertTrue(all(len(r["bins"])==6 for r in row["fp"].values()))
                self.assertEqual(len(row["rmsf"]),len(out["atoms"]))
                self.assertTrue(all(len(v)==6 for v in row["fragmentRmsd"].values()))
            self.assertNotEqual(out["views"][0]["frames"][-1],out["views"][1]["frames"][-1])
            self.assertEqual(runs.load(root,key,2,3)["views"][0]["leg"],2)
            data = runs.playback(root,key,out["viewRevision"],2,3,4)
            self.assertEqual(data["views"][1]["leg"],3)
            self.assertNotIn("runs",data)
            self.assertRaises(ValueError,runs.playback,root,key,"stale",2,3,4)
            self.assertRaises(ValueError,runs.playback,root,key,out["viewRevision"],0,4,1)
            self.assertRaises(ValueError,runs.execute,root,key,lambda p:None)
            with runs.study(root,key,True) as db:
                db.execute("UPDATE frames SET hash='invalid' WHERE leg=0 AND sample=0")
                db.commit()
            self.assertRaisesRegex(ValueError,"Damaged sample",runs.load,root,key)
            with runs.study(root,key,True) as db:
                db.execute("UPDATE state SET hash='invalid'")
                db.commit()
            self.assertRaisesRegex(ValueError,"Damaged checkpoint",runs.load,root,key)


class Public(unittest.TestCase):
    def test_public_abl(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            key=runs.start(root,dict(example(),model="1IEP",replicates=1,temperatures=[298]))
            result=runs.execute(root,key,lambda p:None)
            info=result["info"]
            self.assertEqual(info["sodium"]-info["chloride"],8)
            self.assertEqual(info["solute"],4480)
            self.assertLess(abs(info["charge"]),1.e-4)
            self.assertLess(info["relaxed"],info["initial"])
            self.assertEqual(result["names"]["A:318"],"MET")
            self.assertEqual(result["runs"][0]["traces"]["ps"][-1],.05)
            self.assertEqual(result["summary"][0]["n"],1)
            self.assertTrue(result["views"][0]["frames"][0]["shell"])
            pair = "A:318:N · A:318:H · Lig:1:N35"
            run = result["runs"][0]
            self.assertEqual(len(run["rmsf"]), 4480)
            self.assertIn("A:318",run["pairMeans"])
            self.assertEqual(len(run["fragmentRmsd"]["Pyridine"]), 6)
            self.assertIn(pair, result["hydrogenTracks"])
            self.assertEqual(run["geometry"][pair]["hits"], run["fp"]["A:318"]["triples"][pair])
            self.assertEqual(len(run["geometry"][pair]["angle"]),6)
            print("Public system",json.dumps(info,sort_keys=True))


if __name__=="__main__":
    unittest.main(verbosity=2)
