"""Opt-in Mac checks with synthetic records only. Uses the app interpreter with -I -B."""
from pathlib import Path
import json
import sqlite3
import sys
import tempfile
import unittest
import zipfile

if not sys.flags.isolated:
    raise RuntimeError("Require isolated app Python.")
props = Path(sys.executable).resolve().parents[3] / "properties"
sys.path.insert(0,str(props))
from chemflow import projects as pr
from chemflow.dynamics import solvent_runs as runs, periodic


class Exercises(unittest.TestCase):
    def setUp(self):
        fixture=tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        self.root=Path(fixture.name)

    def test_source_annotations(self):
        from chemflow import mac_study, receptor_scope
        import gemmi
        text=(Path(__file__).resolve().parents[1]/"examples/tutorial/01-model.pdb").read_text()
        name="COMPND    MOL_ID: 1; MOLECULE: Synthetic domain; CHAIN: A;\n"
        req=dict(action="study_structure",protein="pdb",coordinates=name+text)
        preview=mac_study.process(req)
        self.assertEqual(preview["chainAnnotations"]["A"]["name"],"Synthetic domain")
        self.assertFalse(mac_study.process(dict(req,coordinates=name+name+text))["chainAnnotations"])
        self.assertNotIn("chainAnnotations",mac_study.model_for(dict(req,action="study_review"))[0])
        block=gemmi.cif.read_string("""data_mock
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'Synthetic beta type-5'
loop_
_struct_asym.id
_struct_asym.entity_id
DA 1
FA 1
""").sole_block()
        result=receptor_scope.chain_annotations({"L":(0,"DA"),"Z":(1,"FA"),"A":(2,"absent")},block,"")
        self.assertEqual(set(result),{"L","Z"})
        self.assertEqual(result["Z"]["label"],"FA")
        self.assertEqual(result["L"]["name"],"Synthetic beta type-5")

    def test_cancel_during_archive(self):
        from unittest.mock import patch
        import signal
        from chemflow import study_plan as sp
        calls=[]
        def complete(*args):
            signal.raise_signal(signal.SIGTERM)
            return "completed"
        review=dict(review="id",vinaSHA256="ok",runs=[],portable=False)
        job=dict(review="id",confirmed=True,_cancelCampaign=lambda:calls.append(True))
        with patch.object(sp.custom.studies,"digest",return_value="ok"),patch.object(sp,"archive",complete):
            self.assertEqual(sp.execute(job,review,"",None,{}),"completed")
        self.assertEqual(calls,[True])

    def test_stereo(self):
        from chemflow import custom
        from rdkit import Chem
        from rdkit.Chem import AllChem
        for text in ["F[C@H](Cl)Br","F[C@@H](Cl)Br","C/C=C/C","C/C=C\\C"]:
            ligand=Chem.AddHs(Chem.MolFromSmiles(text))
            self.assertEqual(AllChem.EmbedMolecule(ligand,randomSeed=1702),0)
            self.assertEqual(AllChem.MMFFOptimizeMolecule(ligand,maxIters=3000),0)
            custom.verify_geometry(ligand)
            if "@" in text:
                conformer=ligand.GetConformer()
                for i,(x,y,z) in enumerate(conformer.GetPositions()):
                    conformer.SetAtomPosition(i,(-x,y,z))
                self.assertRaises(ValueError,custom.verify_geometry,ligand)

    def test_cohort(self):
        p=pr.dispatch(dict(op="practice",name="Invented"), self.root)["current"]
        req=dict(op="series_report",project=p["id"],rev=p["rev"],
                 states=[s["id"] for s in p["states"]],reference=p["assays"][0]["id"])
        q=pr.dispatch(req,self.root)["series"]
        self.assertEqual(len(q["sar"]["ledger"]),len(p["assays"]))
        by_id={s["state"]:s for s in q["states"]}
        self.assertTrue(any(s["parent"] for s in p["states"]))
        for s in p["states"]:
            row=by_id[s["id"]]
            self.assertEqual((row["compound"],row["parent"]),(s["compound"],s["parent"]))
            if row["parent"]:
                self.assertEqual(by_id[row["parent"]]["compound"],row["compound"])
        self.assertFalse(any(s["archives"] for s in q["states"]))
        for wrong in [dict(rev=0),dict(states=req["states"]*2),dict(reference="bogus")]:
            self.assertRaises(ValueError,pr.dispatch,dict(req,**wrong),self.root)

    def test_search(self):
        p=pr.dispatch(dict(op="create",name="Synthetic"),self.root)["current"]
        def go(op,**values):
            nonlocal p
            reply=pr.dispatch(dict(op=op,project=p["id"],rev=p["rev"],**values),self.root)
            p=reply.get("current",p)
            return reply
        source=Path(ARCHIVE).read_text()
        go("attach",text=source)
        go("import",filename="alcohol.smi",text="CCO")
        job=dict(states=[s["id"] for s in p["states"]], templates=[p["results"][0]["id"]],
                 settings=dict(effort=1,seed=3910,runs=2,modes=2,cpu=1),starts=2)
        plan=go("campaign_plan",**job)["campaign"]
        self.assertEqual(plan["searches"],8, plan["cells"])
        token=plan["review"]
        self.assertRaises(ValueError,go,"campaign_run",**job,review=token)
        self.assertRaises(ValueError,go,"campaign_run",**dict(job,starts=1),confirmed=True,review=token)
        receipt=go("campaign_run",**job,review=token,confirmed=True)["campaign"]
        self.assertEqual(len(receipt["ledger"]),4)
        self.assertTrue(all(c["status"]=="Exploratory" for c in receipt["ledger"]),receipt["ledger"])
        self.assertEqual(go("campaign_plan",**job)["campaign"]["searches"],0)
        out=go("series_report",states=job["states"])["series"]
        self.assertEqual(sum(s["counts"]["archives"] for s in out["states"]),5)
        for s in out["states"]:
            for a in s["archives"]:
                self.assertTrue(a["poses"])
                go("pose",state=s["state"],id=a["id"],pose=a["poses"][0]["id"])

    def test_periodic(self):
        plan=dict(model="helix",run=1,rank=1,temperatures=[298],seed=42,replicates=1,
                  salt=150,equil=25,steps=20,intervals=2,threads=2,fullTrajectory=True)
        key=runs.start(self.root,plan)
        result=runs.execute(self.root,key,lambda _:None)
        self.assertRaises(ValueError,periodic.export,self.root,key,"stale")
        rev=result["viewRevision"]
        with runs.study(self.root,key,True):
            self.assertRaisesRegex(ValueError,"already running",periodic.export,self.root,key,rev)
        receipt=periodic.export(self.root,key,rev)["trajectory"]
        self.assertEqual(receipt["frames"],3)
        with zipfile.ZipFile(self.root/receipt["file"]) as z:
            m=json.loads(z.read("manifest.json"))
            t=json.loads(z.read("topology.json"))
            self.assertEqual(m["frames"][2]["step"],70)
            self.assertFalse(m["incomplete"])
            self.assertEqual(m["frames"][0]["source"],runs.frame_source(m))
            self.assertEqual(m["frames"][2]["ps"],.02)
            self.assertEqual(len(z.read("run-1/sample-2.xyz.bin")),12*t["particleCount"])
            self.assertEqual(len(z.read("run-1/sample-1.box.bin")),72)
        self.assertRaises(ValueError,periodic.export,self.root,key,rev)
        with sqlite3.connect(self.root/(key+".sqlite")) as db:
            state,_=runs.restore(db,key)
            db.execute("UPDATE periodic SET sample=999 WHERE sample=2")
            with self.assertRaisesRegex(ValueError,"Missing periodic sample"):
                runs.check_resume(db,state)
            db.rollback()
            db.execute("UPDATE periodic SET box=zeroblob(72) WHERE sample=1")
        self.assertRaises(ValueError,periodic.export,self.root,key,rev)


if __name__=="__main__":
    ARCHIVE=sys.argv.pop(1)
    unittest.main(verbosity=2)
