"""Opt-in, offline Mac synthetic controls. Run in the packaged isolated interpreter."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Run with the packaged Python -I -B")
props = Path(sys.executable).resolve().parents[3] / "properties"
sys.path.insert(0,str(props))
if "--source" in sys.argv:
    sys.argv.remove("--source")
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from chemflow import projects as pr

archive = Path(sys.argv.pop(1)) if len(sys.argv)>1 else None


class Controls(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)/"synthetic"
        self.p={}
        self.go("create",name="Synthetic")

    def go(self,op,**kw):
        result=pr.dispatch(dict(op=op,project=self.p.get("id"),rev=self.p.get("rev"),**kw),self.root)
        self.p=result["current"]
        return result

    def test_multi_and_stereo(self):
        text="".join(pr.smiles_mol(s)+"$$$$\n" for s in ("C[C@H](F)O","C[C@@H](F)O","C[C@H](F)O"))
        self.go("import",filename="paired.sdf",text=text)
        a,b,c=self.p["states"]
        self.assertEqual(len({s["id"] for s in (a,b,c)}),3)
        self.assertNotEqual(a["canonical"],b["canonical"])
        self.assertEqual(a["canonical"],c["canonical"])
        self.assertEqual(a["original"],b["original"])
        self.go("import",filename="renamed.sdf",text=text)
        self.assertEqual(len(self.p["states"]),3)
        self.go("bbb",state=b["id"])
        report=self.p["results"][0]
        self.assertEqual(self.go("open",id=report["id"],state=b["id"])["payload"]["record"],2)
        with self.assertRaises(ValueError):
            self.go("open",id=report["id"],state=a["id"])
        self.go("import",filename="child.smi",text="CCO",parent=b["id"])
        child=self.p["states"][-1]
        self.assertEqual(child["compound"],b["compound"])
        self.assertEqual(child["parent"],b["id"])
        self.assertEqual(self.p["results"][0]["state"],b["id"])
        root=self.go("import",filename="child.smi",text="CCO")["selected"]
        self.assertNotEqual(root,child["id"])
        self.assertEqual(self.p["states"][-1]["parent"],"")

    def test_conformer_bbb_and_snapshot(self):
        s=self.go("import",filename="ethanol.smi",text="CCO")["selected"]
        self.assertEqual(self.p["states"][0]["properties"]["formula"],"C2H6O")
        self.go("conformer",state=s)
        self.go("bbb",state=s)
        conf,bbb=self.p["results"]
        r=self.go("open",state=s,id=conf["id"])
        self.assertEqual(r["document"]["identity"],r["payload"]["identity"])
        self.assertEqual(r["payload"]["method"],"ETKDGv3")
        self.assertIn("reason",bbb["summary"])
        text=self.go("export")["download"]
        self.go("unpack",text=text)
        self.assertEqual(self.go("original",state=s)["download"],"CCO")
        self.assertTrue(self.p["results"][0]["imported"])
        data=pr.decode(text)
        data.pop("checksum")
        data["manifest"]["states"][0]["properties"]["formula"]="C"
        with self.assertRaises(ValueError):
            self.go("unpack",text=pr.encode(dict(data,checksum=pr.digest(pr.encode(data)))))

    def test_reject_relabelled_bbb_and_record_swap(self):
        s=self.go("import",filename="test.smi",text="CCO")["selected"]
        self.go("bbb",state=s)
        report=self.p["results"][0]
        state=self.p["states"][0]
        raw=self.go("download",id=report["id"])["download"]
        forged=json.loads(raw)
        forged["policy"]["domainThreshold"]=forged["policyComparison"]["rule"]["similarity"]=0.0
        with self.assertRaises(ValueError):
            pr.result_summary("bbb",forged,state)
        for override in (dict(record=2),dict(label="Unsupported"),dict(sha256="f"*64)):
            with self.assertRaises(ValueError):
                pr.result_summary("bbb",dict(json.loads(raw),**override),state)

    def test_unresolved(self):
        s=self.go("import",filename="ambiguous.smi",text="CC(F)O")["selected"]
        self.assertIn("Unassigned stereo",self.p["states"][0]["warnings"])
        with self.assertRaises(ValueError):
            self.go("conformer",state=s)
        self.assertEqual(self.p["results"],[])

    def test_withheld_is_not_a_score(self):
        s=self.go("import",filename="test.smi",text="NCC(=O)NCC(=O)NCC(=O)O")["selected"]
        self.go("bbb",state=s)
        summary=self.p["results"][0]["summary"]
        self.assertEqual(summary["status"],"Withheld")
        self.assertIsNone(summary["score"])

    def test_stored_synthetic_archive(self):
        if archive is None:
            self.skipTest("Saved synthetic test archive required")
        raw=archive.read_text()
        self.go("attach",text=raw)
        result=self.p["results"][0]
        info=result["summary"]
        self.assertEqual(len(info["poses"]),3)
        self.assertEqual(self.go("resolve",archive=info["archive"])["archive"],raw)
        self.go("unpack",text=self.go("export")["download"])
        self.assertEqual(self.go("pose",id=result["id"],pose=info["poses"][1]["id"])["archive"],raw)
        damaged=json.loads(raw)
        damaged["inputs"]["ligand"]="C"
        with self.assertRaises(ValueError):
            self.go("attach",text=json.dumps(damaged))

    def test_practice(self):
        self.go("practice",name="Mock <A>")
        sid=self.p["states"][0]["id"]
        r=self.go("analysis",state=sid,counter="Mock B")["analysis"]
        self.assertEqual(len(r["forms"]),2)
        self.assertEqual(r["forms"][1]["suggestion"],"Possible charge form")
        self.assertEqual(len(r["sar"]["rows"]),4)
        self.assertEqual(r["sar"]["rows"][0]["ratio"],10)
        self.assertTrue(r["sar"]["core"])
        self.assertTrue(any(pair["change"] for pair in r["sar"]["pairs"]))
        self.assertIn("Mock &lt;A&gt;",self.go("report",state=sid)["download"])
        self.go("bbb",state=sid)
        self.go("bbb",state=self.p["states"][-1]["id"])
        self.assertEqual(self.go("analysis",state=sid)["analysis"]["comparison"]["count"],2)
        snap=self.go("export")["download"]
        self.go("unpack",text=snap)
        self.assertEqual(self.go("analysis",state=sid)["analysis"]["comparison"]["count"],0)
        old=json.loads(snap)
        old.pop("checksum")
        old["schema"]="oxiranyl-project/1"
        for a in old["manifest"]["assays"]:
            for k in ("scope","material"):
                del a["row"][k]
        self.go("unpack",text=pr.encode(dict(old,checksum=pr.digest(pr.encode(old)))))
        self.assertEqual(self.p["assays"][0]["row"]["scope"],"")

    def test_destination_and_evidence(self):
        if archive is None:
            self.skipTest("Saved synthetic test archive required")
        raw=archive.read_text()
        a=json.loads(raw)
        spec=pr.study(raw)[1]
        sid=self.go("import",**spec)["selected"]
        origin=self.go("open",state=sid)["origin"]
        other=self.go("import",parent=sid,**spec)["selected"]
        with self.assertRaisesRegex(ValueError,"Several"):
            self.go("attach",text=raw)
        with self.assertRaisesRegex(ValueError,"changed"):
            self.go("attach",text=raw,origin=origin)
        self.go("attach",text=raw,origin=self.go("open",state=other)["origin"])
        self.assertEqual(len(self.p["states"]),2)
        self.assertEqual(self.p["results"][0]["state"],other)
        pose=a["poses"][1]
        r=a["review"]
        prep=dict(archive=a["archiveSHA256"],output=a["outputSHA256"],ligand=r["ligandSHA256"],
            receptor=r["receptorSHA256"],model=r["modelSHA256"],graphToPose=r["topology"]["graphToPose"],
            charge=r["charge"],smiles=r["smiles"],excluded=r["excluded"],pose=pose["id"],score=pose["score"])
        plan=dict(preparation="c"*64,formula=r["formula"],run=pose["run"],rank=pose["rank"])
        prep.update(plan)
        row=dict(temperature=298,seed=42,status="Incomplete diagnostics",
                 observed=dict(temperature=298,seed=42,samples=3))
        seed=next(x["seed"] for x in a["attempts"] if x["run"]==pose["run"])
        d=dict(schema="oxiranyl-study-evidence/1",scientificValidation="Unassessed",
               key="20261212-123456-abcdef1234",viewRevision="e"*64,
               source=dict(model="docking",matched=True,dockingSeed=seed,preparationRecord=prep),
               plan=dict(plan,model="docking",replicates=2,temperatures=[298],seed=42,intervals=2),
               scheduled=2,reportedComplete=1,observedRuns=1,issues=[],
               rows=[row,dict(temperature=298,seed=43,status="Pending")])
        for k,v in (("graphToPose",[]),("rank",999),("output","a"*64)):
            with self.assertRaises(ValueError):
                self.go("evidence",state=other,data=dict(d,source=dict(d["source"],preparationRecord=dict(prep,**{k:v}))))
        with self.assertRaises(ValueError):
            self.go("evidence",state=sid,data=d)
        self.go("evidence",state=other,data=d)
        self.go("unpack",text=self.go("export")["download"])
        self.assertEqual(self.p["results"][1]["summary"]["statuses"],["Incomplete diagnostics","Pending"])

    def test_worker_roundtrip(self):
        script=props/"worker.py"
        if str(props)!=sys.path[0]:
            self.skipTest("Worker smoke requires staged app")
        # A new empty home prevents this process from seeing real application data.
        self.root.mkdir(exist_ok=True)
        env={"HOME":str(self.root), "PATH":"/usr/bin:/bin"}
        def worker(**args):
            result=subprocess.run([sys.executable,"-I","-B",str(script)],env=env,
                input=pr.encode(dict(action="project",**args)).encode(),check=True,capture_output=True)
            return json.loads(result.stdout)
        self.assertEqual(worker(op="catalog")["catalog"],[])
        p=worker(op="create",name="Fixture")["current"]
        self.assertTrue((self.root/"Library/Application Support/Oxiranyl/Projects/registry.sqlite3").is_file())
        r=worker(op="import",project=p["id"],rev=1,filename="test.smi",text="CCO")
        self.assertEqual(r["current"]["states"][0]["canonical"],"CCO")


if __name__=="__main__":
    unittest.main(verbosity=2)
