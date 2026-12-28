"""Opt-in, offline Mac synthetic controls. Run in the packaged isolated interpreter."""
from pathlib import Path
import hashlib
import json
import os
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
        from chemflow import research,project_assays
        example=dict.fromkeys(project_assays.FIELDS,"")
        example.update(dict.fromkeys(research.CONTEXT,"mock"))
        example.update(endpoint="IC50",target="A",qualifier="=",value="10",unit="nM")
        p=dict(self.p,assays=[dict(id=str(i),row=dict(example,state=s["id"])) for i,s in enumerate((a,b))])
        d=research.analyze(p,dict(state=a["id"]))["sar"]["readiness"]
        self.assertEqual((d["states"],d["identifiedParents"],d["repeatedParents"]),(2,1,1))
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
        actual = json.loads(raw)
        for k in ("sourceParent", "usedForFit", "nearestSimilarity", "parentSHA256"):
            overlap = dict(actual["overlap"])
            overlap[k] = not overlap[k]
            with self.subTest(field=k), self.assertRaises(ValueError):
                pr.result_summary("bbb",dict(actual,overlap=overlap),state)
        for override in (dict(record=2),dict(record=True),dict(label="Unsupported"),dict(sha256="f"*64),
                         dict(smiles="COC"),dict(calibrated=True),dict(backboneMatches=3),
                         dict(trainingParent=not actual["trainingParent"])):
            with self.assertRaises(ValueError):
                pr.result_summary("bbb",dict(json.loads(raw),**override),state)

    def test_pre_upgrade_overlap_is_checked_before_display(self):
        for smiles in ("[H]OC","C[C@H](F)O","[CH3:5][CH2:6]O"):
            sid = self.go("import",filename="form.smi",text=smiles)["selected"]
            self.go("bbb",state=sid)
        data = pr.decode(self.go("export")["download"])
        p, blobs = data["manifest"], data["blobs"]
        result = p["results"][-1]
        raw = pr.decode(blobs.pop(result["blob"]))
        for key in ("logD74","research091"):
            raw.pop(key,None)
        def analyze():
            result["blob"] = pr.digest(pr.encode(raw))
            blobs[result["blob"]] = pr.encode(raw)
            return pr.research_report(p,dict(state=sid),blobs.__getitem__)
        self.assertEqual(analyze()["comparison"]["count"],1)
        raw["overlap"]["sourceParent"] = not raw["overlap"]["sourceParent"]
        from chemflow import research
        for imported in (True,False):
            result["imported"] = imported
            report = analyze()
            row = report["forms"][0]
            self.assertEqual(row["bbb"]["status"],"Evidence withheld")
            self.assertIsNone(row["sourceOverlap"])
            self.assertEqual(report["comparison"]["count"],0)
            self.assertIn("Evidence withheld",research.html(report))

    def test_optional_predictions_are_independent(self):
        from unittest.mock import patch
        from chemflow import bbb_research as model
        sid=self.go("import",filename="test.smi",text="O=C(O)c1ccccc1")["selected"]
        self.go("bbb",state=sid)
        obj=self.p["results"][-1]
        data=json.loads(self.go("download",id=obj["id"])["download"])
        state=self.p["states"][0]
        form=self.go("analysis",state=sid)["analysis"]["forms"][0]
        self.assertEqual(form["logD74"],data["logD74"])
        self.assertIn("Predicted logD at pH 7.4",self.go("report",state=sid)["download"])
        for key,field in [("research091","reason"),("logD74","units")]:
            tampered=dict(data)
            tampered[key]=dict(data[key],**{field:"wrong"})
            if data[key]["status"]=="Unavailable":
                tampered[key]["score"]=1.
            with self.assertRaises(ValueError):
                pr.result_summary("bbb",tampered,state)
        legacy={k:v for k,v in data.items() if k not in ("research091","logD74")}
        self.assertEqual(pr.result_summary("bbb",legacy,state),obj["summary"])
        missing=self.root/"absent"
        broken=self.root/"broken"
        broken.write_bytes(b"not a model")
        for a,b in [(missing,model.LOGD),(model.BUNDLE,missing),(missing,missing),(broken,self.root),(self.root,broken)]:
            with patch.object(model,"BUNDLE",a),patch.object(model,"LOGD",b):
                self.go("bbb",state=sid)
                item=self.p["results"][-1]
                self.assertEqual(item["summary"],obj["summary"])
                result=json.loads(self.go("download",id=item["id"])["download"])
                for key,path in [("research091",a),("logD74",b)]:
                    expected="Withheld" if path in (broken,self.root) else "Unavailable" if path==missing else data[key]["status"]
                    self.assertEqual(result[key]["status"],expected)
        if model.LOGD.is_file() and model.BUNDLE.is_file():
            self.assertEqual(data["research091"]["status"],"Exploratory")
            self.assertEqual(data["logD74"]["status"],"Exploratory")
            self.assertAlmostEqual(data["research091"]["score"],.8368228905053567,places=9)
            self.assertAlmostEqual(data["logD74"]["estimate"],1.488116377103923,places=9)
            data["logD74"].update(status="Outside domain",similarity=.2)
            for neighbor in data["logD74"]["neighbors"]:
                neighbor["similarity"]=.2
            with self.assertRaises(ValueError):
                pr.result_summary("bbb",data,state)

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
        data = pr.decode(self.go("export")["download"])
        data.pop("checksum")
        result = data["manifest"]["results"][0]
        raw = pr.decode(data["blobs"].pop(result["blob"]))
        raw["trainingParent"] = True
        result["blob"] = pr.digest(pr.encode(raw))
        data["blobs"][result["blob"]] = pr.encode(raw)
        with self.assertRaisesRegex(ValueError, "Withheld predictions"):
            self.go("unpack",text=pr.encode(dict(data,checksum=pr.digest(pr.encode(data)))))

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
        ready=r["sar"]["readiness"]
        self.assertEqual(ready["observations"],len(self.p["assays"]))
        self.assertGreaterEqual(ready["identifiedParents"],4)
        self.assertFalse(ready["qualified"])
        self.assertIn("Assay readiness",self.go("report",state=sid)["download"])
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

    def test_historical_ambiguous_label_does_not_stop_other_reports(self):
        self.go("practice",name="Historical")
        data=pr.decode(self.go("export")["download"])
        data.pop("checksum")
        data["manifest"]["assays"][0]["row"]["target"] += " "
        self.go("unpack",text=pr.encode(dict(data,checksum=pr.digest(pr.encode(data)))))
        sid=self.p["states"][0]["id"]
        self.assertEqual(self.p["assays"][0]["row"]["target"],"Mock A ")
        params=dict(state=sid,scenario=dict(mode="acid",ph=7,pka=5,logp=1,span=1,source="Mock"))
        r=self.go("analysis",**params)["analysis"]
        self.assertFalse(r["sar"]["rows"])
        self.assertEqual(len(r["sar"]["exclusions"]),len(self.p["assays"]))
        self.assertTrue(r["forms"] and r["scenario"])
        self.assertIn("SAR withheld",self.go("report",**params)["download"])
        current=self.p["assays"][0]
        with self.assertRaisesRegex(ValueError,"trailing"):
            self.go("preview",row=dict(current["row"],value="1"),replace=current["id"])
        patch=dict(row=dict(current["row"],target="Mock A"),replace=current["id"])
        self.go("measure",token=self.go("preview",**patch)["token"],**patch)
        self.assertEqual(self.p["assays"][-1]["row"]["target"],"Mock A")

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
        with self.assertRaisesRegex(ValueError,"only one destination"):
            self.go("attach",text=raw,origin=origin,target=other)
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
        row=dict(temperature=298,seed=42,status="Incomplete diagnostics",diagnostics={},
                 observed=dict(temperature=298,seed=42,samples=3))
        seed=next(x["seed"] for x in a["attempts"] if x["run"]==pose["run"])
        protocol=hashlib.sha256(Path("docs/scientific-validation.md").read_bytes()).hexdigest()
        self.assertEqual(protocol,pr.links.PROTOCOL_SHA256)
        d=dict(schema="oxiranyl-study-evidence/1",scientificValidation="Unassessed",
               key="20261212-123456-abcdef1234",viewRevision="e"*64,
               protocol=dict(revision=2,sha256=protocol),createdUTC="2026-12-12T12:34:56+00:00",
               originalBuild="0.28.0",analysisVersion="0.28.0",step=0,scope="Test index",
               source=dict(model="docking",link="Matched",matched=True,dockingSeed=seed,preparationRecord=prep),
               plan=dict(plan,model="docking",replicates=2,temperatures=[298],seed=42,intervals=2,steps=20,timestepFs=2,
                         schema="oxiranyl-solvent/1",salt=100,equil=50,bar=1,friction=1,barostatSteps=12),
               scheduled=2,reportedComplete=1,observedRuns=1,issues=[],
               rows=[row,dict(temperature=298,seed=43,status="Pending")])
        with self.assertRaisesRegex(ValueError, "provenance"):
            self.go("evidence",state=other,data=dict(d,protocol=dict(revision=2,sha256="d"*64)))
        for k,v in (("graphToPose",[]),("rank",999),("output","a"*64)):
            with self.assertRaises(ValueError):
                self.go("evidence",state=other,data=dict(d,source=dict(d["source"],preparationRecord=dict(prep,**{k:v}))))
        with self.assertRaises(ValueError):
            self.go("evidence",state=sid,data=d)
        with self.assertRaisesRegex(ValueError,"pending"):
            self.go("evidence",state=other,data=dict(d,rows=[row,dict(d["rows"][1],observed={})]))
        with self.assertRaises(ValueError):
            self.go("evidence",state=other,data=dict(d,plan=dict(d["plan"],timestepFs=4,barostatSteps=6)))
        complete = dict(prep,histidines={},field="ff14SB + GAFF2 / AM1-BCC",
                        terms="Synthetic test terms",runtime="1"*64,ambertools="24.8",
                        rdkit="2026.03.1",warnings=0,notes=[])
        modern = dict(d,analysisVersion="0.95.0",source=dict(d["source"],preparationRecord=complete))
        pr.links.evidence(modern,raw)
        for key in set(complete)-set(prep):
            short = dict(complete)
            del short[key]
            with self.assertRaises(ValueError):
                pr.links.evidence(dict(modern,source=dict(modern["source"],preparationRecord=short)),raw)
        for change in (dict(histidines={"777":"HIE"}),dict(runtime="xyz"),dict(terms="ATTN"),
                       dict(ambertools=""),dict(rdkit="unverified"),dict(field="unknown")):
            with self.assertRaises(ValueError):
                pr.links.evidence(dict(modern,source=dict(modern["source"],
                                  preparationRecord=dict(complete,**change))),raw)
        with self.assertRaises(ValueError):
            pr.links.evidence(dict(d,source=dict(d["source"],dockingSeed=float(seed))),raw)
        if binary:=os.environ.get("OXIRANYL_INDEX_TEST_BINARY"):
            package=dict(archive=a,chemistry=complete,key=d["key"],plan=d["plan"],createdUTC=d["createdUTC"])
            cmd=[binary,"project_index_round_trip","--nocapture"]
            result=subprocess.run(cmd,input=pr.encode(package),text=True,check=True,capture_output=True,
                                  timeout=15,env={"OXIRANYL_SYNTHETIC_INDEX":"1"})
            indexed=json.loads(result.stdout.split("INDEX=",1)[1].splitlines()[0])
            self.assertEqual(indexed["source"]["preparationRecord"]["smiles"],r["smiles"])
            self.assertEqual(indexed["schema"],"oxiranyl-study-evidence/2")
            self.assertEqual(pr.links.evidence(indexed,raw)["runs"][0]["late"],0)
            d=pr.decode(pr.encode(indexed))
            d.update(schema="oxiranyl-study-evidence/1",viewRevision="e"*64)
            del d["rows"][0]["observed"]["late"]
            for key in ("screenRecord","recordSHA256"):
                del d["rows"][0][key]
        from chemflow.dynamics.solvent_metrics import diagnostic_flags
        for sign in (-1,1):
            self.assertEqual(diagnostic_flags(dict(equil=25000,timestepFs=2),5*sign,2*sign,5),[])
            self.assertEqual(len(diagnostic_flags(d["plan"],5.1*sign,2.1*sign,5)),3)
        for bad in (True,-1,120,1.5):
            with self.assertRaisesRegex(ValueError,"progress"):
                self.go("evidence",state=other,data=dict(d,step=bad))
        self.go("evidence",state=other,data=d)
        self.assertEqual(self.p["results"][1]["summary"]["statuses"],["Incomplete diagnostics","Pending"])
        revision=self.p["rev"]
        def copy_doc():
            return pr.decode(pr.encode(dict(d,viewRevision="b"*64)))
        partial=copy_doc()
        partial["rows"][0]["diagnostics"]=dict(tailSamples=1,tailMeanK=None,tailMeanBar=None,
            densityChangePct=None,offsetK=6,halfChangeK=1,flags=[])
        with self.assertRaisesRegex(ValueError,"equilibration"):
            self.go("evidence",state=other,data=partial)
        partial["rows"][0]["diagnostics"]["flags"]=diagnostic_flags(d["plan"],6,None,1)
        self.assertEqual(pr.links.evidence(partial,raw)["statuses"][0],"Incomplete diagnostics")
        bad=copy_doc()
        bad["source"]["preparationRecord"].update(warnings=1,notes=[])
        with self.assertRaisesRegex(ValueError,"preparation warnings"):
            self.go("evidence",state=other,data=bad)
        bad=copy_doc()
        bad["plan"]["preparation"]=bad["source"]["preparationRecord"]["preparation"]="d"*64
        for wrong in (bad,dict(copy_doc(),originalBuild="0.17.0"),dict(copy_doc(),createdUTC="2027-01-01")):
            with self.assertRaisesRegex(ValueError,"batch key"):
                self.go("evidence",state=other,data=wrong)
        later=copy_doc()
        diag=dict(tailSamples=5,tailMeanK=299,tailMeanBar=1,densityChangePct=-3,offsetK=6,halfChangeK=2,flags=[])
        later["rows"][0].update(status="Recorded",diagnostics=diag)
        with self.assertRaisesRegex(ValueError,"equilibration"):
            self.go("evidence",state=other,data=later)
        self.assertEqual(self.p["rev"],revision)
        diag["flags"]=diagnostic_flags(later["plan"],6,-3,5)+["Other warning"]
        later["rows"][0]["status"]="Review flags"
        later["step"]=119
        self.go("evidence",state=other,data=later)
        snapshot=self.go("export")["download"]
        bad=pr.decode(snapshot)
        bad.pop("checksum")
        item=bad["manifest"]["results"][-1]
        payload=pr.decode(bad["blobs"].pop(item["blob"]))
        payload["rows"][0]["diagnostics"]["flags"]=["Other warning"]
        raw=pr.encode(payload)
        item["blob"]=pr.digest(raw)
        bad["blobs"][item["blob"]]=raw
        for _ in range(2):
            bad["manifest"]["results"].reverse()
            with self.assertRaisesRegex(ValueError,"equilibration"):
                self.go("unpack",text=pr.encode(dict(bad,checksum=pr.digest(pr.encode(bad)))))
        self.go("unpack",text=snapshot)
        self.assertEqual(self.p["results"][2]["summary"]["statuses"],["Review flags","Pending"])
        if binary:
            self.go("evidence",state=other,data=indexed)
            with self.assertRaisesRegex(ValueError,"already linked"):
                self.go("evidence",state=other,data=indexed)
            mixed=pr.decode(self.go("export")["download"])
            del mixed["checksum"]
            for _ in range(2):
                mixed["manifest"]["results"].reverse()
                self.go("unpack",text=pr.encode(dict(mixed,checksum=pr.digest(pr.encode(mixed)))))
                rows=[item["summary"] for item in self.p["results"] if item["kind"]=="evidence"]
                self.assertEqual(len(rows),3)
                self.assertEqual(sum("runs" in summary for summary in rows),1)
                def checked(state):
                    return pr.dispatch(dict(op="study_report", project=self.p["id"],
                                            rev=self.p["rev"], state=state), self.root)
                reply=checked(other)
                report=reply["studyReport"]
                self.assertEqual(report["counts"],dict(archives=1,poses=len(a["poses"]),linkedPoses=1,
                                                       batches=1,revisions=3))
                linked=pr.by_id(report["archives"][0]["poses"],pose["id"])["batches"][0]
                self.assertEqual(sum(r["historical"] for r in linked["snapshots"]),2)
                self.assertIn("0 of 5 late NPT readings",reply["document"])
                self.assertIn("Other warning",reply["document"])
                self.assertNotIn("screenRecord",reply["document"])
                self.assertEqual(checked(sid)["studyReport"]["archives"],[])
            self.go("archive")
            self.assertTrue(checked(other)["studyReport"]["archived"])

    def test_unrelated_child_and_map_labels(self):
        selected=self.go("import",filename="parent.smi",text="CCO")["selected"]
        other=self.go("import",filename="other.smi",text="c1ccccc1",parent=selected)["selected"]
        for sid in (selected,other):
            self.go("bbb",state=sid)
        r=self.go("analysis",state=selected)["analysis"]
        self.assertEqual(r["comparison"]["count"],1)
        self.assertIsNone(r["comparison"]["disagreement"])
        self.assertFalse(r["forms"][1]["eligible"])
        self.go("import",filename="mapped.smi",text="C[CH2:1]O")
        self.go("import",filename="isotope.smi",text="C[13CH2]O")
        r=self.go("analysis",state=selected)["analysis"]
        self.assertEqual(len(r["forms"]),3)
        self.assertEqual(r["forms"][-1]["suggestion"],"Same isomeric graph")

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
