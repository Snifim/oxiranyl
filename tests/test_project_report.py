"""Read-only registry exercises with invented result records and no scientific runtime."""
from copy import deepcopy
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from chemflow import project_report as report, projects as pr, research


class StudyReport(unittest.TestCase):
    def setUp(self):
        self.blobs = {}
        key = self.put("source")
        s = dict(id="first", original=key, name="<script> & ligand",
                 binding=dict(sourceSHA256=key, suffix=".mol", record=0))
        self.s = s
        fake = SimpleNamespace(read=lambda *a: ([], [None]),
                               identity=lambda *a: dict(sourceSHA256=key, suffix=".mol", record=0))
        self.enterContext(patch.dict(sys.modules, {"chemflow.molecules":fake}))
        self.p = dict(id="a"*32, rev=1, name="Mock", tags="", archived=True, assays=[],
                      states=[s, dict(s, id="second")], results=[], updated="now", change="mock")
        self.info = dict(archive="study", receptor="receptor", model="model",
                         poses=[dict(id="1.1", run=1, rank=1, score=-1.2), dict(id="1.2", run=1, rank=2, score=0)])
        args = dict(text="source", filename="example.mol", record=0)
        attempts = [dict(run=1, status="complete", count=2, seed=3), dict(run=2, status="failed", count=0, seed=4)]
        self.restored = self.enterContext(patch.object(pr, "read_archive", return_value=(self.info,args,dict(attempts=attempts))))
        self.enterContext(patch.object(pr.links, "verify_evidence", side_effect=lambda d,load:d["summary"]))
        self.add("study", self.info, "raw archive")
        self.add_link("r1", False)
        self.add_link("r2", True)

    def put(self, text):
        key = pr.digest(text)
        self.blobs[key] = text
        return key

    def add(self, kind, summary, text):
        self.p["results"].append(dict(kind=kind,id=str(len(self.p["results"])),state="first",
                                      created="now",summary=deepcopy(summary),blob=self.put(text)))

    def add_link(self, revision, modern, plan="plan"):
        runs = [dict(status="Incomplete diagnostics", temperature=298, seed=9, samples=3, late=0,
                     flags=["<warning>"], flagsAvailable=True), dict(status="Pending", temperature=298, seed=10)]
        summary = dict(archive="study", pose="1.2", key="batch", preparation="prep",
                       complete=1, revision=revision)
        if modern:
            summary["runs"] = runs
        doc = dict(summary=summary, originalBuild="old", analysisVersion="mock", key="batch", createdUTC="now",
                   source=dict(preparationRecord=dict(notes=["<warning>"]), dockingSeed=3), plan=plan,
                   rows=[dict(runs[0], observed=dict(samples=3), diagnostics=None),runs[1]])
        self.add("evidence", summary, pr.encode(doc))

    def build(self):
        return report.build(self.p, self.s, self.blobs.__getitem__)

    def test_reversed_history_keeps_counts_and_warnings(self):
        self.p["results"].reverse()
        before = deepcopy(self.p)
        result = self.build()
        self.assertEqual(self.p, before)
        self.restored.assert_called_once_with("raw archive")
        self.assertEqual(result["counts"],dict(archives=1,poses=2,linkedPoses=1,batches=1,revisions=2))
        self.assertNotIn("raw archive",pr.encode(result))
        html = report.html(result)
        for label in ("&lt;script&gt; &amp;", "&lt;warning&gt;", "No saved MD link", "failed", "Historical summary",
                      "Pending", "Warnings unavailable", "default-src 'none'", "Vina -1.2 kcal/mol"):
            self.assertIn(label,html)
        self.assertIn("1 MD batch · 2 saved revisions", html)
        self.assertIn("1 archive · 1 of 2 poses linked", html)
        self.assertEqual(html.count("of 5 late NPT readings"),1)
        self.assertNotIn("<script>",html)
        self.assertNotIn("<warning>",html)

    def test_exact_state_and_missing_archive(self):
        self.assertEqual(report.build(self.p,self.p["states"][1],self.blobs.__getitem__)["archives"],[])
        self.p["results"][0]["state"]="second"
        with self.assertRaisesRegex(ValueError,"Missing docking"):
            self.build()
        self.p["results"][0]["state"]="first"
        self.s["binding"]["record"]=1
        with self.assertRaisesRegex(ValueError,"Ligand graph"):
            self.build()

    def test_size_limit_and_mismatched_conversion(self):
        with patch.object(report, "MAX_PROJECTION", 500), self.assertRaisesRegex(ValueError, "too large"):
            self.build()
        self.s["original"]=self.put("other")
        with patch.object(pr, "smiles_mol",return_value="mismatch"), self.assertRaisesRegex(ValueError,"Converted"):
            self.build()

    def test_changed_summary_or_cross_state_batch(self):
        study, first, second = self.p["results"]
        study["summary"]["poses"][0]["run"]=True
        with self.assertRaisesRegex(ValueError,"Archive"):
            self.build()
        study["summary"]=deepcopy(self.info)
        second["summary"]["complete"]=2
        with self.assertRaisesRegex(ValueError,"summary"):
            self.build()
        second["state"]="second"
        with self.assertRaisesRegex(ValueError,"Another state"):
            self.build()

    def test_batch_identity_and_repeated_revisions(self):
        self.add_link("r1", False)
        with self.assertRaisesRegex(ValueError,"repeated"):
            self.build()
        self.p["results"].pop()
        self.add_link("r3",True,plan="different")
        with self.assertRaisesRegex(ValueError,"conflict"):
            self.build()

    def test_read_only_archived_and_stale(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/"test"
            job=dict(op="study_report",project=self.p["id"],state="first",rev=1)
            with self.assertRaisesRegex(ValueError,"missing"):
                pr.dispatch(job,root)
            self.assertFalse(root.exists())
            root.mkdir()
            path=root/"registry.sqlite3"
            db=sqlite3.connect(path)
            for stmt in pr.SCHEMA:
                db.execute(stmt)
            db.execute("PRAGMA user_version=1")
            data=pr.encode(self.p)
            db.execute("INSERT INTO history VALUES(?,?,?,?,?,?)",(job["project"],1,data,pr.digest(data),"now","mock"))
            db.execute("INSERT INTO heads VALUES(?,?,?,?,?,?)",pr.project_header(self.p))
            db.executemany("INSERT INTO blobs VALUES(?,?)",self.blobs.items())
            db.commit()
            before=path.read_bytes()
            result=pr.dispatch(job,root)
            self.assertEqual(set(result),{"op","document","studyReport"})
            self.assertEqual(result["document"],report.html(self.build()))
            with self.assertRaisesRegex(ValueError,"another window"):
                pr.dispatch(dict(job,rev=2),root)
            self.assertEqual(path.read_bytes(),before)
            db.execute("DELETE FROM blobs WHERE sha=?",(self.s["original"],))
            db.commit()
            db.close()
            with self.assertRaisesRegex(ValueError,"corrupt"):
                pr.dispatch(job,root)

    def test_no_unverified_result_embedded_in_research(self):
        s=dict(self.s,compound="mock",canonical="mock",properties={},warnings=["mock"],parent="")
        results=[dict(id=kind,kind=kind,state=s["id"],blob="file",created="now",
                      summary=dict(score=12345.678, label="rejected")) for kind in ("bbb","study","conformer","evidence")]
        results[0].update(created={"score":"rejected"}, imported=["rejected"])
        fake=SimpleNamespace(Chem=None,rdBase=SimpleNamespace(rdkitVersion="mock"))
        with patch.dict(sys.modules,{"rdkit":fake}),patch.object(research,"relationships",return_value={}):
            doc=research.analyze(dict(self.p,states=[s],results=results),dict(state=s["id"]),lambda *args:None)
        self.assertEqual(len(doc["results"]),4)
        html=research.html(doc)
        self.assertIn("Evidence withheld",html)
        for text in (html,pr.encode(doc)):
            self.assertNotIn("12345.678",text)
            self.assertNotIn("rejected",text)
