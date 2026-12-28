"""Offline storage and assay controls. No chemistry tools required."""
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from chemflow import projects as pr, project_assays as assays


class Projects(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "store"
        self.p = {}
        self.go("create",name="Test")

    def go(self,op,**kw):
        request = {"op":op,"project":self.p.get("id"), "rev":self.p.get("rev"), **kw}
        r = pr.dispatch(request, self.root)
        self.p = r.get("current", self.p)
        return r

    def test_recovery_checks_saved_revision_identity(self):
        self.go("edit",name="second")
        self.go("edit",name="third")
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db:
            records = db.execute("SELECT data,sha,updated,change FROM history ORDER BY rev").fetchall()
            def replace(v, data, sha, updated, change):
                db.execute("UPDATE history SET data=?,sha=?,updated=?,change=? WHERE rev=?",
                           (data,sha,updated,change,v))
                db.commit()

            # Even a matching digest and copied display metadata cannot justify a different revision.
            replace(1,*records[1])
            replace(2,*records[0])
            for v in (1,2):
                with self.assertRaisesRegex(ValueError,"history"):
                    self.go("recover",version=v)
            data, checksum, when, label = records[0]
            bad = pr.encode(dict(pr.decode(data),rev=True))
            for changed in ((data,checksum,"other",label), (data,checksum,when,"other"),
                            (bad,pr.digest(bad),when,label)):
                replace(1,*changed)
                with self.assertRaisesRegex(ValueError,"history"):
                    self.go("recover",version=1)
            self.assertEqual(db.execute("SELECT count(*) FROM history").fetchone(),(3,))
            replace(1,*records[0])
        self.go("recover",version=1)
        self.assertEqual((self.p["name"],self.p["rev"]),("Test",4))

    def test_project_header_drift_cannot_migrate_or_write(self):
        for rev in (True,1.0):
            with self.assertRaisesRegex(ValueError,"another window"):
                self.go("edit",name="bad",rev=rev)
        self.go("edit",name="second")
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db:
            db.execute("PRAGMA user_version=1")
            for query in ("UPDATE heads SET rev=1","UPDATE heads SET name='stale'",
                          "UPDATE heads SET tags='stale'","UPDATE heads SET archived=2",
                          "UPDATE heads SET archived=1","UPDATE heads SET count=1",
                          "DELETE FROM heads","DELETE FROM history WHERE rev=2"):
                with self.subTest(query=query):
                    db.execute("SAVEPOINT damaged")
                    db.execute(query)
                    before = list(db.iterdump())
                    with self.assertRaisesRegex(ValueError,"index"):
                        pr.store(db,dict(op="edit",project=self.p["id"],rev=2,name="bad"),
                                 lambda:self.fail("migration started"))
                    self.assertEqual(list(db.iterdump()),before)
                    db.execute("ROLLBACK TO damaged")
                    db.execute("RELEASE damaged")
            db.execute("UPDATE heads SET count=12")
            db.commit()
            with self.assertRaisesRegex(ValueError,"index"):
                self.go("recover",version=1)
            self.assertEqual(db.execute("PRAGMA user_version").fetchone(),(1,))
            self.assertFalse(list(self.root.glob("registry-before-*")))

    def test_archive_lookup_verifies_hidden_candidates(self):
        selected=self.p["id"]
        other=self.go("create",name="Other")["current"]["id"]
        summary={"archive":"a"*64}
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db, db:
            blob=pr.digest("mock")
            db.execute("INSERT INTO blobs VALUES (?,?)",(blob,"mock"))
            for pid,text in db.execute("SELECT pid,data FROM history").fetchall():
                project=pr.decode(text)
                project["states"]=[dict(id="mock",binding=dict(record=0,suffix=".mol",sourceSHA256=blob))]
                project["results"]=[dict(kind="study",state="mock",summary=summary,blob=blob)]
                data=pr.encode(project)
                db.execute("UPDATE history SET data=?,sha=? WHERE pid=?",(data,pr.digest(data),pid))
            db.execute("UPDATE heads SET count=1")
            db.execute("UPDATE heads SET archived=1 WHERE pid=?",(other,))
        with patch.object(pr,"study",return_value=(summary,dict(text="mock",filename="mock.mol",record=0))), patch.object(pr.links,"origin",return_value={}):
            with self.assertRaisesRegex(ValueError,"index"):
                self.go("resolve",archive=summary["archive"],project=None)
            self.go("resolve",archive=summary["archive"],project=selected)
            self.assertEqual(self.p["id"],selected)

    def test_bad_catalog_neighbor_does_not_replace_selection(self):
        good=self.p["id"]
        bad=self.go("create",name="Other")["current"]["id"]
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db, db:
            db.execute("UPDATE heads SET tags=? WHERE pid=?",(b"invalid",bad))
        rows=self.go("catalog",project=None)["catalog"]
        self.assertTrue(rows[0]["unavailable"])
        self.assertEqual(rows[1]["id"],good)
        self.go("edit",project=good,rev=1,name="Healthy")
        self.assertEqual(self.p["rev"],2)
        with self.assertRaisesRegex(ValueError,"index"):
            self.go("resolve",archive="a"*64,project=bad)
        with self.assertRaisesRegex(ValueError,"index"):
            self.go("resolve",archive="a"*64,project=None)
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db, db:
            db.execute("UPDATE heads SET tags=CAST(X'80' AS TEXT) WHERE pid=?",(bad,))
        rows=self.go("edit",name="Still healthy")["catalog"]
        self.assertEqual([h["id"] for h in rows if not h.get("unavailable")],[good])
        self.assertEqual(sum(bool(h.get("unavailable")) for h in rows),1)
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db, db:
            db.execute("DELETE FROM heads WHERE pid=?",(bad,))
        self.assertTrue(any(h.get("unavailable") for h in self.go("catalog")["catalog"]))
        self.go("recover",version=1)
        self.assertEqual(self.p["name"],"Test")

    def test_recovery_is_new_revision(self):
        self.go("edit",name="Next",notes="updated")
        with self.assertRaisesRegex(ValueError, "another window"):
            self.go("edit",name="Stale",rev=1)
        self.go("recover", version=1)
        self.assertEqual((self.p["name"],self.p["rev"]), ("Test",3))
        self.go("recover", version=2)
        self.assertEqual(self.p["notes"],"updated")

    def test_migration_backup_is_readable_and_rollback_safe(self):
        path=self.root/"registry.sqlite3"
        with sqlite3.connect(path) as db:
            db.execute("PRAGMA user_version=1")
        db.close()
        self.go("catalog")
        self.assertFalse(list(self.root.glob("registry-before-*")))
        with self.assertRaises(ValueError):
            self.go("edit",name="")
        with sqlite3.connect(path) as db:
            self.assertEqual(db.execute("PRAGMA user_version").fetchone()[0],1)
        db.close()
        self.assertFalse(list(self.root.glob("registry-before-*")))
        self.go("edit",name="New")
        self.go("recover",version=1)
        self.assertEqual(self.p["name"],"Test")
        with sqlite3.connect(path) as db:
            self.assertEqual(db.execute("PRAGMA user_version").fetchone()[0],2)
        db.close()
        backups=list(self.root.glob("registry-before-*"))
        self.assertEqual(len(backups),1)
        for copy in backups:
            with sqlite3.connect(copy) as db:
                self.assertEqual(db.execute("PRAGMA user_version").fetchone()[0],1)
                self.assertEqual(db.execute("select name from heads").fetchone()[0],"Test")
            db.close()

    def test_correct_observation_is_previewed_and_recoverable(self):
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            sid=self.go("import",filename="mock.mol",text="data")["selected"]
        row=dict(endpoint="Ki",state=sid,target="A",unit="nM",assay="Mock",qualifier="=",value="1",source="Demo")
        self.go("measure",row=row,token=self.go("preview",row=row)["token"])
        rev=self.p["rev"]
        key=self.p["assays"][0]["id"]
        row["value"]="2"
        token=self.go("preview",row=row,replace=key)["token"]
        with self.assertRaises(ValueError):
            self.go("measure",row=row,token=token)
        self.go("measure",row=row,replace=key,token=token)
        self.assertEqual([a["row"]["value"] for a in self.p["assays"]],["2"])
        self.go("recover",version=rev)
        self.assertEqual(self.p["assays"][0]["row"]["value"],"1")

    def test_copy_archive(self):
        a = self.p["id"]
        self.go("archive")
        with self.assertRaises(ValueError):
            self.go("edit", name="edited")
        self.go("duplicate")
        self.assertNotEqual(a,self.p["id"])
        self.assertFalse(self.p["archived"])
        self.go("catalog",project=a)
        self.assertTrue(self.p["archived"])

    def test_snapshot_rejects_changes_and_missing_links(self):
        text = self.go("export")["download"]
        original = self.p["id"]
        with self.assertRaises(ValueError):
            self.go("unpack",text=text.replace("Test","Bad"))
        with self.assertRaises(ValueError):
            self.go("unpack",text='{"checksum": "bad",'+text[1:])
        data = pr.decode(text)
        data.pop("checksum")
        data["blobs"]["unlinked"] = "junk"
        with self.assertRaises(ValueError):
            self.go("unpack",text=pr.encode(dict(data,checksum=pr.digest(pr.encode(data)))))
        self.go("unpack",text=text)
        self.assertNotEqual(original,self.p["id"])
        self.assertEqual(len(self.go("catalog")["catalog"]),2)

    def test_rollback_even_after_blob_insert(self):
        with patch.object(pr, "source", side_effect=ValueError("bad record")):
            with self.assertRaises(ValueError):
                self.go("import",filename="a.mol",text="bad")
        self.go("catalog")
        self.assertEqual(self.p["rev"],1)
        db = sqlite3.connect(self.root/"registry.sqlite3")
        self.addCleanup(db.close)
        self.assertEqual(db.execute("select count(*) from blobs").fetchone()[0],0)
        db.execute("update history set data='{}'")
        db.commit()
        with self.assertRaisesRegex(ValueError,"damaged"):
            self.go("catalog")

    def test_incompatible_store(self):
        db = sqlite3.connect(self.root/"registry.sqlite3")
        db.execute("pragma user_version=3")
        db.close()
        with self.assertRaisesRegex(ValueError,"compatible"):
            self.go("catalog")

    def test_missing_archive(self):
        with self.assertRaisesRegex(ValueError,"No matching archive"):
            self.go("resolve",archive="a"*64)

    def test_assay_preview_is_bound_to_exact_input(self):
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            sid=self.go("import",filename="mock.mol",text="data")["selected"]
        row=dict(state=sid,endpoint="IC50",value="2.00",unit="nM",target="Mock",
                 assay="example, A",source="ref",qualifier="<",notes="=2+3")
        token=self.go("preview",row=row)["token"]
        with self.assertRaises(ValueError):
            self.go("measure",row=dict(row,value="3"),token=token)
        self.go("measure",row=row,token=token)
        self.assertIn("'=2+3",self.go("csv")["download"])
        with self.assertRaises(ValueError):
            self.go("preview",row=row)
        self.assertEqual(len(self.p["assays"]),1)
        self.assertEqual(self.p["assays"][0]["row"]["value"],"2.00")

    def test_invalid_assays(self):
        row=dict(state="s",endpoint="IC50",value="2",unit="nM",target="Mock",
                 assay="A",source="ref",qualifier="=")
        for override in (dict(state="wrong"),dict(value="NaN"),dict(value="1e9999"),
                         dict(unit="?"),dict(n="0"),dict(uncertainty_type="SD"),dict(qualifier="??")):
            with self.subTest(override=override),self.assertRaises(ValueError):
                assays.parse(assays.write([row,dict(row,**override)]),{"s"},[])
        with self.assertRaises(ValueError):
            assays.parse("state,state\na,a",{"s"},[])

    def test_preview_is_specific_to_project_and_revision(self):
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            sid=self.go("import",filename="mock.mol",text="data")["selected"]
        row=dict(state=sid,endpoint="IC50",value="2",unit="nM",target="Mock",
                 assay="example",source="ref",qualifier="=")
        token=self.go("preview",row=row)["token"]
        self.go("duplicate")
        with self.assertRaises(ValueError):
            self.go("measure",row=row,token=token)
        token=self.go("preview",row=row)["token"]
        self.go("edit",name="change")
        with self.assertRaises(ValueError):
            self.go("measure",row=row,token=token)

    def test_spreadsheet_escape_and_conflicting_replicate(self):
        row=dict(state="s",endpoint="IC50",value="2",unit="nM",target="Mock",
                 assay="example",source="@lab",qualifier="=",notes="'=0\nquoted",replicate="3")
        parsed=assays.parse(assays.write([row]),{"s"},[])
        self.assertEqual(parsed[0]["source"],row["source"])
        self.assertEqual(parsed[0]["notes"],row["notes"])
        with self.assertRaisesRegex(ValueError, "conflicting"):
            assays.parse(assays.write([dict(row,value="3")]),{"s"},[dict(row=parsed[0])])

    def test_corrupt_collection_with_new_checksum(self):
        data=pr.decode(self.go("export")["download"])
        data.pop("checksum")
        data["manifest"]["assays"]={}
        with self.assertRaises(ValueError):
            self.go("unpack",text=pr.encode(dict(data,checksum=pr.digest(pr.encode(data)))))
        self.assertEqual(len(self.go("catalog")["catalog"]),1)

    def test_recovery_rejects_broken_history_before_promoting(self):
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("bytes"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            sid = self.go("import",filename="mock.mol",text="bytes")["selected"]
        row = dict(state=sid,endpoint="IC50",qualifier="=",value="5",unit="nM",target="Mock",
                   assay="test",source="example",replicate="one")
        self.go("measure",row=row,token=self.go("preview",row=row)["token"])
        old = self.p
        self.go("edit",name="Later")
        before = self.p
        a = old["assays"][0]
        s = old["states"][0]
        def counts(db):
            return (db.execute("SELECT * FROM heads").fetchall(),
                    db.execute("SELECT count(*) FROM history").fetchone())
        with closing(sqlite3.connect(self.root/"registry.sqlite3")) as db:
            expected = counts(db)
            def replace(p):
                data = pr.encode(p)
                db.execute("UPDATE history SET data=?, sha=? WHERE rev=?",(data,pr.digest(data),old["rev"]))
                db.commit()
            for i,bad in enumerate((
                dict(old,assays={}),dict(old,results={}),
                dict(old,states=[dict(s,parent=pr.uid())]),
                dict(old,states=[dict(s,original="a"*64)]),
                dict(old,states=[dict(s,properties=[])]),
                dict(old,states=[dict(s,filename="../mock.mol")]),
                dict(old,states=[dict(s,binding=dict(s["binding"],suffix=".sdf"))]),
                *(dict(old,states=[{k:v for k,v in s.items() if k!=missing}])
                  for missing in ("filename","properties","canonical")),
                *(dict(old,results=[dict(id=pr.uid(),state=sid,kind=kind,created="then",
                    blob=pr.digest("bytes"),summary={},imported=flag)])
                  for kind,flag in (("unknown",False),("study",0))),
                dict(old,assays=[dict(a,row=dict(a["row"],state=pr.uid()))]),
                dict(old,assays=[a,a]),
                dict(old,assays=[a,dict(a,id=pr.uid(),row=dict(a["row"],value="8"))]),
                dict(old,results=[dict(id=pr.uid(),state=pr.uid(),blob=pr.digest("bytes"))]),
            )):
                replace(bad)
                with self.subTest(i=i):
                    with self.assertRaises(ValueError):
                        self.go("recover",version=old["rev"])
                    self.assertEqual(counts(db),expected)
                    self.assertEqual(self.go("catalog")["current"],before)
                    with self.assertRaises(ValueError):
                        self.go("backup_registry")
            replace(old)
        self.go("recover",version=old["rev"])
        self.assertEqual(self.p["rev"],before["rev"]+1)
        self.assertEqual(self.p["assays"],old["assays"])

    def test_registry_csv_signed_values_and_record_numbers(self):
        import csv
        import io
        mock = [dict(title="=test",canonical="-text",properties=dict(formal_charge=-1,clogp=-.001),
                     binding=dict(record=0,sourceSHA256=pr.digest("stub"),suffix=".sdf")),
                dict(title="@demo",canonical="+text",properties=dict(formal_charge=1,clogp=.263),
                     binding=dict(record=1,sourceSHA256=pr.digest("stub"),suffix=".sdf"))]
        with patch.object(pr,"source",return_value=mock):
            self.go("import",filename="mock.sdf",text="stub")
        rows = list(csv.DictReader(io.StringIO(self.go("registry")["download"])))
        self.assertEqual([r["clogp"] for r in rows],["-0.001","0.263"])
        self.assertEqual([r["formal_charge"] for r in rows],["-1","1"])
        self.assertEqual([r["record"] for r in rows],["0","1"])
        self.assertEqual([r["recordNumber"] for r in rows],["1","2"])
        self.assertEqual([r["name"] for r in rows],["'=test","'@demo"])
        self.assertEqual([r["canonical"] for r in rows],["'-text","'+text"])
        for bad in (float("inf"),-float("inf"),float("nan")):
            with self.assertRaises(ValueError):
                assays.write([{"clogp":bad}],("clogp",))
