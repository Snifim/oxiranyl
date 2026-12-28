"""Offline storage and assay controls. No chemistry tools required."""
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
        fake = {"title":"Mock","binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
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
        fake = {"title":"Mock","binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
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
        fake = {"title":"Mock","binding":{"record":0,"sourceSHA256":pr.digest("data"),"suffix":".mol"}}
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
