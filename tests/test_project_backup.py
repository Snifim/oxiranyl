"""Temporary SQLite controls. Never open the user's registry or invoke chemistry."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import shutil
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from chemflow import project_backup as backup, projects as pr


class Copies(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)/"test #1"
        self.source = self.root/"registry.sqlite3"
        self.folder = self.root/"Backups"

    def call(self, op, p=None, **fields):
        if p:
            fields.update(project=p["id"], rev=p["rev"])
        return pr.dispatch(dict(op=op, **fields), self.root)

    def create(self):
        return self.call("create", name="Temporary")["current"]

    def save(self):
        return self.call("backup_registry")["backup"]

    def test_empty_or_missing_never_creates_registry(self):
        self.assertEqual(self.call("catalog")["catalog"], [])
        self.assertEqual(self.call("list_backups")["backups"], [])
        with self.assertRaisesRegex(ValueError, "existing"):
            self.save()
        self.assertFalse(self.root.exists())
        self.create()
        with closing(sqlite3.connect(self.source)) as db, db:
            db.execute("PRAGMA user_version=3")
        with self.assertRaisesRegex(ValueError,"schema"):
            self.save()
        self.assertEqual(list(self.folder.iterdir()), [])

    def test_older_than_display_window_and_manual_recovery(self):
        p = self.create()
        for i in range(102):
            p = self.call("edit", p, name=f"Edit {i}")["current"]
        self.call("archive",p)
        self.create()
        before = self.source.read_bytes()
        receipt = self.save()
        name = receipt["name"]
        file = self.folder/name
        self.assertEqual((receipt["projects"],receipt["revisions"]), (2,105))
        self.assertEqual(file.stat().st_mode & 0o777, 0o600)
        self.assertEqual(self.source.read_bytes(),before)
        other = self.root/"isolated"
        other.mkdir()
        shutil.copyfile(file,other/"registry.sqlite3")
        active = pr.dispatch(dict(op="archive",project=p["id"],rev=104),other)["current"]
        recovered = pr.dispatch(dict(op="recover",project=active["id"],rev=105,version=1),other)
        self.assertEqual(recovered["current"]["name"],"Temporary")
        self.assertEqual(recovered["current"]["rev"],106)
        with closing(sqlite3.connect(self.source)) as db:
            db.execute("DELETE FROM history WHERE pid=? AND rev=1", (p["id"],))
            db.commit()
        with self.assertRaisesRegex(ValueError,"history"):
            self.save()
        self.source.rename(self.root/"displaced.sqlite3")
        self.assertEqual(self.call("check_backup",name=name)["backup"],receipt)
        self.assertFalse(self.source.exists())

    def test_historical_only_blob_and_index_damage(self):
        p = self.create()
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("bytes"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            p=self.call("import",p,filename="mock.mol",text="bytes")["current"]
        self.call("recover",p,version=1)
        receipt=self.save()
        self.assertEqual(receipt["blobs"],1)
        for sql in ("UPDATE blobs SET data='altered'", "DELETE FROM blobs", "DELETE FROM heads",
                    "UPDATE heads SET name='other'", "UPDATE history SET change='bad' WHERE rev=1",
                    "UPDATE history SET data=(SELECT data FROM history WHERE rev=3),"
                    "sha=(SELECT sha FROM history WHERE rev=3) WHERE rev=2"):
            with self.subTest(sql=sql), closing(sqlite3.connect(":memory:")) as db:
                with closing(sqlite3.connect(self.source)) as src:
                    src.backup(db)
                db.execute(sql)
                with self.assertRaises(ValueError):
                    backup.inspect(db, float("inf"))
        self.assertEqual(self.call("check_backup",name=receipt["name"])["backup"],receipt)

    def test_failed_publication_and_copy_recheck(self):
        self.create()
        name=self.save()["name"]
        source=self.source.read_bytes()
        f=self.folder/name
        with patch.object(backup.os,"link",side_effect=OSError("full")):
            with self.assertRaisesRegex(ValueError,"disk space"):
                self.save()
        self.assertEqual(list(self.folder.iterdir()),[f])
        (self.folder/".partial-x").touch()
        other=self.folder/name.replace("registry-2","registry-3")
        other.symlink_to(f)
        self.assertEqual(self.call("list_backups")["backups"],[name])
        # An interruption between publication and removal of the staging name.
        other.unlink()
        stage = self.folder/".partial-twin"
        stage.hardlink_to(f)
        self.assertEqual(self.call("list_backups"),dict(op="list_backups",backups=[],incomplete=1))
        stage.unlink()
        other.symlink_to(f)
        replacement = self.folder/".replacement"
        shutil.copyfile(f, replacement)
        original_read = backup.read_only

        def replace_between_reads(path, immutable=False):
            replacement.replace(path)
            return original_read(path, immutable)

        with patch.object(backup,"read_only",side_effect=replace_between_reads):
            with self.assertRaisesRegex(ValueError,"changed"):
                self.call("check_backup",name=name)
        for bad in (other.name, "../registry.sqlite3", str(f)):
            with self.assertRaises(ValueError):
                self.call("check_backup",name=bad)
        wal=self.folder/(name+"-wal")
        wal.touch()
        with self.assertRaisesRegex(ValueError, "standalone"):
            self.call("check_backup",name=name)
        wal.unlink()
        with f.open("ab") as stream:
            stream.write(b"x")
        with self.assertRaisesRegex(ValueError,"checksum"):
            self.call("check_backup",name=name)
        self.assertEqual(self.source.read_bytes(),source)

    def test_v1_no_migration_or_overwrite(self):
        p = self.create()
        fake = {"title":"Mock","canonical":"stub","properties":{},"binding":{"record":0,"sourceSHA256":pr.digest("bytes"),"suffix":".mol"}}
        with patch.object(pr,"source",return_value=[fake]):
            p=self.call("import",p,filename="mock.mol",text="bytes")["current"]
        row = dict(state=p["states"][0]["id"],endpoint="IC50",value="1",unit="nM",
                   target="Mock",assay="test",source="example",qualifier="=")
        token = self.call("preview",p,row=row)["token"]
        p = self.call("measure",p,row=row,token=token)["current"]
        # Schema and historical row fields from e5fbe926612897ae0b1f65847d8a7f1c89cca951.
        legacy = p["assays"][0]["row"]
        for field in ("scope", "material"):
            del legacy[field]
        with closing(sqlite3.connect(self.source)) as db:
            db.execute("PRAGMA user_version=1")
            text = pr.encode(p)
            db.execute("UPDATE history SET data=?,sha=? WHERE rev=3",(text,pr.digest(text)))
            db.commit()
        before=self.source.read_bytes()
        with ThreadPoolExecutor(max_workers=2) as pool:
            copies=list(pool.map(lambda _:self.save(), range(2)))
        self.assertEqual(len(set(r["name"] for r in copies)),2)
        for r in copies:
            self.assertEqual(r["schema"],1)
            self.assertEqual(self.call("check_backup",name=r["name"])["backup"],r)
        self.assertEqual(self.source.read_bytes(),before)
        self.assertFalse(list(self.root.glob("registry-before-*")))
        invalid = dict(p,states=p["states"]+[dict(p["states"][0],id=pr.uid())])
        with self.assertRaisesRegex(ValueError,"Repeated"):
            backup.check_references(invalid,{pr.digest("bytes")})
        legacy["unit"]="missing"
        with self.assertRaisesRegex(ValueError,"unit"):
            backup.check_references(p,{pr.digest("bytes")})
        with closing(sqlite3.connect(self.source)) as db:
            old = pr.decode(db.execute("SELECT data FROM history WHERE rev=1").fetchone()[0])
            text = pr.encode(dict(old,name=""))
            db.execute("UPDATE history SET data=?,sha=? WHERE rev=1",(text,pr.digest(text)))
            db.commit()
        with self.assertRaisesRegex(ValueError,"header"):
            self.save()
        with self.assertRaisesRegex(ValueError,"header"):
            self.call("recover",p,version=1)
        self.assertEqual(len(self.call("list_backups")["backups"]),2)

    def test_wal_uncommitted_writer(self):
        p=self.create()
        with closing(sqlite3.connect(self.source)) as db:
            self.assertEqual(db.execute("PRAGMA journal_mode=WAL").fetchone()[0],"wal")
            db.execute("BEGIN IMMEDIATE")
            db.execute("UPDATE heads SET name='uncommitted'")
            receipt=self.save()
            db.rollback()
        self.call("edit",p,name="Edited")
        self.assertEqual(self.call("check_backup",name=receipt["name"])["backup"],receipt)
        self.assertEqual(receipt["revisions"],1)
        self.assertEqual(self.save()["revisions"],2)
        with patch.object(backup.time, "monotonic", side_effect=[1, 61]):
            with self.assertRaisesRegex(ValueError, "timed out"):
                self.save()
        self.assertEqual(len(self.call("list_backups")["backups"]), 2)
