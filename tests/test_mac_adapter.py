"""Offline checks for selection from a synthetic desktop Library."""
from contextlib import closing
import gzip
import hashlib
from pathlib import Path
import sqlite3
import tempfile
import unittest

from chemflow.mac_study import library


class LibrarySelection(unittest.TestCase):
    def test_listing_and_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            listing = {"action": "study_library"}
            self.assertEqual(library(listing, root), {"entries": []})
            self.assertFalse((root / "library.sqlite3").exists())
            sample = root / "sample"
            sample.write_bytes(gzip.compress(b"data_synthetic\n"))
            sha = hashlib.sha256(sample.read_bytes()).hexdigest()
            with closing(sqlite3.connect(root / "library.sqlite3")) as db:
                db.executescript("""
                    CREATE TABLE files(name TEXT, sha TEXT);
                    CREATE TABLE original(sha TEXT, path TEXT);
                """)
                db.execute("INSERT INTO original VALUES(?, ?)", (sha, str(sample)))
                for name in ("example.CIF.GZ", "unrelated.txt"):
                    db.execute("INSERT INTO files VALUES(?, ?)", (name, sha))
                db.commit()
            entry = dict(name="example.CIF.GZ", sha=sha)
            self.assertEqual(library(listing, root)["entries"], [entry])
            selected = dict(action="study_select", **entry)
            self.assertEqual(library(selected, root),
                             dict(name=entry["name"], originalSHA256=sha,
                                  protein="cif", coordinates="data_synthetic\n"))
            with self.assertRaisesRegex(ValueError, "no longer available"):
                library(dict(selected, name="unrelated.txt"), root)
            sample.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                library(selected, root)
