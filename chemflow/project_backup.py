"""User-requested registry copies. No model imports, restore or live writes."""
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import time

from . import projects as pr
from .project_assays import check, validate

NAME = re.compile(r"registry-([0-9]{8}T[0-9]{12}Z)-([0-9a-f]{64})\.sqlite3")
SIDECARS = ("-journal", "-wal", "-shm")


def regular(path):
    return not path.is_symlink() and path.is_file() and path.stat().st_nlink == 1


def registry_version(db):
    version, = db.execute("PRAGMA user_version").fetchone()
    statements = [r[0] for r in db.execute("SELECT sql FROM sqlite_schema WHERE sql IS NOT NULL")]
    check(version in (1, 2) and sorted(statements) == sorted(pr.SCHEMA),
          "Unexpected registry schema. Keep the original folder intact.")
    return version


def check_references(p, blobs):
    check(type(p["assays"]) is list and type(p["results"]) is list,
          "Invalid revision collections.")
    pr.metadata(p, "name notes tags")
    seen = {p["id"]}

    def require_id(key):
        check(isinstance(key, str) and re.fullmatch("[a-f0-9]{32}", key) and key not in seen,
              "Repeated or invalid record ID in history.")
        seen.add(key)

    states = {}
    for category in ("states", "assays", "results"):
        for item in p[category]:
            key = item["id"]
            require_id(key)
            if category == "states":
                parent = item["parent"]
                check(isinstance(parent, str), "Invalid state parent.")
                if parent:
                    check(parent in states and states[parent] == item["compound"],
                          "Missing state parent in history.")
                else:
                    require_id(item["compound"])
                states[key] = item["compound"]
            elif category == "assays":
                row = item["row"].copy()
                pr.migrate_row(row)
                validate(row, states, historical=True)
            else:
                check(item["state"] in states, "Missing result state in history.")
    check(all(key in blobs for key in pr.references(p)), "Missing historical source or result.")


def inspect(db, deadline):
    version = registry_version(db)
    db.set_progress_handler(lambda: time.monotonic() > deadline, 10000)
    check(db.execute("PRAGMA integrity_check").fetchmany(2) == [("ok",)],
          "SQLite integrity check failed. Preserve the registry.")
    blobs = set()
    for key, raw in db.execute("SELECT sha, data FROM blobs"):
        check(type(raw) is str and pr.digest(raw) == key, "Damaged historical data.")
        blobs.add(key)
    heads = {}
    for header in db.execute("SELECT pid,rev,name,tags,archived,count FROM heads"):
        check(pr.header_valid(*header) and re.fullmatch("[a-f0-9]{32}", header[0]),
              "Invalid project header.")
        heads[header[0]] = header
    check(heads, "No saved projects to back up.")
    latest = {}
    revisions = 0
    for pid, *row in db.execute("SELECT pid,rev,data,sha,updated,change FROM history ORDER BY pid,rev"):
        check(time.monotonic() <= deadline, "Registry check timed out. Keep earlier copies.")
        check(pid in heads, "Missing project index entry.")
        expected = latest[pid][1]+1 if pid in latest else 1
        p = pr.checked_revision(pid, row, expected)
        check_references(p, blobs)
        latest[pid] = pr.project_header(p)
        revisions += 1
    check(latest == heads, "Project index does not match the latest revisions.")
    return dict(projects=len(heads), revisions=revisions, blobs=len(blobs), schema=version)


def read_only(path, immutable=False):
    uri = path.absolute().as_uri()+"?mode=ro"+("&immutable=1" if immutable else "")
    return sqlite3.connect(uri, uri=True, timeout=2)


def verify(path, expected=None):
    check(regular(path) and all(not os.path.lexists(str(path)+ext) for ext in SIDECARS),
          "Choose a complete, standalone registry copy.")
    def identity(stat):
        return stat.st_dev, stat.st_ino, stat.st_nlink, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns

    with path.open("rb") as f:
        original = identity(os.fstat(f.fileno()))
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    check(expected is None or digest == expected, "Backup checksum mismatch. Keep the original.")
    with closing(read_only(path, immutable=True)) as db:
        db.execute("PRAGMA trusted_schema=OFF")
        record = inspect(db, time.monotonic()+55)
    check(original == identity(path.lstat()) and regular(path)
          and all(not os.path.lexists(str(path)+ext) for ext in SIDECARS),
          "Backup changed while checking. Try again.")
    return dict(record, sha256=digest)


def create(source, folder):
    check(regular(source), "No existing local registry to back up.")
    folder.mkdir(mode=0o700, exist_ok=True)
    # A killed worker may leave a partial file. Only published names can be selected.
    fd, name = tempfile.mkstemp(dir=folder, prefix=".partial-")
    os.close(fd)
    stage = Path(name)
    try:
        with closing(read_only(source)) as src, closing(sqlite3.connect(stage)) as dest:
            src.execute("PRAGMA trusted_schema=OFF")
            src.execute("BEGIN")
            version = registry_version(src)
            started = time.monotonic()

            def progress(status, remaining, total):
                check(time.monotonic()-started < 20, "Registry busy or copy timed out. Try again.")

            src.backup(dest, pages=256, progress=progress, sleep=.05)
            dest.execute("PRAGMA trusted_schema=OFF")
            check(dest.execute("PRAGMA journal_mode=DELETE").fetchone() == ("delete",),
                  "Could not finalize a standalone backup.")
        record = verify(stage)
        check(record["schema"] == version, "Registry version changed during backup.")
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        target = folder/f"registry-{stamp}-{record['sha256']}.sqlite3"
        with stage.open("rb") as f:
            os.fsync(f.fileno())
        os.link(stage, target)  # Never replace an existing backup.
        return dict(record, name=target.name)
    finally:
        stage.unlink(missing_ok=True)


def handle(job, source):
    folder = source.parent/"Backups"
    check(not folder.is_symlink(), "Use a local backup folder.")
    op = job["op"]
    try:
        if op == "list_backups":
            candidates = [f for f in folder.iterdir() if NAME.fullmatch(f.name)] if folder.exists() else []
            names = sorted((f.name for f in candidates if regular(f)), reverse=True)
            return dict(op=op, backups=names, incomplete=len(candidates)-len(names))
        if op == "backup_registry":
            record = create(source, folder)
        else:
            name = job["name"]
            match = NAME.fullmatch(name)
            check(op == "check_backup" and match, "Select an existing registry backup.")
            record = dict(verify(folder/name, match[2]), name=name)
        return dict(op=op, backup=record)
    except (OSError, sqlite3.Error):
        raise ValueError("Registry copy unavailable. Check disk space, file access and other windows.") from None
    except (TypeError, KeyError, IndexError, AttributeError, RecursionError):
        raise ValueError("Incomplete registry. Keep the original folder and previous copies.") from None
