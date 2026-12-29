"""A single local library, with immutable originals and a serial transfer queue."""
from contextlib import closing, contextmanager
from datetime import datetime, timezone
import gzip
import hashlib
import json
import logging
from pathlib import Path
import re
import shutil
import sqlite3
import threading
import time
from uuid import uuid4
from urllib.error import HTTPError

from . import maps, sources

CHUNK=256*1024
FORMATS={"cif","mmcif","pdb","pdbqt","mrc","map","mol","cdxml","mol2","sdf","xyz","gz"}


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def suffix(name):
    ext=Path(name.lower().removesuffix(".gz")).suffix[1:]
    if ext not in FORMATS:
        if name.lower().endswith(".gz"):
            return "gz"
        raise ValueError("Unsupported structure format.")
    return ext


def digest(path, algo="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,algo).hexdigest()


def space(path, needed):
    if shutil.disk_usage(path).free < needed+32*1024**2:
        raise ValueError("Insufficient free disk space. Select another storage folder.")


def view(stream, name):
    if name.lower().endswith(".gz"):
        stream=gzip.GzipFile(fileobj=stream)
    fmt=suffix(name)
    if fmt in ("map","mrc"):
        return maps.preview(stream)
    if fmt=="gz":
        raise ValueError("Preview needs a known inner format.")
    raw=stream.read(32*1024**2+1)
    if len(raw)>32*1024**2:
        raise ValueError("Coordinate preview limit is 32 MiB. Export the original for larger models.")
    return raw,1


class Library:
    def __init__(self,root):
        self.root=Path(root)
        self.root.mkdir(mode=0o700,parents=True,exist_ok=True)
        self.lock=threading.RLock()
        self.active={}
        self.offline = False
        self.working=False
        with self.db() as db:
            if db.execute("pragma user_version").fetchone()[0]>1:
                raise ValueError("Newer library schema. Update Oxiranyl.")
            db.executescript("""
                create table if not exists items(id text primary key, source text, accession text,
                    meta text, saved integer default 0, unique(source,accession));
                create table if not exists original(sha text primary key, path text, bytes integer);
                create table if not exists files(item text, name text, sha text, url text, stamp text,
                    unique(item,name,sha));
                create table if not exists events(item text, stamp text, action text, name text);
                create table if not exists prefs(key text primary key,value text);
                create table if not exists searches(key text primary key,stamp real,ids text);
                create table if not exists jobs(id text primary key,item text, spec text, part text,
                    state text, detail text, validator text default '');
                pragma user_version=1;
            """)
            db.execute("update jobs set state='Interrupted' where state in ('Running','Queued')")

    @contextmanager
    def db(self):
        with closing(sqlite3.connect(self.root/"library.sqlite3",timeout=15)) as db:
            db.row_factory=sqlite3.Row
            with db:
                yield db

    def prefs(self,changes=None):
        appearance=self.root/"appearance.txt"
        with self.db() as db:
            for key,value in (changes or {}).items():
                if key=="appearance":
                    if value not in ("system","light","dark"):
                        raise ValueError("Choose Light, Dark or Follow system.")
                    appearance.write_text(value,encoding="utf-8")
                    continue
                if key=="storage":
                    folder=Path(value).expanduser()
                    if not folder.is_absolute() or not folder.is_dir():
                        raise ValueError("Choose an existing absolute directory for new files.")
                    value=str(folder.resolve())
                elif key not in ("cards","source","left","right"):
                    continue
                db.execute("insert or replace into prefs values (?,?)",(key,str(value)[:2048]))
            try:
                theme=appearance.read_text(encoding="utf-8").strip()
            except (OSError,UnicodeError):
                theme="system"
            return {"storage":str(self.root/"originals"),**dict(db.execute("select * from prefs")),
                    "appearance":theme if theme in ("light","dark") else "system"}

    def record(self,meta):
        with self.lock,self.db() as db:
            row=db.execute("select id,meta from items where source=? and accession=?",
                           (meta["source"],meta["accession"])).fetchone()
            uid=row["id"] if row else str(uuid4())
            if row:
                old=json.loads(row["meta"])
                meta={**old,**meta}
            db.execute("""insert into items(id,source,accession,meta) values(?,?,?,?)
                on conflict(id) do update set meta=excluded.meta""",
                (uid,meta["source"],meta["accession"],json.dumps(meta)))
            return uid

    def details(self,uid):
        with self.db() as db:
            row=db.execute("select * from items where id=?",(uid,)).fetchone()
            if not row:
                raise ValueError("Unknown library record.")
            local=[dict(x) for x in db.execute("""select files.*,path,bytes from files
                  join original using(sha) where item=? order by files.rowid desc""",(uid,))]
            history=[dict(x) for x in db.execute("select * from events where item=? order by rowid desc",(uid,))]
            return dict(json.loads(row["meta"]),id=uid,saved=bool(row["saved"]),local=local,history=history)

    def saved(self):
        with self.db() as db:
            ids=[r[0] for r in db.execute("select id from items where saved=1 order by rowid desc")]
        return [self.details(uid) for uid in ids]

    def edit(self,uid,changes):
        with self.lock,self.db() as db:
            current=self.details(uid)
            meta=json.loads(db.execute("select meta from items where id=?",(uid,)).fetchone()[0])
            for k in ("notes","tags","collection"):
                if k in changes:
                    meta[k]=str(changes[k])[:8000]
            if "favorite" in changes:
                meta["favorite"]=bool(changes["favorite"])
            saved=bool(changes.get("saved",True))
            if not saved:
                meta["favorite"]=False
            db.execute("update items set saved=?,meta=? where id=?",(saved,json.dumps(meta),uid))
            db.execute("insert into events values(?,?,?,?)",(uid,now(),"Updated" if saved else "Archived",current["accession"]))
        return self.details(uid)

    def discover(self,source,q,page,offline=False):
        offline = offline or self.offline
        key=json.dumps([source,q.strip(),page])
        with self.db() as db:
            cached=db.execute("select * from searches where key=?",(key,)).fetchone()
        notice=""
        if offline or (cached and time.time()-cached["stamp"]<1800):
            notice="Offline cache" if offline else "Cached results"
        else:
            try:
                ids=[self.record(m) for m in sources.search(source,q,page)]
                with self.db() as db:
                    db.execute("insert or replace into searches values(?,?,?)",(key,time.time(),json.dumps(ids)))
            except (OSError,ValueError,KeyError,TypeError):
                if not cached:
                    raise
                notice="Provider unavailable · showing cached results"
        if notice:
            if not cached:
                raise ValueError("No cached results for this query and page.")
            ids=json.loads(cached["ids"])
        return dict(rows=[self.details(uid) for uid in ids],notice=notice)

    def location(self):
        root=Path(self.prefs()["storage"])
        root.mkdir(mode=0o700,parents=True,exist_ok=True)
        return root

    def commit(self,uid,spec,path,jid=None):
        sha=digest(path)
        name=spec["name"]
        checksum=spec.get("checksum")
        if checksum:
            algo,expected=checksum.split(":",1)
            if algo not in ("md5","sha256") or digest(path,algo)!=expected.lower():
                raise ValueError("Repository checksum mismatch.")
        if not path.stat().st_size:
            raise ValueError("Empty transfer.")
        if name.lower().endswith(".gz"):
            with gzip.open(path) as f:
                for _ in iter(lambda:f.read(CHUNK),b""):
                    pass
        if uid is None:
            uid=self.record(sources.item("Import",sha,name,"User-imported file","",[]))
        with self.lock,self.db() as db:
            if jid and db.execute("select state from jobs where id=?",(jid,)).fetchone()[0]!="Running":
                raise InterruptedError
            prior=db.execute("select * from original where sha=?",(sha,)).fetchone()
            size=path.stat().st_size
            if prior and Path(prior["path"]).is_file():
                if digest(Path(prior["path"]))!=sha:
                    raise ValueError("Existing original failed integrity check.")
                path.unlink()
                action="Reused identical bytes"
            else:
                ext=suffix(name)
                dest=path.with_name(sha+"."+ext+(".gz" if ext!="gz" and name.lower().endswith(".gz") else ""))
                if dest.exists() and digest(dest)!=sha:
                    raise ValueError("Storage conflict. No original was replaced.")
                path.replace(dest)
                db.execute("insert or replace into original values (?,?,?)",(sha,str(dest),size))
                action="Downloaded" if spec.get("url") else "Imported"
            db.execute("insert or ignore into files values (?,?,?,?,?)",(uid,name,sha,spec.get("url"),now()))
            db.execute("insert into events values(?,?,?,?)",(uid,now(),action,name))
            db.execute("update items set saved=1 where id=?",(uid,))
            if jid:
                db.execute("update jobs set state='Complete',detail='SHA-256 recorded' where id=?",(jid,))
        return uid

    def import_file(self,stream,name,size):
        if not 0<size<=128*1024**3 or Path(name).name!=name or len(name)>255:
            raise ValueError("Invalid input name or size.")
        suffix(name)
        path=self.location()/(str(uuid4())+".part")
        space(path.parent,size)
        try:
            with path.open("xb") as out:
                while size:
                    block=stream.read(min(size,CHUNK))
                    if not block:
                        raise ValueError("Truncated file.")
                    out.write(block)
                    size-=len(block)
            return self.details(self.commit(None,{"name":name},path))
        finally:
            path.unlink(missing_ok=True)

    def original(self,uid,sha):
        for row in self.details(uid)["local"]:
            if row["sha"]==sha:
                path=Path(row["path"])
                if digest(path)!=sha:
                    raise ValueError("Original failed SHA-256 verification.")
                return path,row["name"]
        raise ValueError("Unknown file.")

    def set_offline(self, enabled):
        if type(enabled) is not bool:
            raise ValueError("Choose a transfer mode.")
        with self.lock,self.db() as db:
            if enabled:
                db.execute("update jobs set state='Interrupted',detail='Paused offline. Retry to resume.' where state='Queued'")
            self.offline = enabled
        return enabled

    def enqueue(self,uid,index):
        spec=self.details(uid)["files"][index]
        suffix(spec["name"])
        jid=str(uuid4())
        part=self.location()/(jid+".part")
        with self.lock,self.db() as db:
            if self.offline:
                raise ValueError("Offline. Enable public search to download.")
            if db.execute("select 1 from jobs where item=? and spec=? and state in ('Running','Queued')",
                          (uid,json.dumps(spec))).fetchone():
                raise ValueError("Already queued.")
            db.execute("insert into jobs values (?,?,?,?,'Queued','','')",(jid,uid,json.dumps(spec),str(part)))
        self.start()
        return jid

    def start(self):
        with self.lock:
            if not self.working:
                self.working=True
                threading.Thread(target=self.worker,daemon=True).start()

    def jobs(self):
        with self.lock,self.db() as db:
            return [dict(id=r["id"],item=r["item"],state=r["state"],detail=r["detail"],
                    name=json.loads(r["spec"])["name"],**self.active.get(r["id"],{}))
                    for r in db.execute("select * from jobs order by rowid desc")]

    def control(self,jid,retry=False):
        with self.lock,self.db() as db:
            if retry and self.offline:
                raise ValueError("Offline. Enable public search before retrying.")
            if retry and jid in self.active:
                raise ValueError("Wait for the interrupted request to stop before retrying.")
            if retry:
                db.execute("update jobs set state='Queued',detail='' where id=? and state in ('Failed','Cancelled','Interrupted')",(jid,))
            else:
                db.execute("update jobs set state='Cancelled' where id=? and state in ('Queued','Running')",(jid,))
        if retry:
            self.start()

    def worker(self):
        while True:
            with self.lock,self.db() as db:
                row=db.execute("select * from jobs where state='Queued' order by rowid limit 1").fetchone()
                if self.offline or not row:
                    self.working=False
                    return
                jid=row["id"]
                db.execute("update jobs set state='Running' where id=?",(jid,))
                self.active[jid]={}
            try:
                self.transfer(row)
                state,detail="Complete","SHA-256 verified"
            except InterruptedError:
                state,detail="Cancelled",""
            except Exception as e:
                state,detail="Failed",str(e)[:220]
                if isinstance(e,(ValueError,gzip.BadGzipFile,EOFError)):
                    with self.db() as db:
                        db.execute("update jobs set validator='' where id=?",(jid,))
            with self.lock,self.db() as db:
                self.active.pop(jid,None)
                db.execute("update jobs set state=?,detail=? where id=? and state='Running'",(state,detail,jid))
                logging.info(json.dumps(dict(event="transfer",id=jid,status=state)))

    def transfer(self,row):
        spec=json.loads(row["spec"])
        jid=row["id"]
        part=Path(row["part"])
        offset=part.stat().st_size if part.exists() and row["validator"] else 0
        headers={"Range":f"bytes={offset}-","If-Range":row["validator"]} if offset else {}
        try:
            response=sources.connect(spec["url"],headers)
        except HTTPError as e:
            if e.code!=416 or not offset:
                raise
            response=sources.connect(spec["url"])
        with response as r:
            if r.status==206:
                matched=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
                if (not offset or not matched or int(matched[1])!=offset
                        or int(matched[2])+1!=int(matched[3])):
                    raise ValueError("Invalid resume range.")
            elif r.status==200:
                offset=0
            else:
                raise ValueError("Unexpected transfer status.")
            if "text/html" in r.headers.get("Content-Type",""):
                raise ValueError("Repository returned HTML instead of the requested file.")
            total=int(r.headers.get("Content-Length",0))+offset if r.headers.get("Content-Length") else spec.get("size")
            if r.status==206:
                if total and total!=int(matched[3]):
                    raise ValueError("Invalid partial transfer length.")
                total=int(matched[3])
            validator=r.headers.get("ETag") or r.headers.get("Last-Modified","")
            if offset and validator!=row["validator"]:
                raise ValueError("Remote version changed during resume.")
            space(part.parent,(total or offset)-offset)
            with self.db() as db:
                db.execute("update jobs set validator=? where id=?",(validator,jid))
            start=time.monotonic()
            done=offset
            with part.open("ab" if offset else "wb") as out:
                while True:
                    block=r.read(CHUNK)
                    if not block:
                        break
                    with self.db() as db:
                        if db.execute("select state from jobs where id=?",(jid,)).fetchone()[0]!="Running":
                            raise InterruptedError
                    if not total:
                        space(part.parent,len(block))
                    out.write(block)
                    done+=len(block)
                    rate=(done-offset)/max(0.001,time.monotonic()-start)
                    self.active[jid]=dict(done=done,total=total,speed=rate,eta=(total-done)/rate if total else None)
        expected=spec.get("size") or total
        if expected and done<expected:
            raise OSError("Partial transfer. Retry to resume if supported.")
        if (total and done!=total) or (expected and done!=expected):
            raise ValueError("Repository size mismatch.")
        self.active[jid]["checking"]=True
        self.commit(row["item"],spec,part,jid)
