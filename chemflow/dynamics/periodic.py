"""Optional full-system observations. Never deserialize a checkpoint for analysis."""
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import zipfile

import numpy as np

from .records import require


def encode(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",",":")).encode()


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def begin(db, state, doc, directory, legs):
    info = state["info"]
    n = info["particles"]
    atoms = doc["topology"]["atoms"]
    extra = doc.pop("_periodic")
    require(len(atoms)==info["solute"] and len(atoms)+len(extra["atoms"])==n,
            "Water topology differs from the prepared system.")
    topo = encode(dict(solute=doc["topology"],solvent=extra,particleCount=n, indexBase=0))
    key = sha(topo)
    saved = info.get("periodicTopology")
    if saved is None:
        require(state["step"]==state["leg"]==0, "Missing periodic topology.")
        db.execute("INSERT INTO periodic_topology VALUES(1,?)",(topo,))
        info["periodicTopology"]=key
    else:
        require(key==saved, "Full-system atom order changed.")
    remaining = legs*(state["plan"]["intervals"]+1)-db.execute("SELECT count(*) FROM periodic").fetchone()[0]
    reserve = (n*12+4096)*remaining*2 + 128*1024*1024
    require(shutil.disk_usage(directory).free>reserve, "Insufficient storage for full trajectory and checkpoints.")


def metadata(state, source, leg, sample):
    p = state["plan"]
    step = sample*(p["steps"]//p["intervals"])
    return dict(leg=leg,sample=sample,step=step+2*p["equil"],ps=step*p["timestepFs"]*.001,
                count=state["info"]["particles"],source=source,topology=state["info"]["periodicTopology"],
                distance="angstrom",xyz="float32-le",box="float64-le")


def save(db, state, source, leg, sample, positions, box):
    m = metadata(state,source,leg,sample)
    coords = np.asarray(positions,dtype="<f4")
    vectors = np.asarray(box,dtype="<f8")
    require(coords.shape==(m["count"],3) and vectors.shape==(3,3)
            and np.isfinite(coords).all() and np.isfinite(vectors).all() and np.linalg.det(vectors)>0,
            "Invalid raw periodic coordinates or box.")
    x,b = coords.tobytes(),vectors.tobytes()
    db.execute("INSERT INTO periodic VALUES(?,?,?,?,?)",(leg,sample,x,b,sha(encode(m)+x+b)))


def checked(db, state, source, expected, output=None):
    require(db.execute("SELECT count(*) FROM periodic").fetchone()[0]==expected,
            "Periodic frame count differs from the checkpoint.")
    info = state["info"] or {}
    if not expected and "periodicTopology" not in info:
        return
    row = db.execute("SELECT data FROM periodic_topology WHERE id=1").fetchone()
    require(row and sha(row[0])==info["periodicTopology"], "Damaged full-system topology.")
    if output:
        output.writestr("topology.json",row[0])
    records = []
    matched = 0
    query = """SELECT p.leg,p.sample,p.xyz,p.box,p.hash,f.metrics FROM periodic p
               JOIN frames f USING(leg,sample) ORDER BY p.leg,p.sample"""
    for i,(leg,sample,x,b,checksum,text) in enumerate(db.execute(query)):
        require((leg,sample)==divmod(i,state["plan"]["intervals"]+1),"Discontinuous periodic record.")
        matched += 1
        m = metadata(state,source,leg,sample)
        require(len(x)==12*m["count"] and len(b)==72 and sha(encode(m)+x+b)==checksum,
                "Full-system coordinates or identity changed.")
        box = np.frombuffer(b,dtype="<f8").reshape(3,3)
        volume = float(np.linalg.det(box))*.001
        require(np.isfinite(np.frombuffer(x,dtype="<f4")).all() and np.isfinite(box).all()
                and volume>0 and math.isclose(volume,json.loads(text)["volume"],rel_tol=1e-7),
                "Invalid periodic values or box units.")
        if output:
            path = f"run-{leg+1}/sample-{sample+1}"
            output.writestr(path+".xyz.bin",x)
            output.writestr(path+".box.bin",b)
            records.append(dict(**m,path=path,xyzSHA256=sha(x),boxSHA256=sha(b)))
    require(matched==expected, "Missing periodic sample or parent frame.")
    if output:
        return records


def export(root,key,revision):
    from . import solvent_runs as runs
    with runs.study(root,key,True) as db:
        db.execute("PRAGMA query_only=ON")
        db.execute("BEGIN")
        state,_=runs.restore(db,key)
        require(state["plan"].get("fullTrajectory") and state["leg"] and
                runs.view_revision(db,state)==revision, "Reopen a batch recorded with full trajectories.")
        runs.check_resume(db,state)
        expected = db.execute("SELECT count(*) FROM periodic").fetchone()[0]
        require(shutil.disk_usage(root).free>expected*(12*state["info"]["particles"]+4096)+67108864,
                "Insufficient space for trajectory export.")
        with tempfile.TemporaryDirectory(dir=root) as folder:
            tmp = Path(folder)/"frames.zip"
            with zipfile.ZipFile(tmp,"x",allowZip64=True) as out:
                frames = checked(db,state,runs.frame_source(state),expected,out)
                manifest = dict(schema="oxiranyl-periodic/1",key=key,viewRevision=revision,
                    plan=state["plan"],info=state["info"],build=state["build"],completeRuns=state["leg"],
                    createdUTC=state["createdUTC"],step=state["step"],
                    incomplete=state["leg"]<len(runs.schedule(state["plan"])),
                    schedule=runs.schedule(state["plan"]),frames=frames,
                    convention="Raw positions, no fit or wrapping. Row-major xyz and box vectors. "
                               "Indices zero based. Time from production start. Includes committed partial runs.")
                out.writestr("manifest.json",encode(manifest))
            with zipfile.ZipFile(tmp) as audit:
                require(audit.testzip() is None and sha(audit.read("topology.json"))==state["info"]["periodicTopology"]
                        and audit.read("manifest.json")==encode(manifest),"Archive readback failed.")
                for r in frames:
                    for part in ("xyz","box"):
                        require(sha(audit.read(r["path"]+"."+part+".bin"))==r[part+"SHA256"],
                                "Coordinate readback failed.")
            name = key+"-"+sha(encode(manifest))[:16]+".zip"
            try:
                os.link(tmp,root/name)
            except FileExistsError:
                raise ValueError("This export already exists. Keep or move the earlier ZIP first.") from None
            return dict(trajectory=dict(file=name,frames=expected,bytes=tmp.stat().st_size))
