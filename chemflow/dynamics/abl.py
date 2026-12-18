"""Pinned noncovalent model for the saved public imatinib study. No runtime typing."""
import base64
import hashlib
import json
import math
from pathlib import Path
import zlib

import numpy as np
from scipy.spatial import cKDTree

from .records import digest, require
from .complexes import attach

RESOURCE = "59299f7688e4a124eee3b00ed26902d0605f22a38e5736102e76ab344442ad94"


def load():
    raw = Path(__file__).with_name("abl16.json").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == RESOURCE, "Changed 1IEP parameters. Reinstall the verified package.")
    return json.loads(raw)


def open_abl(job):
    require(job.get("confirmed") is True, "Review the 1IEP model before opening.")
    data = load()
    run, rank = job.get("run"), job.get("rank")
    selected = [p for p in data["poses"] if (p["run"],p["rank"]) == (run,rank)]
    require(type(run) is int and type(rank) is int and len(selected)==1, "Unknown saved 1IEP pose.")
    pose = selected[0]

    def unpack(key):
        return zlib.decompress(base64.b64decode(data[key],validate=True)).decode("ascii")

    name = f"Imatinib · 1IEP A · run {run} · pose {rank}"
    doc,(system,info) = attach(dict(topology=unpack("topology"),coordinates=unpack("coordinates"),
                                    ligand="STI",reviewed=True,confirmed=True,source=name))
    g = doc["topology"]
    n = g["split"]
    atoms = g["atoms"]
    charges = info["partialCharges_e"]
    require(n==4411 and len(atoms)==4480 and abs(sum(charges[n:])-1)<1e-6 and
            abs(sum(charges)+8)<1e-5, "Unexpected AMBER particle inventory or net charge.")
    info.update(field="ff14SB + GAFF2 / AM1-BCC", parameterSHA256=RESOURCE,
                model="1IEP A 225–498 · charged termini · HIE · STI +1 · vacuum · no ions or water",
                review="Exploratory. GAFF2 includes analogous and default terms.")
    doc["xyz"][n:] = pose["xyz"]
    x = np.asarray(doc["xyz"])
    require(np.isfinite(x).all() and not cKDTree(x).query_pairs(.3) and
            all(.4<math.dist(x[i],x[j])<3 for i,j,_ in g["bonds"]),
            "Unusable 1IEP starting geometry. Choose a different saved pose.")
    g["bonds"] = [b for b in g["bonds"] if max(b[:2])<n] + [[n+i,n+j,v] for i,j,v in data["orders"]]
    g["poseEvidence"] = dict(score=pose["score"],reference=data["reference"],maps=[],protein=data["receptor"])
    g["source"].update(packageSHA256=RESOURCE,ligandSHA256=data["ligandSHA"],cifSHA256=data["archive"],
                       run=run,rank=rank,model=info["model"])
    g["example"] = "1IEP"
    g["ligand"] = "Lig"
    g["additionalAcceptors"] = [n+i for i in data["nitrogen"]]
    for i,a in enumerate(atoms):
        _,num,symbol = a["id"].split(":")
        a["id"] = f"A:{int(num)+224}:{symbol}" if i<n else f"Lig:1:{symbol}"
        if i>=n:
            a["residue"]="LIG"
            if i<n+37:
                a["depositedName"]=data["ccdNames"][i-n]
                a["poseIndex"]=i-n
        if a["element"]=="H" or i==n-1:
            a["modeled"]=True
    # Compare every heavy atom to the unchanged source snapshot before enabling calculations.
    if "mapping" in job:
        mapping=job["mapping"]
        require(job.get("source")==data["archive"] and isinstance(mapping,list) and len(mapping)==2266,
                "Expected the original 1IEP chain A and saved imatinib.")
        original={a["id"]:a for a in mapping}
        require(len(original)==len(mapping), "Duplicate mapped atom.")
        for i,a in enumerate(atoms):
            if a.get("modeled"): continue
            other=original.pop(a["id"],None)
            require(other and other["element"]==a["element"] and other["residue"]==a["residue"]
                    and other["ligand"]==(i>=n) and math.dist(other["xyz"],x[i])<.001,
                    "1IEP identity or coordinates differ. Return to the original pose.")
        require(not original,"Unmatched saved atoms.")
    doc.update(original=digest(doc["xyz"]),revision=digest(g))
    return doc,(system,info)
