"""Display-only chemistry and partner substitutions on saved, protein-aligned frames."""
import json
from pathlib import Path

import numpy as np

from .records import require


def ligand(g):
    """Map checked chemistry onto solute indices. Never edit the simulation graph."""
    atoms, split = g["atoms"], g["split"]
    heavy = [i for i in range(split, len(atoms)) if atoms[i]["element"] != "H"]
    if g.get("example") == "1IEP":
        graph = json.loads(Path(__file__).parents[1].joinpath("imatinib-graph.json").read_text())
        by_name = {atoms[i]["depositedName"]: i for i in heavy}
        ids = [by_name.get(name) for name in graph["names"]]
        require(None not in ids and len(set(ids)) == len(heavy) == len(ids)
                and [atoms[i]["element"] for i in ids] == graph["atoms"], "STI label mismatch.")
        labels = graph["labels"]
        rings = graph["roles"]["rings"]
        bonds = graph["bonds"]
    elif g.get("example") == "docking":
        from rdkit import Chem
        src = g["source"]["docking"]
        mol = Chem.MolFromSmiles(src["smiles"])
        mapping = src["graphToPose"]
        require(mol is not None and mol.GetNumAtoms() == len(heavy)
                and sorted(mapping) == list(range(len(heavy)))
                and Chem.GetFormalCharge(mol) == src["charge"], "Unknown ligand graph.")
        ids = [heavy[k] for k in mapping]
        require([atoms[i]["element"] for i in ids] == [a.GetSymbol() for a in mol.GetAtoms()],
                "Ligand mapping changed.")
        labels = [dict(hybridization=str(a.GetHybridization()), charge=a.GetFormalCharge(),
                       stereo=str(a.GetChiralTag())) for a in mol.GetAtoms()]
        rings = [r for r in mol.GetRingInfo().AtomRings() if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()) for b in mol.GetBonds()]
    else:
        return {}, [], {}
    orders = {tuple(sorted((ids[i], ids[j]))): order for i,j,order,*_ in bonds}
    nodes = set(ids)
    original = {tuple(sorted((i,j))): rest[0] if rest else None for i,j,*rest in g["bonds"]
                if i in nodes and j in nodes}
    require(orders.keys() == original.keys() and (g["example"] == "1IEP" or original == orders),
            "Ligand edge mapping changed.")
    return dict(zip(ids, labels)), [[ids[i] for i in ring] for ring in rings], orders


def annotate(g, result):
    if g.get("example") == "docking":
        result["startingPose"] = dict(g["source"]["docking"], preparation=g["source"]["preparation"])
    elif g.get("example") == "1IEP":
        from . import abl
        data, src = abl.load(), g["source"]
        matches = [p for p in data["poses"] if (p["run"],p["rank"]) == (src["run"],src["rank"])]
        require(src["packageSHA256"] == abl.RESOURCE and src["ligandSHA256"] == data["ligandSHA"]
                and src["cifSHA256"] == data["archive"] and len(matches) == 1
                and g["poseEvidence"]["score"] == matches[0]["score"], "Unknown 1IEP origin.")
        result["ablStart"] = dict(run=src["run"],rank=src["rank"],score=matches[0]["score"])
    labels, _, orders = ligand(g)
    result["ligandLabels"] = {str(i): label for i, label in labels.items()}
    result["displayOrders"] = [orders.get(tuple(sorted((i,j))), rest[0] if rest else None)
                               for i,j,*rest in g["bonds"]]


def geometry(d, h, a):
    u, v = d-h, a-h
    dh, ha, da = (float(np.linalg.norm(z)) for z in (u,v,d-a))
    if min(dh, ha) < 1e-7:
        return None
    cosine = float(np.dot(u,v)/(dh*ha))
    angle = float(np.degrees(np.arccos(np.clip(cosine,-1.,1.))))
    return [da, ha, angle, .7 <= dh <= 1.25 and .001 < ha <= 2.5 and 2. <= da <= 3.5 and cosine <= -.5]


def freeze(trio, split, ref, frames, row, base):
    if not trio:
        return []
    origin = 0 if base is None else base
    def compare(s, x):
        if (s in row["image"] or base in row["image"]
                or any(min(origin,s) < j <= max(origin,s) for j in row["jumps"])):
            return None
        return [geometry(*(x[i] if ((i < split and res) or (i >= split and lig)) else ref[i]
                           for i in trio)) for res,lig in ((0,0),(1,0),(0,1),(1,1))]
    return [compare(s,x) for s,x in enumerate(frames)]


def plane(points):
    center = points.mean(axis=0)
    _, scale, vt = np.linalg.svd(points-center, full_matrices=False)
    if scale[1] <= 1e-5 or np.max(np.abs((points-center) @ vt[-1])) > .3:
        return None
    return center, vt[-1]


def screens(probe, g, frames, row):
    """Additional geometry flags. They never change the original contact fingerprint."""
    split, atoms = g["split"], g["atoms"]
    protein = probe["backbone"] + probe["side"]
    elem = [a["element"] for a in atoms]
    other = [i for i in range(split,len(atoms)) if elem[i] != "H"]
    names = {atoms[i]["id"].split(":")[-1]: i for i in protein}
    res = atoms[protein[0]]["residue"]
    labels,rings,_ = ligand(g)
    arom = {"PHE":"CG CD1 CE1 CZ CE2 CD2", "TYR":"CG CD1 CE1 CZ CE2 CD2",
            "TRP":"CD2 CE2 CZ2 CH2 CZ3 CE3", "HIS":"CG ND1 CE1 NE2 CD2"}
    ring = [names.get(k) for k in arom.get(res,"").split()]
    if None in ring:
        ring = []
    positive = {"ARG":["NH1","NH2","NE"],"LYS":["NZ"]}.get(res,[])
    negative = {"ASP":["OD1","OD2"],"GLU":["OE1","OE2"]}.get(res,[])
    pos = [names[k] for k in positive if k in names]
    neg = [names[k] for k in negative if k in names]
    cations = [i for i,a in labels.items() if a["charge"] > 0]
    anions = [i for i,a in labels.items() if a["charge"] < 0]
    mixed = [(i,j) for i in protein for j in other if
             (elem[i]=="C" and elem[j] in ("N","O")) or (elem[j]=="C" and elem[i] in ("N","O"))]
    hs = {}
    for i,j,*_ in g["bonds"]:
        if elem[i]=="H":
            i,j = j,i
        if elem[i]=="C" and elem[j]=="H":
            hs.setdefault(i,[]).append(j)
    flags = {}
    def flag(key, mask):
        flags[key] = [None if j in row["image"] else bool(hit) for j,hit in enumerate(mask)]
    def close(pairs, limit):
        mask = np.zeros(len(frames), bool)
        for i,j in pairs:
            mask |= np.linalg.norm(frames[:,i]-frames[:,j],axis=1)<=limit
        return mask
    flag("mixed",close(mixed,4.))
    weak = np.zeros(len(frames),bool)
    for i,j in mixed:
        c,o = (i,j) if elem[i]=="C" else (j,i)
        if elem[o]!="O":
            continue
        for h in hs.get(c,[]):
            u,v = frames[:,c]-frames[:,h], frames[:,o]-frames[:,h]
            dh,ha,da = (np.linalg.norm(z,axis=1) for z in (u,v,u-v))
            weak |= ((dh>=.8)&(dh<=1.25)&(ha>.001)&(ha<=2.7)&(da>=2.)&(da<=3.8)
                     &((u*v).sum(axis=1)<=-.5*dh*ha))
    if hs:
        flag("cho",weak)
    if labels:
        flag("ionic",close([(i,j) for group,lig in ((pos,anions),(neg,cations))
                            for i in group for j in lig],4.))
        stacked,cp = [],[]
        def over(p,point):
            v = p[0]-point
            z = abs(v@p[1])
            return 2.5<=z and np.linalg.norm(v)<=6. and v@v-z*z<=4.
        if not ring and not pos:
            flag("pi", [False]*len(frames))
            flag("cation", [False]*len(frames))
        for frame in (frames if ring or pos else ()):
            a = plane(frame[ring]) if ring else None
            planes = [p for ids in rings if len(ids) in (5,6) and (p:=plane(frame[ids]))]
            cp.append(any(over(p,frame[i]) for i in pos for p in planes)
                      or (a is not None and any(over(a,frame[i]) for i in cations)))
            def parallel(b):
                v = a[0]-b[0]
                return (abs(a[1]@b[1])>=np.cos(np.pi/6) and np.linalg.norm(v)<=5.5 and
                        all(abs(v@p[1])>=3 and v@v-(v@p[1])**2<=4 for p in (a,b)))
            stacked.append(a is not None and any(parallel(b) for b in planes))
        if stacked:
            flag("pi",stacked)
            flag("cation",cp)
    row["screens"] = flags
    row["changes"] = {k:[j for j in range(1,len(m)) if None not in m[j-1:j+1] and m[j-1]!=m[j]]
                      for k,m in flags.items()}
