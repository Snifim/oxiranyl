"""Descriptive summaries. No pose fitting and no inferred physical time."""
from collections import Counter, defaultdict

import numpy as np

from .records import require


def align(x, ids):
    ref = x[0,ids]
    origin = ref.mean(axis=0)
    out = []
    for frame in x:
        offset = frame[ids].mean(axis=0)
        u, s, vt = np.linalg.svd((frame[ids]-offset).T @ (ref-origin))
        require(s[1] > 1e-8, "Alignment atoms are collinear.")
        sign = np.linalg.det(u @ vt)
        u[:,-1] *= 1 if sign > 0 else -1
        out.append((frame-offset) @ u @ vt + origin)
    return np.asarray(out)


def rms(d):
    return np.sqrt(np.mean(np.sum(d*d, axis=-1), axis=-1)).round(6).tolist()


def groups(x, fragments, reference=None):
    result = {}
    for name, ids in fragments.items():
        part = x[:,ids]
        centered = part-part.mean(axis=0)
        row = dict(rmsd=rms(part-part[:1]), spread=rms(centered),
                   meanSpread=float(np.sqrt((centered**2).sum(axis=-1).mean())))
        if reference is not None and max(ids) < reference.shape[1]:
            row["experiment"] = rms(part-reference[:,ids])
        result[name] = row
    return result


def geometry(x, atoms, edges, ligand, fragments=None, *, include_frames=False, acceptor_indices=(), mapped_ligand=False):
    """A frame contributes at most once per residue contact and per D-H-A triple."""
    from scipy.spatial import cKDTree
    contacts, hb = Counter(), Counter()
    frames = defaultdict(list)
    grouped = {k:Counter() for k in (fragments or {})}
    ligand = set(ligand)
    lig = [i for i in sorted(ligand) if atoms[i][1] not in ("H","D")]
    rec = [i for i,a in enumerate(atoms) if i not in ligand and a[1] not in ("H","D")]
    adj = defaultdict(set)
    for i,j in edges:
        adj[i].add(j)
        adj[j].add(i)
    donors = [(d,h) for h,a in enumerate(atoms) if a[1]=="H" and len(adj[h])==1
              for d in adj[h] if atoms[d][1] in ("N","O")]
    # Only terminal carbon-bound oxygen or explicit water. Never invent an H.
    acceptors = [i for i,a in enumerate(atoms) if a[1]=="O" and
                 sorted(atoms[j][1] for j in adj[i]) in (["C"],["H","H"])]
    # Prepared STI uses a pinned, charge-aware nitrogen list. Never infer N
    # acceptors from element alone, or from a display-only docking graph.
    if mapped_ligand:
        # Use only the mapped ligand graph. A carbonyl must not enter twice.
        acceptors = [i for i in acceptors if i not in ligand]
    acceptors = list(dict.fromkeys([*acceptors, *acceptor_indices]))
    for frame_index, frame in enumerate(x):
        if lig and rec:
            distances = cKDTree(frame[lig]).query(frame[rec])[0]
            contacts.update({atoms[rec[j]][2] for j,d in enumerate(distances) if d<=4.})
            for k,counts in grouped.items():
                ids = fragments[k]
                d = cKDTree(frame[ids]).query(frame[rec])[0]
                counts.update({atoms[rec[j]][2] for j,v in enumerate(d) if v<=4.})
        if donors and acceptors:
            tree = cKDTree(frame[acceptors])
            query = frame[[d for d,_ in donors]]
            require(tree.query_ball_point(query,3.5,return_length=True).max()<=128,
                    "Too many overlapping donor and acceptor sites.")
            near = tree.query_ball_point(query,3.5)
            for (d,h), hits in zip(donors,near):
                for slot in hits:
                    a = acceptors[slot]
                    if a in adj[d] or atoms[d][2]==atoms[a][2] or (ligand and ((d in ligand)==(a in ligand))):
                        continue
                    u,v = frame[d]-frame[h],frame[a]-frame[h]
                    dh,ha = np.linalg.norm(u),np.linalg.norm(v)
                    if (0.7 <= dh <= 1.25 and 0.001 < ha <= 2.5 and np.linalg.norm(u-v)>=2.
                            and np.dot(u,v)/(dh*ha) <= -0.5):
                        hb[(d,h,a)] += 1
                        if include_frames:
                            frames[(d,h,a)].append(frame_index)
    hits = []
    for key, count in sorted(hb.items(), key=lambda it:(-it[1],it[0])):
        row = dict(atoms=list(key), count=count)
        if include_frames:
            row["activeFrames"] = frames[key]  # zero-based like atom indices
        hits.append(row)
    def rows(counts):
        return [dict(residue=k,count=v) for k,v in sorted(counts.items(),key=lambda it:(-it[1],it[0]))]
    return (rows(contacts), hits,
            bool(donors and acceptors), {k:rows(v) for k,v in grouped.items()})


def analyze(r, x):
    if "fit" in r:
        x = align(x, r["fit"])
    reference = np.asarray(r["reference"]) if "reference" in r else None
    fragments = groups(x,r["groups"],reference)
    fluct = np.mean(np.sum((x-x.mean(axis=0))**2,axis=2),axis=0)
    residues = defaultdict(list)
    for i,atom in enumerate(r["atoms"]):
        residues[atom[2]].append(i)
    by_res = {name:float(np.sqrt(fluct[ids].mean())) for name,ids in residues.items()}
    contacts,hb,supported,local = [],[],False,{}
    if r["kind"] != "mode":
        ligand = r.get("ligand",[])
        parts = {}
        if r["kind"]=="poses":
            require(len(r["groups"])<=24, "Too many pose fragments.")
            heavy = {i for i in ligand if r["atoms"][i][1] not in ("H","D")}
            parts = {k:ids for k,ids in r["groups"].items() if set(ids)<=heavy}
        contacts,hb,supported,local = geometry(
            x, r["atoms"], r["bonds"], ligand, parts,
            include_frames=r["kind"] in ("md","trajectory"))
    out = dict(fragmentContacts=local, groups=fragments, atomRMSF=np.sqrt(fluct).round(6).tolist(),
               residueRMSF=by_res, contacts=contacts, hydrogen=hb, hydrogenSupported=supported,
               frames=len(x), alignment="Cα to first frame" if "fit" in r else "original frame")
    if "fit" in r:
        out["aligned"] = x.round(6).tolist()
    return out
