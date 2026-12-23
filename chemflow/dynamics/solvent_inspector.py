"""Read-only residue traces from checked, Cα-aligned snapshots. No fitting or integration."""
from collections import Counter
import hashlib
import json

import numpy as np

from . import complexes, solvent_metrics
from .records import require

BACKBONE = {"N", "CA", "C", "O", "OXT"}
GAMMA = dict.fromkeys("ARG ASN ASP GLN GLU HIS HIE HID HIP LEU LYS MET PHE PRO TRP TYR".split(), "CG")
GAMMA.update(SER="OG", THR="OG1", CYS="SG", CYX="SG", VAL="CG1", ILE="CG1")


def parts(g, key):
    ids = {i for i, a in enumerate(g["atoms"][:g["split"]]) if a["id"].rsplit(":", 1)[0] == key}
    require(ids, "Unknown receptor residue.")
    atoms = g["atoms"]
    names = {atoms[i]["id"].split(":")[-1]: i for i in ids}
    require(len(names) == len(ids), "Ambiguous atom names.")
    neighbors = {i: set() for i in ids}
    for i, j, *_ in g["bonds"]:
        if i in ids and j in ids:
            neighbors[i].add(j)
            neighbors[j].add(i)
    main = {i for name, i in names.items() if name in BACKBONE}
    for i in ids:
        if atoms[i]["element"] == "H":
            require(len(neighbors[i]) == 1, "Unassigned residue hydrogen.")
            if neighbors[i] & main:
                main.add(i)
    fourth = GAMMA.get(atoms[min(ids)]["residue"])
    chi = [names.get(name) for name in ("N", "CA", "CB", fourth)]
    if None in chi or not all(j in neighbors[i] for i,j in zip(chi, chi[1:])):
        chi = []
    return sorted(main), sorted(ids-main), chi


def torsion(points):
    """Signed dihedral in degrees. Undefined for a zero axis or collinear plane."""
    a, b, c, d = points
    axis = c-b
    length = np.linalg.norm(axis)
    if length < 1e-7:
        return None
    axis /= length
    v = a-b - (a-b).dot(axis)*axis
    w = d-c - (d-c).dot(axis)*axis
    if min(np.linalg.norm(v), np.linalg.norm(w)) < 1e-7:
        return None
    return float(np.degrees(np.arctan2(np.cross(axis, v).dot(w), v.dot(w))))


def episodes(mask, times):
    """Report spans between observed endpoints, never extrapolate past a sample."""
    starts = [i for i,b in enumerate(mask) if b and (not i or not mask[i-1])]
    ends = [i for i,b in enumerate(mask) if b and (i+1 == len(mask) or not mask[i+1])]
    return [dict(first=a, last=b, spanPs=round(times[b]-times[a], 6),
                 leftCensored=a == 0, rightCensored=b == len(mask)-1) for a,b in zip(starts,ends)]


def inspect(db, doc, system, state, key):
    g = doc["topology"]
    atoms, split = g["atoms"], g["split"]
    main, side, chi = parts(g, key)
    params = solvent_metrics.pair_parameters(system, split)
    rows = []
    n = state["plan"]["intervals"] + 1
    for leg in range(state["leg"]):
        traces = {name: [] for name in ("ps", "coulomb", "lj", "main", "side", "chi1")}
        pairs, counts, masks = [], Counter(), []
        records = db.execute("SELECT sample,coords,metrics,hash FROM frames WHERE leg=? ORDER BY sample", (leg,))
        for j, buf, text, sha in records:
            require(j == len(masks) < n and len(buf) == 12*len(atoms)
                    and hashlib.sha256(buf + text.encode()).hexdigest() == sha, "Damaged inspector frame.")
            f = json.loads(text)
            require(f["sample"] == j and f["leg"] == leg, "Inspector frame order changed.")
            x = np.frombuffer(buf, "<f4").reshape(-1,3).astype(float)
            require(np.isfinite(x).all(), "Invalid coordinates.")
            def terms(group):
                if not group:
                    return np.zeros(2)
                return np.asarray(complexes.pair_terms(None, doc, x, params, group)[key])
            b, s = terms(main), terms(side)
            traces["ps"].append(f["ps"])
            for name, value in zip(("coulomb","lj","main","side"), [*(b+s), sum(b), sum(s)]):
                traces[name].append(round(float(value), 6))
            if chi:
                traces["chi1"].append(torsion(x[chi]))
            entry = f["contacts"].get(key)
            if not entry:
                pairs.append(None)
                masks.append(0)
                continue
            i, k = entry["pair"]
            require((i in main or i in side) and split <= k < len(atoms)
                    and 0 < entry["distance"] <= 4.000001, "Invalid contact pair.")
            area = "Backbone" if i in main else "Side chain"
            counts[area] += 1
            image = bool(abs(np.linalg.norm(x[i]-x[k])-entry["distance"]) > .001)
            pairs.append(dict(ids=[i,k], part=area, distance=entry["distance"], image=image,
                              midpoint=None if image else ((x[i]+x[k])/2).tolist()))
            masks.append(1 + 2*entry["polar"] + 4*entry["packing"] + 8*bool(entry["hb"]))
        require(len(masks) == n, "Incomplete inspector grid.")
        # Never interpolate an undefined torsion.
        if None in traces["chi1"]:
            traces["chi1"] = []
        rows.append(dict(traces=traces, nearest=pairs, counts=dict(counts),
                         episodes={str(bit): episodes([m & bit for m in masks], traces["ps"])
                                   for bit in (1,2,4,8)}))
    return dict(key=key, rows=rows, chiAtoms=chi, backbone=main,
                units="Indices zero-based. Closest heavy pair within 4 Å by saved periodic distance. "
                      "Spans in ps between sampled endpoints. Signed chi1 in degrees. Direct terms "
                      "in kJ/mol in the fitted image, no solvent, PME or entropy.")
