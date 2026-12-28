"""Statistics from a common sampling grid. Each replicate has one vote."""
import base64
import math
from collections import defaultdict

import numpy as np
from scipy.spatial import cKDTree

from .analysis import geometry
from .records import require


class Analyzer:
    def __init__(self, doc):
        g = doc["topology"]
        sites = doc.get("_solvent", [])
        self.site_ids = np.array([i for i,_ in sites], dtype=int)
        self.site_types = [name for _,name in sites]
        self.n = g["split"]
        self.a = [[a["id"], a["element"], a["id"].rsplit(":", 1)[0]] for a in g["atoms"]]
        self.names = {a["id"].rsplit(":", 1)[0]: a["residue"] for a in g["atoms"][:self.n]}
        self.bonds = [b[:2] for b in g["bonds"]]
        self.acceptors = g.get("additionalAcceptors", ())
        self.mapped_ligand = g.get("example") == "docking"
        self.ca = [i for i, a in enumerate(self.a[:self.n]) if a[0].endswith(":CA")]
        self.lig = np.array([i for i in range(self.n, len(self.a)) if self.a[i][1] != "H"])
        self.rec = np.array([i for i in range(self.n) if self.a[i][1] != "H"])
        self.ref = np.asarray(doc["xyz"])
        self.base = self.ref[self.ca].mean(0)
        self.groups = defaultdict(list)
        for i, a in enumerate(self.a[:self.n]):
            self.groups[a[2]].append(i)

    def measure(self, xyz, side):
        """Input and box in Å. Solute molecules are kept whole by OpenMM."""
        bath = xyz[self.site_ids]
        xyz = xyz[:len(self.ref)]
        require(xyz.shape == self.ref.shape and np.isfinite(xyz).all() and side > 20.,
                "Invalid solute or periodic cell.")
        x = xyz.copy()
        delta = x[self.lig].mean(0)-x[self.ca].mean(0)
        x[self.n:] -= side*np.rint(delta/side)
        # Enumerate periodic contacts even if different ligand images contact
        # different receptor residues. Place each contacting residue by the
        # image of its closest pair for the explicit-H geometry calculation.
        def tree(ids):
            return cKDTree(np.mod(x[ids], side) % side, boxsize=side)
        ligand_tree = tree(self.lig)
        pairs = tree(self.rec).sparse_distance_matrix(ligand_tree, 4., output_type="coo_matrix")
        contacts = {}
        local = x.copy()
        shifts = {}
        for q, r, dist in zip(pairs.row, pairs.col, pairs.data):
            i, j = self.rec[q], self.lig[r]
            _, e, k = self.a[i]
            b = self.a[j][1]
            hit = contacts.setdefault(k, dict(name=self.names[k], distance=math.inf, polar=False,
                                              packing=False, hb=[]))
            if dist < hit["distance"]:
                hit.update(distance=float(dist), pair=[int(i), int(j)])
                shifts[k] = side*np.rint((x[j]-x[i])/side)
            hit["polar"] |= bool(e in ("N","O") and b in ("N","O") and dist <= 3.5)
            hit["packing"] |= e in ("C","S") and b in ("C","S")
        for k, shift in shifts.items():
            local[self.groups[k]] += shift
        _, hb, _, _ = geometry(local[None, :, :], self.a, self.bonds, range(self.n, len(self.a)),
                               acceptor_indices=self.acceptors, mapped_ligand=self.mapped_ligand)
        for item in hb:
            ids = item["atoms"]
            k = self.a[min(ids)][2]
            if k in contacts:
                contacts[k]["hb"].append(" · ".join(self.a[i][0] for i in ids))
        # Fit both views to the same original protein, never to the ligand.
        center = x[self.ca].mean(0)
        u, s, vt = np.linalg.svd((x[self.ca]-center).T @ (self.ref[self.ca]-self.base))
        require(s[1] > 1e-8, "Invalid fit.")
        if np.linalg.det(u @ vt) < 0:
            u[:, -1] *= -1
        fitted = (x-center) @ u @ vt + self.base
        rmsd = np.sqrt(np.mean(((fitted[self.lig]-self.ref[self.lig])**2).sum(1)))
        shell = []
        if len(bath):
            distance, nearest = ligand_tree.query(np.mod(bath,side)%side, distance_upper_bound=6.)
            for i in np.flatnonzero(distance<=6.):
                anchor = x[self.lig[nearest[i]]]
                image = bath[i]-side*np.rint((bath[i]-anchor)/side)
                point = (image-center) @ u @ vt + self.base
                shell.append([self.site_types[i],int(self.site_ids[i]),*point.round(4).tolist()])
        return dict(rmsd=float(rmsd), contacts=contacts, shell=shell), fitted.astype("<f4").tobytes()


def stats(values):
    a = np.asarray(values, float)
    require(len(a) and np.isfinite(a).all(), "Invalid statistic.")
    return dict(mean=float(a.mean()), sd=float(a.std(ddof=1)) if len(a)>1 else None)


def scheduled_summary(rows, plan):
    """Inventory all planned replicates, even a wholly pending temperature."""
    size = plan["replicates"]
    seeds = list(range(plan["seed"], plan["seed"] + size))
    schedule = [(t,s) for t in plan["temperatures"] for s in seeds]
    require(len(rows)<=len(schedule) and [(r["temperature"],r["seed"]) for r in rows]==schedule[:len(rows)],
            "Run differs from the planned order.")
    observed = {r["temperature"]:r for r in compare(rows)} if rows else {}
    groups = []
    for i,t in enumerate(plan["temperatures"]):
        group = observed.get(t,dict(temperature=t,n=0,pairs=0,values={},delta={}))
        members = rows[i*size:(i+1)*size]
        clear = [r["seed"] for r in members if r.get("diagnostics",{}).get("flags")==[]
                 and r["diagnostics"].get("tailSamples")==5]
        paired = seeds[:len(members)] if i else []
        group.update(planned=size, observedSeeds=seeds[:len(members)], pendingSeeds=seeds[len(members):],
                     clearSeeds=clear, reviewSeeds=[r["seed"] for r in members if r["seed"] not in clear],
                     pairedSeeds=paired, usedForContrast=paired)
        if i and (len(clear)<size or len(groups[0]["clearSeeds"])<size):
            group.update(delta={},usedForContrast=[],contrastWithheld="Missing or flagged runs")
        groups.append(group)
    return groups


def compare(rows):
    """Descriptive paired differences only. Never pool frames between runs."""
    groups = defaultdict(dict)
    for run in rows:
        temp, seed = run["temperature"], run["seed"]
        require(seed not in groups[temp], "Duplicate replicate.")
        groups[temp][seed] = run["means"]
    summary = []
    first = next(iter(groups))
    for temp, group in groups.items():
        keys = list(next(iter(group.values())))
        paired = sorted(set(group) & set(groups[first]))
        delta = {}
        if temp != first and paired:
            delta = {k: stats([group[s][k]-groups[first][s][k] for s in paired]) for k in keys}
        summary.append(dict(temperature=temp, n=len(group), pairs=len(paired) if delta else 0,
                            values={k:stats([v[k] for v in group.values()]) for k in keys},
                            delta=delta))
    return summary


def report(doc, records):
    """Only completed, uniformly sampled production traces contribute."""
    g = doc["topology"]
    runs = []
    names = {}
    for job, frames in records:
        n = len(frames)
        require(n>=2 and all(f["sample"]==i for i,f in enumerate(frames)), "Missing sample.")
        fp = {}
        for i, f in enumerate(frames):
            for k, hit in f["contacts"].items():
                names[k] = hit["name"]
                if k not in fp:
                    fp[k] = dict(bins=[0]*n, triples={})
                row = fp[k]
                mask = 1 + 2*hit["polar"] + 4*hit["packing"] + 8*bool(hit["hb"])
                row["bins"][i] = mask
                for triple in hit["hb"]:
                    row["triples"].setdefault(triple, []).append(i)
        fields = ("rmsd", "potential", "kelvin", "bar", "volume", "density")
        means = {k:stats([f[k] for f in frames])["mean"] for k in fields}
        for key in ("polar", "packing", "hb"):
            means[key] = float(np.mean([sum(bool(c[key]) for c in f["contacts"].values()) for f in frames]))
        means["contacts"] = float(np.mean([len(f["contacts"]) for f in frames]))
        runs.append(dict(**job, means=means, fp=fp,
                         traces={k:[f[k] for f in frames] for k in (*fields, "ps")}))
    # Only expose heavy atoms and bonds needed to draw synchronized views.
    atoms = [[a["element"],a["id"],a["residue"]] for a in g["atoms"]]
    return dict(runs=runs, summary=compare(runs) if runs else [],
                residues=sorted(names, key=lambda k:int(k.split(":")[1])), names=names,
                atoms=atoms, split=g["split"], bonds=g["bonds"])


def views(db, run, frames, n, focus=None, limit=64):
    """Limit the IPC payload while keeping the full sample grid on disk."""
    import hashlib, json
    plan = sorted(set(np.linspace(0, frames-1, min(limit, frames), dtype=int).tolist()))
    if focus is not None:
        require(type(focus) is int and 0 <= focus < frames, "Unknown sample.")
        if focus not in plan:
            plan[min(range(1, len(plan)-1), key=lambda k: abs(plan[k]-focus))] = focus
            plan.sort()
    out = []
    for i in plan:
        row = db.execute("SELECT coords,hash,metrics FROM frames WHERE leg=? AND sample=?",
                         (run, i)).fetchone()
        require(row and len(row[0]) == 12*n and
                hashlib.sha256(row[0]+row[2].encode()).hexdigest() == row[1],
                "Damaged trajectory.")
        out.append(dict(sample=i, shell=json.loads(row[2])["shell"], xyz=base64.b64encode(row[0]).decode()))
    return out
