"""Saved searches are discrete samples. Their order conveys no physical time."""
import numpy as np
from scipy.spatial import cKDTree

from .records import data, digest, require


def abl_rows():
    a, names = data("abl.json"), data("labels.json")["1iep"]
    require(a["sha256"] == names["source"], "ABL label source mismatch.")
    return rows(a["rows"], [names["layouts"][i] for i in names["indices"]])


def rows(model, labels):
    for (chain, number, symbols, *flat), (code, *names) in zip(model, labels, strict=True):
        points = np.asarray(flat).reshape((-1, 3)) * .001
        yield f"{chain} {code} {number}", list(zip(names, symbols, points.tolist(), strict=True))


def pocket(r, residues):
    """Static display context, whole residues within 6 Å of any leader."""
    tree = cKDTree(np.asarray(r["frames"]).reshape(-1,3))
    extra = []
    for res, atoms in residues:
        xyz = np.asarray([a[2] for a in atoms])
        if tree.query(xyz)[0].min() > 6:
            continue
        offset = len(r["atoms"])
        for name, el, pt in atoms:
            r["atoms"].append([f"{res} · {name}", el, res])
            extra.append(pt)
        # Heavy atom lines for display only. Never use as donor-H connectivity.
        for i,j in sorted(cKDTree(xyz).query_pairs(1.92)):
            if np.linalg.norm(xyz[i]-xyz[j]) > 1.1:
                r["bonds"].append([offset+i, offset+j])
    for f in r["frames"]:
        f.extend(extra)
    return r


def record(title, symbols, edges, frames, names, groups, basis, source):
    ligand = list(range(len(symbols)))
    atoms = [[f"{el} #{i+1}", el, "Ligand"] for i,el in enumerate(symbols)]
    return dict(kind="poses", title=title, atoms=atoms, ligand=ligand, units="angstrom",
                bonds=[b[:2] for b in edges], frames=frames, frameNames=names,
                groups={"Whole ligand":ligand, **{k:list(v) for k,v in groups.items()}},
                inputSHA256=digest(source), basis=basis+" · Static 6 Å context with estimated residue lines.")


def cp():
    v, tv = data("tv-results.json"), data("tv20s.json")
    p = v["variants"]["parent"]
    site, = [s for s in tv["sites"] if s["chain"]=="L"]
    names = v["scaffold"]
    lookup = dict(zip(tv["names"], zip(tv["atoms"], site["xyz"], strict=True), strict=True))
    require(len(names)==44 and len(p["atoms"])==50 and
            [lookup[k][0] for k in names]==p["atoms"][:44], "CP-17 mapping changed.")
    ref = [lookup[k][1] for k in names]
    refs = []
    for run in p["runs"]:
        def error(points):
            return np.sqrt(np.sum((np.asarray(run["xyz"][:44])-points)**2)/44)
        best = min((ref,ref[:-5]+ref[-5:][::-1]), key=error)
        require(abs(error(best)-run["rmsd"])<.002, "CP-17 reference mismatch.")
        refs.append(best)
    r = record("CP-17 · 8P0T", p["atoms"], p["bonds"], [s["xyz"] for s in p["runs"]],
               [f"Seed {s['seed']}" for s in p["runs"]],
               {"Mapped scaffold":range(44), "Acyl tail":range(7), "Trp 1":range(9,19),
                "Trp 2":range(23,33), "Phe":range(37,44), "Backbone":[7,8,19,20,21,22,33,34,35,36],
                "Epoxyketone":range(44,50)},
               "Saved leaders · Thr1 omitted · X5C chemistry unresolved. Reference covers 44 atoms "
               "with phenyl symmetry. No warhead comparison.", [v,tv])
    r["reference"] = refs
    return pocket(r, ((f"{a['chain']} {a['code']} {a['number']}",
                       [(k,k[0],pt) for k,pt in a["atoms"].items()]) for a in v["residues"]
                      if (a["chain"],a["number"])!=("L",1)))


def abl():
    d = data("docking.json")["results"]
    require(len(d["atoms"])==37, "Unexpected imatinib mapping.")
    r = record("Imatinib · 1IEP", d["atoms"], d["bonds"], [s["poses"][0]["xyz"] for s in d["runs"]],
               [f"Seed {s['seed']} · effort {s['effort']}" for s in d["runs"]],
               {"Piperazine":[13,14,15,16,18,19], "Amide":[5,6,7], "Methylphenyl":[0,1,2,3,4,22,23],
                "Benzoyl ring":[8,9,10,11,20,21], "Pyrimidine":[25,26,27,28,29,36],
                "Pyridyl":range(30,36)}, "Saved leaders at different efforts · fixed atom order, "
               "no symmetry correction.", [d,data("abl.json")])
    r["reference"] = [d["reference"] for _ in r["frames"]]
    return pocket(r, abl_rows())


def custom(s, leaders=False):
    poses = s["poses"]
    if leaders:
        poses = [p for p in poses if p.get("rank")==1]
        require(len({p["run"] for p in poses})==len(poses), "Repeated run ID.")
    require(2 <= len(poses) <= 100, "Load at least two poses from the same study.")
    symbols = [a[0] for a in poses[0]["atoms"]]
    require(all([a[0] for a in p["atoms"]]==symbols for p in poses), "Inconsistent atom order.")
    elements = {"A":"C","OA":"O","NA":"N","NS":"N","SA":"S","HD":"H","HS":"H"}
    names = [f"Run {p['run']} · rank {p['rank']}" if "rank" in p else f"Pose {i+1}"
             for i,p in enumerate(poses)]
    r = record("Study leaders" if leaders else "Study poses", [elements.get(el,el) for el in symbols], s["bonds"], [[a[1] for a in p["atoms"]] for p in poses],
               names, {}, "Shared prepared atom order. Only rank 1 per completed run." if leaders else
               "Within-study poses · shared atom order. Ranks may share a search.", s)
    display = s.get("review", {}).get("ligandDisplay")
    if display is not None:
        r["ligandDisplay"] = display
    return pocket(r, rows(s["model"]["rows"],s["model"]["labels"]))
