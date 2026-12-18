"""Bounded, in-memory trajectory exchange. Coordinates in Å. No executable input."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

MAX_ATOMS = 4096
MAX_SAMPLES = 360_000
MAX_FRAMES = 1201
SCHEMA = "oxiranyl-motion/1"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(value):
    raw = value.encode() if isinstance(value, str) else json.dumps(
        value, allow_nan=False, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
    return hashlib.sha256(raw).hexdigest()


def label(s):
    return type(s) is str and 0 < len(s) <= 100 and s.isprintable()


def indices(ids, n):
    return isinstance(ids, list) and 0 < len(ids) <= n and all(
        type(i) is int and 0 <= i < n for i in ids) and len(set(ids)) == len(ids)


def check_record(r):
    require(r.get("units") == "angstrom" and r.get("kind") in ("poses", "trajectory", "md", "mode"),
            "Expected Å coordinates and a recognized motion type.")
    atoms, frames = r["atoms"], r["frames"]
    n, t = len(atoms), len(frames)
    require(2 <= n <= MAX_ATOMS and 2 <= t <= MAX_FRAMES and n*t <= MAX_SAMPLES,
            "Use 2–4096 atoms, 2–1201 frames and at most 360,000 atom positions.")
    require(isinstance(r["basis"],str) and 0<len(r["basis"])<=600 and isinstance(atoms,list)
            and isinstance(frames,list) and isinstance(r["bonds"],list), "Malformed motion data.")
    if "gnm" in r:
        values = np.asarray(r["gnm"])
        require(r["kind"]=="mode" and values.shape==(n,) and values.dtype.kind in "fiu"
                and np.isfinite(values).all() and np.all(values>=0),"Invalid GNM values.")
    require(label(r["title"]) and all(isinstance(a,list) and len(a) == 3 and all(map(label, a)) and
            len(a[1]) <= 3 for a in atoms) and len(set(a[0] for a in atoms)) == n,
            "Provide unique atom IDs, elements and residue IDs.")
    require(len(r["bonds"]) <= n*6 and all(len(pair) == 2 and indices(pair, n) for pair in r["bonds"])
            and len({tuple(sorted(b)) for b in r["bonds"]}) == len(r["bonds"]), "Invalid bond map.")
    require(all(len(f) == n for f in frames), "Changing atom count in trajectory.")
    require(all(isinstance(f,list) and all(isinstance(p,list) and len(p)==3
                and all(type(v) in (int,float) for v in p) for p in f) for f in frames),
            "Expected three numeric coordinates per atom.")
    x = np.asarray(frames)
    require(x.shape == (t, n, 3) and x.dtype.kind in "fiu" and np.isfinite(x).all()
            and np.abs(x).max() < 100000, "Invalid or nonfinite coordinates.")
    if r["kind"] == "poses":
        lig = r.get("ligand", [])
        require(indices(lig, n) and lig==list(range(len(lig))) and "frameNames" in r,
                "Pose series must identify the ligand and every pose.")
    if "timePs" in r:
        time = np.asarray(r["timePs"])
        require(r["kind"] in ("md", "trajectory") and time.shape == (t,) and time.dtype.kind in "fiu"
                and np.isfinite(time).all() and np.all(time[1:] > time[:-1]) and time[0] >= 0,
                "Physical time must be finite and strictly increasing.")
    if r["kind"] == "md":
        require("timePs" in r, "Missing trajectory times.")
    for key in ("energy","kinetic"):
        if key not in r:
            continue
        e = np.asarray(r[key])
        require(r["kind"]=="md" and e.shape == (t,) and e.dtype.kind in "fiu" and np.isfinite(e).all(), "Invalid energies.")
    if "frameNames" in r:
        require(isinstance(r["frameNames"],list) and len(r["frameNames"]) == t and all(map(label, r["frameNames"])), "Invalid frame labels.")
    if "reference" in r:
        require(r["kind"]=="poses", "A mapped reference requires a pose series.")
        require(all(isinstance(f,list) and all(isinstance(p,list) and len(p)==3
                    and all(type(v) in (int,float) for v in p) for p in f) for f in r["reference"]),
                "Expected numeric reference coordinates.")
        ref = np.asarray(r["reference"])
        require(ref.ndim == 3 and ref.shape[0] == t and 0 < ref.shape[1] <= len(r["ligand"]) and ref.shape[2] == 3
                and ref.dtype.kind in "fiu" and np.isfinite(ref).all() and np.abs(ref).max() < 100000,
                "Invalid reference correspondence.")
    groups = r["groups"]
    require(0 < len(groups) <= 512 and all(label(k) and indices(v, n) for k, v in groups.items())
            and sum(map(len, groups.values())) <= n*8, "Invalid fragment membership.")
    for key in ("ligand", "fit"):
        if key in r:
            require(indices(r[key], n), "Invalid atom selection.")
    if "fit" in r:
        require(len(r["fit"]) >= 3 and r["kind"] in ("trajectory","md")
                and not set(r["fit"]).intersection(r.get("ligand", [])), "Invalid alignment selection.")
    require(len(json.dumps(r,allow_nan=False,ensure_ascii=False).encode())<28_000_000,
            "Record too large. Supply fewer frames.")
    return x.astype(float)


def result(r):
    from .analysis import analyze
    from ..study_record import release
    import platform
    import scipy
    x = check_record(r)
    r.setdefault("topologySHA256", digest([r["atoms"], r["bonds"]]))
    require(r["topologySHA256"] == digest([r["atoms"], r["bonds"]]), "Topology digest mismatch.")
    r.setdefault("producer", release())
    r.setdefault("versions", dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                  machine=platform.machine(), os=platform.system()))
    summary = analyze(r, x)
    doc = dict(schema=SCHEMA, record=r, recordSHA256=digest(r), analysis=summary,
               analysisSHA256=digest(summary), analyzedBy=release())
    require(len(json.dumps(doc,allow_nan=False,ensure_ascii=False).encode())<=46_000_000,
            "Result too large to reopen. Use a shorter series.")
    return doc


def reopen(text):
    require(len(text) <= 48_000_000, "Motion file too large.")
    doc = json.loads(text)
    require(isinstance(doc, dict) and doc.get("schema") == SCHEMA, "Choose an Oxiranyl motion JSON.")
    r = doc["record"]
    require(isinstance(r, dict) and doc.get("recordSHA256") == digest(r),
            "Motion record digest mismatch. Original data required.")
    # Never execute settings or trust previously computed metrics.
    doc = result(r)
    doc["replayed"] = True
    return doc


def residue_groups(atoms, ligand=()):
    by_res = {}
    for i, (_, _, res) in enumerate(atoms):
        by_res.setdefault(res, []).append(i)
    groups = {"All atoms": list(range(len(atoms)))}
    if ligand:
        groups["Ligand"] = list(ligand)
    # Per-residue fluctuations are always reported, even for very large groups.
    if len(by_res) <= 500:
        groups.update({"Residue " + k: v for k, v in by_res.items()})
    return groups


def pdb_models(text, ca_only=False):
    """Strict fixed-column identity and record order. Never add atoms or join frames."""
    require(isinstance(text, str) and 0 < len(text) <= 24_000_000, "Select a PDB up to 24 MB.")
    frames, identity, rows, edges = [], [], [], set()
    explicit = active = False
    def finish():
        require(rows, "Empty PDB model.")
        key = [a for a, _ in rows]
        if not frames:
            require(len({a[0] for a in key}) == len(key) and len({a[1:4] for a in key}) == len(key),
                    "Duplicate atom identity in model.")
            identity.extend(key)
        require(key == identity, "Atom order or identity changed between PDB models.")
        frames.append([xyz for _, xyz in rows])
        require(len(frames) <= MAX_FRAMES and len(frames)*len(key) <= MAX_SAMPLES, "Too many frames.")
        rows.clear()
    for line in text.splitlines():
        tag = line[:6].strip()
        if tag == "MODEL":
            require(not active and not rows, "Overlapping PDB models.")
            explicit = active = True
        elif tag == "ENDMDL":
            require(active, "Unexpected ENDMDL.")
            finish()
            active = False
        elif tag in ("ATOM", "HETATM"):
            require(active or not explicit, "Atom outside MODEL.")
            name = line[12:16].strip()
            if ca_only and (tag != "ATOM" or name != "CA"):
                continue
            require(len(line) >= 78 and not line[16].strip() and not line[26].strip()
                    and float(line[54:60]) == 1., "Resolve missing elements, occupancy, alternate or insertion codes.")
            element = line[76:78].strip().title()
            chain, code, number = line[21].strip() or "_", line[17:20].strip(), int(line[22:26])
            require(name and element.isalpha() and code and (not ca_only or element == "C"), "Missing atom identity.")
            key = (int(line[6:11]), f"{chain} {code} {number}", name, element, tag)
            xyz = [float(line[i:i+8]) for i in (30,38,46)]
            require(all(math.isfinite(x) and abs(x)<1e5 for x in xyz), "Invalid coordinate.")
            rows.append((key, xyz))
            require(len(rows) <= MAX_ATOMS, "Use a smaller complete system.")
        elif tag == "CONECT" and not ca_only:
            fields = [int(line[i:i+5]) for i in (6,11,16,21,26) if line[i:i+5].strip()]
            for other in fields[1:]:
                edges.add(tuple(sorted((fields[0], other))))
            require(len(edges)<=6*MAX_ATOMS, "Excessive connectivity.")
    require(not active, "Missing ENDMDL.")
    if rows:
        finish()
    require(identity, "No supported atoms found.")
    atoms = [[f"{res} · {name}", el, res] for _,res,name,el,_ in identity]
    lookup = {a[0]:i for i,a in enumerate(identity)}
    require(all(a in lookup and b in lookup and a != b for a,b in edges), "Unknown bonded atom.")
    return atoms, [[lookup[a],lookup[b]] for a,b in sorted(edges)], frames


def import_pdb(job):
    text = job["text"]
    atoms, bonds, frames = pdb_models(text)
    require(len(frames)>1, "Choose a multi-model PDB trajectory with fixed atom order.")
    r = dict(kind="trajectory", title="Imported PDB", units="angstrom", atoms=atoms, bonds=bonds,
             frames=frames, groups=residue_groups(atoms), inputSHA256=digest(text),
             basis="CONECT bonds only · no inferred time or periodic imaging")
    code = job.get("ligand","").strip()
    if code:
        matches = {a[2] for a in atoms if a[2].split()[1]==code}
        require(len(matches)==1, "Specify a residue code occurring exactly once.")
        r["ligand"] = [i for i,a in enumerate(atoms) if a[2] in matches]
        r["groups"] = residue_groups(atoms,r["ligand"])
    if job.get("align"):
        ca = [i for i,a in enumerate(atoms) if a[0].endswith(" · CA") and a[1]=="C"]
        require(len(ca)>=3, "Need three non-collinear Cα atoms for alignment.")
        r["fit"] = ca
    return r


def data(name):
    path = Path(__file__).parent/"data"/name
    if not path.exists():
        root = Path(__file__).resolve().parents[2]
        path = (root/"chemflow/web" if name.startswith("tv") else root/"native/data")/name
    return json.loads(path.read_text())
