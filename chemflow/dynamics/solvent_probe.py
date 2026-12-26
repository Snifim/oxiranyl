"""Read-only measurements on explicit solute atoms in the stored C-alpha frame."""
import numpy as np

from .records import require
from .solvent_inspector import parts, torsion
from .solvent_metrics import values


def signed_change(a, b):
    """Shortest signed change from a to b. The half-turn convention is -180."""
    return None if a is None or b is None else (b-a+180.) % 360. - 180.


def events(mask):
    """Index of the second frame of each observed transition. Edges are censored."""
    return [i for i in range(1, len(mask)) if bool(mask[i-1]) != bool(mask[i])]


def selection(g, residue, path, triple, sample):
    atoms, split = g["atoms"], g["split"]
    index = {a["id"]: i for i, a in enumerate(atoms)}
    require(len(index) == len(atoms), "Ambiguous solute identity.")
    main, side, chi = parts(g, residue)
    ids = sorted(main+side)
    names = {atoms[i]["id"].rsplit(":", 1)[1]: i for i in ids}
    neighbors = [set() for _ in atoms]
    for i, j, *_ in g["bonds"]:
        require(0 <= i < len(atoms) and 0 <= j < len(atoms) and i != j, "Unknown bond.")
        neighbors[i].add(j)
        neighbors[j].add(i)

    def bonded(q):
        return (type(q) is list and len(q) == 4
                and all(type(i) is int and 0 <= i < len(atoms) for i in q)
                and len(set(q)) == 4 and all(j in neighbors[i] for i, j in zip(q, q[1:])))

    polar = []
    for i in ids+list(range(split, len(atoms))):
        if atoms[i]["element"] == "H":
            require(len(neighbors[i]) == 1, "Ambiguous hydrogen parent.")
            parent, = neighbors[i]
            if atoms[parent]["element"] in ("O", "N", "S"):
                polar.append(i)
    trio = []
    require(type(triple) is str, "Invalid geometry selection.")
    if triple:
        trio = [index.get(k) for k in triple.split(" · ")]
        require(len(trio) == 3 and None not in trio, "Unknown interaction atoms.")
        d, h, a = trio
        require(h in polar and d in neighbors[h] and (d < split) == (h < split) != (a < split)
                and min(d, a) in ids and atoms[d]["element"] in ("O", "N")
                and atoms[a]["element"] in ("O", "N"), "Unmatched hydrogen geometry.")
    presets = []
    # A hydroxyl torsion requires the explicit hydrogen bonded to the named oxygen.
    for oxygen in ("OG", "OG1", "OH"):
        o = names.get(oxygen)
        if o is None or atoms[o]["element"] != "O":
            continue
        for h in sorted(neighbors[o] & set(polar)):
            start = ("CE1", "CZ") if oxygen == "OH" else ("CA", "CB")
            q = [names.get(k) for k in start]+[o, h]
            if bonded(q):
                presets.append(dict(label="Hydroxyl", ids=q))
    if chi:
        presets.append(dict(label="χ1", ids=chi))
    if path == []:
        path = presets[0]["ids"] if presets else []
    else:
        require(bonded(path), "Choose four distinct, consecutively bonded solute atoms.")
    anchor = [names.get(k) for k in ("N", "CA", "C")]
    if None in anchor or any(i not in neighbors[anchor[1]] for i in (anchor[0], anchor[2])):
        anchor = []
    heavy = lambda group: [i for i in group if atoms[i]["element"] != "H"]
    return dict(residue=residue, sample=sample, ids=path, chi=chi, presets=presets, anchor=anchor,
                polar=polar, triple=triple, trio=trio, backbone=heavy(main), side=heavy(side),
                referenceIds=sorted(set(ids+path+trio)), rows=[],
                units="Å in saved protein Cα frame. Signed degrees. Zero-based indices. "
                      "Local frame centered at CA, x toward C, y toward the N half-plane. "
                      "Local polar H includes the selected residue only. "
                      "Event index is the second sample. Unavailable values are null or empty.",
                limits="Events concern stored samples only. Geometry is not bond energy. "
                       "Image flags indicate a mismatched contact or a possible periodic jump. "
                       "Coordinates are not unwrapped. Local RMSDs are not additive.")


def local(x, anchor):
    """Right-handed, per-frame N–CA–C basis. Return unavailable for singular frames."""
    n, ca, c = (x[:, i].astype(float) for i in anchor)
    u, v = c-ca, n-ca
    w = np.cross(u, v)
    valid = np.ones(len(x), dtype=bool)
    for axis in (u, w):
        norm = np.linalg.norm(axis, axis=1)
        valid &= norm > 1e-7
        axis /= np.maximum(norm[:, None], 1e-7)
    return ca, np.stack([u, np.cross(w, u), w], axis=-1), valid


def measure(probe, doc, frames, records):
    """Use the same reference and sample indices as ligand_motion.append."""
    n = len(frames)
    s = probe["sample"]
    require(len(records) == n and (s is None or type(s) is int and 0 <= s < n),
            "Reference outside recorded grid.")
    ref = np.asarray(doc["xyz"] if s is None else frames[s], dtype=float)
    require(ref.shape == frames.shape[1:] and np.isfinite(ref).all(), "Invalid reference.")
    key, trio, path = probe["residue"], probe["trio"], probe["ids"]
    split = doc["topology"]["split"]
    row = dict(referenceXYZ=values(ref[probe["referenceIds"]]))

    def angles(q):
        if not q:
            return [], None
        return [torsion(f.astype(float)) for f in frames[:, q]], torsion(ref[q])

    for field, q in (("torsion", path), ("chi1", probe["chi"])):
        series, origin = angles(q)
        row[field] = series
        row[field+"Reference"] = origin
        row[field+"Delta"] = [signed_change(origin, a) for a in series]

    def rms(x):
        return np.sqrt(np.sum(x*x, axis=2).mean(axis=1))

    for field in ("backbone", "side"):
        group = probe[field]
        row[field] = values(rms(frames[:, group]-ref[group])) if group else []
    if probe["anchor"]:
        ca, basis, valid = local(frames, probe["anchor"])
        base, rb, ok = local(ref[None, :, :], probe["anchor"])
        for field, group in (("sideLocal", probe["side"]),
                             ("polarLocal", [i for i in probe["polar"] if i < split])):
            if group and ok[0]:
                u = (frames[:, group]-ca[:, None]) @ basis
                v = (ref[group]-base) @ rb[0]
                row[field] = [z if flag else None for z, flag in zip(values(rms(u-v)), valid)]
    row["shifts"] = {str(i): values(np.linalg.norm(frames[:, i]-ref[i], axis=1))
                     for i in set(trio+path)}
    flags, hits, masks = [], [], []
    for j, record in enumerate(records):
        hit = record["contacts"].get(key)
        masks.append(0 if not hit else 1+2*hit["polar"]+4*hit["packing"]+8*bool(hit["hb"]))
        hits.append(bool(hit and trio and probe["triple"] in hit["hb"]))
        mismatch = False
        if hit:
            a, b = hit["pair"]
            mismatch = abs(np.linalg.norm(frames[j, a]-frames[j, b])-hit["distance"]) > .001
        if mismatch:
            flags.append(j)
    # Detect discontinuities of the ligand centroid in stored coordinates. This is a warning,
    # never a reconstruction of another periodic image.
    center = frames[:, split:].mean(axis=1, dtype=float)
    steps = np.linalg.norm(np.diff(center, axis=0), axis=1)
    row["jumps"] = [j for j, step in enumerate(steps, 1)
                    if step > 4.5*min(records[j]["volume"], records[j-1]["volume"])**(1/3)]
    row["image"] = flags
    row["mask"] = masks
    row["hits"] = [j for j, hit in enumerate(hits) if hit]
    row["events"] = {str(bit): events([v & bit for v in masks]) for bit in (1, 2, 4, 8)}
    row["events"]["pair"] = events(hits)
    from . import contact_detail
    row["frozen"] = contact_detail.freeze(trio, split, ref, frames, row, s)
    contact_detail.screens(probe, doc["topology"], frames, row)
    probe["rows"].append(row)
