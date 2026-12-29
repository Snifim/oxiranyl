"""Transient evidence for local inspection. Never edit the model or the archive."""
import json
import math

from . import structure_review as sr
from .contracts import check

MAX_SHOWN = 64


def linked(rows, groups):
    """Draft common labels only. File adjacency and proximity do not establish correlation."""
    from scipy.spatial import cKDTree

    if not groups:
        return [], ""
    options = {g["residue"]: {s["state"]: s["occupancy"] for s in g["options"] if s["usable"]}
               for g in groups}
    keys = [sr.label(c, r) for c, r in rows]
    if len(set(keys)) != len(keys):
        return [], "Duplicate residue identifiers. Resolve these before choosing alternates."
    parent = {k: k for k in options}

    def root(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    def join(a, b):
        parent[root(a)] = root(b)

    coords, owners = [], []
    for i, (c, r) in enumerate(rows):
        k = keys[i]
        if k not in options:
            continue
        if i and rows[i-1][0].name == c.name and keys[i-1] in options:
            join(keys[i-1], k)
        for a in r:
            if sr.alt(a) and not a.element.is_hydrogen:
                if not sr.valid(a):
                    return [], "Invalid alternate occupancy or coordinates. Review the original."
                if len(coords) >= 50000:
                    return [], "Too many alternate atoms for a linked draft."
                coords.append(a.pos.tolist())
                owners.append(k)
    if coords:
        tree = cKDTree(coords)
        # Bound allocation before materializing the undirected graph.
        if tree.count_neighbors(tree, 4.) > 1_000_000:
            return [], "Too many close alternate positions for a linked draft."
        for i, j in tree.query_pairs(4., output_type="ndarray"):
            join(owners[i], owners[j])
    sets = {}
    for k in sorted(options):
        sets.setdefault(root(k), []).append(k)
    result = []
    for members in sets.values():
        common = set.intersection(*(set(options[k]) for k in members))
        means = {x: math.fsum(options[k][x] for k in members)/len(members) for x in common}
        labels = sorted(common, key=lambda x: (-means[x], x))
        result.append(dict(members=members, options=labels, means=means,
                           tied=len(labels) > 1 and abs(means[labels[0]]-means[labels[1]]) < 1e-9,
                           unresolved=[k for k in members if not options[k]]))
    return result, ""


def inventory(rows, groups):
    sets, reason = linked(rows, groups)
    partial = []
    for c, r in rows:
        for a in r:
            if (not sr.alt(a) and not a.element.is_hydrogen and math.isfinite(a.occ)
                    and abs(a.occ-1) > .0001):
                partial.append(dict(residue=sr.label(c, r), atom=a.name, occupancy=float(a.occ)))
    return dict(linked=sets, linkHold=reason, partialSites=partial)


def peptide_guard(model, states):
    """Only for new copies. Never reinterpret an existing archive."""
    rows = sr.proteins(model)
    for (c, r), (d, q) in zip(rows, rows[1:]):
        if c.name != d.name or (sr.label(c, r) not in states and sr.label(d, q) not in states):
            continue
        left = [a for a in r if a.name == "C" and sr.valid(a)]
        right = [a for a in q if a.name == "N" and sr.valid(a)]
        consecutive = (q.seqid.num == r.seqid.num + 1 if r.label_seq is None and q.label_seq is None
                       else r.label_seq is not None and q.label_seq == r.label_seq + 1)
        check(consecutive and len(left) == len(right) == 1 and
              1.15 < left[0].pos.dist(right[0].pos) < 1.55,
              f"Review peptide continuity at {sr.label(c, r)} / {sr.label(d, q)} before using this copy.")


def source_atom(c, r, a):
    return dict(position=[repr(x) for x in a.pos.tolist()], chain=c.name, segment=r.subchain, number=r.seqid.num,
                insertion=r.seqid.icode.strip(), component=r.name, atom=a.name,
                element=a.element.name, alt=sr.alt(a), occupancy=repr(float(a.occ)),
                water=(r.het_flag == "H" and r.label_seq is None and
                       r.name in ("HOH", "WAT", "DOD") and a.element.name == "O"))


def residue_id(row):
    return (row["chain"], row["segment"], row["number"], row["insertion"])


def obstruction(p, hits, records, counts):
    """Preserve distinct atom rows, even when their short display labels collide."""
    water = sum(records[j]["water"] for _, j in hits)
    category = ("clear" if not hits else "other" if not water else
                "water" if water == len(hits) else "mixed")
    rows = []
    for distance, j in sorted(hits)[:MAX_SHOWN]:
        a = records[j]
        rows.append(dict(a, distance=repr(distance), unique=counts[residue_id(a)] == 1))
    complete = len(rows) == len(hits)
    review = (complete and p["boxEligible"] and category == "water" and
              all(r["unique"] and not r["alt"] and float(r["occupancy"]) == 1 for r in rows))
    return dict(rank=p["rank"], identity=p["identity"], kind=category, count=len(hits),
                complete=complete, waterReview=review, atoms=rows)


def seal(result):
    # The wire copy contains integers and strings, so both runtimes can reproduce it exactly.
    text = json.dumps(result, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return sr.digest(text)
