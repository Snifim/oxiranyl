"""Read-only receptor-frame comparisons. No superposition or score-based sorting."""
from math import dist, sqrt, isfinite
from .contracts import check

# Frozen policy for historical archives and the current geometric diagnostic.
REFERENCE_ANGSTROMS = 2.0


def coordinates(points, n):
    return len(points) == n and all(len(point) == 3 and all(
        type(x) in (int, float) and isfinite(x) and abs(x) < 100000 for x in point
    ) for point in points)


def validate_maps(maps, n, labels=None, bonds=()):
    identity = tuple(range(n))
    check(1 <= len(maps) <= 128 and all(len(m) == n and all(type(i) is int for i in m)
          and tuple(sorted(m)) == identity for m in maps), "Incompatible heavy-atom symmetry map.")
    permutations = {tuple(m) for m in maps}
    check(identity in permutations and len(permutations) == len(maps),
          "Missing identity or repeated symmetry map.")
    edges = {tuple(sorted(edge)) for edge in bonds}
    for m in permutations:
        inverse = [0]*n
        for i, j in enumerate(m):
            inverse[j] = i
        check(tuple(inverse) in permutations and
              (labels is None or all(labels[i] == labels[j] for i,j in enumerate(m))) and
              all(tuple(sorted((m[i],m[j]))) in edges for i,j in edges),
              "Symmetry map violates atom type, bond connectivity or inverse correspondence.")


def rmsd(a, b, maps):
    n = len(a)
    check(1 <= n <= 200 and coordinates(a,n) and coordinates(b,n), "Invalid RMSD coordinates.")
    validate_maps(maps, n)
    return _rmsd(a, b, maps)


def _rmsd(a, b, maps):
    return min(sqrt(sum(dist(p, b[j])**2 for p, j in zip(a, order, strict=True))/len(a))
               for order in maps)


def validate_ranks(poses, attempts, plan):
    specs = plan["runs"]
    check(len(specs) == len(attempts) == plan["settings"]["runs"] and
          len({a["seed"] for a in attempts}) == len(attempts), "Inconsistent search schedule.")
    expected = []
    for i, (a, spec) in enumerate(zip(attempts, specs, strict=True), 1):
        count = a["count"]
        check(all(type(a[k]) is int for k in ("run","seed","count")) and
              a["seed"] == spec["seed"] and a["run"] == spec["run"] == i and
              (1 <= count <= plan["settings"]["modes"] if a["status"] == "complete" else
               count == 0 and a["status"] in ("failed","cancelled","skipped")),
              "Search count or status mismatch.")
        expected.extend((i, rank, f"{i}.{rank}") for rank in range(1, count+1))
    check(all(type(p["run"]) is int and type(p["rank"]) is int for p in poses) and
          expected == [(p["run"],p["rank"],p["id"]) for p in poses],
          "Missing or out-of-order search ranks.")


def families(poses, attempts, plan):
    """Deterministic complete linkage. Each seed contributes at most one vote per family."""
    settings = plan["settings"]
    cutoff = settings["cutoff"]
    ref = plan.get("reference")
    maps = plan["permutations"]
    n = plan["heavyAtoms"]
    check(type(n) is int and 1 <= n <= 200 and len(poses) <= 160, "Invalid pose dimensions.")
    validate_ranks(poses, attempts, plan)
    xyz = [[point for _, point in p["atoms"]] for p in poses]
    labels = [label for label, _ in poses[0]["atoms"]] if poses else None
    check(all(coordinates(points, n) for points in xyz) and
          all([label for label, _ in p["atoms"]] == labels for p in poses),
          "Inconsistent pose atom count, types or coordinates.")
    if maps:
        validate_maps(maps, n, labels, plan["bonds"])
    if ref:
        threshold = ref.get("threshold", REFERENCE_ANGSTROMS)
        check(type(threshold) in (int, float) and threshold == REFERENCE_ANGSTROMS,
              "Unknown reference policy.")
        check(len(ref["xyz"]) == n and all(len(p)==3 and all(
            type(x) in (int,float) and isfinite(x) and abs(x)<100000 for x in p
        ) for p in ref["xyz"]), "Invalid reference points.")
    runs = [dict(run=a["run"], seed=a["seed"], status=a["status"], count=a["count"])
            for a in attempts]
    done = sum(a["status"] == "complete" for a in attempts)
    out = dict(method="frame-heavy-complete-link/1", cutoff=cutoff, atoms=n,
               planned=len(attempts), completed=done, failed=sum(a["status"]=="failed" for a in attempts),
               cancelled=sum(a["status"]=="cancelled" for a in attempts),
               missing=sum(a["status"]=="skipped" for a in attempts),
               families=[], rows=[], runs=runs, reference=bool(ref), symmetryMaps=len(maps))
    if not poses or not maps:
        out["reason"] = ("No completed poses." if not poses else
                         "Symmetry exceeds the comparison budget. Raw ranks retained.")
        return out
    ids = range(len(poses))
    d = {(j,i): _rmsd(xyz[i], xyz[j], maps) for i in ids for j in range(i)}
    def distance(i,j):
        return d[min(i,j), max(i,j)] if i != j else 0.
    # Indices are in plan/run/rank order. Use those immutable IDs to break ties.
    groups = {i:[i] for i in ids}
    links = dict(d)
    while links:
        a,b = min(links, key=lambda pair: (links[pair],pair))
        if links[a,b] > cutoff:
            break
        groups[a].extend(groups.pop(b))
        del links[a,b]
        for c in groups:
            if c != a:
                ac = min(a,c),max(a,c)
                bc = min(b,c),max(b,c)
                links[ac] = max(links[ac],links.pop(bc))
    membership = {}
    for key, members in groups.items():
        members.sort()
        first = min(members, key=lambda i:(poses[i]["rank"],i))
        medoid = min(members, key=lambda i:(sum(distance(i,j) for j in members),i))
        leads = sum(poses[i]["rank"]==1 for i in members)
        support = len({poses[i]["run"] for i in members})
        out["families"].append(dict(id=key+1, members=members, representative=medoid,
            bestRanked=first, support=support, leaders=leads,
            diameter=round(max(distance(i,j) for i in members for j in members),6)))
        membership.update({i:key+1 for i in members})
    out["families"].sort(key=lambda g:(-g["support"],-g["leaders"],g["id"]))
    for i,p in enumerate(poses):
        row = dict(id=p["id"],family=membership[i])
        if ref:
            row["rmsd"] = _rmsd(xyz[i],ref["xyz"],maps)
        out["rows"].append(row)
    for a in runs:
        here = [i for i in ids if poses[i]["run"] == a["run"]]
        if here:
            a["leaderFamily"] = membership[here[0]]
            if ref:
                values = [out["rows"][i]["rmsd"] for i in here]
                a.update(leaderRmsd=values[0], bestRmsd=min(values),
                         bestRank=values.index(min(values))+1,
                         firstHit=next((k for k,x in enumerate(values,1) if x<=threshold), None))
    if ref:
        out["rankOneHits"] = sum(a.get("firstHit")==1 for a in runs)
        out["anyHits"] = sum(bool(a.get("firstHit")) for a in runs)
    else:
        out["reason"] = "No reviewed reference. Pose accuracy is unknown."
    return out
