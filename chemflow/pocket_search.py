"""Explicit geometric proposals in a reviewed coordinate frame, never ligand predictions."""
from itertools import product
import math
from .contracts import check

# Versioned because a proposal must reconstruct from immutable archived inputs.
METHOD = "opposing-rays/1"
MAX_GRID = 500_000
MAX_CANDIDATES = 12
DIRECTIONS = tuple(v for v in product((-1,0,1), repeat=3) if v > (0,0,0))


def centers(model, *, neighborhoods=None):
    """Sample a 2 Å Cartesian grid. Return geometric ranks before source obstruction checks."""
    import numpy as np
    from scipy.spatial import cKDTree
    from scipy import ndimage
    points, keys = [], []
    for i,row in enumerate(model["rows"]):
        check(len(row)==3+3*len(row[2]) and all(type(x) is int and abs(x)<=100_000_000 for x in row[3:]),
              "Invalid protein positions.")
        points.extend(zip(row[3::3],row[4::3],row[5::3],strict=True))
        keys.extend([i]*len(row[2]))
    check(0<len(points)<=150_000,"Use a retained protein with 1–150,000 heavy atoms.")
    xyz=np.asarray(points,dtype=np.int64)
    lo=xyz.min(0)//2000
    shape=tuple((xyz.max(0)//2000-lo+1).tolist())
    check(math.prod(shape)<=MAX_GRID and max(shape)<=512,
          "Search exceeds 500,000 grid points or 512 steps per axis. Review chain selection or select a residue.")
    tree=cKDTree(xyz)
    grid=(np.indices(shape,dtype=np.int64).reshape(3,-1).T+lo)*2000
    distances=tree.query(grid)[0].reshape(shape)
    # No periodic wrap. Opposing occupied grid samples within 8 Å in each direction.
    occupied=np.pad(distances<=2600,4)
    score=np.zeros(shape,dtype=np.uint8)
    for direction in DIRECTIONS:
        both=np.ones(shape,dtype=bool)
        steps=math.floor(4/math.sqrt(sum(d*d for d in direction)))
        for sign in (-1,1):
            seen=np.zeros(shape,dtype=bool)
            for step in range(1,steps+1):
                offset=[4+sign*step*d for d in direction]
                seen |= occupied[tuple(slice(o,o+n) for o,n in zip(offset,shape))]
            both &= seen
        score += both
    labels,count=ndimage.label((distances>=3250)&(distances<=6000)&(score>=6))
    if not count:
        return [],0
    # Six-neighbor connected components. Rank by peak enclosure, size, radius and XYZ.
    ids=labels.ravel()
    sizes=np.bincount(ids)
    active=np.flatnonzero((ids>0)&(sizes[ids]>=3))
    if not len(active):
        return [],0
    radius=np.rint(distances.ravel()).astype(np.int64)
    ordered=active[np.lexsort((active,-radius[active],-sizes[ids[active]],-score.ravel()[active].astype(int)))]
    seen=set()
    peaks=[]
    for pos in ordered:
        key=ids[pos]
        if key in seen:
            continue
        seen.add(key)
        if len(seen)>MAX_CANDIDATES:
            continue
        point=grid[pos]
        members=grid[ids==key]
        span=np.max(np.abs(members-point),axis=0)
        lining={}
        for j in tree.query_ball_point(point,8000):
            i=keys[j]
            lining[i]=min(lining.get(i,math.inf),float(np.linalg.norm(xyz[j]-point)))
        if len(lining)<3:
            continue
        rows=[]
        for i in sorted(lining,key=lambda k:(lining[k],k)):
            r=model["rows"][i]
            rows.append(f'{r[0]}:{r[1]} {model["labels"][i][0]} · {lining[i]/1000:.2f} Å')
        # Do not silently crop connected channels. A smaller region requires a manual site.
        side=max(16,2*int(max(span))//1000+10)
        if neighborhoods is not None:
            neighborhoods.append(local_points(point, members, score.ravel(), radius, lo, shape, tree, keys))
        peaks.append(dict(center=(point//1000).tolist(),side=side,extent=(span//1000).tolist(),
                         sites=int(sizes[key]),pairs=int(score.ravel()[pos]),radiusMilli=int(radius[pos]),
                         chains=sorted({model["rows"][i][0] for i in lining}),lining=rows))
    return peaks,len(seen)


NEARBY = "same-component/1"


def local_points(point, members, score, radius, lo, shape, tree, keys):
    """At most 32 other samples of this connected component within 4 Å."""
    import numpy as np
    low, high = members.min(axis=0), members.max(axis=0)
    distances2 = ((members-point)**2).sum(axis=1)
    rows = []
    for q in members[(distances2 > 0) & (distances2 <= 4000**2)]:
        pos = np.ravel_multi_index(tuple(q//2000-lo), shape)
        span = np.maximum(q-low, high-q)
        side = max(16, 2*int(max(span))//1000+10)
        # Stop at the third distinct residue. Only coverage, never identity, determines passage.
        residues = set()
        if side <= 32:
            for j in tree.query_ball_point(q, 8000):
                residues.add(keys[j])
                if len(residues) >= 3:
                    break
        rows.append(dict(center=(q//1000).tolist(), side=side, pairs=int(score[pos]),
                         radiusMilli=int(radius[pos]), liningOK=len(residues) >= 3))
    return rows


def compare_points(peak, detail, neighbors, original, atoms):
    """Descriptive only. Keep the held peak and all of its application restrictions."""
    counts = dict(size=0, lining=0, obstructed=0, passing=0)
    row = dict(identity=peak["identity"], rank=peak["rank"], status="excluded",
               considered=0, counts=counts, point=None)
    if not detail["waterReview"]:
        return row
    eligible = []
    for q in neighbors:
        row["considered"] += 1
        if q["side"] > 32:
            counts["size"] += 1
        elif not q["liningOK"]:
            counts["lining"] += 1
        elif any(math.dist(atoms[j][0], q["center"]) < 3.25
                 for j in original.query_ball_point(q["center"], 3.25)):
            counts["obstructed"] += 1
        else:
            counts["passing"] += 1
            delta2 = sum((x-y)**2 for x, y in zip(q["center"], peak["center"], strict=True))
            eligible.append(dict(q, shiftSquared=delta2))
    row["status"] = "comparison" if eligible else "no-clear-point"
    if eligible:
        best = min(eligible, key=lambda p: (p["shiftSquared"], -p["pairs"], -p["radiusMilli"], p["center"]))
        nearest = original.query(best["center"])[1]
        row["point"] = dict(best, sourceClearance=repr(math.dist(atoms[nearest][0], best["center"])))
    return row


def search(model, files, *, inspect=False, compare=False):
    """Rescan the original model, including all omitted chains, alternates and components."""
    from . import structure_review as sr
    from .study_plan import digest
    from scipy.spatial import cKDTree
    check(files and model.get("receptorScope") and not model.get("partialOccupancy"),
          "Review all chain roles and resolve partial protein occupancy first.")
    text, fmt, index=files["coordinates"], files["protein"], model["modelIndex"]
    check(sr.digest(text)==model["fileSHA256"],"Source changed. Select the site again.")
    original,recipe=sr.unpack(text,fmt,index)
    check(not (recipe and recipe.get("fragmentEnds")), "Fragment models require their verified component.")
    st,_=sr.read(original,fmt,index)
    from collections import Counter
    from . import site_inspection as si
    records, details = [], []
    atoms=[]
    for chain in st[index]:
        for r in chain:
            check(r.name!="X5C","X5C adduct requires independent chemical review.")
            for a in r:
                if not a.element.is_hydrogen:
                    check(sr.valid(a),"Invalid original occupancy or location. Review this site manually.")
                    if inspect:
                        records.append(si.source_atom(chain, r, a))
                    atoms.append((a.pos.tolist(),f"{sr.label(chain,r)} {a.name} {sr.alt(a)}".strip()))
    check(0<len(atoms)<=250_000,"Unsupported source atom count.")
    counts = Counter(map(si.residue_id, records))
    tree=cKDTree([a[0] for a in atoms])
    neighborhoods = []
    check(not compare or inspect, "Comparison requires a complete inspection.")
    if compare:
        peaks,total=centers(model, neighborhoods=neighborhoods)
    else:
        peaks,total=centers(model)
    scope=model["receptorScope"]["selection"]
    binding=dict(method=METHOD,file=model["fileSHA256"],model=model["sha256"],index=index,
                 selection=scope,source=sr.digest(original))
    for rank,p in enumerate(peaks):
        reasons=[]
        # Fixed equal-radius center exclusion, not element-specific van der Waals radii.
        hits = [(d, j) for j in tree.query_ball_point(p["center"], 3.25)
                if (d := math.dist(atoms[j][0], p["center"])) < 3.25]
        blocked = sorted({atoms[j][1] for _, j in hits})
        if blocked:
            reasons.append(f"{len(blocked)} source atom labels inside 3.25 Å · "+", ".join(blocked[:8]))
        if p["side"]>32:
            reasons.append("Connected void exceeds the 32 Å box limit.")
        p.update(rank=rank,issues=reasons,sourceBlocked=bool(blocked),boxEligible=p["side"]<=32,
                 modeledTail=bool(recipe and recipe.get("tail")))
        p["identity"]=digest([binding,p])
        if inspect:
            details.append(si.obstruction(p, hits, records, counts))
    result = dict(binding=binding, candidates=peaks, clusters=total)
    if inspect:
        result["inspection"] = details
        result["inspectionSHA256"] = si.seal(result)
        if compare:
            extension = dict(method=NEARBY, inspectionSHA256=result["inspectionSHA256"],
                             rows=[compare_points(p, d, n, tree, atoms)
                                   for p, d, n in zip(peaks, details, neighborhoods, strict=True)])
            result.update(comparison=extension, comparisonSHA256=si.seal(extension))
    return result


def verify(model, files, job, center):
    from .study_plan import digest
    check(job.get("portable") is True,"Keep exact inputs to reconstruct an exploratory void.")
    data=search(model,files)
    i=job.get("anchor")
    check(type(i) is int and 0<=i<len(data["candidates"]),"Reselect the exploratory void.")
    candidate=data["candidates"][i]
    check(not candidate["issues"] and center==candidate["center"]
          and job.get("cavityID")==candidate["identity"],"Void or center changed or obstructed. Select it again.")
    evidence=dict(binding=data["binding"],candidate=candidate)
    if "cavity" in job:
        check(digest(job["cavity"])==digest(evidence),"Void evidence changed.")
    return evidence
