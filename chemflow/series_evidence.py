"""Read-only comparisons across portable studies for ONE registered chemical state."""
from collections import Counter, defaultdict
from itertools import combinations
import math

from . import projects as pr, pose_families as pf
from .project_assays import check

# Conservative grouping. Reference and build metadata are deliberately not pooled.
GROUP = ("modelSHA256","modelDigest","receptorSHA256","center","size","vinaSHA256","engine",
         "settings","runs","timeoutSeconds","platform","protocol","smiles","charge","heavyAtoms",
         "rdkit","meeko","gemmi")
LIMIT = 12_000_000  # symmetry-mapped atom distances per state
CUTOFF = pf.REFERENCE_ANGSTROMS


def common_order(raw):
    """Parse source, PRIMARY index map and an independent SMILES serial map before comparison."""
    from rdkit import Chem
    from . import custom, mac_study, study_plan, study_record
    p, f = raw["review"], raw["inputs"]
    n = p["heavyAtoms"]
    source = mac_study.graph(dict(ligand=f["ligand"],suffix=p["suffix"],record=p["record"]))
    mol = custom.checked_ligand(Chem.Mol(source))
    check(mol.GetNumAtoms()==n and Chem.MolToSmiles(mol)==p["smiles"] and
          Chem.GetFormalCharge(mol)==p["charge"], "Source graph or charge differs.")
    topology = study_plan.topology(f["prepared"], n)
    order = topology["graphToPose"]
    check(pr.encode(topology)==pr.encode(p["topology"]) and
          pr.encode(study_record.source_mapping(source,mol,order))==pr.encode(p["sourceMap"]),
          "Prepared atom correspondence differs.")
    maps = study_plan.permutations(mol,list(range(n)),p["settings"])
    check(maps and study_plan.permutations(mol,order,p["settings"])==p["permutations"],
          "Missing, truncated or incompatible symmetry maps.")
    lines = f["prepared"].splitlines()
    strings = [s.split()[2] for s in lines if s.startswith("REMARK SMILES ") and " IDX " not in s]
    probe = Chem.MolFromSmiles(strings[0]) if len(strings)==1 else None
    check(probe and Chem.MolToSmiles(probe)==p["smiles"], "Prepared stereochemical graph differs.")
    idx = [int(v) for s in lines if s.startswith("REMARK SMILES IDX ") for v in s.split()[3:]]
    lookup = dict(zip(idx[1::2],idx[::2],strict=True))
    serials = [a[0] for a in topology["atoms"] if a[2] not in ("HD","HS","H")]
    other = [lookup[serials[i]]-1 for i in order]
    check(len(idx)==2*n and sorted(other)==list(range(n)) and
          tuple(other) in probe.GetSubstructMatches(mol,uniquify=False,useChirality=True,maxMatches=129),
          "Independent SMILES mapping differs.")
    check(study_plan.schedule(p["settings"],p["center"],p["size"])==p["runs"],
          "Search arguments differ from their settings.")
    # Recreate the reference from its molecule and checked graph order. Never fit to it.
    reference=study_plan.comparison(dict(reference=f["reference"],sameFrame=True),mol,order)
    check(pr.encode(reference)==pr.encode(p["reference"]),"Reference mapping differs.")
    pf.validate_ranks(raw["poses"],raw["attempts"],p)
    by_seed = {}
    for row in raw["attempts"]:
        by_seed[row["seed"]] = []
    for pose in raw["poses"]:
        seed = raw["attempts"][pose["run"]-1]["seed"]
        xyz = [pose["atoms"][i][1] for i in order]
        check(pf.coordinates(xyz,n),"Invalid pose geometry.")
        by_seed[seed].append((pose["id"],xyz))
    group = pr.digest(pr.encode({k:p[k] for k in GROUP}))
    return dict(group=group, maps=maps, n=n, poses=by_seed,
                reference=reference and dict(sha=reference["sha256"],xyz=[reference["xyz"][i] for i in order]))


def collect(archive, raw):
    """Only compact, common-order data survive the per-archive check. No model copies."""
    try:
        return common_order(raw)
    except (ValueError, KeyError, TypeError, AttributeError, RuntimeError, IndexError, OverflowError):
        archive["comparisonHold"]="Atom correspondence or search protocol could not be independently reconstructed."
        return None


def paired(a, b, maps, reference=None):
    """Pair planned searches by seed. Preserve the absence of coordinates as missing."""
    rows = []
    for seed,left in a.items():
        right = b[seed]
        row = dict(seed=seed, countA=len(left), countB=len(right))
        if left and right:
            leader = pf._rmsd(left[0][1],right[0][1],maps)
            # Deterministic rank order resolves exact ties.
            dist,i,j = min((pf._rmsd(x,y,maps),i,j) for i,(_,x) in enumerate(left)
                           for j,(_,y) in enumerate(right))
            row.update(leader=leader, minimum=dist, poseA=left[i][0], poseB=right[j][0],
                       leaderA=left[0][0],leaderB=right[0][0])
            if reference:
                for side,poses in (("A",left),("B",right)):
                    distances=[pf._rmsd(xyz,reference["xyz"],maps) for _,xyz in poses]
                    row["first"+side]=distances[0]
                    row["closest"+side]=distances[i if side=="A" else j]
                    row["best"+side]=min(distances)
                    row["bestPose"+side]=poses[distances.index(min(distances))][0]
        rows.append(row)
    out=dict(rows=rows,planned=len(rows),paired=sum("leader" in r for r in rows),
                top=sum(r.get("leader",math.inf)<=CUTOFF for r in rows),
                any=sum(r.get("minimum",math.inf)<=CUTOFF for r in rows))
    if reference:
        out.update(reference=reference["sha"],sharedMiss=sum(
            r.get("leader",math.inf)<=CUTOFF and min(r["firstA"],r["firstB"])>CUTOFF for r in rows))
        out["closestMiss"]=sum(r.get("minimum",math.inf)<=CUTOFF and
            min(r["closestA"],r["closestB"])>CUTOFF for r in rows)
        out["jointRecovery"]=sum(r.get("minimum",math.inf)<=CUTOFF and
            max(r["closestA"],r["closestB"])<=CUTOFF for r in rows)
    return out


def compare(archives, geometries):
    """No self-votes, retry cherry-picking, or cross-protocol alignment."""
    groups, repeats = defaultdict(list), defaultdict(list)
    for archive,g in zip(archives,geometries,strict=True):
        repeats[archive["search"]].append(archive["id"])
        if g:
            archive["comparisonGroup"]=g["group"]
            groups[g["group"]].append((archive,g))
    result = dict(groups=len(groups), inputs=len(repeats), pairs=[], cutoff=CUTOFF,
                  repeated=[ids for ids in repeats.values() if len(ids)>1], withheld=[])
    budget = LIMIT
    for key,group in groups.items():
        for (x,a),(y,b) in combinations(group,2):
            record = dict(a=x["id"],b=y["id"],startA=x["embeddingSeed"],startB=y["embeddingSeed"],group=key)
            reason = None
            if len(repeats[x["search"]])>1 or len(repeats[y["search"]])>1:
                reason="Repeated search input. Resolve duplicate histories first."
            elif x["embeddingSeed"]==y["embeddingSeed"] or x["preparation"]==y["preparation"]:
                reason="Same starting seed or identical prepared ligand."
            elif a["maps"]!=b["maps"] or list(a["poses"])!=list(b["poses"]):
                reason="Symmetry or schedule mismatch."
            else:
                reference=a.get("reference") if a.get("reference")==b.get("reference") else None
                cost = a["n"]*len(a["maps"])*sum(
                    len(rows)*len(b["poses"][seed])+1+
                    (len(rows)+len(b["poses"][seed]) if reference else 0)
                    for seed,rows in a["poses"].items())
                if budget < cost:
                    reason="Comparison size limit. No approximate distances substituted."
                else:
                    budget -= cost
            if reason:
                result["withheld"].append(dict(record,reason=reason))
            else:
                result["pairs"].append(dict(record,**paired(a["poses"],b["poses"],a["maps"],reference)))
    return result


def trajectory(archives):
    """One batch can have multiple saved views. Do not pick a favorable revision."""
    batches=[]
    for a in archives:
        for pose in a["poses"]:
            for batch in pose["batches"]:
                views=batch["snapshots"]
                rows=[v["runs"] for v in views]
                runs=rows[0] if rows else []
                issues=Counter()
                if not views or not runs or any(v["historical"] for v in views):
                    issues["Historical or missing diagnostic readings"]+=1
                if any(pr.encode(r)!=pr.encode(runs) for r in rows[1:]):
                    issues["Saved revisions disagree or cover different progress"]+=1
                # Count each affected temperature and seed once per issue, across all views.
                effects=defaultdict(set)
                for snapshot in rows:
                    for row in snapshot:
                        run=(row["temperature"],row["seed"])
                        if row["status"]!="Recorded":
                            effects[row["status"]].add(run)
                        for flag in row.get("flags",[]):
                            effects[flag].add(run)
                issues.update({key:len(val) for key,val in effects.items()})
                batches.append(dict(id=batch["key"],archive=a["id"],pose=pose["id"],
                                    views=len(views), issues=dict(issues),
                                    status="Review" if issues else "Diagnostics recorded"))
    return dict(batches=batches,review=sum(bool(b["issues"]) for b in batches))


def summarize(s, geometry, sar):
    """A worklist, never an aggregate score. Keep competing endpoints separate."""
    archives=s["archives"]
    work=[]
    support=compare(archives,geometry)
    md=trajectory(archives)
    ledger=[a for a in (sar or {}).get("ledger",[]) if a["state"]==s["state"]]
    primary=sum(a["role"]=="primary" for a in ledger)
    by_scope=Counter(a["row"]["scope"] or "state" for a in s["assays"])
    attempts=Counter(row["status"] for a in archives for row in a["attempts"])
    b=s["bbb"]
    if s["warnings"]:
        work.append("Review chemical identity and form warnings.")
    if not s["assays"]:
        work.append("Add a measured endpoint and experimental context.")
    elif not sar:
        work.append("Select a measurement to check which observations are comparable.")
    elif sar.get("withheld") or primary!=1:
        work.append("Review assay exclusions, repeated measurements and scope.")
    if not b or b["status"]!="Exploratory":
        work.append("No verified saved BBB decision for this state.")
    elif b["usedForFit"] is not False:
        work.append("Review BBB fitting overlap before interpreting the prediction.")
    if b and b["status"]=="Exploratory":
        cutoff=b.get("domainThreshold")
        if cutoff is None or b.get("similarity") is None or b["similarity"] < cutoff:
            work.append("Insufficient similarity support under the saved BBB policy.")
        if b.get("sourceParent") and b.get("usedForFit") is False:
            work.append("BBB parent in source data but outside fitting. Check study independence.")
    if not archives:
        work.append("Attach a portable study before comparing receptor-frame poses.")
    elif not support["pairs"]:
        work.append("Need distinct verified starts with matched receptor, site and search protocol.")
    if support["repeated"] or support["withheld"] or any(a.get("comparisonHold") for a in archives):
        work.append("Inspect withheld or repeated inputs before interpreting agreement.")
    if any(p.get("sharedMiss") for p in support["pairs"]):
        work.append("Rank-one agreement includes a pair where both poses miss the same reference. Review the shared orientation.")
    if any(p.get("closestMiss") for p in support["pairs"]):
        work.append("A closest pair agrees within 2 Å but both members miss the shared reference.")
    if any(p["any"]>p["top"] for p in support["pairs"]):
        work.append("Some seeds agree only among lower ranks. Inspect the closest pair alongside both leaders.")
    if sum(attempts.values())!=attempts["complete"]:
        work.append("Retain failed, skipped or cancelled searches in the denominator.")
    if md["review"]:
        work.append("Review linked MD diagnostics and saved revisions.")
    elif archives and not md["batches"]:
        work.append("No linked trajectory evidence. Inspect the specific pose before an MD handoff.")
    return dict(agreement=support,md=md,scope=dict(by_scope),primary=primary if sar else None,
                attempts=dict(attempts),actions=work)
