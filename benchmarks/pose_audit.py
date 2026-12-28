"""Offline, no-fit geometric audit. No docking, receptor preparation or model fitting."""
import hashlib
import json
import math
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
PINNED = {
    "native/data/docking.json": "13b1e0cb81bfef2143c313d03650c3ad5a8e2f8b616d67ee8359016a660728eb",
    "benchmarks/cp17-pymol.json": "700df6f970d40887310bc3a165d14ff41968f2017fd2e21ddb62ac3b4cb60637",
    "chemflow/web/tv-results.json": "9424c7a27eeb041a48b3ce92f6fff3ec17187c18484d9ff957e0b1257fc653c1",
    "chemflow/web/tv20s.json": "48a7abe5a2a6266972683ddce1f6637f8f7b74a13ec2c13ac2658bb04b270fe2",
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def deviation(predicted, reference, maps, fixed=()):
    """Reference indices for each prediction index, never fit a ligand to the answer."""
    n = len(reference)
    require(len(predicted) == n and maps and n > 0, "Incomplete atom map")
    require(all(len(p) == 3 and all(type(x) in (float, int) and math.isfinite(x)
                                   and abs(x) < 100000 for x in p)
                for p in [*predicted, *reference]), "Invalid coordinates")
    require(all(type(i) is int and 0 <= i < n for i in fixed)
            and len(set(fixed)) == len(fixed) < n, "Invalid fixed indices")
    choices = []
    for order in maps:
        require(all(type(i) is int for i in order) and sorted(order) == list(range(n))
                and all(order[i] == i for i in fixed), "Nonbijective or moved anchor")
        errors = [None if i in fixed else math.dist(p, reference[order[i]])
                  for i, p in enumerate(predicted)]
        rmsd = math.sqrt(math.fsum(d*d for d in errors if d is not None)/(n-len(fixed)))
        choices.append((rmsd, order, errors))
    rmsd, mapping, errors = min(choices, key=lambda x: x[0])
    return dict(rmsd=rmsd, mapping=mapping, errors=errors)


def identifier(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def contacts(seen, expected):
    require(isinstance(seen,list) and isinstance(expected,list)
            and all(identifier(x) for x in seen+expected), "Invalid contact identifiers")
    a, b = set(seen), set(expected)
    require(b and len(a) == len(seen) and len(b) == len(expected), "Invalid contact set")
    return dict(recall=len(a & b)/len(b), precision=len(a & b)/len(a) if a else None)


def check_shift(reference, maps):
    shifted = [[x+3, y, z] for x, y, z in reference]
    shift = deviation(shifted, reference, maps)["rmsd"]
    require(abs(shift-3) < 1e-8, "Translation control failed")
    return round(shift, 6)


def audit():
    records = []
    for source, sha in PINNED.items():
        raw = (ROOT/source).read_bytes()
        require(digest(raw) == sha, "Changed evidence, review " + source)
        records.append(json.loads(raw))
    abl, readback, tv, bound = records
    r = abl["results"]
    maps = [list(range(37))]
    for pairs in [( (9, 21), (10, 20) ), ( (14, 19), (15, 18) )]:
        for order in maps[:]:
            alt = order.copy()
            for a, b in pairs:
                alt[a], alt[b] = order[b], order[a]
            maps.append(alt)
    runs = []
    require(sorted((t["effort"], t["seed"]) for t in r["runs"]) ==
            [(e, s) for e in (8, 32) for s in (17, 29, 43)], "Missing or duplicated trial")
    for trial in r["runs"]:
        poses = []
        for rank, p in enumerate(trial["poses"], 1):
            m = deviation(p["xyz"], r["reference"], maps)
            c = contacts(p["contacts"], r["reference_contacts"])
            success = m["rmsd"] <= 2 and c["recall"] >= .7
            require(p["rank"] == rank and abs(m["rmsd"]-p["rmsd"]) <= .0001 and
                    c["recall"] == p["recall"] and success == p["recovered"], "1IEP mismatch")
            poses.append(dict(**m, **c, rank=rank, clashes=p["close_pairs"], passed=success))
        best = min(poses, key=lambda p: p["rmsd"])
        runs.append(dict(seed=trial["seed"], effort=trial["effort"], leader=poses[0],
                         count=len(poses), best=best["rmsd"], bestRank=best["rank"]))
    abl_check = dict(runs=runs, shift=check_shift(r["reference"], maps),
                     referenceContacts=r["reference_contacts"], source=abl["run"],
                     passed=all(sum(t["leader"]["passed"] for t in runs if t["effort"] == e)
                                >= 2 for e in (8, 32)))
    names = bound["names"]
    atoms = dict(zip(names, bound["atoms"], strict=True))
    graph = {n: set() for n in names}
    for a, b in bound["bonds"]:
        graph[names[a]].add(names[b])
        graph[names[b]].add(names[a])
    require(graph["C45"] == {"C37", "O47", "C46", "C54"} and
            graph["C46"] == {"C45"} and atoms["C46"] == "C", "X5C graph changed")
    site, = [s for s in bound["sites"] if s["chain"] == "L" and s["component"] == "DA"]
    parent = tv["variants"]["parent"]
    require([atoms[k] for k in tv["scaffold"]] == parent["atoms"][:44]
            and len(set(tv["scaffold"])) == 44 and parent["atoms"][44:46] == ["C","O"]
            and [36,44] in parent["bonds"] and [44,45] in parent["bonds"]
            and tv["scaffold"][36] == "C37", "CP-17 mapping changed")
    ref = [site["xyz"][names.index(k)] for k in tv["scaffold"]]
    maps = [list(range(44)), list(range(39))+list(range(43, 38, -1))]
    runs = []
    for p, check in zip(parent["runs"], readback["controls"], strict=True):
        m = deviation(p["xyz"][:44], ref, maps)
        require(p["seed"] == check["seed"] and abs(m["rmsd"]-check["pymol"]) <= .0001
                and abs(m["rmsd"]-p["rmsd"]) <= .0001, "CP-17 mismatch")
        runs.append(dict(seed=p["seed"], pymol=check["pymol"], leader=dict(
            **m, clashes=p["clashes"], passed=m["rmsd"] <= 2 and p["clashes"] == 0)))
    cp_check = dict(runs=runs, shift=check_shift(ref, maps), names=tv["scaffold"],
                    passed=sum(t["leader"]["passed"] for t in runs) >= 2,
                    identity=readback["covalent"], site=sorted(graph["C45"]),
                    archive=readback["inputs"], localFit=readback["archiveFit"])
    return dict(schema="pose-audit/1", inputs=PINNED,
                protocol=digest((ROOT/"benchmarks/pose-audit.md").read_bytes()),
                abl=abl_check, cp=cp_check, heldOut=0, promotion=False)


def interval(cases):
    families = {}
    for case in cases:
        families.setdefault(case["family"], []).append(int(case["passed"]))
    if len(families) < 10:
        return None
    rng = random.Random(43)
    groups = [(sum(v), len(v)) for v in families.values()]
    rates = []
    for _ in range(2000):
        draw = rng.choices(groups, k=len(groups))
        rates.append(sum(k for k, n in draw)/sum(n for k, n in draw))
    rates.sort()
    return [rates[49], rates[1949]]


def linked_evidence(case, fixed):
    """Evidence references are declarations. A geometric result cannot approve them."""
    name = "".join(c for c in json.dumps(case).upper() if c.isalnum())
    require(not any(x in name for x in ("CP17", "8P0T", "X5C")),
            "CP-17 / 8P0T product identity is on hold.")
    require(isinstance(fixed,list) and fixed, "Declare every imposed anchor")
    if "product" not in case:
        return False  # Read legacy panels, but withhold qualification in the UI.
    product = case["product"]
    require(product.get("state")=="fixed-product" and
            product.get("anchors")==[case["atoms"][i] for i in fixed],
            "Match product state and imposed atoms")
    for key in ("topology","atomMap","parameters","density","independentReview"):
        h = product.get(key)
        require(isinstance(h,str) and len(h)==64 and all(c in "0123456789abcdef" for c in h),
                "Missing product evidence hash")
    return True


def pool_digest(predictions):
    """Bind all submitted inputs except the explicitly variable second-method fields."""
    stripped = {}
    for case, results in predictions.items():
        require(isinstance(results, dict), "Expected a seed map")
        stripped[case] = {}
        for seed, poses in results.items():
            require(isinstance(poses, list) and all(isinstance(p, dict) for p in poses), "Expected poses")
            stripped[case][seed] = [
                {k: v for k, v in p.items() if k not in ("alternateScore", "alternateFailure")}
                for p in poses]
    return digest(json.dumps(stripped, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


def comparison(rows):
    """The estimand is a difference in case rates. Resample whole related families."""
    changes = {}
    gains = losses = both = failed = 0
    for r in rows:
        a, b = r["passed"], r["alternatePass"]
        gains += b and not a
        losses += a and not b
        both += a and b
        failed += sum(bool(run.get("scoringFailures")) for run in r["runs"])
        changes.setdefault(r["family"].casefold(), []).append(int(b)-int(a))
    ci = None
    if len(changes) >= 10:
        rng = random.Random(43)
        groups = [(sum(v),len(v)) for _,v in sorted(changes.items())]
        rates = []
        for _ in range(2000):
            draw = rng.choices(groups, k=len(groups))
            rates.append(sum(x for x,n in draw)/sum(n for x,n in draw))
        rates.sort()
        ci = [rates[49], rates[1949]]
    return dict(both=both, gained=gains, lost=losses, neither=len(rows)-both-gains-losses,
                alternateRecovered=both+gains, delta=(gains-losses)/len(rows),
                scoringFailures=failed, families=len(changes), familyDelta95=ci,
                method="Paired case rate difference, whole families, 2000 draws, seed 43")


def panel(plan, predictions):
    """Score an already unblinded panel. Only reviewed correspondence and contact sets are inputs."""
    require(plan["chemistry"] in ("covalent", "noncovalent")
            and plan["task"] in ("redock", "cross-dock", "prospective")
            and identifier(plan["engine"]) and identifier(plan["settings"]), "Specify one method and task")
    cases, seeds = plan["cases"], plan["seeds"]
    require(len(set(seeds)) == len(seeds) >= 3 and all(type(s) is int for s in seeds),
            "Expected unique seeds")
    require(isinstance(predictions, dict), "Expected a map of results")
    pool = pool_digest(predictions)
    if "poolSHA256" in plan:
        require(plan["poolSHA256"] == pool, "Baseline pose pool differs from the frozen plan")
    for field in ("id","family","scaffold"):
        old = plan["development"][field]
        require(isinstance(old,list) and all(isinstance(x,str) and x.strip() for x in old),
                "Invalid development identifiers")
        prior = {x.strip().casefold() for x in old}
        labels = {}
        for case in cases:
            name = case[field]
            require(isinstance(name,str) and name and name == name.strip() and
                    name.casefold() not in prior, "Ambiguous identifier or development overlap")
            require(labels.setdefault(name.casefold(),name)==name, "Conflicting case or family spelling")
    ids = {c["id"] for c in cases}
    require(cases and len(ids) == len(cases) and predictions.keys() <= ids, "Invalid case IDs")
    rows = []
    rescore = plan.get("rescore")
    if rescore is not None:
        require(isinstance(rescore,dict) and rescore.get("order") in ("lower","higher")
                and rescore.get("onFailure","reject") in ("reject","fail-seed")
                and all(isinstance(rescore.get(k),str) and rescore[k].strip()
                        for k in ("method","version","units")), "Freeze the rescore method first")
    for case in cases:
        key = case["id"]
        require(all(case[field] and case[field] not in plan["development"][field]
                    for field in ("id", "family", "scaffold")), "Overlap with development")
        # The held 9SDR reference has no approved parser audit. This is a
        # declared-identifier screen, not proof that other cases are resolved.
        require(all("9SDR" not in "".join(c for c in str(case.get(k,"")).upper() if c.isalnum())
                    for k in ("id","family","frame","pdb","accession","source")),
                "9SDR parser review is on hold")
        covalent = plan["chemistry"] == "covalent"
        require(case["identityReviewed"] is True and case["referenceReviewed"] is True
                and (not covalent or case["topologyReviewed"] is True), "Unresolved reference")
        points, maps, fixed = case["reference"], case["maps"], case["fixed"]
        require(isinstance(case["atoms"], list) and len(case["atoms"]) == len(points)
                and len(set(case["atoms"])) == len(points)
                and all(identifier(x) for x in case["atoms"])
                and identifier(case["frame"]), "Invalid reference")
        require(len(maps) <= 256 and len(points) <= 512 and list(range(len(points))) in maps,
                "Provide the identity map and reviewed permutations")
        require(all(isinstance(case[k],str) and 0 < len(case[k]) <= 128
                    for k in ("id","family","scaffold")), "Invalid case metadata")
        require(not fixed or covalent, "Unexpected constraints")
        check_shift(points, maps)
        deviation(points, points, maps, fixed)
        evidence = linked_evidence(case, fixed) if covalent else None
        contacts([], case["contacts"])
        results = predictions.get(key, {})
        require(results.keys() <= set(map(str, seeds)), "Unknown seed")
        runs = []
        for seed in seeds:
            poses = results.get(str(seed), [])
            require(isinstance(poses, list), "Expected ranked poses")
            if not poses:
                runs.append(dict(seed=seed, passed=False, missing=True))
                continue
            require(all(isinstance(p,dict) for p in poses), "Expected pose records")
            if any("id" in p for p in poses):
                labels = [p.get("id") for p in poses]
                require(all(map(identifier, labels)) and len(set(labels)) == len(labels),
                        "Provide unique pose identities for every rank")
            scored, failures = [], []
            for rank, pose in enumerate(poses, 1):
                require(type(pose["rank"]) is int and pose["rank"] == rank
                        and pose["frame"] == case["frame"] and pose["atoms"] == case["atoms"], "Frame, atom identity or rank mismatch")
                metrics = deviation(pose["xyz"], points, maps, fixed)
                if covalent:
                    require(all(math.dist(pose["xyz"][i], points[i])<=0.001 for i in fixed),
                            "Imposed anchor moved outside 0.001 Å tolerance")
                    if evidence:
                        require(pose.get("productTopology")==case["product"]["topology"],
                                "Product topology mismatch")
                if rescore is not None:
                    if "alternateFailure" in pose:
                        reason = pose["alternateFailure"]
                        require(rescore.get("onFailure")=="fail-seed" and "alternateScore" not in pose
                                and reason in ("unsupported","timeout","calculation","missing-output"),
                                "Undeclared or ambiguous scoring failure")
                        failures.append(dict(rank=rank,reason=reason))
                    else:
                        value=pose.get("alternateScore")
                        require(type(value) in (int,float) and math.isfinite(value), "Missing alternate score")
                        metrics["alternateScore"]=value
                metrics.update(contacts(pose["contacts"], case["contacts"]))
                gates = ["stereo", "strain", "identity"] + (["linkage"] if covalent else [])
                require(type(pose["clashes"]) is int and pose["clashes"] >= 0, "Missing clash count")
                failed = [k for k in gates if pose.get(k) is not True]
                if metrics["rmsd"] > 2:
                    failed.append("RMSD")
                if metrics["recall"] < .7:
                    failed.append("contact recall")
                if pose["clashes"]:
                    failed.append("clashes")
                ok = not failed
                if "id" in pose:
                    metrics["poseID"] = pose["id"]
                metrics["poseSHA256"] = digest(json.dumps([pool,key,seed,rank]).encode())
                scored.append(dict(**metrics, rank=rank, passed=ok, failedChecks=failed,
                                   clashes=pose["clashes"]))
            extra=dict(returned=len(scored))
            if failures:
                extra.update(rescoredRank=None,rescoredPassed=False,scoringFailures=failures)
            elif rescore is not None:
                # Stable input ranks break exact ties. Both methods use identical pose records.
                second=sorted(scored,key=lambda m:m["alternateScore"], reverse=rescore["order"]=="higher")
                extra.update(rescoredRank=second[0]["rank"],rescoredPassed=second[0]["passed"],
                           alternate=second[0],
                           tied=sum(x["alternateScore"]==second[0]["alternateScore"] for x in second)>1)
            runs.append(dict(seed=seed, passed=scored[0]["passed"], leader=scored[0], **extra,
                             best=min(m["rmsd"] for m in scored),
                             anyPassed=any(m["passed"] for m in scored)))
        first=sum(r["passed"] for r in runs)
        any_rank=sum(bool(r.get("anyPassed")) for r in runs)
        missing=sum(bool(r.get("missing")) for r in runs)
        outcomes=dict(planned=len(seeds),first=first,anyRank=any_rank,lowerOnly=any_rank-first,
                      noReturnedPass=len(seeds)-any_rank-missing,missing=missing)
        if rescore is not None:
            outcomes.update(rescoredFirst=sum(bool(r.get("rescoredPassed")) for r in runs),
                            ties=sum(bool(r.get("tied")) for r in runs))
        rows.append(dict(id=key, family=case["family"], runs=runs, outcomes=outcomes,
                         sampledPass=3*any_rank >= 2*len(seeds),
                         alternatePass=(3*outcomes["rescoredFirst"] >= 2*len(seeds) if rescore else None),
                         evidenceDeclared=evidence, excludedAtoms=len(fixed), evaluatedAtoms=len(points)-len(fixed),
                         passed=3*sum(r["passed"] for r in runs) >= 2*len(seeds)))
    return dict(schema="external-audit/1", rescore=rescore, chemistry=plan["chemistry"], task=plan["task"],
                engine=plan["engine"], settings=plan["settings"], seeds=seeds,
                n=len(rows), recovered=sum(r["passed"] for r in rows), cases=rows,
                familyInterval95=interval(rows), promotion=False,
                poolSHA256=pool, poolMatched="poolSHA256" in plan,
                sampledRecovered=sum(r["sampledPass"] for r in rows),
                missingRuns=sum(r["outcomes"]["missing"] for r in rows),
                comparison=comparison(rows) if rescore else None)


def parse_document(raw):
    def unique(pairs):
        record = dict(pairs)
        require(len(record) == len(pairs), "Duplicated JSON key")
        return record
    def invalid(_):
        raise ValueError("Nonfinite JSON number")
    return json.loads(raw, object_pairs_hook=unique, parse_constant=invalid)


def evaluate(raw, expected, data):
    require(digest(raw) == expected, "Manifest changed after freeze")
    plan = parse_document(raw)
    ranked = parse_document(data)
    if plan.get("schema") == "oxiranyl-ranking/1":
        if __package__:
            from .ranking_study import compare
        else:
            from ranking_study import compare
        return dict(planSHA256=expected, resultsSHA256=digest(data), **compare(plan,ranked))
    require(isinstance(plan["engine"],str) and len(plan["engine"]) <= 150
            and isinstance(plan["cases"], list) and len(plan["cases"]) <= 5000
            and len(plan["seeds"]) <= 100 and len(plan["cases"])*len(plan["seeds"]) <= 20000,
            "Panel exceeds report limits")
    return dict(planSHA256=expected, resultsSHA256=digest(data), **panel(plan, ranked))


def encode(result):
    return json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n"


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(encode(audit()), end="")
    elif len(sys.argv) == 4:
        manifest, expected, results = sys.argv[1:]
        raw = Path(manifest).read_bytes()
        print(encode(evaluate(raw, expected, Path(results).read_bytes())), end="")
    else:
        sys.exit("Usage: pose_audit.py [manifest.json frozen-sha256 predictions.json]")
