"""Offline, outcome-free receipts and post-disclosure comparisons. No engine calls."""
import json
from pathlib import Path
import re
import sys

if __package__:
    from . import pose_audit as audit
else:
    import pose_audit as audit

require = audit.require
METHODS = ("minimization", "trajectory")
CONTRASTS = (("trajectory","docking"), ("trajectory","minimization"), ("minimization","docking"))
FAILURES = ("unsupported", "timeout", "calculation", "missing-output")
SCHEMA = "oxiranyl-ranking/1"


def sha(obj):
    """Canonical within this Python workflow. Externally retain the exact source bytes too."""
    return audit.digest(json.dumps(obj, sort_keys=True, separators=(",",":"), allow_nan=False).encode())


def exact(obj, keys):
    require(isinstance(obj,dict) and obj.keys() == set(keys), "Missing or unexpected study fields")


def digest_key(value):
    return isinstance(value,str) and re.fullmatch("[0-9a-f]{64}",value) is not None


def integer(x, limit):
    return type(x) is int and 1 <= x <= limit


def design_lock(d):
    # No reference coordinates, descriptive identifiers, free text or labels.
    exact(d, ("schema","referenceSHA256","protocolSHA256","softwareSHA256","task",
              "cases","seeds","maxRanks","methods","primary"))
    require(d["schema"] == SCHEMA and d["task"] in ("redock","cross-dock","prospective"),
            "Unsupported design")
    require(all(digest_key(d[k]) for k in ("referenceSHA256","protocolSHA256","softwareSHA256")),
            "Missing design commitment")
    require(d["primary"] in [a+"-"+b for a,b in CONTRASTS], "Choose a primary contrast")
    seeds, cases = d["seeds"], d["cases"]
    require(isinstance(seeds,list) and 3 <= len(seeds) <= 100 and all(integer(s,2**31-1) for s in seeds)
            and len(set(seeds)) == len(seeds), "Invalid seed roster")
    require(isinstance(cases,dict) and cases and len(cases)*len(seeds) <= 20000
            and integer(d["maxRanks"],100), "Invalid design size")
    for key, prepared in cases.items():
        require(re.fullmatch("case-[0-9]{4,8}",key), "Use opaque IDs")
        exact(prepared, ("inputSHA256","frameSHA256","atomMapSHA256","residueMapSHA256","units","atomCount"))
        require(prepared["units"]=="angstrom" and integer(prepared["atomCount"],512)
                and all(digest_key(v) for k,v in prepared.items() if k.endswith("SHA256")),
                "Missing system, frame, map or coordinate units")
    require(len({v["inputSHA256"] for v in cases.values()}) == len(cases), "Repeated prepared input")
    exact(d["methods"], ("docking",*METHODS))
    for name, m in d["methods"].items():
        exact(m, ("settingsSHA256","budgetSeconds","order"))
        require(digest_key(m["settingsSHA256"]) and integer(m["budgetSeconds"],10**7)
                and m["order"] in (("rank",) if name=="docking" else ("lower","higher")),
                "Freeze method settings, budget and order")
    return sha(d)


def freeze_pool(design, pool):
    """Lock original Cartesian coordinates before alternative rankings."""
    study = design_lock(design)
    exact(pool,design["cases"])
    bindings = {}
    for key, jobs in pool.items():
        exact(jobs,map(str,design["seeds"]))
        n = design["cases"][key]["atomCount"]
        for seed, poses in jobs.items():
            require(isinstance(poses,list) and len(poses)<=design["maxRanks"], "Missing or excessive ranks")
            for rank, pose in enumerate(poses,1):
                # Pose ordinal is the rank within a case and seed. An empty list
                # explicitly declares that the search returned no poses.
                exact(pose,("rank","xyz","contacts","stereo","strain","identity","clashes"))
                require(type(pose["rank"]) is int and pose["rank"]==rank, "Rank mismatch")
                xyz = pose["xyz"]
                require(isinstance(xyz,list) and 0<len(xyz)<=512 and n==len(xyz)
                        and all(isinstance(p,list) and len(p)==3 and
                                all(type(x) in (float,int) and abs(x)<100000 for x in p) for p in xyz),
                        "Invalid pose geometry")
                contacts=pose["contacts"]
                require(isinstance(contacts,list) and all(isinstance(i,int) and integer(i,10**7) for i in contacts)
                        and len(set(contacts))==len(contacts), "Use unique opaque residue ordinals")
                require(all(type(pose[k]) is bool for k in ("stereo","strain","identity"))
                        and type(pose["clashes"]) is int and pose["clashes"]>=0, "Invalid plausibility fields")
                for method in METHODS:
                    slot=f"{method}/{key}/{seed}/{rank}"
                    bindings[slot]=sha([study,slot,pose])
    return dict(designSHA256=study, poolSHA256=sha(pool), bindings=bindings)


def freeze_scores(design, pool, scores):
    """Outcome-free. Receipt must be independently witnessed before disclosure."""
    locked = freeze_pool(design,pool)
    expected = locked.pop("bindings")
    exact(scores,expected)
    for slot, target in expected.items():
        row = scores[slot]
        require(isinstance(row,dict) and row.get("binding")==target, "Method, case, seed or pose mismatch")
        if "failure" in row:
            exact(row,("binding","failure"))
            require(row["failure"] in FAILURES, "Unknown failure")
        else:
            exact(row,("binding","score"))
            require(type(row["score"]) in (int,float) and abs(row["score"]) < 1e100, "Invalid score")
    return dict(**locked,scoresSHA256=sha(scores))


def receipt(payload):
    """One-way public planning interface. Never accepts reference records."""
    require(isinstance(payload,dict), "Expected study")
    if "scores" in payload:
        exact(payload,("design","pool","scores","designReceipt","poolReceipt"))
        locked=freeze_scores(payload["design"],payload["pool"],payload["scores"])
        require(payload["designReceipt"]==locked["designSHA256"] and payload["poolReceipt"]==locked["poolSHA256"],
                "Earlier design or pool receipt differs")
        return locked
    if "pool" in payload:
        exact(payload,("design","pool","designReceipt"))
        locked=freeze_pool(payload["design"],payload["pool"])
        require(payload["designReceipt"]==locked["designSHA256"],"Earlier design receipt differs")
        return locked
    exact(payload,("design",))
    return dict(designSHA256=design_lock(payload["design"]))


def compare(plan, payload):
    """After authorized disclosure only. No claim about the timing of receipt."""
    exact(plan,("schema","reference","receipt"))
    exact(payload,("design","pool","scores","designReceipt","poolReceipt"))
    d, pool, scores = (payload[k] for k in ("design","pool","scores"))
    frozen = receipt(payload)
    require(plan["schema"]==SCHEMA and frozen==plan["receipt"], "Ranking commitments differ")
    ref = plan["reference"]
    require(sha(ref)==d["referenceSHA256"], "Reference differs from design")
    exact(ref,("chemistry","task","engine","settings","seeds","development","cases"))
    require(ref["chemistry"]=="noncovalent" and ref["task"]==d["task"] and ref["seeds"]==d["seeds"],
            "Reference schedule or task mismatch")
    cases = {c["id"]:c for c in ref["cases"]}
    require(len(cases)==len(ref["cases"]) and cases.keys()==pool.keys(), "Reference roster mismatch")
    for key, case in cases.items():
        # The prepared atom order and frame are committed before opening the
        # reference. A digest match cannot assess the physical alignment.
        system=dict(inputSHA256=case["inputSHA256"], frameSHA256=sha(case["frame"]),
                    atomMapSHA256=sha(case["atoms"]), residueMapSHA256=case["residueMapSHA256"],
                    units=case["units"], atomCount=len(case["atoms"]))
        require(system==d["cases"][key] and case["fixed"]==[], "Prepared system mismatch")
        require(all(re.fullmatch("[1-9][0-9]{0,6}|10000000",v) for v in case["contacts"]),
                "Reference contacts must use the committed ordinals")
    reports = {}
    for method in METHODS:
        ranked = {}
        for key, jobs in pool.items():
            c = cases[key]
            ranked[key] = {}
            for seed, poses in jobs.items():
                ranked[key][seed] = out = []
                for p in poses:
                    slot=f"{method}/{key}/{seed}/{p['rank']}"
                    result=scores[slot]
                    pose=dict(p, frame=c["frame"],atoms=c["atoms"], contacts=list(map(str,p["contacts"])))
                    if "failure" in result:
                        pose["alternateFailure"]=result["failure"]
                    else:
                        pose["alternateScore"]=result["score"]
                    out.append(pose)
        rule = dict(method=method,version=d["methods"][method]["settingsSHA256"],units="protocol",
                    order=d["methods"][method]["order"],onFailure="fail-seed")
        reports[method] = audit.panel(dict(ref,rescore=rule),ranked)

    result = reports["minimization"]
    require(result["poolSHA256"]==reports["trajectory"]["poolSHA256"], "Reconstructed pools differ")
    by_case = []
    for base, other in zip(result["cases"],reports["trajectory"]["cases"],strict=True):
        decisions = dict(docking=base["passed"],minimization=base["alternatePass"],trajectory=other["alternatePass"])
        by_case.append((base["family"],decisions))
        base["rankingPass"] = decisions
        for r, t in zip(base["runs"],other["runs"],strict=True):
            require(r["seed"]==t["seed"] and r["passed"]==t["passed"],"Seed mismatch")
            r["rankings"]={}
            for name, run in zip(METHODS,(r,t),strict=True):
                r["rankings"][name]=dict(rank=run.get("rescoredRank"), passed=run.get("rescoredPassed",False),
                    failures=run.get("scoringFailures",[]), tied=run.get("tied",False), selected=run.get("alternate"))
    contrasts=[]
    for candidate, baseline in CONTRASTS:
        # comparison() sorts families and resets seed 43 for each contrast.
        # All three therefore use identical whole-family resampling indices.
        paired=audit.comparison([dict(family=f,passed=row[baseline],alternatePass=row[candidate],runs=[])
                                 for f,row in by_case])
        contrasts.append(dict(candidate=candidate, baseline=baseline,
            primary=d["primary"]==candidate+"-"+baseline,
            **{k:paired[k] for k in ("both","gained","lost","neither","delta","families","familyDelta95")}))
    summary = {method:dict(recovered=r["comparison"]["alternateRecovered"],
                           failedSeeds=r["comparison"]["scoringFailures"],
                           ties=sum(c["outcomes"]["ties"] for c in r["cases"]))
               for method,r in reports.items()}
    result["study"]=dict(receipt=frozen,primary=d["primary"],design=d,summary=summary,
                         contrasts=contrasts, custodyVerified=False, independentValidation=False,
                         scope="Selection of original poses. No coordinates refined. No affinity inference.")
    result["schema"]=SCHEMA
    result["legacyAlternateMethod"]="minimization"
    result["poolMatched"]=True
    # Audit fields refer to the reconstructed pool with evaluator-supplied
    # atom and frame identifiers. Keep its digest separate from the input lock.
    result["evaluatedPoolSHA256"]=result["poolSHA256"]
    result["poolSHA256"]=frozen["poolSHA256"]
    return result


if __name__ == "__main__":
    if len(sys.argv)!=2:
        sys.exit("Usage: python -m benchmarks.ranking_study study.json")
    print(json.dumps(receipt(audit.parse_document(Path(sys.argv[1]).read_bytes())),indent=2,sort_keys=True))
