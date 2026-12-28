"""Recheck project bindings without changing signed or hashed study bytes."""
from pathlib import Path
import re

from .project_assays import check


def matches(s, spec):
    from .projects import digest
    b = s["binding"]
    suffix = Path(spec["filename"]).suffix
    key = digest(spec["text"])
    if suffix == ".smi":
        return key == s["original"] and spec["record"] == b["record"] == 0
    return key == b["sourceSHA256"] and spec["record"] == b["record"] and suffix == b["suffix"]


def origin(p, s):
    return dict(project=p["id"], rev=p["rev"], state=s["id"], original=s["original"], binding=s["binding"])


def destination(p, spec, request):
    choices = [s for s in p["states"] if matches(s, spec)]
    if request is not None:
        check(isinstance(request, dict), "Missing source binding.")
        choices = [s for s in choices if origin(p, s) == request]
        check(len(choices) == 1, "Source or project changed. Reopen the record or attach the saved archive separately.")
    check(len(choices) <= 1, "Several states match. Select a matching state and use Attach to selected state.")
    return choices[0]["id"] if choices else None


PROTOCOL_SHA256 = "bc1dba92540191b33668587444df5f18792571cf6aa94b4d95a5b9004b7af6fa"


def evidence(d, raw):
    from .projects import by_id, encode
    from .mac_study import restore
    check(len(encode(d).encode()) <= 256000 and d["schema"] == "oxiranyl-study-evidence/1"
          and d["scientificValidation"] == "Unassessed" and d["source"]["matched"] is True
          and re.fullmatch(r"[0-9]{8}-[0-9]{6}-[a-f0-9]{10}", d["key"])
          and re.fullmatch("[0-9a-f]{64}", d["viewRevision"]), "Use a saved, matched docking batch.")
    fields = ("schema protocol key createdUTC originalBuild analysisVersion viewRevision plan step source "
              "scheduled reportedComplete observedRuns issues rows scientificValidation scope")
    check(set(d) == set(fields.split()) and d["protocol"]["revision"] == 2
          and set(d["protocol"]) == {"revision","sha256"}
          and d["protocol"]["sha256"] == PROTOCOL_SHA256
          and all(re.fullmatch(r"[0-9]+[.][0-9]+[.][0-9]+", d[k]) for k in ("originalBuild","analysisVersion"))
          and isinstance(d["createdUTC"],str) and d["createdUTC"]
          and set(d["source"]) == {"model","preparationRecord","matched","dockingSeed","link"},
          "Incomplete batch provenance.")
    a = restore(raw)
    r = a["review"]
    c = d["source"]["preparationRecord"]
    p = d["plan"]
    pose = by_id(a["poses"], c["pose"])
    expected = dict(archive=a["archiveSHA256"], output=a["outputSHA256"], ligand=r["ligandSHA256"],
                    receptor=r["receptorSHA256"], model=r["modelSHA256"], graphToPose=r["topology"]["graphToPose"],
                    formula=r["formula"], charge=r["charge"], excluded=r["excluded"], smiles=r["smiles"],
                    run=pose["run"], rank=pose["rank"], score=pose["score"])
    attempts = [x for x in a["attempts"] if x["run"] == pose["run"]]
    check(all(encode(c[k]) == encode(v) for k,v in expected.items())
          and len(attempts) == 1 and attempts[0]["status"] == "complete"
          and d["source"]["dockingSeed"] == attempts[0]["seed"] and attempts[0]["seed"] > 0
          and d["source"]["model"] == p["model"] == "docking"
          and all(c[k] == p[k] for k in ("run","rank","formula","preparation"))
          and re.fullmatch("[0-9a-f]{64}", c["preparation"]), "Archive, pose, seed, atom map or preparation mismatch.")
    n = d["reportedComplete"]
    check(type(n) is int and 1 <= n == d["observedRuns"] <= d["scheduled"] == len(d["rows"]) <= 8
          and d["issues"] == [] and type(p["replicates"]) is int and 1 <= p["replicates"] <= 4
          and 1 <= len(p["temperatures"]) <= 2 and len(set(p["temperatures"])) == len(p["temperatures"]),
          "Batch schedule is inconsistent or empty.")
    from .dynamics.solvent_runs import plan_for
    check(encode(plan_for(p)) == encode(p), "Invalid simulation schedule or mass settings.")
    check(set(c) <= set(expected) | {"preparation","histidines","pose","field","terms","warnings",
                                     "notes","runtime","ambertools","rdkit"}, "Unknown preparation fields.")
    schedule = [(t,p["seed"]+i) for t in p["temperatures"] for i in range(p["replicates"])]
    check(schedule == [(row["temperature"],row["seed"]) for row in d["rows"]], "Wrong run order.")
    statuses = []
    for i, row in enumerate(d["rows"]):
        status = "Pending"
        if i < n:
            check(set(row) == {"temperature","seed","status","observed","diagnostics"}
                  and set(row["observed"]) == {"temperature","seed","samples"}, "Invalid run fields.")
            obs = row["observed"]
            check((obs["temperature"], obs["seed"]) == schedule[i] and obs["samples"] == p["intervals"]+1,
                  "Mismatched run or sample count.")
            diag = row.get("diagnostics") or {}
            check(set(diag) <= {"flags","tailSamples","tailMeanK","tailMeanBar","densityChangePct",
                               "offsetK","halfChangeK"}, "Unknown diagnostics.")
            flags = diag.get("flags")
            valid = diag.get("tailSamples") == 5 and isinstance(flags, list) and all(
                type(x) is str and x for x in flags) and all(type(diag.get(k)) in (int,float)
                for k in ("tailMeanK","tailMeanBar","densityChangePct","offsetK","halfChangeK"))
            status = "Incomplete diagnostics" if not valid else ("Review flags" if flags else "Recorded")
        else:
            check(set(row) == {"temperature","seed","status"}, "A pending run cannot contain observations.")
        check(status == row["status"], "Diagnostics do not support the displayed status.")
        statuses.append(status)
    return dict(archive=c["archive"], pose=c["pose"], run=c["run"], rank=c["rank"], key=d["key"],
                revision=d["viewRevision"], preparation=c["preparation"], complete=n, statuses=statuses)
