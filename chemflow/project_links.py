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


def immutable_batch(d):
    from .projects import encode
    # A later analysis or a resumed leg may change the revision and row summaries.
    return encode([d[k] for k in ("key", "createdUTC", "originalBuild", "plan")] +
                  [d["source"]["preparationRecord"], d["source"]["dockingSeed"]])


def check_preparation(c, model, version, original="0.0.0"):
    """Check reported metadata. The full parameter package is not in the index."""
    required = any(tuple(map(int,s.split("."))) >= (0,95,0) for s in (version,original))
    if required or c.get("histidines") is not None:
        expected = {str(r[1]) for r,n in zip(model["rows"],model["labels"],strict=True) if n[0]=="HIS"}
        states = c.get("histidines")
        check(type(states) is dict and set(states)==expected and
              all(x in ("HIE","HID","HIP") for x in states.values()),
              "Histidines do not match the archived receptor.")
    for k, pattern in (("field",r"ff14SB [+] GAFF2 / AM1-BCC"),("runtime","[0-9a-f]{64}"),
                       ("ambertools",r"24[.]8"),("rdkit",r"[0-9]{4}[.][0-9]+[.][0-9]+")):
        if required or c.get(k) is not None:
            check(type(c.get(k)) is str and re.fullmatch(pattern,c[k]),
                  "Missing or unsupported preparation metadata.")
    terms = c.get("terms")
    if required or terms is not None:
        check(type(terms) is str and terms.strip() and "ATTN" not in terms.upper()
              and "NEED REVISION" not in terms.upper(), "Unresolved preparation terms.")
    if required or c.get("warnings") is not None or c.get("notes") is not None:
        check(type(c.get("warnings")) is int and isinstance(c.get("notes"),list)
              and all(isinstance(note,str) and (not required or note.strip()) for note in c["notes"])
              and len(c["notes"]) == c["warnings"], "Inconsistent preparation warnings.")


def evidence(d, raw):
    from .mac_study import restore
    return verify_evidence(d, lambda: restore(raw))


def verify_evidence(d, load_archive):
    from .projects import by_id, encode
    recheck = d["schema"] == "oxiranyl-study-evidence/2"
    check(len(encode(d).encode()) <= (1_200_000 if recheck else 256000)
          and (recheck or d["schema"] == "oxiranyl-study-evidence/1")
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
    a = load_archive()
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
          and type(d["source"]["dockingSeed"]) is int and d["source"]["dockingSeed"] == attempts[0]["seed"] and attempts[0]["seed"] > 0
          and d["source"]["model"] == p["model"] == "docking"
          and all(encode(c[k]) == encode(p[k]) for k in ("run","rank","formula","preparation"))
          and re.fullmatch("[0-9a-f]{64}", c["preparation"]), "Archive, pose, seed, atom map or preparation mismatch.")
    n = d["reportedComplete"]
    check(all(type(d[k]) is int for k in ("reportedComplete","scheduled","observedRuns"))
          and 1 <= n == d["observedRuns"] <= d["scheduled"] == len(d["rows"]) <= 8
          and d["issues"] == [] and type(p["replicates"]) is int and 1 <= p["replicates"] <= 4
          and 1 <= len(p["temperatures"]) <= 2 and len(set(p["temperatures"])) == len(p["temperatures"]),
          "Batch schedule is inconsistent or empty.")
    from .dynamics.solvent_runs import plan_for
    check(encode(plan_for(p)) == encode(p), "Invalid simulation schedule or mass settings.")
    check(type(d["step"]) is int and 0 <= d["step"] < 2*p["equil"] + p["steps"]
          and (n < d["scheduled"] or d["step"] == 0), "Invalid batch progress.")
    check(d["source"]["link"] in ("Matched", "Matched original archive, pose and preparation",
                                  "Matched archive and pose · preparation ID recorded"),
          "Unrecognized docking link.")
    check(set(c) <= set(expected) | {"preparation","histidines","pose","field","terms","warnings",
                                     "notes","runtime","ambertools","rdkit"}, "Unknown preparation fields.")
    check_preparation(c,a["model"],d["analysisVersion"],d["originalBuild"])
    schedule = [(t,p["seed"]+i) for t in p["temperatures"] for i in range(p["replicates"])]
    check(encode(schedule) == encode([(row["temperature"],row["seed"]) for row in d["rows"]]), "Wrong run order.")
    statuses, details = [], []
    for i, row in enumerate(d["rows"]):
        status = "Pending"
        if i < n:
            extra = {"screenRecord","recordSHA256"} if recheck else set()
            check(set(row) == {"temperature","seed","status","observed","diagnostics"} | extra
                  and set(row["observed"]) == {"temperature","seed","samples"} | ({"late"} if recheck else set()),
                  "Invalid run fields.")
            obs = {k:row["observed"][k] for k in ("temperature","seed","samples")}
            check(encode(obs) == encode(dict(temperature=schedule[i][0],seed=schedule[i][1],samples=p["intervals"]+1)),
                  "Mismatched run or sample count.")
            if recheck:
                from .project_diagnostics import verify
                details.append(verify(d,row,i))
                statuses.append(details[-1]["status"])
                continue
            diag = row.get("diagnostics")
            check(diag is None or type(diag) is dict, "Malformed diagnostics.")
            diag = diag or {}
            check(set(diag) <= {"flags","tailSamples","tailMeanK","tailMeanBar","densityChangePct",
                               "offsetK","halfChangeK"}, "Unknown diagnostics.")
            flags = diag.get("flags")
            valid = diag.get("tailSamples") == 5 and isinstance(flags, list) and all(
                type(x) is str and x for x in flags) and all(type(diag.get(k)) in (int,float)
                for k in ("tailMeanK","tailMeanBar","densityChangePct","offsetK","halfChangeK"))
            if diag:
                from .dynamics.solvent_metrics import diagnostic_flags
                tail = diag.get("tailSamples")
                check(type(tail) is int and 0 <= tail <= 5 and (valid or
                      (tail < 5 and all(diag.get(k) is None for k in
                      ("tailMeanK","tailMeanBar","densityChangePct")) and
                      all(type(diag.get(k)) in (int,float) for k in ("offsetK","halfChangeK")) and
                      isinstance(flags,list) and all(type(x) is str and x for x in flags))),
                      "Inconsistent late NPT diagnostics.")
                required = diagnostic_flags(p, diag["offsetK"], diag.get("densityChangePct"), tail)
                check(set(required).issubset(flags), "Missing required equilibration flags.")
            status = "Incomplete diagnostics" if not valid else ("Review flags" if flags else "Recorded")
        else:
            check(set(row) == {"temperature","seed","status"}, "A pending run cannot contain observations.")
            if recheck:
                details.append(dict(row))
        check(status == row["status"], "Diagnostics do not support the displayed status.")
        statuses.append(status)
    result = dict(archive=c["archive"], pose=c["pose"], run=c["run"], rank=c["rank"], key=d["key"],
                  revision=d["viewRevision"], preparation=c["preparation"], complete=n, statuses=statuses)
    if recheck:
        result["runs"] = details
    return result
