"""Offline 12-pair development replay. Lock unbound outputs separately before scoring."""
from pathlib import Path
import json
import math
import sys

if not sys.flags.isolated:
    raise RuntimeError("Use the existing isolated Mac runtime")
ROOT = Path(__file__).resolve().parents[1]
PROPS = Path(sys.executable).resolve().parents[3]/"properties"
PACKAGED = "--packaged" in sys.argv
sys.path[:0] = [str(PROPS if PACKAGED else ROOT), str(PROPS), str(ROOT/"benchmarks")]
from unbound_0150 import check, path, sha, validate, PLAN
from chemflow import mac_study, pocket_search, site_inspection

LOCK = Path("benchmarks/nearby-lock-0152.json")
PRED = Path("benchmarks/nearby-predictions-0152.json")
ORIGINAL = Path("benchmarks/unbound-results-0150.json")
FIXED = Path("benchmarks/unbound-states-0150.json")


def read(file):
    return json.loads(file.read_bytes())


def frozen():
    lock = read(LOCK)
    for name, want in lock["files"].items():
        check(sha(Path(name).read_bytes()) == want, "Locked source differs: "+name)
        if name.startswith("chemflow/") and PACKAGED:
            check(sha((PROPS/name).read_bytes()) == want, "Worker module changed")
    for module in (mac_study, pocket_search, site_inspection):
        check(Path(module.__file__).parent == (PROPS if PACKAGED else ROOT)/"chemflow", "Module path")
    import gemmi, numpy, scipy, meeko, rdkit
    versions = [gemmi.__version__, numpy.__version__, scipy.__version__, meeko.__version__, rdkit.__version__]
    check(versions == lock["versions"], "Runtime mismatch")
    plan = read(PLAN)
    validate(plan)
    return list(zip(plan["pairs"], read(ORIGINAL)["rows"], read(FIXED)["rows"], strict=True))


def variant(job, v, chain):
    result = dict(variant=v["variant"], sites=[])
    if v["states"]:
        job = dict(job, coordinates=mac_study.process(dict(job, action="study_resolve",
                   states=v["states"], tail=""))["coordinates"])
        check(sha(job["coordinates"].encode()) == v["copySHA256"], "Copy drift")
    try:
        model = mac_study.process(dict(job, action="study_structure"))
    except ValueError as error:
        check(not v["imported"] and "occupancy" in str(error), "Unexpected import refusal")
        return dict(result, hold="import")
    check(v["imported"] and model["sha256"] == v["model"], "Model drift")
    request = dict(job, action="study_cavities", compareNearby=True,
                   receptorSelection=dict(modelSHA256=model["sha256"], roles={chain:"retain"}))
    try:
        reply = mac_study.process(request)
    except ValueError as error:
        check("hold" in v and model["partialOccupancy"] and "partial protein occupancy" in str(error),
              "Unexpected search refusal")
        return dict(result, hold="occupancy")
    check("hold" not in v and reply["clusters"] == v["clusters"], "Unexpected result")
    comparison = reply["comparison"]
    check(reply["comparisonSHA256"] == site_inspection.seal(comparison), "Extension digest")
    for p, d, extra, old in zip(reply["candidates"], reply["inspection"], comparison["rows"],
                                 v["proposals"], strict=True):
        check(p["rank"]+1 == old["rank"] and all(p[k] == old[k] for k in ("center","side","issues"))
              and d["waterReview"] == old["waterReview"] and d["kind"] == old["kind"]
              and old["applicable"] == (not p["issues"]), "Original peak changed")
        check(extra["identity"] == p["identity"] and extra["rank"] == p["rank"]
              and (extra["status"] != "excluded") == d["waterReview"]
              and sum(extra["counts"].values()) == extra["considered"], "Comparison drift")
        result["sites"].append(dict(rank=old["rank"], center=p["center"], side=p["side"],
            clear=old["applicable"], nearby=extra))
    return dict(result, digest=reply["comparisonSHA256"])


def predict():
    rows = []
    for pair, original, fixed in frozen():
        apo = pair["apo"]
        check(original["apo"] == fixed["apo"] == apo, "Order drift")
        raw = path("apo",apo).read_bytes()
        check(sha(raw) == original["apoSHA256"], "Source drift")
        job = dict(protein="cif", coordinates=raw.decode(), source=sha(raw), modelIndex=0, request=1)
        report = mac_study.process(dict(job, action="study_inspect"))
        check(report["linked"] == fixed["groups"], "Alternate grouping changed")
        copies = [variant(job, v, pair["chain"]) for v in fixed["variants"]]
        rows.append(dict(apo=apo, variants=copies, hold=None if copies else "incompatible alternates"))
    return dict(lock=sha(LOCK.read_bytes()), method=pocket_search.NEARBY, rows=rows)


def metric(points, center, side):
    distance = math.dist(points.mean(axis=0), center)
    margin = float(side/2-abs(points-center).max())
    return dict(distance=distance, margin=margin, contains=margin>=2, success=distance<=6 and margin>=2)


def score_copy(copy, points):
    before, after, shifted = [], [], []
    for p in copy["sites"]:
        rank = p["rank"]
        peak = metric(points, p["center"], p["side"])
        if p["clear"]:
            before.append(dict(rank=rank, **peak))
            after.append(dict(rank=rank, **peak))
        q = p["nearby"]["point"]
        if q:
            check(not p["clear"], "Clear peak cannot have a shift")
            same = metric(points, q["center"], p["side"])
            changed = metric(points, q["center"], q["side"])
            shift = dict(rank=rank, peak=peak, shiftedFixedSide=same,
                         peakNewSide=metric(points, p["center"], q["side"]), shifted=changed)
            shifted.append(shift)
            after.append(dict(rank=rank, **changed))
    def summary(items):
        return dict(first=items[0] if items else None, anySuccess=any(x["success"] for x in items))
    return dict(variant=copy["variant"], count=len(copy["sites"]), before=summary(before),
                after=summary(after), shifts=shifted)


def score():
    import unbound_states_score_0150 as scoring
    locked = read(PRED)
    check(locked == predict(), "Unbound prediction replay differs")
    rows = []
    for (pair, old, fixed), pred in zip(frozen(), locked["rows"], strict=True):
        for key in ("apo","holo","ccd"):
            check(pair[key] == old[key] and sha(path(key,pair[key]).read_bytes()) == old[key+"SHA256"],
                  "Reference source changed")
        stats = dict(originallyAssessable=old["assessable"])
        try:
            points = scoring.reference(pair,stats)
        except ValueError as exc:
            check(fixed["reference"].get("hold") == str(exc), "Reference refusal differs")
            points = None
        else:
            prior = fixed["reference"]
            check("hold" not in prior and stats["mappingSHA256"] == prior["mappingSHA256"]
                  and abs(stats["fitRMSD"]-prior["fitRMSD"]) < 1.e-8
                  and abs(stats["localRMS"]-prior["localRMS"]) < 1.e-8, "Reference drift")
        row = dict(apo=pred["apo"], reference=points is not None, variants=[])
        if pred["hold"]:
            row["hold"] = pred["hold"]
        for v in pred["variants"]:
            if v.get("hold") or points is None:
                row["variants"].append(dict(variant=v["variant"], hold=v.get("hold","no reference")))
            else:
                row["variants"].append(score_copy(v, points))
        rows.append(row)
    primary = [r["variants"][0] for r in rows if r["variants"] and "before" in r["variants"][0]]
    def hit(v,k):
        return bool(v[k]["first"] and v[k]["first"]["success"])
    return dict(attempts=len(rows), references=sum(r["reference"] for r in rows), paired=len(primary),
                first={k:sum(hit(v,k) for v in primary) for k in ("before","after")},
                anyRank={k:sum(v[k]["anySuccess"] for v in primary) for k in ("before","after")},
                gains=sum(hit(v,"after") and not hit(v,"before") for v in primary),
                losses=sum(hit(v,"before") and not hit(v,"after") for v in primary),
                predictions=sha(PRED.read_bytes()), rows=rows)


if __name__ == "__main__":
    cmd = sys.argv[1]
    check(cmd in ("predict","score"), "Choose predict or score")
    print(json.dumps(predict() if cmd == "predict" else score(), allow_nan=False, sort_keys=True, indent=2))
