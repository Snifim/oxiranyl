"""Post hoc read-only diagnostics for the frozen comparison. No alternative scoring."""
from collections import Counter
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path("benchmarks").resolve()))
import unbound_0150 as pilot
from unbound_0150 import check, path, sha

RESULTS = Path("benchmarks/unbound-results-0150.json")


def inventory(st):
    ca = {}
    counts = Counter()
    nonstandard = Counter()
    for c in st[0]:
        for r in c:
            if r.label_seq is None:
                continue
            name = gemmi.find_tabulated_residue(r.name).one_letter_code
            if not name.isupper():
                nonstandard[r.name] += 1
            names = Counter(a.name for a in r if not a.element.is_hydrogen)
            if r.het_flag == "A":
                counts["missingBackbone"] += any(not names[k] for k in ("N","CA","C","O"))
                counts["multipleBackbone"] += any(names[k]>1 for k in ("N","CA","C","O"))
                counts["zeroOccupancy"] += sum(a.occ<=0 for a in r if not a.element.is_hydrogen)
            for a in r:
                if a.name=="CA" and a.occ>0:
                    ca.setdefault(r.label_seq,[]).append(a.pos)
    counts["multipleCA"] = sum(len(v)>1 for v in ca.values())
    return ca, dict(counts,modified=dict(nonstandard))


def crosscheck(pair, pred, result, st, ca):
    # Reconstruct coordinates through Gemmi's structure view and its superposition routine.
    keys = sorted(ca["apo"].keys() & ca["holo"].keys())
    check(len(keys)==result["correspondences"] and all(len(v)==1 for m in ca.values()
          for v in m.values()), "ambiguous crosscheck coverage")
    transform = gemmi.superpose_positions(*[[ca[k][i][0] for i in keys] for k in ("apo","holo")])
    ligand = [transform.transform.apply(a.pos).tolist() for c in st["holo"][0] for r in c
              if r.name==pair["ccd"] for a in r if not a.element.is_hydrogen]
    check(len(ligand)==pair["heavy"], "crosscheck ligand")
    center = [math.fsum(x)/len(x) for x in zip(*ligand,strict=True)]
    bounds = [abs(transform.rmsd-result["fitRMSD"]),
              abs(math.dist(center,pred["baseline"])-result["baseline"])]
    sites = []
    for i,p in enumerate(pred["candidates"],1):
        distance = math.dist(center,p["center"])
        nearby = [r for c in st["apo"][0] for r in c for a in r if not a.element.is_hydrogen
                  and math.dist(p["center"],a.pos.tolist()) < 3.25]
        check(p["sourceBlocked"] == bool(nearby), "obstruction mismatch")
        inside = all(abs(pt[j]-p["center"][j])+2<=p["side"]/2 for j in range(3) for pt in ligand)
        sites.append(dict(rank=i,distance=distance,waters=sum(r.is_water() for r in nearby),
                          other=sum(not r.is_water() for r in nearby),contains=inside))
    chosen = dict(first=sites[0] if sites else None,
                  nearest=min(sites,key=lambda x:x["distance"],default=None),
                  applicable=next((s for s,p in zip(sites,pred["candidates"],strict=True)
                                   if not s["waters"] and not s["other"] and p["side"]<=32),None))
    for key,site in chosen.items():
        if site is None:
            check(result[key] is None,"unexpected rank")
        else:
            check(site["rank"]==result[key]["rank"] and site["contains"]==result[key]["contains"],
                  "rank or containment disagreement")
            bounds.append(abs(site["distance"]-result[key]["distance"]))
    check(max(bounds)<1e-6, "fit disagreement")
    return dict(maxAbsDifference=max(bounds),sites=sites)


def audit():
    plan = json.loads(pilot.PLAN.read_bytes())
    predictions = json.loads(pilot.PRED.read_bytes())
    results = json.loads(RESULTS.read_bytes())
    check(sha(pilot.PLAN.read_bytes())==pilot.LOCK and
          sha(pilot.PRED.read_bytes())==results["predictionsSHA256"], "input drift")
    pilot.verify(plan,predictions)
    pilot.verify_history(True)
    check(results==report(plan,predictions,sha(pilot.PRED.read_bytes())), "report drift")
    diagnostics = []
    for pair,pred,row in zip(plan["pairs"],predictions["rows"],results["rows"],strict=True):
        st,ca = {},{}
        data = {"apo":pair["apo"]}
        for key in ("apo","holo","ccd"):
            p = path(key,pair[key])
            check(sha(p.read_bytes())==row[key+"SHA256"], "changed file")
            if key!="ccd":
                st[key] = gemmi.read_structure(str(p))
                ca[key],data[key+"Inventory"] = inventory(st[key])
        text = path("apo",pair["apo"]).read_text()
        try:
            info = process(dict(action="study_inspect",protein="cif",coordinates=text,
                                modelIndex=0,request=1,source=pred["file"]))
            data.update(issues=len(info["issues"]),alternateGroups=len(info["groups"]),
                        withoutUsableState=sum(not any(s["usable"] for s in r["options"])
                                               for r in info["groups"]),
                        missingOXT=any("OXT absent" in i["detail"] for i in info["issues"]),
                        sequenceContinues=any("past observed end" in i["detail"] for i in info["issues"]))
        except Exception as e:
            data["inspectorFailure"] = pilot.err(e)
        if row["assessable"]:
            data.update(crosscheck(pair,pred,row,st,ca))
        diagnostics.append(data)
    return dict(resultsSHA256=sha(RESULTS.read_bytes()),rows=diagnostics)


if __name__=="__main__":
    pilot.runtime(json.loads(pilot.PLAN.read_bytes()))
    import gemmi
    from chemflow.mac_study import process
    from unbound_score_0150 import report
    print(json.dumps(audit(), indent=2, sort_keys=True, allow_nan=False))
