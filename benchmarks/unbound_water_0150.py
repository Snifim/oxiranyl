"""Post hoc context for the locked sensitivity report. Distances cannot authorize removal."""
from pathlib import Path
from collections import defaultdict
import json
import math
import sys

sys.path.insert(0,str(Path("benchmarks").resolve()))
from unbound_states_0150 import ORIGINAL, base, check, sha, validate_inputs
import gemmi

REPORT = Path("benchmarks/unbound-states-0150.json")
EXPECTED = "cc95b24fbfa7b159476c126e29e3b04d2e751c51557e9b77264f75df8822292a"


def summary(rows):
    counts = defaultdict(int)
    for row in rows:
        variants = row["variants"]
        counts["pairs"] += 1
        counts["withCopy"] += any(v["states"] and v["imported"] for v in variants)
        counts["imported"] += any(v["imported"] for v in variants)
        counts["searched"] += any("clusters" in v for v in variants)
        counts["withRegions"] += any(v["proposals"] for v in variants)
        counts["reference"] += "hold" not in row["reference"]
        counts["paired"] += any(v.get("evaluation",{}).get("first") is not None for v in variants)
        counts["withApplicable"] += any(s["applicable"] for v in variants for s in v["proposals"])
        counts["firstHit"] += any((v.get("evaluation",{}).get("first") or {}).get("hit",False)
                                  for v in variants)
        counts["anyRankHit"] += any(v.get("evaluation",{}).get("withinSix") for v in variants)
        for k in ("applicable","waterReview"):
            hits = [s for v in variants for s in v["proposals"]
                    if s[k] and s["rank"] in v.get("evaluation",{}).get("withinSix",[])]
            counts[k+"Hit"] += bool(hits)
        for k in ("firstApplicable","firstWaterReview"):
            counts[k+"Box"] += any(t and t["hit"] and t["contains"]
                                   for v in variants if (t:=v.get("evaluation",{}).get(k)))
    return dict(counts)


def anchors(st, masked):
    sites = defaultdict(list)
    for c in st[0]:
        for r in c:
            if r.label_seq is None:
                continue
            for a in r:
                if a.name=="CA":
                    sites[r.label_seq].append(a)
    return {i:atoms[0].pos for i,atoms in sites.items() if len(atoms)==1 and atoms[0].occ>0
            and (not masked or (not atoms[0].altloc.strip("\x00 ") and atoms[0].occ==1))}


def water_atoms(st):
    return [(c,r,a) for c in st[0] for r in c for a in r if r.is_water()
            and a.element.name=="O" and a.occ==1 and not a.altloc.strip("\x00 ")]


def describe(hit, center, apo_water, bound_water, ligand):
    c,r,a = apo_water
    pos = a.pos.tolist()
    check(a.serial==int(hit["id"]) and c.name==hit["chain"] and str(r.seqid.num)==hit["number"]
          and r.seqid.icode.strip()==hit["insertion"] and r.name==hit["component"]
          and a.name==hit["atom"] and r.subchain==hit["label"],"unbound identity")
    check(abs(math.dist(center,pos)-hit["distance"])<1e-7,"unbound distance")
    nearest = min(ligand,key=lambda x:math.dist(pos,x[1]))
    w = min(bound_water,key=lambda x:math.dist(pos,x[1]),default=None)
    return dict(water=f"{c.name}:{r.seqid}",toCenter=hit["distance"],ligandAtom=nearest[0],
                toLigand=math.dist(pos,nearest[1]),nearestBoundWater=w[0] if w else None,
                toBoundWater=math.dist(pos,w[1]) if w else None)


def check_reference(pair, row, apo):
    bound = gemmi.read_structure(str(base.path("holo",pair["holo"])))
    evidence = row["reference"]
    source,dest = [anchors(st,not evidence["originallyAssessable"]) for st in (bound,apo)]
    ids = sorted(source.keys() & dest.keys())
    check(sha(str(ids).encode())==evidence["mappingSHA256"],"different fit residues")
    fit = gemmi.superpose_positions([dest[i] for i in ids],[source[i] for i in ids])
    check(abs(fit.rmsd-evidence["fitRMSD"])<1e-6,"different global fit")
    def moved(a):
        return fit.transform.apply(a.pos).tolist()
    ligand = [(a.name,moved(a)) for c in bound[0] for r in c if r.name==pair["ccd"]
              for a in r if not a.element.is_hydrogen]
    check(len(ligand)==pair["heavy"],"ligand count")
    center = [math.fsum(axis)/len(axis) for axis in zip(*(p for _,p in ligand),strict=True)]
    waters = [(f"{c.name}:{r.seqid}",moved(a)) for c,r,a in water_atoms(bound)]
    original = {a.serial:(c,r,a) for c,r,a in water_atoms(apo)}
    details = []
    for v in row["variants"]:
        if "hold" in v:
            check("evaluation" not in v,"held evaluation")
            continue
        found = []
        for s in v["proposals"]:
            err = math.dist(center,s["center"])
            if err<=6:
                found.append(s["rank"])
                inside = all(abs(p[i]-s["center"][i])+2<=s["side"]/2
                             for _,p in ligand for i in range(3))
                details.append(dict(variant=v["variant"],rank=s["rank"],side=s["side"],
                                    centerError=err,contains=inside,applicable=s["applicable"],
                                    waterReview=s["waterReview"],
                                    distances=[describe(b,s["center"],original[int(b["id"])],waters,ligand)
                                               for b in s["blockers"] if s["waterReview"]]))
        check(found==v["evaluation"]["withinSix"],"different hit ranks")
    return details


def audit():
    check(sha(REPORT.read_bytes())==EXPECTED,"changed result")
    data = json.loads(REPORT.read_bytes())
    plan,old,pred = [json.loads(p.read_bytes()) for p in (base.PLAN,ORIGINAL,base.PRED)]
    check(sha(ORIGINAL.read_bytes())==data["baselineSHA256"],"changed primary report")
    for key,digest in data["protocol"].items():
        check(sha(Path(key).read_bytes())==digest,"method drift")
    base.runtime(plan)
    validate_inputs(plan,old,pred)
    strict = pred["rows"]
    check([r["apo"] for r in strict]==[r["apo"] for r in data["rows"]],"panel alignment")
    original = dict(imported=sum("model" in r for r in strict),
                    searched=sum("clusters" in r for r in strict),
                    withRegions=sum(bool(r["candidates"]) for r in strict),
                    withApplicable=sum(any(not c["issues"] for c in r["candidates"]) for r in strict),
                    reference=sum(r["assessable"] for r in old["rows"]),
                    paired=sum(bool(r.get("first")) for r in old["rows"]),
                    firstHit=old["counts"]["firstHit"]["success"],
                    anyRankHit=old["counts"]["anyHit"]["success"])
    check(all(not r["applicableHit"] and (not r["anyHit"] or r["nearest"]["blocked"])
              for r in old["rows"] if r["assessable"]), "unexpected primary hit")
    output = []
    for pair,row in zip(plan["pairs"],data["rows"],strict=True):
        check(row["apo"]==pair["apo"],"reordered entry")
        apo = gemmi.read_structure(str(base.path("apo",pair["apo"])))
        partial = [(c,r,a) for c in apo[0] for r in c if r.het_flag=="A"
                   for a in r if not a.element.is_hydrogen and not a.altloc.strip("\x00 ")
                   and 0<a.occ<.9999]
        item = dict(apo=pair["apo"],unlabeledFractionalAtoms=len(partial),
                    fractionalResidues=sorted({f"{c.name}:{r.seqid} {r.name}" for c,r,_ in partial}))
        item["reference"] = row["reference"].get("hold","supported")
        item["search"] = ("regions" if any(v["proposals"] for v in row["variants"]) else
                          "empty" if any("clusters" in v for v in row["variants"]) else
                          "held" if any(v["imported"] for v in row["variants"]) else "no import")
        if item["reference"]=="supported" and item["search"]=="regions":
            item["hits"] = check_reference(pair,row,apo)
            item["comparison"] = "nearby" if item["hits"] else "miss"
        else:
            item["comparison"] = "unevaluated"
        output.append(item)
    return dict(sourceSHA256=EXPECTED,original=original,counts=summary(data["rows"]),rows=output)


if __name__=="__main__":
    print(json.dumps(audit(),sort_keys=True,indent=2,allow_nan=False))
