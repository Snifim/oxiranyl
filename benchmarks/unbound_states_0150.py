"""Opt-in sensitivity analysis. Only the frozen panel and installed 0.150.0 runtime."""
from pathlib import Path
import json
import math
import sys

if not sys.flags.isolated:
    raise RuntimeError("Use isolated Mac interpreter")
sys.path[:0] = [str(Path(sys.executable).resolve().parents[3]/"properties"),
                str(Path("benchmarks").resolve())]
from scipy.spatial import cKDTree

from chemflow import structure_review as sr
from chemflow.mac_study import process
import unbound_0150 as base
from unbound_0150 import check, sha
import unbound_score_0150 as ref
from unbound_states_score_0150 import reference, evaluate

START = "f8cc971a0506822376c05392fbb0e45c0806a04c"
ORIGINAL = Path("benchmarks/unbound-results-0150.json")
SOURCES = [Path("docs/unbound-states-0150.md"), Path("benchmarks/unbound_states_0150.py"),
           Path("benchmarks/unbound_states_score_0150.py"),Path("benchmarks/test_unbound_states_0150.py")]


def linked_groups(rows):
    """A conservative joint-label hypothesis, based entirely on the unbound input."""
    opts, coords, owners, graph = {}, [], [], {}
    for i,(c,r) in enumerate(rows):
        states = sr.alternatives(r)
        if not states:
            continue
        key = sr.label(c,r)
        check(key not in opts, "duplicate residue label")
        opts[key] = {s["state"]:s["occupancy"] for s in states if s["usable"]}
        graph[key] = {key}
        if i and rows[i-1][0].name==c.name:
            prev = sr.label(*rows[i-1])
            if prev in graph:
                graph[key].add(prev)
                graph[prev].add(key)
        for a in r:
            if sr.alt(a) and not a.element.is_hydrogen:
                coords.append(a.pos.tolist())
                owners.append(key)
    if coords:
        for i,j in cKDTree(coords).query_pairs(4.0):
            graph[owners[i]].add(owners[j])
            graph[owners[j]].add(owners[i])
    components = []
    while graph:
        pending, done = {min(graph)}, set()
        while pending:
            key = pending.pop()
            done.add(key)
            pending.update(graph.pop(key)-done)
        keys = sorted(done)
        common = set.intersection(*(set(opts[k]) for k in keys))
        means = {g:math.fsum(opts[k][g] for k in keys)/len(keys) for g in common}
        labels = sorted(common,key=lambda g:(-means[g],g))
        components.append(dict(members=keys, options=labels, means=means,
                               tied=len(labels)>1 and abs(means[labels[0]]-means[labels[1]])<1e-9,
                               unresolved=[k for k in keys if not opts[k]]))
    return components


def choices(groups):
    if not groups:
        return [("original",{})]
    if any(not g["options"] for g in groups):
        return []
    out = []
    for idx, name in enumerate(("highest","runner-up")):
        states = {k:g["options"][min(idx,len(g["options"])-1)] for g in groups for k in g["members"]}
        if not out or states!=out[0][1]:
            out.append((name,states))
    return out


class PeptideHold(ValueError):
    pass


def unchanged(original, reviewed, states):
    """Reconcile atom positions, including environment, before measuring any centers."""
    def snapshot(st, selecting):
        for c in st[0]:
            for r in c:
                for a in r:
                    label = sr.label(c,r)
                    g = sr.alt(a)
                    if selecting and r.het_flag=="A" and g:
                        if states[label]!=g:
                            continue
                        g, occ = "",1.
                    else:
                        occ = a.occ
                    yield (label,r.subchain,r.het_flag,a.name,a.element.name,g,occ,*a.pos.tolist())
    check(list(snapshot(original,True))==list(snapshot(reviewed,False)), "atom replay mismatch")
    rows = sr.proteins(reviewed[0])
    for (c,r),(d,q) in zip(rows,rows[1:]):
        if sr.label(c,r) not in states and sr.label(d,q) not in states:
            continue
        left = [a for a in r if a.name=="C" and sr.valid(a)]
        right = [a for a in q if a.name=="N" and sr.valid(a)]
        if not (c.name==d.name and r.label_seq is not None and q.label_seq==r.label_seq+1
                and len(left)==len(right)==1 and 1.15<left[0].pos.dist(right[0].pos)<1.55):
            raise PeptideHold("uncertain peptide at "+sr.label(c,r)+" / "+sr.label(d,q))


def blockers(atoms, proposal):
    """No use of the worker's shortened label list for identifying waters."""
    found = []
    for a in atoms:
        point = ref.xyz(a)
        check(float(a["occupancy"])>0,"zero occupancy in source")
        distance = math.dist(point,proposal["center"])
        if distance >= 3.25:
            continue
        is_water = (not a["label_seq_id"] and a["group_pdb"]=="HETATM"
                    and a["label_comp_id"] in ("HOH","WAT","DOD") and a["type_symbol"]=="O")
        found.append(dict(id=a["id"],chain=a["auth_asym_id"],number=a["auth_seq_id"],
                          insertion=a.get("pdbx_pdb_ins_code",""),label=a["label_asym_id"],
                          component=a["label_comp_id"],atom=a["label_atom_id"],alt=a["label_alt_id"],
                          occupancy=float(a["occupancy"]),distance=distance,water=is_water))
    size = proposal["side"]<=32
    check(bool(found)==proposal["sourceBlocked"] and size==proposal["boxEligible"] and
          len(proposal["issues"])==int(bool(found))+int(not size),"worker obstruction disagreement")
    waters = [b for b in found if b["water"]]
    kind = ("clear" if not found else "other" if not waters else
            "water" if len(waters)==len(found) else "mixed")
    eligible = size and not proposal["issues"]
    review = (size and kind=="water" and all(not w["alt"] and w["occupancy"]==1 for w in waters)
              and len({(w["label"],w["chain"],w["number"],w["insertion"]) for w in waters})==len(waters))
    return dict(rank=proposal["rank"]+1,center=proposal["center"],side=proposal["side"],
                blockers=found,kind=kind,applicable=eligible,waterReview=review,issues=proposal["issues"])


def variant(raw, chain, original, atoms, name, states):
    outcome = dict(variant=name,states=states,imported=False,proposals=[])
    job = dict(protein="cif",coordinates=raw,modelIndex=0,source=sha(raw.encode()),request=1)
    if states:
        try:
            resolved = process(dict(job,action="study_resolve",states=states,tail=""))
        except ValueError as exc:
            return dict(outcome,hold=str(exc)[:260])
        text = resolved["coordinates"]
        source,recipe = sr.unpack(text,"cif",0)
        check(source==raw and recipe["source"]==job["source"] and recipe["states"]==states and
              recipe["tail"]=="" and "fragmentEnds" not in recipe,"source or state drift")
        reviewed,_ = sr.read(text,"cif",0)
        try:
            unchanged(original,reviewed,states)
        except PeptideHold as exc:
            return dict(outcome,hold=str(exc))
        job["coordinates"] = text
        outcome.update(copySHA256=sha(text.encode()),view=recipe["view"])
        model = process(dict(job,action="study_structure"))
        check(model==resolved["model"],"model replay mismatch")
    else:
        try:
            model = process(dict(job,action="study_structure"))
        except ValueError as exc:
            return dict(outcome,hold=str(exc)[:260])
    check({r[0] for r in model["rows"]}=={chain},"unexpected chain")
    outcome.update(imported=True,model=model["sha256"])
    job["receptorSelection"] = dict(modelSHA256=model["sha256"],roles={chain:"retain"})
    try:
        result = process(dict(job,action="study_cavities"))
    except ValueError as exc:
        return dict(outcome,hold=str(exc)[:260])
    proposals = [blockers(atoms,c) for c in result["candidates"]]
    return dict(outcome, proposals=proposals,clusters=result["clusters"])


def analyze_input(raw,chain):
    st,_ = sr.read(raw,"cif",0)
    groups = linked_groups(sr.proteins(st[0]))
    atoms = ref.atoms(ref.block(raw))
    check(len({a["id"] for a in atoms})==len(atoms),"duplicate original atom ID")
    return dict(groups=groups,variants=[variant(raw,chain,st,atoms,name,states)
                                      for name,states in choices(groups)])


def validate_inputs(plan, old, predictions):
    base.validate(plan)
    base.verify(plan,predictions)
    base.verify_history(True)
    check(sha(base.PLAN.read_bytes())==base.LOCK and
          old["predictionsSHA256"]==sha(base.PRED.read_bytes()), "original lock mismatch")
    for pair,r in zip(plan["pairs"],old["rows"],strict=True):
        for key in ("apo","holo","ccd"):
            check(pair[key]==r[key] and sha(base.path(key,r[key]).read_bytes())==r[key+"SHA256"],
                  "original bytes changed")


def run():
    for p in [*base.METHOD,base.PRED,ORIGINAL]:
        check(p.read_bytes()==base.git("show",START+":"+str(p)),"baseline drift")
    base.frozen(SOURCES)
    plan,old,predictions = [json.loads(p.read_bytes()) for p in (base.PLAN,ORIGINAL,base.PRED)]
    versions = base.runtime(plan)
    validate_inputs(plan,old,predictions)
    rows = []
    for p,frozen in zip(plan["pairs"],predictions["rows"],strict=True):
        raw = base.path("apo",p["apo"]).read_bytes().decode()
        data = analyze_input(raw,p["chain"])
        if data["groups"] and not data["variants"]:
            data["hold"] = "incomplete or incompatible alternate groups"
        if not data["groups"]:
            v = data["variants"][0]
            check(v["imported"]==("failure" not in frozen) and v.get("model")==frozen.get("model")
                  and v.get("hold")==frozen.get("failure")
                  and len(v["proposals"])==len(frozen["candidates"]), "original replay mismatch")
            for site,c in zip(v["proposals"],frozen["candidates"],strict=True):
                check(site["rank"]==c["rank"]+1 and all(site[k]==c[k] for k in ("side","center","issues")),
                      "original proposal drift")
        rows.append(dict(apo=p["apo"],source=frozen["file"],**data))
    before = sha(json.dumps(rows,sort_keys=True,allow_nan=False).encode())
    for pair,r,previous in zip(plan["pairs"],rows,old["rows"],strict=True):
        stats = dict(originallyAssessable=previous["assessable"])
        r["reference"] = stats
        try:
            points = reference(pair,stats)
        except ValueError as exc:
            stats["hold"] = str(exc)
            continue
        if previous["assessable"]:
            check(stats["mappingSHA256"]==previous["mappingSHA256"] and
                  abs(stats["fitRMSD"]-previous["fitRMSD"])<1e-8, "original alignment drift")
        for v in r["variants"]:
            if "hold" not in v:
                v["evaluation"] = evaluate(v["proposals"],points)
    validate_inputs(plan,old,predictions)
    return dict(base=START,versions=versions,baselineSHA256=sha(ORIGINAL.read_bytes()),
                protocol={str(p):sha(p.read_bytes()) for p in SOURCES},beforeScoring=before,rows=rows)


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2,allow_nan=False))
