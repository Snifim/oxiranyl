"""Rebuild only with local academic authorization. All row data and weights stay offline."""
import argparse
import base64
from collections import Counter, defaultdict
from hashlib import sha256
import gzip
import json
import math
from pathlib import Path

import numpy as np
import scipy
import sklearn
from rdkit import Chem, DataStructs, rdBase
from chemflow.bbb_research import family
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold

from benchmarks import bbb_fit as fit, bbb_sources as src, bbb_reporting as reporting
from chemflow import bbb_features as ft, bbb_research as research, benchmark_bbb as legacy, bbb_panel
from chemflow.custom import check

PLAN = "2a85dbf4cf00123b083af1cea81696b1e6ec98d8027143a86e1867521e5ed2b6"
PINS = "c2dc3ad988a8920d9f3989f551abc565850159da1aad007946c031023025b021"


def packed(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def pinned(path, digest):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == digest, "Wrong input digest for " + path.name)
    return raw


def atlas(folder, pins, table):
    pin = pins["tables"][table]
    d = json.loads(pinned(folder/(table+".json"), pin["sha256"]))
    meta, rows = d["metadata"], d["compounds"]
    quant = table == "quantitative"
    check(len(rows) == meta["total_compounds"] == pin["rows"] and meta["quantitative_data"] is quant,
          "Atlas schema changed.")
    seen = Counter()
    for key, row in rows.items():
        check(key == row["compound_id"] and row["bbb_status"] == row["original_classification"]
              and row["bbb_status"] in ("BBB+", "BBB-"), "Atlas identity or class mismatch.")
        y = int(row["bbb_status"] == "BBB+")
        seen[y] += 1
        yield key, row, y
    check([seen[0], seen[1]] == [meta["bbb_negative_count"], meta["bbb_positive_count"]], "Class counts")


def skeleton(s):
    mol = Chem.MolFromSmiles(s)
    Chem.RemoveStereochemistry(mol)
    for atom in mol.GetAtoms():
        atom.SetIsAromatic(False)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(True)
    for bond in mol.GetBonds():
        bond.SetIsAromatic(False)
        bond.SetBondType(Chem.BondType.SINGLE)
    return "s:"+Chem.MolToSmiles(mol, isomericSmiles=False)


def components(keys):
    """Transitive grouping. A family can connect different scaffold strings."""
    parents = {}
    def root(x):
        parents.setdefault(x, x)
        while parents[x] != x:
            parents[x] = parents[parents[x]]
            x = parents[x]
        return x
    for row in keys:
        for key in row[1:]:
            parents[root(key)] = root(row[0])
    return [root(row[0]) for row in keys]


def curate(data, old, folder, pins):
    martins, _ = legacy.read_table(old/"bbb_martins.tab", True)
    b3db, _ = legacy.read_table(old/"B3DB.tsv", False)
    reserved = legacy.filtered(b3db, Counter(), set(martins), {r[0][3] for r in martins.values()})
    check(len(reserved) == 1424, "Original comparison changed")
    protected = {r[3] for r in reserved}
    prior = {sha256(k.encode()).hexdigest() for k in set(martins) | set(b3db)}
    previous = defaultdict(set)
    for source in (martins,b3db):
        for k, entries in source.items():
            previous[sha256(k.encode()).hexdigest()].update(e[2] for e in entries)
    # Descriptive audit added after freezing the results. No change to eligibility.
    excluded_labels = defaultdict(set)
    rows = list(data["tasks"]["bbb"])
    audit, local, parents = Counter(), {}, set()
    for key, row, y in atlas(folder, pins, "qualitative"):
        reason = "eligible"
        try:
            s = src.accepted(row["smiles"])
            check(src.accepted(row["canonical_smiles"]) == s, "Identity disagreement")
            p, g = ft.identity(Chem.MolFromSmiles(s))
            if p in prior:
                excluded_labels[p].add(y)
                reason = "priorParent"
            elif g in protected:
                reason = "comparisonScaffold"
            else:
                rows.append([s, y, p, g, "Atlas", key])
            parents.add(p)
        except (ValueError, RuntimeError):
            reason = "unsupportedOrUnresolved"
        audit[reason] += 1
        local[key] = reason
    quant = Counter()
    for key, row, y in atlas(folder, pins, "quantitative"):
        value = row["logbb_value"]
        if type(value) not in (int, float) or not math.isfinite(value) or int(value > -1) != y:
            quant["definitionMismatch"] += 1
            continue
        try:
            s = src.accepted(row["smiles"])
            p, _ = ft.identity(Chem.MolFromSmiles(s))
            quant["sharedParent" if p in parents else "otherParent"] += 1
        except (ValueError, RuntimeError):
            quant["unsupportedOrUnresolved"] += 1
    keys, training, targets = [], [], defaultdict(set)
    rejected = Counter()
    def add(s, p, g):
        t, h = family(s)
        keys.append(("p:"+p, "p:"+t, "g:"+g, "g:"+h, skeleton(s)))
        return t
    data["unresolved"] = set()
    for s, _, _ in data["comparison"]:
        p, g = ft.identity(Chem.MolFromSmiles(s))
        try:
            add(s,p,g)
        except (ValueError, RuntimeError):
            data["unresolved"].add(s)
            keys.append(("p:"+p,"g:"+g,skeleton(s)))
    n = len(keys)
    check(n == 867, "Archived cohort changed.")
    reasons = []
    for r in rows:
        try:
            t = add(r[0],r[2],r[3])
        except (ValueError, RuntimeError):
            rejected["tautomerFailure"] += 1
            reasons.append([r, "tautomerFailure"])
            continue
        training.append((r, t))
        targets[t].add(r[1])
    groups = components(keys)
    blocked = set(groups[:n])
    result, seen = [], set()
    for (r,t), group in zip(training, groups[n:], strict=True):
        if group in blocked:
            reason = "linkedComparison"
        elif len(targets[t]) > 1:
            reason = "conflict"
        elif r[0] in seen:
            reason = "duplicate"
        else:
            try:
                research.encode(r[0])
            except (ValueError, RuntimeError):
                reason = "featureQC"
            else:
                seen.add(r[0])
                result.append((r,group))
                continue
        rejected[reason] += 1
        reasons.append([r,reason])
    check(len(result)+sum(rejected.values()) == len(rows), "Curation reconciliation")
    disagreement = {p for p, labels in excluded_labels.items() if len(previous[p] | labels)>1}
    shared = dict(parents=len(excluded_labels), discordant=len(disagreement),
                  discordantRetained=len({r[2] for r,_ in result} & disagreement))
    data["ledger"]["atlas"] = local
    data["ledger"]["excluded091"] = reasons
    return result, dict(legacyEligible=len(data["tasks"]["bbb"]), binary=dict(audit), logBB=dict(quant),
                        priorOverlap=shared,
                        filtered=dict(rejected), retained=len(result), unresolvedComparison=len(data["unresolved"]),
                        newParents=len({r[2] for r,_ in result if r[4]=="Atlas"}))


def train(records):
    rows, groups = zip(*records)
    features = [research.encode(r[0]) for r in rows]
    x = np.array([list(fp)+v for fp,v in features], dtype=float)
    scale = np.ones(x.shape[1])
    scale[-10:] = [400,4,90,3,6,6,2,1,3,30]
    y = np.array([r[1] for r in rows])
    g = np.array(groups)
    def splits(index,n):
        for a,b in StratifiedGroupKFold(n,shuffle=True,random_state=91).split(x[index],y[index],g[index]):
            u,v = index[a],index[b]
            check(set(g[u]).isdisjoint(g[v]) and len(set(y[u]))==len(set(y[v]))==2, "Invalid partition")
            yield u,v
    dev,cal = next(splits(np.arange(len(y)),10))
    scores = {name:np.full(len(y),np.nan) for name in fit.ALGORITHMS}
    arrays = {name:(x/scale if name=="linear" else x) for name in scores}
    sim = []
    for i,(tr,va) in enumerate(splits(dev,5)):
        subset = [features[j][0] for j in tr]
        sim.extend(max(DataStructs.BulkTanimotoSimilarity(features[j][0],subset)) for j in va)
        for name,values in arrays.items():
            scores[name][va] = fit.predict(fit.fit(name,values[tr],y[tr],True),values[va],True)
        print("Fold", i+1, flush=True)
    validation = {k:fit.stats(y[dev],v[dev],True) for k,v in scores.items()}
    winner = max(scores,key=lambda k:validation[k]["auc"])
    chosen = arrays[winner]
    clf = fit.fit(winner,chosen[dev],y[dev],True)
    raw = fit.predict(clf,chosen,True)
    scaler = LogisticRegression(random_state=91).fit(raw[cal,None],y[cal])
    model = fit.encode(clf,True,scale)
    model["calibration"] = [float(scaler.coef_[0,0]),float(scaler.intercept_[0])]
    check(model["calibration"][0] > 0,"Calibration direction reversed")
    expected = scaler.predict_proba(raw[:,None])[:,1]
    error = max(abs(bbb_panel.estimate(model,vec)-p) for vec,p in zip(x,expected))
    check(error<1e-10,"Serialization mismatch")
    model.update(algorithm=winner, parents=[rows[i][2] for i in dev],
                 bank=[base64.b64encode(DataStructs.BitVectToBinaryText(features[i][0])).decode() for i in dev])
    rule = dict(negative=.35,positive=.85,similarity=float(np.quantile(sim,.05)))
    counts = dict(fit=len(dev),calibration=len(cal))
    bundle = dict(format="oxiranyl-academic/1",**counts,model=model,rule=rule,
                  columns=research.COLUMNS,rdkit=rdBase.rdkitVersion,calParents=[rows[i][2] for i in cal])
    slope, bias = model["calibration"]
    report = dict(**counts,rule=rule,algorithm=winner,development=validation,
                  sigmoid=[slope,bias],scoreRange=[bbb_panel.sigmoid(bias+slope*x) for x in (0,1)],
                  positives=int(y[dev].sum()),calibrationPositives=int(y[cal].sum()),
                  groups=len(set(g[dev])),calibrationGroups=len(set(g[cal])),
                  largestGroup=max(Counter(groups).values()),serializationMaxError=error,
                  fitSources=dict(Counter(rows[i][4] for i in dev)))
    return bundle,report,dict(fit=dev.tolist(),calibration=cal.tolist())


def main():
    parser=argparse.ArgumentParser()
    for arg in ("old","atlas","output"):
        parser.add_argument(arg,type=Path)
    args=parser.parse_args()
    args.output.mkdir(exist_ok=False)
    def write(name,data):
        with (args.output/name).open("xb") as f:
            f.write(data)
        return sha256(data).hexdigest()
    pinned(Path("docs/bbb-091-plan.md"), PLAN)
    pins = json.loads(pinned(Path("benchmarks/atlas-091.json"), PINS))
    data = src.read(args.old)
    records,audit = curate(data,args.old,args.atlas,pins)
    print("Audit",audit,flush=True)
    bundle,model,split = train(records)
    bundle.update(source=pins["source"],plan=PLAN,pins=PINS)
    digest=write("bbb-research-091.json.gz",gzip.compress(packed(bundle),mtime=0))
    ledger=write("local-only.json",packed(dict(ledger=data["ledger"],records=records,split=split)))
    print("Locked", digest, model["fitSources"], flush=True)
    cache={}
    for s,_,_ in data["comparison"]:
        try:
            cache[s]=None if s in data["unresolved"] else research.encode(s)
        except (ValueError,RuntimeError):
            cache[s]=None
    result=fit.compare(data,cache,bundle["model"],bundle["rule"])
    decisions=write("decisions.json",packed(data["decisions"]))
    secondary=fit.compare(data,cache,bundle["model"],dict(bundle["rule"],positive=.70))
    report=dict(plan=PLAN,pins=PINS,bundle=digest,ledger=ledger,decisions=decisions,
                environment=dict(sklearn=sklearn.__version__,rdkit=rdBase.rdkitVersion,
                                 numpy=np.__version__,scipy=scipy.__version__),
                audit=audit,model=model,comparison=result,diagnostic070=secondary["candidate"],
                status="Previously inspected B3DB comparison. No external validation or promotion.")
    write("mac-bbb-091.json",json.dumps(report,indent=2,allow_nan=False).encode()+b"\n")
    print(result["candidate"])


if __name__ == "__main__":
    main()
