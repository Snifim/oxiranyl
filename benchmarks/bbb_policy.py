"""Separate scaffold-grouped development from locked comparison. Requires project approval."""
from argparse import ArgumentParser
import base64
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, rdBase
import sklearn
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold

from chemflow import benchmark_bbb as base, local_bbb as local
from chemflow.custom import checked_ligand, check


def source(folder, name):
    path = folder / name
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    check(digest == json.loads(Path("chemflow/public-inputs.json").read_text())[name]["sha256"],
          "Benchmark source mismatch.")
    return base.read_table(path, name == "bbb_martins.tab")


def eligible(row):
    try:
        checked_ligand(Chem.MolFromSmiles(row[1]))
        return not row[4]
    except ValueError:
        return False


def fp(row):
    return base.FP.GetFingerprint(Chem.MolFromSmiles(row[1]))


def predict(scores, sims, rule):
    ok = sims >= rule["similarity"]
    return np.where(ok & (scores >= rule["positive"]), 1,
                    np.where(ok & (scores <= rule["negative"]), 0, -1))


def metrics(y, calls):
    tp, tn, fp, fn = [int(np.sum((calls == c) & (y == t))) for c,t in [(1,1),(0,0),(1,0),(0,1)]]
    ratio = lambda n, d: float(n/d) if d else None
    return dict(n=len(y), tp=tp, tn=tn, fp=fp, fn=fn, uncertain=int(sum(calls == -1)),
                uncertainPositive=int(sum((calls == -1) & (y == 1))),
                coverage=ratio(tp+tn+fp+fn,len(y)), precision=ratio(tp,tp+fp), npv=ratio(tn,tn+fn),
                positiveRecall=ratio(tp,sum(y)), falsePositiveRate=ratio(fp,len(y)-sum(y)))


def develop(train, rows, output):
    model = local.load_model()
    check(sklearn.__version__ == model["sklearn"], "Use the pinned development tools.")
    y = np.array([r[2] for r in rows])
    groups = np.array([r[3] for r in rows])
    x = base.features(rows)
    fits = [fp(r) for r in rows]
    s, sim = np.full(len(y), np.nan), np.full(len(y), np.nan)
    for tr, dev in StratifiedGroupKFold(5, shuffle=True, random_state=24).split(x,y,groups):
        check(set(groups[tr]).isdisjoint(groups[dev]), "Scaffold leak.")
        forest = RandomForestClassifier(n_estimators=300, random_state=17, n_jobs=1)
        s[dev] = forest.fit(x[tr], y[tr]).predict_proba(x[dev])[:,1]
        bank = [fits[i] for i in tr]
        for i in dev:
            sim[i] = max(DataStructs.BulkTanimotoSimilarity(fits[i], bank))
    check(np.isfinite(s+sim).all(), "Incomplete development scores.")
    eligible_rows = np.array([eligible(r) for r in rows])
    y,s,sim = (a[eligible_rows] for a in (y,s,sim))
    # Fixed search grid. Prefer broader coverage only within development targets.
    limit = float(np.quantile(sim, .05))
    rule = dict(similarity=limit)
    for name, label, target, thresholds in [
            ("positive",1,.85,(.70,.75,.80,.85,.90,.95)),
            ("negative",0,.70,(.45,.40,.35,.30,.25,.20,.15,.10))]:
        for t in thresholds:
            keep = (sim >= limit) & ((s >= t) if label else (s <= t))
            if keep.sum() >= 30 and np.mean(y[keep] == label) >= target:
                rule[name] = t
                break
        check(name in rule, "No supported "+name+" development threshold.")
    counts = metrics(y,predict(s,sim,rule))
    check(counts["coverage"] >= .30, "Insufficient development coverage.")
    parents = sorted(local.parent_id(k) for k,v in train.items() if len({r[2] for r in v}) == 1)
    check(len(parents) == len(fits), "Training parent mismatch.")
    data = dict(version=1, forest=local.SHA256, rdkit=rdBase.rdkitVersion, sklearn=sklearn.__version__,
                sources=model["sources"], rule=rule, development=counts, parents=parents,
                fingerprints=[base64.b64encode(DataStructs.BitVectToBinaryText(f)).decode() for f in fits])
    print(rule, counts)
    with output.open("xb") as out:
        out.write(gzip.compress(json.dumps(data, sort_keys=True, separators=(",",":")).encode(),mtime=0))


def compare(train, folder, locked, out):
    sha = hashlib.sha256(locked.read_bytes()).hexdigest()
    policy = json.loads(gzip.decompress(locked.read_bytes()))
    check(policy["forest"] == local.SHA256, "Policy mismatch.")
    model = local.load_model()
    bank = [DataStructs.CreateFromBinaryText(base64.b64decode(a)) for a in policy["fingerprints"]]
    groups, audit = source(folder, "B3DB.tsv")
    scaffolds = {v[0][3] for v in train.values()}
    rows = base.filtered(groups, audit, set(train), scaffolds)
    check(len(rows)==1424 and scaffolds.isdisjoint(r[3] for r in rows), "Comparison changed.")
    y = np.array([r[2] for r in rows])
    fps = [fp(r) for r in rows]
    scores = np.array([local.score(model["trees"], f) for f in fps])
    sim = np.array([max(DataStructs.BulkTanimotoSimilarity(f, bank)) for f in fps])
    old = (scores >= .50).astype(int)
    check(all(metrics(y,old)[k]==v for k,v in model["benchmark"]["confusion"].items()),
          "Legacy implementation drift.")
    mask = np.array([eligible(r) for r in rows])
    group = np.array([r[3] for r in rows])[mask]
    y, old, scores, sim = (a[mask] for a in (y,old,scores,sim))
    calls = predict(scores,sim,policy["rule"])
    blocks = [np.flatnonzero(group==g) for g in sorted(set(group))]
    rng = np.random.default_rng(43)
    draws = [np.concatenate([blocks[j] for j in rng.integers(0,len(blocks),len(blocks))]) for _ in range(500)]
    def report(c):
        m = metrics(y,c)
        boots = [metrics(y[d],c[d]) for d in draws]
        m["intervals"] = {k:np.percentile([b[k] for b in boots if b[k] is not None],[2.5,97.5]).tolist()
                          for k in ("precision","npv","coverage","positiveRecall","falsePositiveRate") if m[k] is not None}
        return m
    report_data = dict(rule=policy["rule"], policySHA256=sha, forest=local.SHA256, source="B3DB",
                       inputs=model["sources"], retained=len(rows), excluded=int(sum(~mask)),
                       groups=len(blocks), old=report(old), exploratory=report(calls),
                       development=policy["development"],
                       calibration=[dict(bin=i,n=int(sum(b)),observed=float(y[b].mean()),score=float(scores[b].mean()))
                                    for i in range(10) if (b:=np.minimum(9,(scores*10).astype(int))==i).any()])
    with out.open("x") as f:
        json.dump(report_data,f,indent=2)
        f.write("\n")
    print(report_data["exploratory"])


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("folder",type=Path)
    cli.add_argument("policy",type=Path)
    cli.add_argument("--comparison",type=Path)
    args = cli.parse_args()
    train, audit = source(args.folder, "bbb_martins.tab")
    rows = base.filtered(train,audit,set(),set())
    check(len(rows)==1928, "Training cohort changed.")
    if args.comparison:
        compare(train,args.folder,args.policy,args.comparison)
    else:
        develop(train,rows,args.policy)
