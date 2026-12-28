"""Fixed development-only nested experiment. Requires an approved local audit."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import warnings
from sklearn.exceptions import ConvergenceWarning
from pathlib import Path

import numpy as np
from rdkit import DataStructs, rdBase
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold

from benchmarks.bbb_audit_092 import LEDGER, PLAN
from benchmarks.expand_bbb import fit, packed, pinned, reporting, research
from chemflow.custom import check

ARMS = ("raw", "sigmoid", "logit")
EPS = 1e-5
AUDIT = "5073f4b31e6e3810d6b80f90f2c3907872d98fd7f7ce74ad4091da81a919427c"


def digest(data):
    return sha256(packed(data)).hexdigest()


def transform(scores):
    p = np.clip(scores, EPS, 1-EPS)
    return np.log(p) - np.log1p(-p)


def splits(index, y, g, n):
    splitter = StratifiedGroupKFold(n, shuffle=True, random_state=92)
    seen = set()
    for a, b in splitter.split(index, y[index], g[index]):
        left, right = index[a], index[b]
        check(set(g[left]).isdisjoint(g[right]) and len(set(y[left])) == len(set(y[right])) == 2
              and not seen.intersection(right), "Invalid partition")
        seen.update(right)
        yield left, right
    check(seen == set(index), "Incomplete folds")


def calibrate(scores, y, calibration, arm):
    check(arm in ("logit","sigmoid"), "Unknown transform")
    convert = transform if arm == "logit" else np.asarray
    x = convert(scores)[:, None]
    model = LogisticRegression(C=1, solver="lbfgs", random_state=92).fit(x[calibration], y[calibration])
    limits = model.predict_proba(convert([0., 1.])[:, None])[:, 1]
    return model.predict_proba(x)[:, 1], dict(slope=float(model.coef_[0,0]),
        intercept=float(model.intercept_[0]), limits=limits.tolist())


def preflight(records):
    check(bool(records), "No retained parents")
    rows, groups = zip(*records)
    check(all(type(r[1]) is int and r[1] in (0, 1) and r[2] and g for r,g in records)
          and len({r[2] for r in rows}) == len(rows), "Invalid parent, group or label")
    y, g = np.array([r[1] for r in rows]), np.array(groups)
    check(min(len(set(g[y == c])) for c in (0,1)) >= 5, "Too few class components")
    schedule = []
    for j, (pool, test) in enumerate(splits(np.arange(len(y)), y, g, 5), 1):
        try:
            dev, cal = next(splits(pool, y, g, 5))
            inner = list(splits(dev, y, g, 4))
        except ValueError as exc:
            raise ValueError(f"Outer fold {j} lacks two-class calibration or selection support") from exc
        schedule.append((dev, cal, test, inner))
    return schedule


def nested(records):
    schedule = preflight(records)
    rows, groups = zip(*records)
    features = [research.encode(r[0]) for r in rows]
    x = np.array([list(fp)+v for fp,v in features], dtype=float)
    y = np.array([r[1] for r in rows])
    g = np.array(groups)
    check(np.isfinite(x).all() and len({r[2] for r in rows}) == len(rows), "Invalid development input")
    scaled = x.copy()
    scaled[:, -10:] /= [400,4,90,3,6,6,2,1,3,30]
    arrays = {name: scaled if name == "linear" else x for name in fit.ALGORITHMS}
    def similarity(a, b):
        bank = [features[i][0] for i in a]
        return [max(DataStructs.BulkTanimotoSimilarity(features[i][0], bank)) for i in b]
    def summary(idx):
        return dict(n=len(idx), positives=int(y[idx].sum()), groups=len(set(g[idx])),
                    largest=max(Counter(g[idx]).values()),
                    classGroups=[len(set(g[idx][y[idx]==c])) for c in (0,1)], sources=dict(Counter(rows[i][4] for i in idx)),
                    membership=digest(sorted(rows[i][2] for i in idx)))
    def predict(name, train, test):
        values = arrays[name]
        return fit.predict(fit.fit(name, values[train], y[train], True), values[test], True)
    scores = {arm:np.full(len(y),np.nan) for arm in (*ARMS,"prevalence")}
    sim, floors = np.full(len(y),np.nan), np.full(len(y),np.nan)
    decisions, folds = [], []
    for j, (dev, cal, test, inner_splits) in enumerate(schedule):
        selection = {name:np.full(len(y),np.nan) for name in arrays}
        distances, inner = [], []
        for tr, va in inner_splits:
            distances.extend(similarity(tr, va))
            inner.append(dict(fit=summary(tr), validation=summary(va)))
            for name in arrays:
                selection[name][va] = predict(name, tr, va)
        auc = {name:fit.stats(y[dev], p[dev], True)["auc"] for name, p in selection.items()}
        winner = max(auc, key=auc.get)
        threshold = float(np.quantile(distances,.05))
        floors[test] = threshold
        sim[test] = similarity(dev, test)
        raw = predict(winner, dev, np.arange(len(y)))
        scores["raw"][test] = raw[test]
        scores["prevalence"][test] = y[dev].mean()
        transforms = {"raw": dict(limits=[0.,1.], slope=1.)}
        for arm in ARMS[1:]:
            prob, transforms[arm] = calibrate(raw, y, cal, arm)
            scores[arm][test] = prob[test]
        folds.append(dict(fit=summary(dev), calibration=summary(cal), assessment=summary(test),
                          inner=inner, auc=auc, selected=winner, floor=threshold, transforms=transforms))
        decisions.append(dict(fit=dev.tolist(), calibration=cal.tolist(), assessment=test.tolist()))
        print("Completed fold",j+1,winner,flush=True)
    check(all(np.isfinite(v).all() for v in (sim, floors, *scores.values())), "Missing prediction")
    return scores, sim, floors, folds, decisions


def intervals(y, groups, raw, new, old_score, new_score):
    # One draw resamples whole components for every arm and observable.
    _, idx = np.unique(groups, return_inverse=True)
    old, candidate = (np.array([r[3] for r in rows]) for rows in (raw, new))
    change = (candidate==1).astype(float) - (old==1)
    cols = [1-y, y, np.ones(len(y)), change*(1-y), change*y,
            (candidate!=2).astype(float)-(old!=2), (new_score-y)**2-(old_score-y)**2]
    table = np.stack([np.bincount(idx, weights=v) for v in cols], axis=1)
    rng = np.random.default_rng(260)
    values = []
    for _ in range(100):
        draws = rng.integers(len(table), size=(100,len(table)))
        a,b,n,fp,tp,cov,loss = table[draws].sum(axis=1).T
        with np.errstate(invalid="ignore",divide="ignore"):
            values.append(np.stack([fp/a,tp/b,cov/n,loss/n]))
    result = {}
    for name, v in zip(("eligibleFPR","eligibleRecall","coverage","brier"),np.hstack(values),strict=True):
        valid = v[np.isfinite(v)]
        result[name] = dict(undefined=len(v)-len(valid),
                            ci=np.percentile(valid,[2.5,97.5]).tolist() if len(valid)>=9500 else None)
    return result


def assess(records, scores, sim, floors, folds, partitions):
    roster = [(r[2],r[1],g) for r,g in records]
    y = np.array([r[1] for r in roster])
    stats = {k:fit.stats(y,v,True) for k,v in scores.items()}
    for record in stats.values():
        for item in record["bins"]:
            item["sparse"] = item["n"] < 30
    def classify(arm, high):
        return [(*r,*reporting.decision(float(p),float(s),dict(negative=.35,positive=high,similarity=f)))
                for r,p,s,f in zip(roster,scores[arm],sim,floors,strict=True)]
    results = {}
    for high in (.70,.85):
        raw = classify("raw",high)
        for arm in ARMS:
            new = classify(arm,high)
            paired = reporting.paired(roster,raw,new)
            m = paired["candidate"]
            gates = dict(precision=.85,eligibleRecall=.80,coverage=.75,positiveCoverage=.75,negativeCoverage=.75)
            failures = [k for k,v in gates.items() if m[k]["rate"] is None or m[k]["rate"] < v]
            if m["eligibleFPR"]["rate"] is None or m["eligibleFPR"]["rate"] > .2:
                failures.append("eligibleFPR")
            if stats[arm]["brier"] >= stats["prevalence"]["brier"]:
                failures.append("brier")
            unreachable = []
            for i,fold in enumerate(folds,1):
                params = fold["transforms"][arm]
                lo, hi = params["limits"]
                if params["slope"] <= 0 or lo > .35 or hi < high:
                    unreachable.append(i)
            if unreachable:
                failures.append("scoreRange")
            absent = [i for i, part in enumerate(partitions,1)
                      if not {0,1}.issubset(new[k][3] for k in part["assessment"])]
            if absent:
                failures.append("callDirections")
            ci = intervals(y,[r[2] for r in roster],raw,new,scores["raw"],scores[arm])
            results[f"{arm}-{high:.2f}"] = dict(paired=paired, deltaVsRaw=ci, failed=failures,
                                               unreachableFolds=unreachable, missingDirectionFolds=absent)
    negative = [(*r,0,None) for r in roster]
    return dict(scores=stats, policies=results,
                alwaysNegative=reporting.paired(roster,negative,negative)["candidate"])


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("audit",type=Path)
    cli.add_argument("output",type=Path)
    args = cli.parse_args()
    pinned(Path("docs/bbb-092-plan.md"), PLAN)
    data = json.loads(pinned(args.audit, AUDIT))
    check(data["plan"] == PLAN and data["ledger"] == LEDGER, "Unexpected audit")
    args.output.mkdir(exist_ok=False)
    records = data["records"]
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        try:
            scores, sim, floors, folds, partitions = nested(records)
        except (ValueError, ConvergenceWarning) as exc:
            (args.output/"incomplete.json").write_bytes(packed(dict(plan=PLAN, audit=AUDIT,
                curation=data["summary"], status="Incomplete", reason=str(exc))))
            raise
    local = packed(dict(audit=AUDIT, partitions=partitions, similarity=sim.tolist(), floors=floors.tolist(),
                        scores={k:s.tolist() for k,s in scores.items()}))
    (args.output/"predictions.json").write_bytes(local)
    report = dict(schema="oxiranyl-development/1", plan=PLAN, audit=AUDIT, input=LEDGER,
                  predictions=sha256(local).hexdigest(), versions=dict(rdkit=rdBase.rdkitVersion,
                  sklearn=sklearn.__version__,numpy=np.__version__), curation=data["summary"], folds=folds,
                  **assess(records,scores,sim,floors,folds,partitions))
    (args.output/"report.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    main()
