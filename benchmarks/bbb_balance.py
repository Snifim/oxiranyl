"""Opt-in development comparison. Emit only aggregate statistics."""
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import roc_auc_score

from benchmarks import bbb_nested_092 as prior, bbb_reporting as reporting
from benchmarks.expand_bbb import pinned, research, packed
from chemflow.custom import check

PLAN = "4dd01462f17d7a0c9b45e6b785d68b54e88c583e2c002ce2db8ede529f9076ec"


def compare(records):
    scores, sim, floor, _, partitions = prior.nested(records)
    roster = [(r[2], r[1], g) for r, g in records]
    y = np.array([r[1] for r in roster])
    groups = np.array([r[2] for r in roster])
    features = [research.encode(r[0]) for r, _ in records]
    desc = np.array([v for fp, v in features])
    matrix = np.array([list(fp) + v for fp, v in features])
    alternatives = {k: np.full(len(y), np.nan) for k in ("balanced", "trees", "blend", "calibrated")}
    transforms = []
    for split in partitions:
        fit, cal, test = (split[k] for k in ("fit","calibration","assessment"))
        fitted = StandardScaler().fit(desc[fit]).transform(desc)
        linear = LogisticRegression(C=.2, solver="liblinear", class_weight="balanced", random_state=100)
        trees = ExtraTreesClassifier(n_estimators=256, min_samples_leaf=2, max_features="sqrt",
                                     class_weight="balanced", random_state=100, n_jobs=1)
        a = linear.fit(fitted[fit], y[fit]).predict_proba(fitted)[:,1]
        b = trees.fit(matrix[fit], y[fit]).predict_proba(matrix)[:,1]
        blend = (a+b)/2
        calibrated, transform = prior.calibrate(blend, y, cal, "logit")
        transforms.append(transform)
        for k, s in zip(alternatives, (a, b, blend, calibrated), strict=True):
            alternatives[k][test] = s[test]

    def calls(s):
        check(np.isfinite(s).all() and min(s)>=0 and max(s)<=1, "Invalid predictions")
        return [(*r,*reporting.decision(float(p),float(d),dict(negative=.35,positive=.70,similarity=t)))
                for r,p,d,t in zip(roster,s,sim,floor,strict=True)]

    raw = calls(scores["raw"])
    control = float(np.mean((scores["prevalence"]-y)**2))
    results = []
    for name, s in dict(raw=scores["raw"], **alternatives).items():
        new = calls(s)
        table = reporting.paired(roster, raw, new)
        m = table["candidate"]
        gates = dict(precision=.85, eligibleRecall=.8, coverage=.75, negativeCoverage=.75, positiveCoverage=.75)
        failed = [k for k,v in gates.items() if m[k]["rate"] is None or m[k]["rate"] < v]
        if m["eligibleFPR"]["rate"] > .2:
            failed.append("false positives")
        brier = float(np.mean((s-y)**2))
        if brier >= control:
            failed.append("Brier vs prevalence")
        if name=="calibrated" and any(t["slope"]<=0 or t["limits"][0]>.35 or
                                      t["limits"][1]<.70 for t in transforms):
            failed.append("calibration reach or reversal")
        cells = [[sum(r[1]==label and r[3]==c for r in new) for c in range(3)] for label in range(2)]
        absent = [i for i, split in enumerate(partitions,1)
                  if not {0,1}.issubset(new[k][3] for k in split["assessment"])]
        if absent:
            failed.append("missing call direction in assessment fold")
        delta = prior.intervals(y, groups, raw, new, scores["raw"], s)
        if name!="raw" and (delta["eligibleFPR"]["ci"] is None or delta["eligibleFPR"]["ci"][1]>=0):
            failed.append("uncertain FPR improvement")
        results.append(dict(method=name, counts=cells, missingDirectionFolds=absent, paired=table, interval=delta, failed=failed,
                            brier=brier, auc=float(roc_auc_score(y,s))))
    return dict(schema="oxiranyl-bbb-balance/1", plan=PLAN, audit=prior.AUDIT,
                assess=len(y), groups=len(set(groups)), prevalenceBrier=control,
                rows=results, calibrationFlags=[dict(reversed=t["slope"]<=0, unreachableNegative=t["limits"][0]>.35,
                    unreachablePositive=t["limits"][1]<.70) for t in transforms], primary="0.24", promoted=False,
                limitations="Previously examined, small grouped development set. Fixed-prediction intervals omit refitting.")


if __name__=="__main__":
    pinned(Path("docs/bbb-0100-plan.md"), PLAN)
    audit = json.loads(pinned(Path(sys.argv[1]), prior.AUDIT))
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        result = compare(audit["records"])
    with Path(sys.argv[2]).open("xb") as out:
        out.write(packed(result)+b"\n")
