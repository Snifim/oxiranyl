"""Development only. No model serialization, uploads or holdout access."""
import json
from pathlib import Path
import sys
import warnings

import numpy as np
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.utils.class_weight import compute_sample_weight

from benchmarks import bbb_nested_092 as prior, bbb_reporting as reporting
from benchmarks.expand_bbb import packed, pinned, research
from chemflow.custom import check

PLAN = "802148de370a307a80f339121537b73deed68630c47b0e6070e75d96c99cb4eb"
SEEDS = (102, 103, 104)


def train(x, y, groups, split):
    """Only fit labels and fit feature statistics can influence these scores."""
    n = len(y)
    check(x.shape == (n, 10) and np.isfinite(x).all() and groups.shape == y.shape
          and set(y.tolist()) == {0, 1}, "Invalid descriptors, groups or labels")
    fit, cal, test = (np.asarray(split[k]) for k in ("fit", "calibration", "assessment"))
    all_idx = np.concatenate((fit, cal, test))
    check(all_idx.dtype.kind in "iu" and sorted(all_idx.tolist()) == list(range(n)),
          "Incomplete partition")
    seen = set()
    for rows in (fit, cal, test):
        keys = set(groups[rows])
        check(seen.isdisjoint(keys) and len(set(y[rows])) == 2, "Overlapping groups or one class")
        seen.update(keys)
    z = StandardScaler().fit(x[fit]).transform(x)
    weights = compute_sample_weight("balanced", y[fit])

    def predict(estimator):
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            estimator.fit(z[fit], y[fit], sample_weight=weights)
        scores = estimator.predict_proba(z)[:, 1]
        check(np.isfinite(scores).all() and scores.min() >= 0 and scores.max() <= 1,
              "Invalid fitted score")
        return scores

    linear = predict(LogisticRegression(C=.2, solver="liblinear", random_state=100))
    networks = [predict(MLPClassifier(hidden_layer_sizes=(4, 2), activation="tanh",
                solver="lbfgs", alpha=1., max_iter=2000, max_fun=25000, tol=1e-6,
                early_stopping=False, random_state=seed)) for seed in SEEDS]
    return linear, np.stack(networks)


def calls(roster, predictions, sim, floors):
    check(np.isfinite(predictions).all(), "Missing or invalid prediction")
    return [(*r, *reporting.decision(float(p), float(s),
                dict(negative=.35, positive=.70, similarity=f)))
            for r, p, s, f in zip(roster, predictions, sim, floors, strict=True)]


def failures(m, brier, prevalence):
    failed = []
    for k, lo in dict(precision=.85, eligibleRecall=.8, coverage=.75,
                      positiveCoverage=.75, negativeCoverage=.75).items():
        if m[k]["rate"] is None or m[k]["rate"] < lo:
            failed.append(k)
    if m["eligibleFPR"]["rate"] is None or m["eligibleFPR"]["rate"] > .20:
        failed.append("eligibleFPR")
    if brier >= prevalence:
        failed.append("Brier vs prevalence")
    return failed


def calibration_flags(params):
    lo, hi = sorted(params["limits"])
    check(0 <= lo <= hi <= 1 and np.isfinite(params["slope"]), "Invalid calibration")
    return dict(reversed=params["slope"] <= 0,
                unreachableNegative=lo > .35, unreachablePositive=hi < .70)


def compare(records):
    scores, sim, floors, folds, splits = prior.nested(records)
    roster = [(r[2], r[1], g) for r, g in records]
    y = np.array([r[1] for r in roster])
    g = np.array([r[2] for r in roster])
    check((len(y), len(set(g)), int(y.sum())) == (132, 108, 114), "Development cohort drift")
    x = np.asarray([research.encode(r[0])[1] for r, _ in records], dtype=float)
    methods = dict(raw=scores["raw"])
    for k in ("logistic", "neural", "calibrated"):
        methods[k] = np.full(len(y), np.nan)
    by_seed = np.full((len(SEEDS), len(y)), np.nan)
    transforms = []
    for split in splits:
        idx = split["assessment"]
        linear, network = train(x, y, g, split)
        ensemble = network.mean(axis=0)
        calibrated, params = prior.calibrate(ensemble, y, split["calibration"], "logit")
        transforms.append(calibration_flags(params))
        by_seed[:, idx] = network[:, idx]
        for name, pred in zip(("logistic","neural","calibrated"),
                              (linear,ensemble,calibrated), strict=True):
            methods[name][idx] = pred[idx]

    vote = {k:calls(roster, p, sim, floors) for k,p in methods.items()}
    seed_calls = np.array([[entry[3] for entry in calls(roster,p,sim,floors)] for p in by_seed])
    disagreement = int((np.ptp(seed_calls, axis=0) > 0).sum())
    control = float(np.mean((scores["prevalence"] - y)**2))
    rows = []
    for name, s in methods.items():
        paired = reporting.paired(roster, vote["raw"], vote[name])
        m = paired["candidate"]
        brier = float(np.mean((s-y)**2))
        failed = failures(m, brier, control)
        absent = [i for i, split in enumerate(splits,1)
                  if not {0,1}.issubset(vote[name][k][3] for k in split["assessment"])]
        if absent:
            failed.append("missing call direction")
        if name == "calibrated" and any(any(t.values()) for t in transforms):
            failed.append("calibration reach or reversal")
        intervals, transitions = {}, {}
        if name in ("neural", "calibrated"):
            for ref in ("raw","logistic"):
                delta = prior.intervals(y, g, vote[ref], vote[name], methods[ref], s)
                intervals[ref] = delta
                table = reporting.paired(roster, vote[ref], vote[name])
                transitions[ref] = {k:table[k] for k in ("order", "rows", "columns",
                                                         "trueNegativeClass", "truePositiveClass")}
                ci = delta["eligibleFPR"]["ci"]
                if ci is not None and ci[0] > 0:
                    failed.append("higher FPR vs "+ref)
                elif ci is None or ci[1] >= 0:
                    failed.append("uncertain FPR gain vs "+ref)
        rows.append(dict(method=name, metrics=m, intervals=intervals, transitions=transitions, failed=failed,
                         missingDirectionFolds=absent, auc=float(roc_auc_score(y,s)), brier=brier,
                         positiveAP=float(average_precision_score(y,s)),
                         negativeAP=float(average_precision_score(1-y,1-s))))
    return dict(schema="oxiranyl-bbb-neural/1", plan=PLAN, audit=prior.AUDIT,
                sklearn=sklearn.__version__, numpy=np.__version__, rdkit=prior.rdBase.rdkitVersion,
                primary="0.24", promoted=False, n=len(y), groups=len(set(g)), negatives=int(sum(1-y)),
                prevalenceBrier=control, rows=rows, calibrationFlags=transforms,
                assessmentSHA256=[f["assessment"]["membership"] for f in folds],
                seeds=list(SEEDS), seedCallDisagreements=disagreement,
                meanSeedRange=float(np.ptp(by_seed, axis=0).mean()),
                maxSeedRange=float(np.ptp(by_seed, axis=0).max()),
                limits="Previously examined grouped development only. Intervals condition on fitted predictions.")


if __name__ == "__main__":
    pinned(Path("docs/bbb-0102-plan.md"), PLAN)
    audit = json.loads(pinned(Path(sys.argv[1]), prior.AUDIT))
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        results = compare(audit["records"])
    with Path(sys.argv[2]).open("xb") as dest:
        dest.write(packed(results) + b"\n")
