"""Frozen two-probe comparison. Existing audited development rows only."""
import json
from pathlib import Path
import sys
import warnings

from benchmarks import representation_103 as base
from benchmarks.representation_103 import (np, prior, reporting, rules, check,
                                             research, pinned, packed)

PLAN = "a5aa6f7ce1f769b2a36722fcf456ccc316e4de908088f0211a6581f0e3d7e2d5"
CONTROL = "fb31b0e62baaddb2f1e08a56151866d08930ca516465f6e05bc066ab7166afc0"


def compare(records):
    pinned(Path("docs/bbb-0110-plan.md"), PLAN)
    old = json.loads(pinned(Path("benchmarks/representation-0103.json"), CONTROL))
    check(old["audit"] == prior.AUDIT, "Historical source changed")
    roster = [(r[2], r[1], g) for r, g in records]
    y = np.array([r[1] for r in roster])
    groups = np.array([r[2] for r in roster])
    check(len(roster) == len({r[0] for r in roster}) == 132 and
          len(set(groups)) == 108 and y.sum() == 114, "Roster mismatch")
    scores, similarities, floors, folds, parts = prior.nested(records)
    check(len(parts) == 5 and base.fold_evidence(folds) == old["splitEvidence"] and
          sorted(i for p in parts for i in p["assessment"]) == list(range(132)), "Split drift")
    methods = {"raw": scores["raw"]}
    for name, features in [("bits", base.bits([r[0] for r, _ in records])),
                           ("descriptors", np.array([research.encode(r[0])[1] for r, _ in records]))]:
        out = np.full(len(y), np.nan)
        for part in parts:
            idx = part["assessment"]
            out[idx] = base.probe(features, y, groups, part)[idx]
        methods[name] = out
    methods["fusion"] = (methods["bits"] + methods["descriptors"]) / 2
    calls = {k: rules.calls(roster, values, similarities, floors) for k, values in methods.items()}
    losses = {k: float(np.mean((s-y)**2)) for k, s in methods.items()}
    prevalence = float(np.mean((scores["prevalence"]-y)**2))
    comparisons = {}
    for key in ("bits","raw","descriptors"):
        table = reporting.paired(roster, calls[key], calls["fusion"])
        ref = next(r for r in old["rows"] if r["method"] == key)
        check(ref["metrics"] == table["baseline"] and abs(ref["brier"]-losses[key]) < 1e-9,
              "Historical control changed")
        table["delta"] = prior.intervals(y, groups, calls[key], calls["fusion"],
                                         methods[key], methods["fusion"])
        comparisons[key] = table
    metrics = comparisons["bits"]["candidate"]
    failed = rules.failures(metrics, losses["fusion"], prevalence)
    absent = [i for i, p in enumerate(parts, 1)
              if not {0,1}.issubset(calls["fusion"][k][3] for k in p["assessment"])]
    if absent:
        failed.append("missing call direction")
    for k in ("bits","raw"):
        ci = comparisons[k]["delta"]["eligibleFPR"]["ci"]
        if ci is None or ci[1] >= 0:
            failed.append("unproven FPR gain vs " + k)
        for metric in ("eligibleRecall","negativeCoverage","positiveCoverage"):
            if metrics[metric]["rate"] < comparisons[k]["baseline"][metric]["rate"]:
                failed.append(metric+" below "+k)
    return dict(schema="oxiranyl-paired-development/1", audit=prior.AUDIT, plan=PLAN,
                controls=CONTROL, n=len(y), groups=len(set(groups)), positives=int(y.sum()),
                splitEvidence=old["splitEvidence"], primary="0.24", promoted=False,
                independent=False, brier=losses, prevalenceBrier=prevalence, comparisons=comparisons,
                failed=failed, missingDirectionFolds=absent, numpy=np.__version__,
                sklearn=base.sklearn.__version__, rdkit=base.rdBase.rdkitVersion,
                scipy=base.scipy.__version__, draws=10000)


if __name__ == "__main__":
    source = json.loads(pinned(Path(sys.argv[1]), prior.AUDIT))
    with warnings.catch_warnings():
        warnings.simplefilter("error", base.ConvergenceWarning)
        result = compare(source["records"])
    with Path(sys.argv[2]).open("xb") as f:
        f.write(packed(result)+b"\n")
