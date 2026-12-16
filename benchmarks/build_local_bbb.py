"""Offline rebuild of the public random forest and comparison with its portable export."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import sklearn
from rdkit import Chem, rdBase
from sklearn.ensemble import RandomForestClassifier

from chemflow import benchmark_bbb as base, local_bbb as local
from chemflow.custom import check


def encode(tree):
    out = []
    for i, left in enumerate(tree.children_left):
        if left < 0:
            values = tree.value[i, 0]
            out.append(float(values[1] / values.sum()))
        else:
            check(left == i + 1 and tree.threshold[i] == .5, "Unexpected forest split.")
            out.append([int(tree.feature[i]), int(tree.children_right[i])])
    return out


def run(public, output):
    sources = json.loads(Path("chemflow/public-inputs.json").read_text())
    hashes = {}
    for name in ("bbb_martins.tab", "B3DB.tsv"):
        hashes[name] = hashlib.sha256((public / name).read_bytes()).hexdigest()
        check(hashes[name] == sources[name]["sha256"], "Input hash mismatch")
    tr, tc = base.read_table(public / "bbb_martins.tab", True)
    te, ec = base.read_table(public / "B3DB.tsv", False)
    scaffolds = {group[0][3] for group in tr.values()}
    train = base.filtered(tr, tc, set(), set())
    test = base.filtered(te, ec, set(tr), scaffolds)
    check(len(train) == 1928 and len(test) == 1424, "Unexpected cohort sizes.")
    check(scaffolds.isdisjoint(row[3] for row in test), "Shared scaffold")
    estimator = RandomForestClassifier(n_estimators=300, random_state=17, n_jobs=1)
    estimator.fit(base.features(train), [row[2] for row in train])
    scores = estimator.predict_proba(base.features(test))[:, 1]
    y = np.array([r[2] for r in test])
    groups = np.array([r[3] for r in test])
    eligible = np.array([not r[4] for r in test])
    metrics = base.evaluate(y, scores, groups)
    subset = base.evaluate(y[eligible], scores[eligible], groups[eligible])
    model = dict(format=1, rdkit=rdBase.rdkitVersion, sklearn=sklearn.__version__,
                 sources=hashes, train=len(train), parents=sorted(local.parent_id(k) for k in tr),
                 trees=[encode(t.tree_) for t in estimator.estimators_],
                 benchmark={k: metrics[k] for k in ("n", "roc_auc", "confusion", "brier")})
    raw = gzip.compress(json.dumps(model, separators=(",",":"), sort_keys=True).encode(), mtime=0)
    trees = json.loads(gzip.decompress(raw))["trees"]
    actual = [local.score(trees, local.FP.GetFingerprint(Chem.MolFromSmiles(row[1]))) for row in test]
    delta = float(np.max(np.abs(scores - actual)))
    check(delta <= 1e-12 and np.array_equal(scores >= .5, np.array(actual) >= .5),
          "Portable forest does not match sklearn")
    report = dict(training=dict(tc), evaluation=dict(ec), inputs=hashes, rdkit=model["rdkit"],
                  sklearn=model["sklearn"], all=metrics, excludingPeptideProxy=subset,
                  sha256=hashlib.sha256(raw).hexdigest(), maxExportDifference=delta)
    output.mkdir(parents=True, exist_ok=False)
    (output / local.MODEL.name).write_bytes(raw)
    (output / "benchmark.json").write_text(json.dumps(report, indent=2)+"\n")
    print(report["sha256"], len(raw), delta, metrics["roc_auc"], metrics["confusion"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("public", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.public, args.output)
