"""Frozen public pilot only. Run in the isolated BBB interpreter."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

BACKBONE = Chem.MolFromSmarts("[#7]-[C;X4]-[C](=[O])")
FRAGMENT = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
UNCHARGE = rdMolStandardize.Uncharger()
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def read_table(path, training):
    groups = defaultdict(list)
    counts = Counter()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for index, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
            counts["source"] += 1
            smi = row["Drug" if training else "SMILES"]
            label = {"0": 0, "1": 1}[row["Y"]] if training else {"BBB+": 1, "BBB-": 0}[row["BBB+/BBB-"]]
            counts["source_positive"] += label
            mol = Chem.MolFromSmiles(smi)
            if mol is None or not mol.GetNumAtoms():
                counts["invalid"] += 1
                continue
            if not training and len(Chem.GetMolFrags(mol)) > 1:
                counts["mixtures"] += 1
                continue
            parent = UNCHARGE.uncharge(FRAGMENT.choose(mol))
            key = Chem.MolToSmiles(parent, isomericSmiles=False)
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=parent, includeChirality=False)
            groups[key].append((index, smi, label, scaffold, len(mol.GetSubstructMatches(BACKBONE)) >= 2))
    return groups, counts


def filtered(groups, counts, known, scaffolds):
    rows = []
    for key, items in groups.items():
        if len({item[2] for item in items}) > 1:
            counts["conflicting_rows"] += len(items)
            continue
        counts["duplicates"] += len(items)-1
        if key in known:
            counts["shared_parents"] += 1
        elif items[0][3] in scaffolds:
            counts["shared_scaffolds"] += 1
        else:
            rows.append(items[0])
    counts["included"] = len(rows)
    return rows


def features(rows):
    return np.stack([FP.GetFingerprintAsNumPy(Chem.MolFromSmiles(row[1])) for row in rows])


def stats(y, p):
    return np.array([roc_auc_score(y, p), average_precision_score(y, p), np.mean((y-p)**2)])


def evaluate(y, p, scaffold, subgroup=False):
    n = len(y)
    pos = int(y.sum())
    report = dict(n=n, positive=pos, negative=n-pos, scaffolds=len(set(scaffold)))
    enough = min(pos, n-pos) >= (20 if subgroup else 30) and (subgroup or n >= 100)
    report["coverage"] = "sufficient counts" if enough else "insufficient counts"
    if not enough:
        return report
    calls = (p >= .5).astype(int)
    report["confusion"] = dict(zip(("tn","fp","fn","tp"), np.bincount(2*y+calls, minlength=4).tolist()))
    report["calibration"] = []
    bins = np.minimum(9, (p*10).astype(int))
    for i in range(10):
        mask = bins == i
        if mask.any():
            report["calibration"].append(dict(bin=i, n=int(mask.sum()), predicted=float(p[mask].mean()),
                                              observed=float(y[mask].mean())))
    estimates = stats(y, p)
    rng = np.random.default_rng(43)
    groups = defaultdict(list)
    for index, name in enumerate(scaffold):
        groups[name].append(index)
    blocks = list(groups.values())
    draws = []
    for _ in range(500):
        idx = np.concatenate([blocks[j] for j in rng.integers(len(blocks), size=len(blocks))])
        if len(np.unique(y[idx])) == 2:
            draws.append(stats(y[idx], p[idx]))
    report["bootstrap_draws"] = len(draws)
    for k, name in enumerate(("roc_auc", "average_precision", "brier")):
        report[name] = dict(value=float(estimates[k]), interval=(
            np.percentile(np.asarray(draws)[:, k], [2.5, 97.5]).tolist() if draws else None))
    return report


def run(public, out):
    import torch
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_MODELS_DIR

    torch.set_num_threads(4)
    torch.manual_seed(17)
    train_groups, tc = read_table(public / "bbb_martins.tab", True)
    test_groups, ec = read_table(public / "B3DB.tsv", False)
    if (tc["source"], tc["source_positive"], ec["source"], ec["source_positive"]) != (2039,1560,7807,4956):
        raise ValueError("Source balance mismatch")
    excluded = {items[0][3] for items in train_groups.values()}
    train = filtered(train_groups, tc, set(), set())
    test = filtered(test_groups, ec, set(train_groups), excluded)
    if not test or excluded.intersection(r[3] for r in test):
        raise ValueError("Empty evaluation or scaffold overlap")
    print("Martins", dict(tc), "B3DB", dict(ec), flush=True)
    forest = RandomForestClassifier(n_estimators=300, random_state=17, n_jobs=4)
    labels = np.array([r[2] for r in train])
    forest.fit(features(train), labels)
    y = np.array([r[2] for r in test])
    smiles = [r[1] for r in test]
    weights = {str(f.relative_to(DEFAULT_MODELS_DIR)):hashlib.sha256(f.read_bytes()).hexdigest()
               for f in sorted(Path(DEFAULT_MODELS_DIR).rglob("*.pt"))}
    model = ADMETModel(drugbank_path=None, include_physchem=False, num_workers=0)
    predictions = model.predict(smiles=smiles)
    if list(predictions.index) != smiles:
        raise ValueError("ADMET-AI changed record order or dropped records")
    scores = {
        "ADMET-AI": predictions["BBB_Martins"].to_numpy(dtype=float),
        "Random forest": forest.predict_proba(features(test))[:,1],
        "Prevalence": np.full(len(test), labels.mean()),
    }
    if any(not np.all((p >= 0) & (p <= 1)) for p in scores.values()):
        raise ValueError("Invalid class probability")
    with (out/"predictions.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["b3db_row","label","scaffold_sha256","peptide_proxy",*scores])
        for row, values in zip(test, zip(*scores.values())):
            writer.writerow([row[0],row[2],hashlib.sha256(row[3].encode()).hexdigest(),row[4],*values])
    scaffolds = np.array([r[3] for r in test])
    peptide = np.array([r[4] for r in test])
    return dict(training=dict(tc), evaluation=dict(ec), weights=weights, threshold=.5, abstentions=0,
                models={name:evaluate(y,p,scaffolds) for name,p in scores.items()},
                peptide={name:evaluate(y[peptide],p[peptide],scaffolds[peptide],True)
                         for name,p in scores.items()},
                limitation="Exact multitask training overlap is unknown. Insufficient evidence for "
                           "independent validation or brain exposure.")
