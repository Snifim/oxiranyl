"""Retrospective paired logD errors on the exact 0.91 supported holdout."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from benchmarks import expand_bbb as b
from benchmarks.logd_091 import SOURCE

LEDGER = "5a688a18f2c3c482dc38b02b5baa698132d2f30f42da4ea7b0627eeda483b7eb"


def contrasts(e, baseline, groups):
    _, idx = np.unique(groups, return_inverse=True)
    rows = np.stack([np.bincount(idx), np.bincount(idx, weights=e-baseline)], axis=1)
    rng = np.random.default_rng(260)
    values = []
    for _ in range(100):
        draws = rng.integers(len(rows), size=(100,len(rows)))
        n, diff = rows[draws].sum(axis=1).T
        values.extend(diff/n)
    return dict(n=len(e), groups=len(rows), largest=int(max(rows[:,0])),
                mae=float(e.mean()), medianMAE=float(baseline.mean()), change=float((e-baseline).mean()),
                conditional95=np.percentile(values, [2.5,97.5]).tolist())


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("source",type=Path)
    cli.add_argument("bundle",type=Path)
    args = cli.parse_args()
    original = json.loads(Path("benchmarks/logd-091.json").read_text())
    b.pinned(args.source, SOURCE)
    bank = json.loads(gzip.decompress(b.pinned(args.bundle/"logd-091.json.gz", original["digest"])))
    ledger = json.loads(b.pinned(args.bundle/"local-only.json", LEDGER))
    b.check(rdBase.rdkitVersion == bank["rdkit"] and bank["source"] == SOURCE, "Wrong runtime or data")
    split = {i:(code, tag) for i,code,tag in ledger}
    fp = [DataStructs.CreateFromBinaryText(b.base64.b64decode(x[3])) for x in bank["refs"]]
    median = np.median([x[1] for x in bank["refs"]])
    keys, errors, baseline, supported, fit, test = [], [], [], [], [], []
    with args.source.open(newline="", encoding="utf-8-sig") as stream:
        for i,row in enumerate(csv.DictReader(stream, strict=True),1):
            code, tag = split[i]
            b.check(code == row["CMPD_CHEMBLID"], "Changed holdout identity")
            if tag not in ("fit","holdout"):
                continue
            s = b.src.accepted(row["smiles"])
            t,h = b.family(s)
            p,g = b.ft.identity(Chem.MolFromSmiles(s))
            (fit if tag == "fit" else test).append(len(keys))
            keys.append(("p:"+p,"p:"+t,"g:"+g,"g:"+h,b.skeleton(s)))
            if tag == "holdout":
                vec, values = b.research.encode(s)
                obs = float(row["exp"])
                score = b.bbb_panel.estimate(bank["params"],list(vec)+values)
                errors.append(abs(score-obs))
                baseline.append(abs(median-obs))
                supported.append(max(DataStructs.BulkTanimotoSimilarity(vec,fp))>=bank["floor"])
    groups = np.array(b.components(keys))
    b.check(set(groups[fit]).isdisjoint(groups[test]),"Component leakage")
    e, m, held, ok = np.array(errors), np.array(baseline), groups[test], np.array(supported)
    b.check(len(e)==original["test"] and ok.sum()==original["supported"]
            and abs(e.mean()-original["mae"])<1e-10 and abs(e[ok].mean()-original["supportedMAE"])<1e-10
            and abs(m.mean()-original["medianMAE"])<1e-10, "Holdout parity failure")
    print(json.dumps(dict(model=original["digest"],ledger=LEDGER,all=contrasts(e,m,held),
                          supported=contrasts(e[ok],m[ok],held[ok])),indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
