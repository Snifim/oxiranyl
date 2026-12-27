"""Opt-in 0.25 research build. Run offline from the repository root with approved inputs."""
import argparse
import base64
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
from rdkit import Chem, DataStructs, rdBase
import scipy
import sklearn
from sklearn import ensemble, linear_model, metrics, model_selection

from benchmarks import bbb_policy, bbb_sources, bbb_reporting as reporting
from chemflow import bbb_features as ft, bbb_panel as panel, local_bbb as legacy
from chemflow.custom import check

SEED = 250
ALGORITHMS = ("linear", "forest", "extraTrees")


def feature(s):
    try:
        fp, values = ft.features(s)
        return s, (fp, values)
    except (ValueError, RuntimeError):
        return s, None


def predict(model, x, binary):
    # A fixed tree reduction order prevents last-bit variation in Platt coefficients.
    if hasattr(model, "estimators_"):
        model.n_jobs = 1
    return model.predict_proba(x)[:,1] if binary else model.predict(x)


def fit(name, x, y, binary):
    if name == "linear":
        model = (linear_model.LogisticRegression(C=.2,solver="liblinear",random_state=SEED)
                 if binary else linear_model.Ridge(alpha=10.))
    else:
        clf, reg = ((ensemble.RandomForestClassifier,ensemble.RandomForestRegressor)
                    if name=="forest" else (ensemble.ExtraTreesClassifier,ensemble.ExtraTreesRegressor))
        model = (clf if binary else reg)(n_estimators=96,max_depth=16,max_features="sqrt",
                                         min_samples_leaf=2,random_state=SEED,n_jobs=2)
    return model.fit(x,y)


def encode(model, binary, scale):
    if not hasattr(model,"estimators_"):
        return dict(bias=float(np.ravel(model.intercept_)[0]),
                    weights=(np.ravel(model.coef_) / scale).tolist())
    trees = []
    for estimator in model.estimators_:
        t = estimator.tree_
        tree = []
        for i, col in enumerate(t.feature):
            if col == -2:
                v = t.value[i,0]
                tree.append(float(v[1]/sum(v) if binary else v[0]))
            else:
                check(t.children_left[i] == i+1, "Unexpected tree layout")
                tree.append([int(col),float(t.threshold[i]),int(t.children_right[i])])
        trees.append(tree)
    return dict(trees=trees)


def stats(y, p, binary):
    if not binary:
        return dict(n=len(y),mae=float(np.mean(abs(y-p))),rmse=float(np.sqrt(np.mean((y-p)**2))))
    return dict(n=len(y), positives=int(y.sum()), auc=float(metrics.roc_auc_score(y,p)),
                averagePrecision=float(metrics.average_precision_score(y,p)),brier=float(np.mean((y-p)**2)),
                bins=[dict(lower=j/10,n=int(mask.sum()),mean=float(p[mask].mean()),observed=float(y[mask].mean()))
                      for j in range(10) if (mask := np.minimum((10*p).astype(int),9)==j).any()])


def classify(p, sim, rule):
    labels = np.where(p >= rule["positive"], 1, np.where(p <= rule["negative"], 0, -1))
    return np.where(sim < rule["similarity"], -1, labels)


def train(task, rows, cache):
    binary = task not in ("logBB","kpuu")
    good = [r for r in rows if cache[r[0]]]
    bank = [cache[r[0]][0] for r in good]
    x = np.array([list(bank[i])+cache[r[0]][1] for i,r in enumerate(good)],dtype=float)
    y = np.array([r[1] for r in good])
    if task=="kpuu":
        check((y>0).all(), "Invalid Kp,uu")
        y = np.log10(y)
    g = np.array([r[3] for r in good])
    def folds(index):
        cls = model_selection.StratifiedGroupKFold if binary else model_selection.GroupKFold
        splitter=cls(n_splits=5,shuffle=True,random_state=SEED)
        for a,b in splitter.split(x[index],y[index],g[index]):
            tr,va=index[a],index[b]
            check(set(g[tr]).isdisjoint(g[va]),"Scaffold leak")
            yield tr,va
    idx=np.arange(len(y))
    dev,test = (idx,None) if task=="bbb" else next(folds(idx))
    # Constants specified in advance. No scaling fit across folds.
    scale=np.ones(x.shape[1])
    scale[-14:] = [400,4,90,3,6,6,2,1,3,30,1,1,4,1]
    scores={k:np.full(len(y),np.nan) for k in ALGORITHMS}
    sims=np.zeros(len(y))
    for tr,va in folds(dev):
        subset=[bank[i] for i in tr]
        for j in va:
            sims[j]=max(DataStructs.BulkTanimotoSimilarity(bank[j],subset))
        for name in ALGORITHMS:
            v=x/scale if name=="linear" else x
            scores[name][va]=predict(fit(name,v[tr],y[tr],binary),v[va],binary)
    comparison={k:stats(y[dev],p[dev],binary) for k,p in scores.items()}
    winner=min(ALGORITHMS,key=lambda k:-comparison[k]["auc"] if binary else comparison[k]["mae"])
    v=x/scale if winner=="linear" else x
    model=fit(winner,v[dev],y[dev],binary)
    output=encode(model,binary,scale)
    expected=predict(model,v,binary)
    if binary:
        cal = linear_model.LogisticRegression(random_state=SEED).fit(scores[winner][dev,None],y[dev])
        output["calibration"]=[float(cal.coef_[0,0]),float(cal.intercept_[0])]
        expected=cal.predict_proba(expected[:,None])[:,1]
    error=max(abs(panel.estimate(output,a)-b) for a,b in zip(x,expected))
    check(error<1e-10,"Serialized prediction mismatch")
    output.update(algorithm=winner,floor=float(np.quantile(sims[dev],.05)),
                  parents=[good[i][2] for i in dev],
                  bank=[base64.b64encode(DataStructs.BitVectToBinaryText(bank[i])).decode() for i in dev])
    report=dict(candidateN=len(rows),featureFailures=len(rows)-len(good),fit=len(dev),
                groups=len(set(g[dev])),algorithm=winner,similarityFloor=output["floor"],
                calibration=output.get("calibration"),development=comparison,serializationMaxError=error,
                fitSources=dict(Counter(good[i][4] for i in dev)))
    if test is not None:
        report["test"]=stats(y[test],expected[test],binary)
        report["test"]["constantLoss"]=float(np.mean((y[test]-y[dev].mean())**2) if binary
                                            else np.mean(abs(y[test]-np.median(y[dev]))))
        report["test"]["groups"]=len(set(g[test]))
    return output,report


def paired(y, groups, old, new):
    indices=[np.flatnonzero(groups==g) for g in sorted(set(groups))]
    rng=np.random.default_rng(SEED)
    samples=[]
    for _ in range(1000):
        ix=np.concatenate([indices[i] for i in rng.integers(len(indices),size=len(indices))])
        samples.append([bbb_policy.metrics(y[ix],calls[ix]) for calls in (old,new)])
    result={}
    for name in ("falsePositiveRate","precision","positiveRecall","coverage"):
        defined = [[v[name] for v in pair] for pair in samples
                   if all(v[name] is not None for v in pair)]
        if not defined:
            result[name] = dict(defined=0, undefined=len(samples), difference=None,
                                baseline=None, candidate=None)
            continue
        a,b=np.array(defined).T
        result[name]={k:np.quantile(v,[.025,.975]).tolist() for k,v in
                      (("baseline",a),("candidate",b),("difference",b-a))}
        result[name].update(defined=len(defined), undefined=len(samples)-len(defined))
    return result


def compare(data, cache, model, rule):
    rows=data["comparison"]
    old=legacy.load_model()
    index,_=legacy.load_policy(old)
    bank=[DataStructs.CreateFromBinaryText(base64.b64decode(a)) for a in index["fingerprints"]]
    newbank=[DataStructs.CreateFromBinaryText(base64.b64decode(a)) for a in model["bank"]]
    y=np.array([r[1] for r in rows])
    group=np.array([ft.identity(Chem.MolFromSmiles(r[0]))[1] for r in rows])
    base,base_sim,p,sim=[],[],[],[]
    for s,_,original in rows:
        fp=legacy.FP.GetFingerprint(Chem.MolFromSmiles(original))
        base.append(legacy.score(old["trees"],fp))
        base_sim.append(max(DataStructs.BulkTanimotoSimilarity(fp,bank)))
        if cache[s] is None:
            p.append(np.nan)
            sim.append(-1)
            continue
        q,desc=cache[s]
        p.append(panel.estimate(model,np.array(list(q)+desc)))
        sim.append(max(DataStructs.BulkTanimotoSimilarity(q,newbank)))
    base,p=np.array(base),np.array(p)
    valid=np.isfinite(p)
    incumbent=bbb_policy.predict(base,np.array(base_sim),index["rule"])
    new=classify(p,np.array(sim),rule)
    prior=bbb_policy.metrics(y,incumbent)
    locked=json.loads(Path("benchmarks/mac-bbb-024.json").read_text())["exploratory"]
    check(all(locked[k]==v for k,v in prior.items()), "Incumbent result drift")
    candidate = bbb_policy.metrics(y, new)
    roster = [(key, int(label), str(g)) for key, label, g in
              zip(data["comparisonIds"], y, group, strict=True)]
    def calls(scores, similarities, policy):
        return [(*row, *reporting.decision(float(score) if np.isfinite(score) else None,
                                          float(similarity), policy))
                for row, score, similarity in zip(roster, scores, similarities, strict=True)]
    first, second = calls(base, base_sim, index["rule"]), calls(p, sim, rule)
    for entries, decisions in ((first, incumbent), (second, new)):
        check(all(row[3] == (2 if call == -1 else call)
                  for row, call in zip(entries, decisions, strict=True)), "Inconsistent policy")
    transitions = reporting.paired(roster, first, second, (prior, candidate))
    transitions["policiesSHA256"] = reporting.fingerprint([index["rule"], rule])
    transitions["baselineModelSHA256"] = legacy.SHA256
    # Keep row-level decisions in the restricted output folder only.
    data["decisions"] = dict(roster=roster, baseline=first, candidate=second)
    transitions["decisionsSHA256"] = reporting.fingerprint(data["decisions"])
    return dict(transitions=transitions,eligible=len(rows),excluded=557,groups=len(set(group)),featureFailures=int((~valid).sum()),
                baseline=prior,candidate=candidate,simBelow=int(sum(np.array(sim)<rule["similarity"])-sum(~valid)),
                paired95=paired(y,group,incumbent,new),baselineCommon=stats(y[valid],base[valid],True),
                candidateCommon=stats(y[valid],p[valid],True))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=False)
    data=bbb_sources.read(args.folder)
    def local_only(name, obj):
        with (args.out/name).open("x", encoding="utf-8") as stream:
            json.dump(obj, stream, allow_nan=False, sort_keys=True, separators=(",", ":"))
    local_only("source-ledger.json", data["ledger"])
    ids=sorted({r[0] for rows in [*data["tasks"].values(),data["comparison"]] for r in rows})
    with ThreadPoolExecutor(3) as pool:
        cache=dict(pool.map(feature,ids))
    print(len(cache),"structures",flush=True)
    models={}
    evidence=dict(audit=data["audit"],models={},environment=dict(rdkit=rdBase.rdkitVersion,
                  sklearn=sklearn.__version__,numpy=np.__version__,scipy=scipy.__version__,
                  python=platform.python_version(),machine=platform.machine()),seed=SEED,
                  plan=sha256(Path("docs/bbb-025-plan.md").read_bytes()).hexdigest())
    for task in panel.ENDPOINTS:
        m,r=train(task,data["tasks"][task],cache)
        models[task]=m
        evidence["models"][task]=r
        print(task,r["algorithm"],r["fit"],flush=True)
    rule=dict(positive=.70,negative=.35,similarity=models["bbb"]["floor"])
    encode_json=lambda v:json.dumps(v,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    frozen=encode_json([models,rule])
    evidence["frozen"]=sha256(frozen).hexdigest()
    (args.out/"frozen.json").write_bytes(frozen)
    print("Locked",evidence["frozen"],flush=True)
    evidence["comparison"]=compare(data,cache,models["bbb"],rule)
    evidence["comparison"]["transitions"]["candidateBundleSHA256"] = evidence["frozen"]
    local_only("paired-decisions.json", data["decisions"])
    print(evidence["comparison"]["candidate"],flush=True)
    obj=dict(format=1,rdkit=rdBase.rdkitVersion,columns=ft.COLUMNS,models=models,rule=rule,
             evidence=evidence,references=data["references"],sources=data["sources"])
    bundle=gzip.compress(encode_json(obj),mtime=0)
    (args.out/"bbb-panel.json.gz").write_bytes(bundle)
    (args.out/"mac-bbb-025.json").write_text(json.dumps(dict(evidence,bundle=sha256(bundle).hexdigest(),
          rule=rule,references=len(data["references"])),allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    main()
