"""Opt-in frozen molecular encoders, offline. No saved weights or row-level predictions."""
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
import scipy
from scipy.special import expit
import sklearn
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.utils.class_weight import compute_sample_weight

from benchmarks import bbb_nested_092 as prior, bbb_neural as rules, bbb_reporting as reporting
from benchmarks.expand_bbb import packed, pinned, research
from benchmarks.exposure_103 import PLAN, MANIFEST
from chemflow.custom import check

BANK = "567df8615389dcacec75e993da2b994603479a3026d1d7821f83b9bd232530f8"
EXPOSURE = "1c3a970ba4f68daf8996e323cf0195a9cbf72f0d3cdfffa1a04aed18a770d26b"
LEDGER = "de7ab25aa1c93ca150a3ad40d1be5636aa76092b80d3219c1ebe890a07f4d12e"
PREVIOUS = "b3dda073d876e05aeb216d9bacd1e17c1e956f030a7f4189a1b5123814895b6d"
HISTORICAL = "5f96df44919d4a6ee184bb68f9b8beb6c3752e5f18d8c9906629a7f9e3161f81"
SEEDS = (103,104,105)
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=512,includeChirality=True)
WIDTH = 16
EPOCHS = 30


def bits(states):
    return np.stack([FP.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in states]).astype(np.float64)


def initialize(features, freq, rng):
    limit = np.sqrt(6/(features+WIDTH))
    return [rng.uniform(-limit,limit,(features,WIDTH)),np.zeros(WIDTH),
            rng.uniform(-limit,limit,(WIDTH,features)),np.log(freq)-np.log1p(-freq)]


def encode(x, params):
    return np.tanh(x @ params[0] + params[1])


def objective(x, mask, freq, params, *, gradient=True):
    check(mask.dtype==np.bool_ and x.shape==mask.shape and mask.any(),"Invalid mask")
    check(all(np.isfinite(p).all() for p in params),"Nonfinite parameters")
    corrupt = np.where(mask,freq,x)
    h = encode(corrupt,params)
    logits = h @ params[2] + params[3]
    check(np.isfinite(logits).all(),"Nonfinite logits")
    loss = np.mean(np.logaddexp(0.,logits[mask])-x[mask]*logits[mask])
    check(np.isfinite(loss),"Nonfinite reconstruction loss")
    if not gradient:
        return float(loss)
    err = (expit(logits)-x)*mask/mask.sum()
    hidden = (err @ params[2].T)*(1.-h*h)
    grads = [corrupt.T @ hidden, hidden.sum(axis=0), h.T @ err, err.sum(axis=0)]
    check(all(np.isfinite(p).all() for p in grads),"Nonfinite gradients")
    return loss, grads


def pretrain(x, seed, epochs=EPOCHS):
    check(x.ndim==2 and len(x)>0 and np.isin(x,[0.,1.]).all(),"Invalid binary matrix")
    rng = np.random.default_rng(seed)
    freq = (x.sum(axis=0)+.5)/(len(x)+1)
    params = initialize(x.shape[1],freq,rng)
    initial = [p.copy() for p in params]
    mean, var = ([np.zeros_like(p) for p in params] for _ in range(2))
    step = 0
    for _ in range(epochs):
        order = rng.permutation(len(x))
        for start in range(0,len(x),128):
            batch=x[order[start:start+128]]
            mask=rng.random(batch.shape)<.20
            _, grads=objective(batch,mask,freq,params)
            step+=1
            for i,g in enumerate(grads):
                mean[i]=.9*mean[i]+.1*g
                var[i]=.999*var[i]+.001*g*g
                params[i]-=.003*(mean[i]/(1-.9**step))/(np.sqrt(var[i]/(1-.999**step))+1e-8)
    check(step>0 and all(np.isfinite(p).all() for p in params),"Invalid fitted weights")
    return initial,params,freq


def held_loss(x, freq, params):
    rng=np.random.default_rng(7103)
    baseline=[p.copy() for p in params]
    baseline[2].fill(0)
    baseline[3]=np.log(freq)-np.log1p(-freq)
    results=[]
    for _ in range(5):
        mask=rng.random(x.shape)<.2
        results.append([objective(x,mask,freq,p,gradient=False) for p in (baseline,params)])
    base,loss=np.mean(results,axis=0)
    return dict(frequencyLoss=float(base),maskedLoss=float(loss),improved=bool(loss<base))


def probe(x,y,groups,partition):
    check(x.ndim==2 and np.isfinite(x).all() and len(x)==len(y)==len(groups)
          and set(y.tolist())=={0,1},"Invalid probe inputs")
    fit,cal,test=(np.asarray(partition[k]) for k in ("fit","calibration","assessment"))
    all_idx=np.concatenate((fit,cal,test))
    check(all_idx.dtype.kind in "iu" and sorted(all_idx.tolist())==list(range(len(y))),"Incomplete partition")
    seen=set()
    for idx in (fit,cal,test):
        ids=set(groups[idx])
        check(seen.isdisjoint(ids) and len(set(y[idx]))==2,"Overlapping or one-class split")
        seen.update(ids)
    z=StandardScaler().fit(x[fit]).transform(x)
    model=LogisticRegression(C=.2,solver="liblinear",random_state=100)
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        model.fit(z[fit],y[fit],sample_weight=compute_sample_weight("balanced",y[fit]))
    scores=model.predict_proba(z)[:,1]
    check(np.isfinite(scores).all() and scores.min()>=0 and scores.max()<=1,"Invalid probe outputs")
    return scores


def summarize(y, g, roster, partitions, methods, similarities, floors, flags):
    calls={k:rules.calls(roster,s,similarities,floors) for k,s in methods.items()}
    control=float(np.mean((methods["prevalence"]-y)**2))
    out=[]
    for name,s in methods.items():
        if name=="prevalence":
            continue
        c=calls[name]
        m=reporting.paired(roster,calls["raw"],c)["candidate"]
        brier=float(np.mean((s-y)**2))
        failed=rules.failures(m,brier,control)
        absent=[j for j,p in enumerate(partitions,1)
                if not {0,1}.issubset(c[k][3] for k in p["assessment"])]
        if absent:
            failed.append("missing call direction")
        if name=="calibrated" and any(any(f.values()) for f in flags):
            failed.append("calibration reach or reversal")
        comparisons={}
        if name in ("learned","calibrated"):
            for ref in ("random","bits","raw","pca","descriptors"):
                paired=reporting.paired(roster,calls[ref],c)
                delta=prior.intervals(y,g,calls[ref],c,methods[ref],s)
                ci=delta["eligibleFPR"]["ci"]
                if ref in ("random","bits") and (ci is None or ci[1]>=0):
                    failed.append(("higher FPR vs " if ci and ci[0]>0 else "unproven FPR gain vs ")+ref)
                comparisons[ref]=dict(delta=delta,transitions={k:paired[k] for k in
                    ("order","rows","columns","trueNegativeClass","truePositiveClass")})
        bins=[]
        for lo in range(5):
            ix=np.minimum((s*5).astype(int),4)==lo
            bins.append(dict(n=int(ix.sum()),positives=int(y[ix].sum()),
                             average=float(s[ix].mean()) if ix.any() else None))
        out.append(dict(method=name,auc=float(roc_auc_score(y,s)),brier=brier,
                        positiveAP=float(average_precision_score(y,s)),
                        negativeAP=float(average_precision_score(1-y,1-s)),metrics=m,bins=bins,
                        failed=failed,missingDirectionFolds=absent,comparisons=comparisons))
    return out,control


def verify_bank(bank, split):
    check(len(bank)==len({r[0] for r in bank})==len({r[1] for r in bank}) and
          all(type(r[3]) is bool and r[3]==(int(r[2],16)%5==0) for r in bank),"Invalid sample membership")
    for i,k in enumerate(("fit","held")):
        p=[r for r in bank if r[3]==i]
        check(len(p)==split[k]["n"] and len(p)>=(100 if i else 500) and
              prior.digest(p)==split[k]["membership"],"Representation partition changed")


def pretraining_gate(checks, rows):
    check(tuple(r["seed"] for r in checks)==SEEDS,"Missing or reordered encoder")
    passed=all(r["maskedLoss"]<r["frequencyLoss"] for r in checks)
    if not passed:
        for r in rows:
            if r["method"] in ("learned","calibrated"):
                r["failed"].append("masked reconstruction")
    return passed


def fold_evidence(folds):
    return [dict(floor=f["floor"], **{role:f[role]["membership"]
        for role in ("fit","calibration","assessment")}) for f in folds]


def comparison_inputs(folder):
    evidence=json.loads(pinned(folder/"exposure.json",EXPOSURE))
    check(evidence["manifest"]==MANIFEST and evidence["plan"]==PLAN,"Exposure provenance drift")
    pinned(folder/"assays-local.json",LEDGER)
    return json.loads(pinned(folder/"zinc-local.json",BANK)),evidence["zinc"]


def compare(records,bank,split):
    verify_bank(bank,split)
    check(len(records)==132,"Development drift")
    previous=json.loads(pinned(Path("benchmarks/bbb-neural-0102.json"),PREVIOUS))
    old=json.loads(pinned(Path("benchmarks/mac-bbb-092.json"),HISTORICAL))
    scores,sim,floors,folds,parts=prior.nested(records)
    roles=fold_evidence(folds)
    check(roles==fold_evidence(old["folds"]),"Historical roles or similarity floors changed")
    hashes=[f["assessment"]["membership"] for f in folds]
    check(previous["audit"]==prior.AUDIT and hashes==previous["assessmentSHA256"],"Assessment split drift")
    roster=[(r[2],r[1],g) for r,g in records]
    y=np.array([r[1] for r in roster])
    g=np.array([r[2] for r in roster])
    check(len(set(g))==108 and int(y.sum())==114,"Cohort drift")
    train,held=(bits([r[1] for r in bank if r[3]==side]) for side in (False,True))
    x=bits([r[0] for r,_ in records])
    fixed=dict(bits=x,descriptors=np.asarray([research.encode(r[0])[1] for r,_ in records]),
               pca=PCA(n_components=WIDTH,svd_solver="full").fit(train).transform(x))
    learned,random,checks=[],[],[]
    for seed in SEEDS:
        init,trained,freq=pretrain(train,seed)
        learned.append(encode(x,trained))
        random.append(encode(x,init))
        checks.append(dict(seed=seed,**held_loss(held,freq,trained)))
        print("Completed encoder",seed,flush=True)

    methods={k:scores[k] for k in ("raw","prevalence")}
    for name in [*fixed,"random","learned","calibrated"]:
        methods[name]=np.full(len(y),np.nan)
    by_seed=np.full((len(SEEDS),len(y)),np.nan)
    flags=[]
    for p in parts:
        idx=p["assessment"]
        for k,matrix in fixed.items():
            methods[k][idx]=probe(matrix,y,g,p)[idx]
        methods["random"][idx]=np.mean([probe(v,y,g,p)[idx] for v in random],axis=0)
        ensemble=np.stack([probe(v,y,g,p) for v in learned])
        by_seed[:,idx]=ensemble[:,idx]
        pred=ensemble.mean(axis=0)
        methods["learned"][idx]=pred[idx]
        calibrated,transform=prior.calibrate(pred,y,p["calibration"],"logit")
        methods["calibrated"][idx]=calibrated[idx]
        flags.append(rules.calibration_flags(transform))
    rows,control=summarize(y,g,roster,parts,methods,sim,floors,flags)
    for name,baseline in zip(("raw","descriptors"),previous["rows"][:2],strict=True):
        r=next(r for r in rows if r["method"]==name)
        check(r["metrics"]==baseline["metrics"] and abs(r["brier"]-baseline["brier"])<1e-9,
              "Historical control changed")
    seed_calls=np.asarray([[r[3] for r in rules.calls(roster,p,sim,floors)] for p in by_seed])
    for i,row in enumerate(checks):
        row.update(tp=int(((seed_calls[i]==1)&(y==1)).sum()),fp=int(((seed_calls[i]==1)&(y==0)).sum()),
                   deferred=int((seed_calls[i]==2).sum()),
                   deferredPositive=int(((seed_calls[i]==2)&(y==1)).sum()),
                   deferredNegative=int(((seed_calls[i]==2)&(y==0)).sum()))
        row.update(eligibleRecall=dict(numerator=row["tp"],denominator=int(y.sum()),rate=row["tp"]/int(y.sum())))
    passed=pretraining_gate(checks,rows)
    return dict(schema="oxiranyl-zinc-encoder/1",plan=PLAN,manifest=MANIFEST,audit=prior.AUDIT,
                pretrainingGate=passed,splitEvidence=roles,exposure=EXPOSURE,
                numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,rdkit=rdBase.rdkitVersion,
                rows=rows,pretraining=checks,assessmentSHA256=hashes,zinc=split,n=len(roster),
                positives=int(y.sum()),negatives=int(len(y)-y.sum()),groups=len(set(g)),
                calibrationFlags=flags,prevalenceBrier=control,
                variableCalls=int((np.ptp(seed_calls,axis=0)>0).sum()),primary="0.24",promoted=False,
                limits="Previously inspected development data. Fixed prediction intervals exclude refitting.")


if __name__=="__main__":
    pinned(Path("docs/bbb-0103-plan.md"),PLAN)
    folder=Path(sys.argv[1])
    audit=json.loads(pinned(Path(sys.argv[2]),prior.AUDIT))
    bank,split=comparison_inputs(folder)
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        out=compare(audit["records"],bank,split)
    with Path(sys.argv[3]).open("xb") as f:
        f.write(packed(out)+b"\n")
