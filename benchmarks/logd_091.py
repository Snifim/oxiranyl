"""Offline ChEMBL logD 7.4 comparator, build only. See docs/logd-091-plan.md."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import gzip
import json
import math
from hashlib import sha256
import numpy as np
from rdkit import DataStructs, Chem, rdBase
from sklearn.model_selection import GroupKFold
from benchmarks import expand_bbb as b

SOURCE = "aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd"


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=False)
    b.pinned(Path("docs/logd-091-plan.md"),"136cc439b3892523016cecb8b5c407a2fa76f3c930a66eec782bb7e69c084b92")
    b.pinned(args.source,SOURCE)
    groups=defaultdict(list)
    audit=Counter()
    ledger=[]
    with args.source.open(newline="",encoding="utf-8-sig") as file:
        reader=csv.DictReader(file,strict=True)
        b.check(reader.fieldnames==["CMPD_CHEMBLID","exp","smiles"],"Wrong columns.")
        for i,row in enumerate(reader,1):
            code=row["CMPD_CHEMBLID"]
            value=float(row["exp"])
            b.check(code.startswith("CHEMBL") and code[6:].isdigit() and math.isfinite(value), "Invalid observation.")
            try:
                s=b.src.accepted(row["smiles"])
                b.research.encode(s)
                t,h=b.family(s)
            except (ValueError, RuntimeError):
                audit["unsupported"]+=1
                ledger.append((i,code,"unsupported"))
                continue
            p,g=b.ft.identity(Chem.MolFromSmiles(s))
            groups[s].append((i,code,value,p,("p:"+p,"p:"+t,"g:"+g,"g:"+h,b.skeleton(s))))
    records=[]
    for s,items in groups.items():
        if len({r[2] for r in items})!=1:
            audit["conflict"]+=len(items)
            ledger.extend((i,code,"conflict") for i,code,*_ in items)
            continue
        audit["duplicate"]+=len(items)-1
        ledger.extend((i,code,"duplicate") for i,code,*_ in items[1:])
        records.append(items[0]+(s,))
    b.check(len(records)+sum(audit.values())==4200,"Ledger mismatch.")
    ids=np.array(b.components([r[4] for r in records]))
    y=np.array([r[2] for r in records])
    tr,te=next(GroupKFold(5,shuffle=True,random_state=91).split(y,y,ids))
    b.check(set(ids[tr]).isdisjoint(ids[te]),"Overlap.")
    encoded=[b.research.encode(r[-1]) for r in records]
    x=np.array([list(fp)+desc for fp,desc in encoded])
    model=b.fit.fit("extraTrees",x[tr],y[tr],False)
    predicted=b.fit.predict(model,x[te],False)
    params=b.fit.encode(model,False,None)
    bank=[encoded[i][0] for i in tr]
    parity=max(abs(b.bbb_panel.estimate(params,vec)-expected) for vec,expected in zip(x[te],predicted))
    b.check(parity<1e-10,"Regression serialization mismatch.")
    refs=[[records[i][1],records[i][2],records[i][3],
           b.base64.b64encode(DataStructs.BitVectToBinaryText(encoded[i][0])).decode()] for i in tr]
    ok=np.array([max(DataStructs.BulkTanimotoSimilarity(encoded[i][0],bank))>=.35 for i in te])
    raw=gzip.compress(b.packed(dict(rdkit=rdBase.rdkitVersion,params=params,refs=refs,source=SOURCE,floor=.35)),mtime=0)
    (args.out/"logd-091.json.gz").write_bytes(raw)
    err=abs(predicted-y[te])
    for label,idx in (("fit",tr),("holdout",te)):
        ledger.extend((records[i][0],records[i][1],label) for i in idx)
    (args.out/"local-only.json").write_bytes(b.packed(ledger))
    report=dict(source=SOURCE, rows=4200,audit=dict(audit),fit=len(tr),test=len(te),
                digest=sha256(raw).hexdigest(),mae=float(err.mean()),supported=int(ok.sum()),
                supportedMAE=float(err[ok].mean()) if ok.any() else None, parity=parity,
                medianMAE=float(abs(y[te]-np.median(y[tr])).mean()),floor=.35,
                plan=sha256(Path("docs/logd-091-plan.md").read_bytes()).hexdigest())
    print(report)
    (args.out/"logd-091.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__=="__main__":
    main()
