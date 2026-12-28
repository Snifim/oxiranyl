"""Check frozen public aggregate arithmetic and source linkage without scientific tools."""
from hashlib import sha256
import json
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError("Inconsistent 0.103 evidence: " + reason)


def exposure(d, q):
    c=d["chemistry"]
    require(c["binaryLabelsAdded"]==c["admittedForTraining"]==q["admittedForTraining"]==0,"admission")
    require([v["endpoint"] for v in c["views"]]==["total","unbound"],"order of ratios")
    require(sum(v["inventory"]["n"] for v in c["views"])==c["inventory"]["n"]==q["rows"],"intake")
    for v in c["views"]:
        require(sum(v["reasons"].values())==v["inventory"]["n"] and
                sum(v["chemicalReview"].values())==v["reasons"]["screened"]==v["screen"]["n"] and
                v["structure"]["n"]==v["rat"]["n"]+v["mouse"]["n"]==v["chemicalReview"]["screened"],
                "screen denominators")
    require([r["document"] for r in c["examples"]]==["CHEMBL1795238","CHEMBL6074702"],"protocol order")
    for x in c["examples"]:
        require(x["pairs"]==x["pairedTotal"]["n"]==x["pairedUnbound"]["n"]==x["unbound"]["n"]
                <=x["total"]["n"]<=x["totalRows"],"pair denominators")
        require(0<=x["lower"]<=x["pairs"] and 0<=x["structureReadyPairs"]<=x["pairs"],"pair screen")
        require(x["totalRows"]==x["absentUnbound"]+x["unboundRows"] and
                x["unboundRows"]==x["explicitMissingUnbound"]+x["unbound"]["n"],"missing values")
        for k in ("total","unbound","pairedTotal","pairedUnbound"):
            r=x[k]
            require(0<r["minimum"]<=r["median"]<=r["maximum"],"ratio range")
    counts=q["disposition"]
    require(sum(counts.values())==q["groups"]==q["bothEndpoints"]+counts["totalOnly"]+counts["unboundOnly"]
            and counts["protocolReview"]==q["inAnchorAssays"]+q["outsideAnchorAssays"]
            and q["inAnchorAssays"]==sum(x["structureReadyPairs"] for x in c["examples"]),"review groups")
    z=d["zinc"]
    require(z["fit"]["n"]+z["held"]["n"]+sum(z["excluded"].values())==z["received"]<=z["requested"],
            "ZINC selection")


def decisions(d):
    require(d["promoted"] is False and d["primary"]=="0.24","promotion")
    n,neg,pos=d["n"],d["negatives"],d["positives"]
    require(n==neg+pos==132 and neg==18 and d["groups"]==108,"historical cohort")
    rows={r["method"]:r for r in d["rows"]}
    require(set(rows)=={"raw","bits","pca","descriptors","random","learned","calibrated"}
            and len(rows)==len(d["rows"]),"arms")
    counts={}
    for method,row in rows.items():
        m=row["metrics"]
        tn,fp,fn,tp=(m[k] for k in ("tn","fp","fn","tp"))
        counts[method]=[[tn,fp,neg-tn-fp],[fn,tp,pos-fn-tp]]
        require(all(type(x) is int and x>=0 for side in counts[method] for x in side),"class counts")
        require(m["uncertainPositive"]==pos-fn-tp and m["uncertain"]==n-tn-fp-fn-tp and
                sum(m["reasons"].values())==m["uncertain"] and row["failed"],"deferrals or holds")
        for k,a,b in [("eligibleFPR",fp,neg),("eligibleRecall",tp,pos),("precision",tp,tp+fp),
                      ("positiveCoverage",tp+fn,pos),("negativeCoverage",tn+fp,neg),
                      ("coverage",tp+tn+fp+fn,n)]:
            require(m[k]==dict(numerator=a,denominator=b,rate=a/b if b else None),k)
        require(sum(x["n"] for x in row["bins"])==n and sum(x["positives"] for x in row["bins"])==pos,
                "calibration bins")
    for candidate in ("learned","calibrated"):
        refs=rows[candidate]["comparisons"]
        require(set(refs)==set(rows)-{"learned","calibrated"},"controls")
        for baseline,delta in refs.items():
            t=delta["transitions"]
            require(t["order"]==["negative","positive","deferred"] and t["rows"]=="baseline" and
                    t["columns"]=="candidate","transition axes")
            for i,k in enumerate(["trueNegativeClass","truePositiveClass"]):
                matrix=t[k]
                require(len(matrix)==3 and all(len(v)==3 and all(type(x) is int and x>=0 for x in v)
                        for v in matrix) and list(map(sum,matrix))==counts[baseline][i] and
                        list(map(sum,zip(*matrix)))==counts[candidate][i],"transition counts")
            for value in delta["delta"].values():
                low,high=value["ci"]
                require(-1<=low<=high<=1 and 0<=value["undefined"]<=500,"interval")
    pre=d["pretraining"]
    require([x["seed"] for x in pre]==[103,104,105] and d["pretrainingGate"] is True and
            all(x["improved"] is True and 0<x["maskedLoss"]<x["frequencyLoss"]
                and x["deferred"]==x["deferredPositive"]+x["deferredNegative"] and
                x["eligibleRecall"]==dict(numerator=x["tp"],denominator=pos,rate=x["tp"]/pos) for x in pre),
            "seed evidence")


def check(root):
    base=root/"benchmarks"
    def load(stem):
        return json.loads((base/(stem+".json")).read_bytes())
    def digest(path):
        return sha256(path.read_bytes()).hexdigest()
    x=load("exposure-0103")
    q=load("exposure-review-0103")
    d=load("representation-0103")
    require(d["manifest"]==x["manifest"]==digest(base/"exposure-sources-0103.json")
            and d["plan"]==x["plan"]==digest(root/"docs/bbb-0103-plan.md")
            and d["exposure"]==digest(base/"exposure-0103.json") and x["zinc"]==d["zinc"],"provenance")
    previous=load("bbb-neural-0102")
    old=load("mac-bbb-092")
    require(d["audit"]==old["audit"]==previous["audit"] and
            d["assessmentSHA256"]==previous["assessmentSHA256"] and
            d["splitEvidence"]==[dict(floor=f["floor"],**{k:f[k]["membership"]
                for k in ("fit","assessment","calibration")}) for f in old["folds"]],"partitions")
    exposure(x,q)
    decisions(d)


if __name__=="__main__":
    check(Path(__file__).resolve().parents[1])
    print("Frozen aggregate arithmetic, transitions, split and provenance checks passed")
