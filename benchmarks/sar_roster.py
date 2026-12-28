"""Outcome-blind SAR planning control on invented linkage keys. Never dispatch a model."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
import re
from statistics import median

FIELDS = set(("id split context publication family parent series scaffold acyclic fingerprint "
              "kind identity neutral singleComponent assignedStereo fingerprintProfile material rights comparable independent replicates uncertainty sdMicroLog").split())
VERIFIED = ("identity","neutral","singleComponent","assignedStereo","material","rights","comparable","independent","uncertainty")
SPLITS = ("development","holdout")


def key(s):
    if type(s) is not str:
        return ""
    text=" ".join(s.split()).casefold()
    return text if re.fullmatch("[a-z0-9][a-z0-9._/ -]{0,127}",text) and text not in (
        "unknown","none","na","n/a","unresolved","null","missing","not reported") else ""


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def near(a,b):
    return 20*(a & b).bit_count() >= 19*(a | b).bit_count()


def screen(rows):
    require(type(rows) is list and 1<=len(rows)<=1500,"One bounded, fictional roster required")
    indexed={}
    errors=defaultdict(set)
    seen=defaultdict(list)
    bits={}
    for row in rows:
        require(type(row) is dict and set(row)==FIELDS,"Expected outcome-free metadata only")
        i=key(row["id"])
        require(i and i not in indexed and row["split"] in SPLITS,"Invalid ID or partition")
        require(row["kind"] in ("point","bound","absent"),"Unknown observation class")
        require(all(row[k] is None or type(row[k]) is bool for k in (*VERIFIED,"acyclic")),
                "Expected explicit review flags")
        require(all(row[k] is None or type(row[k]) is str for k in
                    ("context","publication","family","parent","series","scaffold","fingerprint")),
                "Expected opaque grouping keys")
        require(all(row[k] is None or type(row[k]) is int and 0<=row[k]<=10**9 for k in
                    ("replicates","sdMicroLog")),"Invalid replicate or noise count")
        indexed[i]=row
        for field in ("context","publication","family","parent","series"):
            identifier=key(row[field])
            if identifier:
                seen[field,identifier].append(i)
            else:
                errors[i].add("Unresolved "+field)
        scaffold=key(row["scaffold"])
        if scaffold:
            seen["scaffold",scaffold].append(i)
        if not (row["acyclic"] is True and row["scaffold"]=="" or row["acyclic"] is False and scaffold):
            errors[i].add("Unresolved scaffold")
        fp=row["fingerprint"]
        if row["fingerprintProfile"]!="morgan-r2-2048-v1":
            errors[i].add("Unsupported fingerprint convention")
        elif fp and re.fullmatch("[0-9a-f]{512}",fp) and int(fp,16):
            bits[i]=int(fp,16)
        else:
            errors[i].add("Unresolved fingerprint")
        for k in VERIFIED:
            if row[k] is not True:
                errors[i].add("Unverified "+k)
        if (row["replicates"] or 0)<2:
            errors[i].add("Insufficient independent replicates")
        if row["sdMicroLog"] is None:
            errors[i].add("Missing propagated SD")
        if row["kind"]!="point":
            errors[i].add("No point observation")

    ids=sorted(indexed)
    parent={i:i for i in ids}
    def root(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i

    def join(i,j):
        left,right=sorted((root(i),root(j)))
        parent[right]=left

    def flag(group,message):
        for i in group:
            errors[i].add(message)

    if len({key(r["context"]) for r in rows})!=1:
        flag(ids,"Mixed assay contexts")
    for (field,_),group in seen.items():
        if field in ("series","parent","scaffold"):
            for j in group[1:]:
                join(group[0],j)
        if field=="parent" and len(group)>1:
            flag(group,"Repeated nonstereo parent")
        if field in ("publication","family") and len({indexed[i]["split"] for i in group})>1:
            flag(group,"Publication family crosses split")
        if field=="publication" and len({key(indexed[i]["family"]) for i in group})>1:
            flag(group,"Conflicting publication families")
    pairs=0
    collisions=0
    for n,i in enumerate(ids):
        if i not in bits:
            continue
        for j in ids[:n]:
            if j in bits and near(bits[i],bits[j]):
                join(i,j)
                pairs+=1
                if bits[i]==bits[j] and key(indexed[i]["parent"])!=key(indexed[j]["parent"]):
                    collisions+=1
                    flag((i,j),"Exact fingerprint collision needs review")
    groups=defaultdict(list)
    for i in ids:
        groups[root(i)].append(i)
    for group in groups.values():
        if len({indexed[i]["split"] for i in group})!=1:
            flag(group,"Linked structures cross split")
        if len({key(indexed[i]["series"]) for i in group})!=1:
            flag(group,"Linked series need regrouping")

    summary={}
    holds=set()
    for split,minimum,series in (("development",60,6),("holdout",20,3)):
        block=[i for i in ids if indexed[i]["split"]==split]
        eligible=[i for i in block if not errors[i]]
        count=len({key(indexed[i]["series"]) for i in eligible})
        summary[split]=dict(raw=len(block),eligibleParents=len(eligible),eligibleSeries=count,
                            shortfallParents=max(0,minimum-len(eligible)),shortfallSeries=max(0,series-count))
        if len(eligible)<minimum or count<series:
            holds.add(split+" below planning minimum")
    ignored={"No point observation"}
    # A censored or absent outcome with complete linkage remains in the denominator.
    # Quality gaps require adjudication even when an unrelated row meets the floor.
    for i in ids:
        if indexed[i]["kind"]=="point":
            holds.update(errors[i])
        else:
            holds.update(x for x in errors[i]-ignored if x not in
                         {"Unverified uncertainty","Insufficient independent replicates",
                          "Missing propagated SD","Unverified independent"})
    dev=[i for i in ids if indexed[i]["split"]=="development" and not errors[i]]
    # Grouped development only. An exact threshold comparison avoids float rounding.
    supported=sum(any(root(i)!=root(j) and
                      5*(bits[i]&bits[j]).bit_count()>=2*(bits[i]|bits[j]).bit_count()
                      for j in dev) for i in dev)
    if not dev or 5*supported<4*len(dev):
        holds.add("Insufficient grouped development support")
    noise=[indexed[i]["sdMicroLog"] for i in dev]
    mid=median(noise) if noise else None
    if mid is None or mid>300000:
        holds.add("Development variability exceeds limit or is unavailable")
    roster=json.dumps([indexed[i] for i in ids],sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    return dict(schema="oxiranyl-invented-sar-roster/1",scope="Synthetic linkage controls only",
                rosterSHA256=sha256(roster).hexdigest(),summary=summary,
                observations=dict(sorted(Counter(r["kind"] for r in rows).items())),
                auditedPairs=len(bits)*(len(bits)-1)//2,nearPairs=pairs,
                missingFingerprints=len(rows)-len(bits),fingerprintCollisions=collisions,
                groupedDevelopmentSupport=dict(numerator=supported,denominator=len(dev)),
                developmentMedianMicroLog=mid,externalVariabilityAssessed=False,
                groups=len(groups),holds=sorted(holds),metadataChecksMet=not holds,
                independentValidation=False,trainingAuthorized=False,scientificPromotion=False,
                rows=[dict(id=i,group=root(i),eligible=not errors[i],reasons=sorted(errors[i])) for i in ids])
