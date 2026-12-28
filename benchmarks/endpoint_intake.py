"""Endpoint-specific research intake. Catalog counts are never observations."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import math
import re
from pathlib import Path
from statistics import mean, median
import json
import sys

from benchmarks.bbb_intake import link, token, LINKS

UNITS = {"binary":"class","total-time":"ratio","unbound":"ratio","logBB":"log10",
         "PAMPA":"cm/s","P-gp":"class","BCRP":"class","logD":"log10"}
CONTEXT = ("endpoint","species","matrix","route","time","units","definition","method",
           "target","pH","rule","protocol")
ORIGINS = ("experiment", "sampleSet", "assay")
EXPOSURE = {"unbound", "total-time", "logBB"}


def source_hold(row):
    """Known public source holds take precedence over a local claim of clearance.

    These checks cover recognized identifiers only. A custodian must resolve aliases,
    provenance, missing identifiers and distinct laboratory/sample evidence.
    """
    fields = ("assay", "document", "study", "doi", "source", "experiment", "aid", "pubmed", "pmid")
    identifiers = [str(row[k]).strip().casefold() for k in fields if k in row]
    # Keep identifier boundaries. An experiment ending in "chembl" should not
    # turn an unrelated number from the next field into a linked accession.
    for text in identifiers:
        if (re.search(r"(?<![a-z0-9])chembl[ :_-]*(4823491|4823245)(?![a-z0-9])", text)
                or "10.1021/acs.jmedchem.0c02011" in text
                or re.search(r"(?<![a-z0-9])(?:pmid[ :_-]*)?33619967(?![a-z0-9])", text)):
            return "genotypeReview"
    for text in identifiers:
        if (re.search(r"(?<![a-z0-9])chembl[ :_-]*(4376721|4373746)(?![a-z0-9])", text)
                or "10.1016/j.ejmech.2019.111813" in text
                or re.search(r"(?<![a-z0-9])(?:pmid[ :_-]*)?31732255(?![a-z0-9])", text)):
            return "quantificationReview"
    for text in identifiers:
        if (re.search(r"(?<![a-z0-9])(?:aid[ :_-]*)?(1508612|1845228)(?![a-z0-9])", text)
                or re.search(r"(?<![a-z0-9])(?:pmid[ :_-]*)?(38108064|40032960)(?![a-z0-9])", text)
                or "10.1038/s41598-025-90888-2" in text or "10.3389/fphar.2023.1291246" in text):
            return "membraneReview"
    return None


def origin_key(row, key):
    value = token(row.get(key))
    if key == "experiment":
        return link({"study": value}, "study")
    if key == "assay":
        match = re.fullmatch(r"(?:chembl[ :_-]*|https?://www\.ebi\.ac\.uk/chembl/explore/assay/chembl)([1-9][0-9]*)/?", value)
        if match:
            return "chembl" + match[1]
        match = re.fullmatch(r"(?:aid[ :_-]*|https?://pubchem\.ncbi\.nlm\.nih\.gov/bioassay/)([1-9][0-9]*)/?", value)
        if match:
            return "aid:" + match[1]
        require(re.fullmatch(r"(?:mock-[0-9]+|local:[a-z0-9][a-z0-9._-]*)", value), "Noncanonical assay ID.")
    return value


def context_key(r):
    fields = CONTEXT
    if r.get("endpoint") in EXPOSURE:
        fields += ("strain", "genotype", "dose")
    elif r.get("endpoint") == "PAMPA":
        fields += ("membrane",)
        require(token(r.get("membrane")) in ("gi", "brain-lipid"), "Unknown membrane.")
    values = tuple(token(r.get(k)) for k in fields)
    require(all(values) and token(r.get("material")) and token(r.get("state")),
            "Incomplete measurement context.")
    return values


def require(ok, message):
    if not ok:
        raise ValueError(message)


def catalog(path):
    """Reconcile one row per assay and count DOI overlaps, including cross-species papers."""
    with path.open(encoding="utf8",newline="") as stream:
        rows = list(csv.DictReader(stream))
    ids, pubs, categories, authors, linked = set(),set(),Counter(),defaultdict(set),set()
    for r in rows:
        key = r["ChEMBL assay"].strip()
        require(key.startswith("CHEMBL") and key[6:].isdigit() and key not in ids,"Invalid or repeated assay.")
        ids.add(key)
        cat = r["screening category"]
        categories[cat]+=1
        doi = link({"study":r["resolved DOI"]},"study")
        if doi:
            require(doi.startswith("10.") and "/" in doi, "Unresolved publication alias.")
            pubs.add(doi)
            authors[cat].add(doi)
            if r["matching PubChem AIDs"] and cat=="follow_up_ratio":
                linked.add(doi)
    total, free = authors["follow_up_ratio"], authors["unbound_exposure"]
    return dict(assays=len(ids), publications=len(pubs), categories=dict(categories),
                ratioPapers=len(total), unboundWording=len(free), both=len(total&free),
                representedInPubChem=len(linked), recordsAdmitted=0,
                inventorySHA256=sha256(path.read_bytes()).hexdigest())


def partition(rows):
    """All related identities, even excluded links, stay together. Never infer a label."""
    rows = tuple(rows)
    require(bool(rows),"Empty endpoint ledger.")
    root = {}
    def find(k):
        root.setdefault(k,k)
        while k!=root[k]:
            root[k]=root[root[k]]
            k=root[k]
        return k
    seen=set()
    states={}
    for r in rows:
        rid=token(r.get("id"))
        require(rid and rid not in seen,"Duplicate or absent observation ID.")
        seen.add(rid)
        require(r.get("split") in ("fit","calibration","assessment","excluded"),"Invalid role.")
        keys=[(k,link(r,k)) for k in LINKS]
        # Join before any filtering. Excluded and held rows can still bridge partitions.
        keys.extend((k, origin_key(r, k)) for k in ORIGINS)
        require(all(v for _,v in keys),"Incomplete study or chemical identity.")
        state=token(r.get("state"))
        parent=link(r,"parent")
        require(state and states.setdefault(state,parent)==parent,"Ambiguous state to parent mapping.")
        for k in keys[1:]:
            root[find(k)] = find(keys[0])
    assigned,selected,excluded,parents={},{},Counter(),set()
    for r in rows:
        side=r["split"]
        if side=="excluded" or r.get("rights")!="cleared" or r.get("qualifier")!="=":
            excluded["excluded" if side=="excluded" else "rights" if r.get("rights")!="cleared" else "bound"]+=1
            continue
        reason = source_hold(r)
        if reason:
            excluded[reason] += 1
            continue
        group=find(("parent",link(r,"parent")))
        require(assigned.setdefault(group,side)==side,"Linked studies or structures cross partitions.")
        parent=link(r,"parent")
        require(parent not in parents,"Resolve duplicate parents before fitting.")
        parents.add(parent)
        context=context_key(r)
        require(UNITS.get(r["endpoint"])==r["units"],"Unknown endpoint or incompatible units.")
        require(len(selected)==0 or context in selected,"Separate incompatible measurement contexts.")
        value=r.get("value")
        require(type(value) in (float,int) and math.isfinite(value)
                and (r["units"]!="class" or (type(value) is int and value in (0,1)))
                and (r["units"]=="log10" or value>=0),"Invalid endpoint measurement.")
        require(type(r.get("feature")) in (float,int) and math.isfinite(r["feature"]),"Invalid descriptor.")
        selected.setdefault(context,defaultdict(list))[side].append(r)
    require(len(selected)==1,"No eligible records.")
    parts=next(iter(selected.values()))
    for phase in ("fit","calibration","assessment"):
        require(len(parts[phase])>=2,"Empty or insufficient partition.")
        if parts[phase][0]["units"]=="class":
            require({r["value"] for r in parts[phase]}=={0,1},"Both classes required.")
    return parts,dict(excluded),len(assigned)


def regression(rows):
    """A fixed one-descriptor regression with disjoint median residual correction."""
    data,excluded,groups=partition(rows)
    train,cal,test=data["fit"],data["calibration"],data["assessment"]
    require(train[0]["units"]!="class","Keep class and regression models separate.")
    x=mean(r["feature"] for r in train)
    y=mean(r["value"] for r in train)
    base=median(r["value"] for r in train)
    denom=sum((r["feature"]-x)**2 for r in train)
    require(denom>0,"Constant training feature.")
    slope=sum((r["feature"]-x)*(r["value"]-y) for r in train)/denom
    def raw(r):
        return y+(r["feature"]-x)*slope
    correction=median(r["value"]-raw(r) for r in cal)
    errors=[raw(r)+correction-r["value"] for r in test]
    require(all(map(math.isfinite,errors)),"Nonfinite estimate.")
    return dict(endpoint=train[0]["endpoint"],units=train[0]["units"],assessed=len(test),
                rawMAE=mean(abs(raw(r)-r["value"]) for r in test),
                mae=mean(map(abs,errors)),bias=mean(errors),
                medianMAE=mean(abs(base-r["value"]) for r in test),groups=groups,excluded=excluded)


def invented(endpoint):
    return [dict(id=str(i), **{k:k+str(i) for k in LINKS},split=("fit","calibration","assessment")[i//4],
                 feature=i%4, value=(i%2 if UNITS[endpoint]=="class" else .1+.2*(i%4)+.01*(i//4)),
                 endpoint=endpoint,units=UNITS[endpoint],species="mock",matrix="A",method="direct",
                 definition="invented",rule="mock",time="1 h",route="mock",target="mock",pH="7.4",
                 assay="mock-"+str(i),protocol="mock",experiment="experiment-"+str(i),
                 sampleSet="samples-"+str(i),membrane="brain-lipid",genotype="mock",
                 strain="mock",dose="mock",material="mock",state=str(i),rights="cleared",qualifier="=") for i in range(12)]


if __name__=="__main__":
    out=dict(catalog=catalog(Path(sys.argv[1])),
             invented=[regression(invented(k)) for k in UNITS if UNITS[k]!="class"])
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))
