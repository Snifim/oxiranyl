"""Post hoc ChEMBL review inventory. Offline. No ratio matching by proximity or parent."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tempfile


LEDGER = "de7ab25aa1c93ca150a3ad40d1be5636aa76092b80d3219c1ebe890a07f4d12e"
KEY = ("document","molecule","source","record","species","strain")
UNKNOWN = {"", "-", "unknown", "unreported", "not specified", "not available", "not reported",
           "unspecified", "n/a", "n.a.", "na", "none", "null", "nd", "mixed"}


def require(condition):
    if not condition:
        raise ValueError("Invalid exposure ledger or review membership")


def known(value):
    return isinstance(value,str) and value.strip().casefold() not in UNKNOWN


def disposition(group):
    # Never pick a convenient assay or discard an incomplete repeat before matching.
    kinds=Counter(r["endpoint"] for r in group)
    if len(kinds)==1:
        return "totalOnly" if "total" in kinds else "unboundOnly"
    if len(group)!=2:
        return "ambiguous"
    if any(r["status"]=="missing" for r in group):
        return "missingMeasurement"
    if any(r["status"]!="screened" or "withinAssay" in r for r in group):
        return "assayReview"
    if any(r["identityReview"]!="screened" for r in group):
        return "identityReview"
    if any(not known(r["doi"]) and not known(str(r["pubmed"] or "")) for r in group):
        return "citationReview"
    return "protocolReview"


def inventory(rows):
    grouped=defaultdict(list)
    unresolved=[]
    sources,ids={},set()
    for r in rows:
        require(all(type(r[k]) is int and r[k]>0 for k in ("activity","record","source")))
        require(r["activity"] not in ids and r["endpoint"] in ("total","unbound") and r["training"] is False)
        require(all(isinstance(r[k],str) and re.fullmatch("CHEMBL[1-9][0-9]*",r[k])
                    for k in ("molecule","document","assay")))
        ids.add(r["activity"])
        row_key=tuple(r[k] for k in KEY)
        require(sources.setdefault(r["record"],row_key[:3])==row_key[:3])
        if all(known(v) for v in row_key[4:]):
            grouped[row_key].append(r)
        else:
            unresolved.append(r["activity"])
    groups=[]
    seen=set(unresolved)
    counts=Counter()
    leads=[]
    prior=0
    for key,items in sorted(grouped.items()):
        category=disposition(items)
        counts[category]+=1
        if category=="protocolReview":
            leads.append(items[0])
            assays={r["assay"] for r in items}
            if assays in ({"CHEMBL1798465","CHEMBL1798466"},{"CHEMBL6077548","CHEMBL6077549"}):
                prior+=1
        activities=sorted(r["activity"] for r in items)
        require(seen.isdisjoint(activities))
        seen.update(activities)
        groups.append(dict(zip(KEY,key),activities=activities,reason=category))
    require(seen==ids and len(rows)==len(unresolved)+sum(len(g["activities"]) for g in groups))
    by_parent=defaultdict(set)
    for r in leads:
        require(r["groupingParent"])
        by_parent[r["groupingParent"]].add(r["document"])
    result=dict(schema="oxiranyl-exposure-review/1",rows=len(rows),unknownContextRows=len(unresolved),
                groups=len(groups),disposition=dict(sorted(counts.items())),
                bothEndpoints=len(groups)-counts["totalOnly"]-counts["unboundOnly"],
                inAnchorAssays=prior, outsideAnchorAssays=len(leads)-prior,
                reviewDocuments=len({r["document"] for r in leads}),reviewParents=len(by_parent),
                multiDocumentParents=sum(len(v)>1 for v in by_parent.values()),
                reviewMolecules=len({r["molecule"] for r in leads}),admittedForTraining=0,
                method="Post hoc inventory. Exact reported document, molecule, source, record, species and strain. Check timing, route, dose, methods and material before pairing.")
    return result,dict(groups=groups,unknownContextActivities=sorted(unresolved))


def run(ledger,destination):
    raw=ledger.read_bytes()
    require(sha256(raw).hexdigest()==LEDGER)
    result,local=inventory(json.loads(raw))
    result.update(ledger=LEDGER,license="Adapted from ChEMBL 37, EMBL-EBI https://www.ebi.ac.uk/chembl/ · CC BY-SA 3.0 Unported https://creativecommons.org/licenses/by-sa/3.0/")
    require(not destination.exists() and not destination.is_symlink())
    with tempfile.TemporaryDirectory(dir=destination.parent,prefix=".review-") as temp:
        for name,content in [("review-local",dict(local,summary=result)),("review",result)]:
            (Path(temp)/(name+".json")).write_text(json.dumps(content,allow_nan=False,sort_keys=True,
                ensure_ascii=False,separators=(",",":"))+"\n",encoding="utf-8")
        Path(temp).rename(destination)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
