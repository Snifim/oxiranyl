"""Offline follow-up on co-reported ChEMBL 37 methods, without reading assay magnitudes for ranking."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tempfile

from benchmarks import exposure_review as review

PLAN = "c2e3525c7b482141da6c7472bf72b9b6449fdbd73a66292bad3e6a3d367b66be"
SOURCES = "9ed8dfcfd56d0af516c11392fdbfc4b160da8e8fcfb2b08db65e8f7f24b5af65"
POOL = "0daaede7586f9342a3e16e27014717acb4a571614c993a4a3ba16c25123e1d93"
FEATURED = {"CHEMBL1798465","CHEMBL1798466","CHEMBL6077548","CHEMBL6077549"}
ROUTES = {"oral":"po","subcutaneous":"sc","intravenous":"iv","intraperitoneal":"ip",
          "po":"po","sc":"sc","iv":"iv","ip":"ip"}
DOSE = re.compile(r"\b(\d+(?:\.\d+)?)(?: to (\d+(?:\.\d+)?))? mg/kg\b")
TIME = re.compile(r"\b(after|at|up to) (\d+(?:\.\d+)?)(?: to (\d+(?:\.\d+)?))? (mins?|hrs?)\b")
TRIAD = {"dose","route","time"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned(path, digest):
    raw=path.read_bytes()
    require(sha256(raw).hexdigest()==digest,"Source drift in "+path.name)
    return raw


def number(v):
    require(isinstance(v,str) and re.fullmatch(r"[0-9]{1,6}(?:\.[0-9]{1,9})?",v)
            and Decimal(v)>0,"Expected a positive decimal")
    return Decimal(v)


def route(value):
    require(isinstance(value,str) and value.lower() in ROUTES,"Unknown administration route")
    return ROUTES[value.lower()]


def written(method):
    """Narrow grammar for the frozen descriptions. Unrecognized conditions never supply a match."""
    s=method.casefold()
    require(not re.search(r"[<>~≤≥±≈]|\b(?:about|approximately|under|over|below|above)\b",s),
            "Unresolved numerical qualifier")
    doses=DOSE.findall(s)
    # The trailing number in an alternative or bounded dose cannot stand alone.
    for i,m in enumerate(DOSE.finditer(s)):
        prefix=s[:m.start()]
        require((prefix.endswith("at ") or not prefix) if i==0 else
                bool(re.search(r"mg/kg, (?:po|iv|ip|sc) or $",prefix)),"Unresolved dose syntax")
    routes=[route(m) for m in re.findall(r"\b("+"|".join(ROUTES)+r")\b",s)]
    times=TIME.findall(s)
    require(len(times)<=1 and len(doses)==s.count("mg/kg"),"Unparsed dose or multiple times")
    require(not re.search(r"\binfusion",s),"Infusion requires a separate clock")
    require(len(times)==len(re.findall(r"\b(?:mins?|hrs?)\b",s)),"Unparsed sampling time")
    require(not ("single dose" in s and re.search(r"\b(qd|daily|multiple|repeated|bid|tid)\b",s)),
            "Contradictory dosing regimen")
    require(not re.search(r"\b(following|prior|before|pretreatment|predose)\b",s),"Unverified clock")
    sexes=set(re.findall(r"\b(male|female)\b",s))
    values=dict(dose=tuple(number(n) for d in doses for n in d if n),route=tuple(routes),
                time=(),window=False,single="single dose" in s,cassette="cassette" in s,
                frequency=bool(re.search(r"\bqd\b",s)),disease="neuropathic pain" in s,
                sex="mixed" if len(sexes)>1 or "mixed sex" in s else next(iter(sexes),"unspecified"),
                fraction="unbound fraction" in s,
                analysis=tuple(re.findall(r"\b(?:uhplc|uplc|hplc|lc)\b",s)))
    if times:
        when,a,b,unit=times[0]
        values.update(time=tuple(number(t)*(60 if unit.startswith("h") else 1) for t in (a,b) if t),
                      window=when=="up to" or bool(b))
    return values


def property_value(p):
    """Check original against standardized conditions, returning raw-time minutes."""
    k=p["type"].lower()
    require(k==p["standard_type"].lower() and not p["comments"]
            and p.get("active",1)==1 and p.get("result_flag",0)==0,"Unexpected property context")
    if k=="route":
        require(all(p[f] is None for f in ("relation","standard_relation","value","standard_value",
                                            "units","standard_units")),"Unexpected route qualifier")
        v=route(p["text_value"])
        require(v==route(p["standard_text_value"]),"Route standardization conflict")
        return k,v
    require(p["relation"]==p["standard_relation"]=="=","Qualified property")
    if p["text_value"] is not None:
        require(k=="time" and p["units"]=="hrs" and p["standard_units"]=="hr"
                and p["value"] is None and p["standard_value"] is None
                and p["text_value"]==p["standard_text_value"] and p["text_value"].startswith("<="),
                "Unsupported text condition")
        return "upper_time",number(p["text_value"][2:])*60
    require(p["standard_text_value"] is None,"Unexpected text normalization")
    a,b=number(p["value"]),number(p["standard_value"])
    if k in ("dose","dose_lower","dose_upper"):
        require(p["units"]=="mg/kg" and p["standard_units"] in ("mg.kg-1","mg/kg") and a==b,
                "Dose units or standardization conflict")
        return k,a
    require(k=="time" and p["units"] in ("min","hrs") and p["standard_units"]=="hr",
            "Unknown property or time units")
    minutes=a*(60 if p["units"]=="hrs" else 1)
    # Standardized 5 min is printed as 0.08333 h. Compare pairs using the original minutes.
    require(abs(minutes-60*b)<=Decimal("0.0003"),"Time standardization conflict")
    return k,minutes


def reconcile(method, properties):
    fields=written(method)
    structured={}
    for p in properties:
        k,v=property_value(p)
        require(k not in structured,"Repeated protocol field")
        structured[k]=v
        if k in ("dose_lower","dose_upper"):
            require(len(fields["dose"])==2 and fields["dose"][k=="dose_upper"]==v,"Dose bound conflict")
        elif k=="upper_time":
            require(fields["window"] and fields["time"]==(v,),"Time bound conflict")
        else:
            require(v in fields[k] and (k!="time" or not fields["window"]),"Property disagrees with description")
    return fields,set(structured)


def classify(a,b):
    if a["fraction"] or b["fraction"]:
        return "ambiguousEndpoint"
    if any(len(f["route"])>1 or len(f["dose"])>1 for f in (a,b)):
        return "alternativeConditions"
    if a["window"] or b["window"]:
        return "timeWindow"
    if any(a[k] and b[k] and a[k]!=b[k] for k in TRIAD):
        return "differentConditions"
    if any(not f[k] for f in (a,b) for k in ("dose","route")):
        return "missingDoseOrRoute"
    if not a["time"] or not b["time"]:
        return "missingTime"
    if any(a[k]!=b[k] for k in ("frequency","single","disease","cassette")):
        return "regimenConflict"
    return "samePointConditions"


def connected(pool):
    """Transitive document–parent links, computed before any new method exclusion."""
    by_node=defaultdict(set)
    for i,r in enumerate(pool):
        for node in (("paper",r["document"]),("parent",r["parent"])):
            by_node[node].add(i)
    labels={}
    for start in range(len(pool)):
        if start in labels:
            continue
        todo={start}
        while todo:
            i=todo.pop()
            labels[i]=start
            r=pool[i]
            todo.update((by_node["paper",r["document"]]|by_node["parent",r["parent"]])-labels.keys())
    return labels


def describe(rows, anchors):
    components=Counter(r["component"] for r in rows)
    return dict(groups=len(rows),documents=len({r["document"] for r in rows}),
                parents=len({r["parent"] for r in rows}),components=len(components),
                largest=max(components.values(),default=0),
                species=dict(sorted(Counter(r["species"] for r in rows).items())),
                linkedToFeatured=sum(
                    r["component"] in anchors for r in rows))


def protocol(r,methods):
    m=methods[r["assay"]]
    require((r["document"],r["method"],r["species"],r["strain"])==
            (m["document_chembl_id"],m["description"],m["assay_organism"],m["assay_strain"]),
            "Assay context changed")
    return reconcile(r["method"],m["assay_parameters"]+r["sourceFields"]["activity_properties"])


def context(f):
    def joined(k):
        return " / ".join(str(n) for n in f[k]) or "unspecified"
    return [joined("dose"),joined("route"),joined("time"),"window" if f["window"] else
            "point" if f["time"] else "unspecified","single" if f["single"] else
            "daily" if f["frequency"] else "unspecified",f["sex"],joined("analysis"),
            ", ".join(k for k in ("cassette","fraction","disease") if f[k])]


def agreement(reason,lkeys,rkeys):
    if not (TRIAD<=lkeys and TRIAD<=rkeys):
        return "partial or absent"
    if reason!="samePointConditions":
        return "complete fields, protocol held"
    return "matching point fields"


def assemble(rows,methods,expected):
    counts,local=review.inventory(rows)
    require(all(expected[k]==v for k,v in counts.items()),"Review pool mismatch")
    lookup={r["activity"]:r for r in rows}
    pool=[]
    sheet=[]
    for g in local["groups"]:
        if g["reason"]!="protocolReview":
            continue
        a,b=sorted((lookup[i] for i in g["activities"]),key=lambda r:r["endpoint"])
        require(a["groupingParent"]==b["groupingParent"] and a["doi"]==b["doi"],"Source mismatch")
        row=dict(document=a["document"],parent=a["groupingParent"],species=a["species"])
        pool.append(row)
        if a["assay"] in FEATURED or b["assay"] in FEATURED:
            require(a["assay"] in FEATURED and b["assay"] in FEATURED,"Partial anchor")
            row.update(reason="featured")
            continue
        left,lkeys=protocol(a,methods)
        right,rkeys=protocol(b,methods)
        reason=classify(left,right)
        status=agreement(reason,lkeys,rkeys)
        corroborated=status=="matching point fields"
        single=left["single"] and right["single"]
        flags=[k for k in ("sex","analysis") if left[k]!=right[k]]
        flags.extend(k for k in ("frequency","disease","cassette","fraction") if left[k] or right[k])
        row.update(reason=reason,structured=corroborated,single=single,flags=flags)
        sheet.append([a["doi"],a["pubmed"],a["source"],a["document"],a["molecule"],a["record"],a["species"],a["strain"],
                      a["activity"],b["activity"],a["assay"],b["assay"],*context(left),*context(right),
                      reason,", ".join(sorted(lkeys)),", ".join(sorted(rkeys)),status,", ".join(flags),
                      "unresolved","unresolved","unresolved","withhold"])
    links=connected(pool)
    for i,r in enumerate(pool):
        r["component"]=links[i]
    anchor={r["component"] for r in pool if r["reason"]=="featured"}
    new=[r for r in pool if r["reason"]!="featured"]
    require(len(new)==len(sheet)==expected["outsideAnchorAssays"],"Queue size changed")
    subsets={key:describe([r for r in new if r["reason"]==key],anchor) for key in sorted({r["reason"] for r in new})}
    point=[r for r in new if r["reason"]=="samePointConditions"]
    summary=dict(pointFlags=dict(sorted(Counter(k for r in point for k in r["flags"]).items())),
                 pool=describe(pool,anchor),followUp=describe(new,anchor),byReason=subsets,
                 corroborated=describe([r for r in point if r["structured"]],anchor),
                 singleDose=describe([r for r in point if r["single"] and r["structured"]],anchor),
                 componentScope="Links use all 76 review candidates before filtering. Largest counts members of the displayed subset. Featured links include self. Do not sum components across subsets.",
                 trainingAdmissions=0,independentValidation=False,source=POOL,protocol=PLAN,
                 schema="oxiranyl-method-review/1",license=expected["license"])
    return summary,sheet


def run(folder,ledger,dest):
    pinned(Path("docs/roadmap-exposure-methods.md"),PLAN)
    expected=json.loads(pinned(Path("benchmarks/exposure-review-0103.json"),POOL))
    sources=json.loads(pinned(Path("benchmarks/exposure-sources-0103.json"),SOURCES))
    raw=json.loads(pinned(ledger,expected["ledger"]))
    methods={}
    for i in range(0,2144,100):
        name=f"assay{i}.json"
        for m in json.loads(pinned(folder/name,sources["files"][name]))["assays"]:
            key=m["assay_chembl_id"]
            require(key not in methods,"Duplicate assay")
            methods[key]=m
    require(len(methods)==2144,"Incomplete assay list")
    summary,sheet=assemble(raw,methods,expected)
    labels=["doi","pubmed","source","document","compound","record","species","strain","total_activity","unbound_activity",
            "total_assay","unbound_assay"]
    labels+=[side+"_"+k for side in ("total","unbound") for k in
             ("dose_mg_kg","route","minutes","time_type","regimen","sex","analysis_tokens","flags")]
    labels+=["method_screen","total_fields","unbound_fields","structured_agreement","check_flags","source_table","binding_correction",
             "replicate_basis","disposition"]
    require(not dest.exists() and not dest.is_symlink(),"Select a fresh output folder")
    with tempfile.TemporaryDirectory(dir=dest.parent,prefix=".method-") as tmp:
        csv_path=Path(tmp)/"review-local.csv"
        with csv_path.open("x",encoding="utf-8",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(labels)
            for row in sheet:
                require(len(row)==len(labels) and all(not str(v).lstrip().startswith(("=","+","-","@"))
                        for v in row),"Unexpected spreadsheet cell")
                writer.writerow(row)
        with csv_path.open(encoding="utf-8",newline="") as f:
            require(list(csv.reader(f))==[labels]+[["" if x is None else str(x) for x in row] for row in sheet],
                    "CSV round trip changed a field")
        (Path(tmp)/"methods.json").write_text(json.dumps(summary,sort_keys=True,indent=2)+"\n",encoding="utf-8")
        Path(tmp).rename(dest)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
