"""Opt-in local curation of pinned public data. No network or private inputs."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from statistics import median
import sys
import tempfile
from decimal import Decimal

from rdkit import Chem, rdBase
from benchmarks.expand_bbb import components, family, ft, packed, pinned, skeleton
from benchmarks.bbb_nested_092 import AUDIT
from chemflow.custom import check

PLAN = "4e73242fdf2d789b87ea31caa5b6f93ecc2f35930953757bb4ffe4543a6f089e"
MANIFEST = "9ed8dfcfd56d0af516c11392fdbfc4b160da8e8fcfb2b08db65e8f7f24b5af65"
# Post-inventory crosswalk from the compound_record endpoint by document.
# These extra checks never change the predeclared representation cohort.
CROSSWALK = {"A":"cf2dc7b65d58cc49b3e6ed3400a248a8303b677a064e8b41fdfe883a4e1e2c3e",
             "B":"28d0b3789470f9588c3aab789a44257ea147b30823a125ed535357e82beb8d89"}
TABLE2 = "b796c51fef922537f5d7246910dbc0a74affbd94387c54c8a53a6470720a9cfa"
KINDS = {"BPR": "total", "K(p,uu,brain)": "unbound"}
RAT, MOUSE = "Rattus norvegicus", "Mus musculus"
TARGETS = {
    "A": ("CHEMBL1795238", "10.1021/jm901036q", "CHEMBL1798465", "CHEMBL1798466"),
    "B": ("CHEMBL6074702", "10.1021/acsmedchemlett.4c00481", "CHEMBL6077548", "CHEMBL6077549"),
}


def digest(x):
    return sha256(x.encode()).hexdigest()


def distinct(rows, key):
    result = {}
    for r in rows:
        k = r[key]
        check(k and k not in result, "Missing or duplicated "+key)
        result[k] = r
    return result


def pages(data, column, total):
    check(all(x["page_meta"]["total_count"] == len(x[column]) and
              x["page_meta"]["offset"] == 0 and not x["page_meta"]["next"] for x in data),
          "Incomplete metadata page")
    rows = [row for page in data for row in page[column]]
    check(len(rows) == total, "Metadata count changed")
    return rows


def activities(pages_, kind, count):
    out = []
    for p in pages_:
        meta = p["page_meta"]
        check(meta["offset"] == len(out) and meta["total_count"] == count and
              len(p["activities"]) == min(1000, count-len(out)), "Bad page alignment")
        out += p["activities"]
        check(bool(meta["next"]) == (len(out) < count), "Unresolved continuation")
    check(len(out) == count and all(x["standard_type"] == kind for x in out), "Endpoint drift")
    return out


def load(folder):
    pinned(Path("docs/bbb-0103-plan.md"), PLAN)
    manifest = json.loads(pinned(Path("benchmarks/exposure-sources-0103.json"), MANIFEST))
    files = {name[:-5]:json.loads(pinned(folder/name,h)) for name,h in manifest["files"].items()}
    check(files["status"] == files["status-after"] and
          files["status"]["chembl_db_version"] == manifest["release"] == "ChEMBL_37", "Release drift")
    a = activities([files["bpr"+str(n)] for n in range(0,3491,1000)], "BPR",3491)
    a += activities([files["unbound"],files["unbound2"]], "K(p,uu,brain)",1194)
    by_id = distinct(a,"activity_id")
    refs = {}
    for kind, n in [("assay",2144),("document",1032)]:
        tag = kind+"_chembl_id"
        entries = pages([files[kind+str(i)] for i in range(0,n,100)],kind+"s",n)
        refs[kind] = distinct(entries,tag)
        check(refs[kind].keys() == {r[tag] for r in a}, "Unresolved "+kind+" join")
    refs["compound"] = {}
    for key,(doc,doi,t,u) in TARGETS.items():
        check(pages([files["doc"+key]],"documents",1)[0] == refs["document"][doc]
              and refs["document"][doc]["doi"].lower() == doi,"Document mismatch")
        source = files["activity"+key]
        own = pages([source],"activities",source["page_meta"]["total_count"])
        ids = distinct([r for r in own if r["standard_type"] in KINDS],"activity_id")
        check(ids == {k:r for k,r in by_id.items() if r["document_chembl_id"] == doc}
              and {x["assay_chembl_id"] for x in ids.values()} == {t,u}, "Anchor activity mismatch")
        methods = files["assay"+key]
        verify = distinct(pages([methods],"assays",methods["page_meta"]["total_count"]),"assay_chembl_id")
        check(all(verify.get(mid) == refs["assay"][mid] for mid in (t,u)),"Anchor method mismatch")
        entries = json.loads(pinned(folder/("record"+key+".json"),CROSSWALK[key]))
        refs["compound"][doc] = distinct(pages([entries],"compound_records",43 if key=="A" else 34),"record_id")
    sample = files["sample2"]
    check(sample["status"] == "SUCCESS","Unfinished ZINC sample")
    lines = sample["result"].splitlines()
    check(lines[0].split() == ["tranche","zincid","SMILES"] and len(lines)==7627, "Sample drift")
    zinc = {}
    for line in lines[1:]:
        tranche, key, smiles = line.split()
        check(re.fullmatch(r"ZINC[A-Za-z0-9]{12}",key) and key not in zinc
              and re.fullmatch(r"H[0-9]{2}[PM][0-9]{3}",tranche), "Invalid sample identifier")
        zinc[key] = (smiles,tranche)
    return manifest, a, refs, zinc


def molecule(s):
    """Grouping is broader than the actual chemical state. Keep usable excluded bridges."""
    def missing(reason):
        return dict(reason=reason, keys=[])
    if not isinstance(s,str) or not s or len(s)>2048 or not s.isascii() or any(c.isspace() for c in s):
        return missing("invalidField")
    parser = Chem.SmilesParserParams()
    parser.parseName = parser.allowCXSMILES = False
    parser.removeHs = False
    m = Chem.MolFromSmiles(s,parser)
    if not m or not m.GetNumAtoms():
        return missing("invalidGraph")
    if any(a.GetAtomMapNum() or a.GetIsotope() or a.HasQuery() for a in m.GetAtoms()) or any(
            b.HasQuery() or b.GetBondType() not in (Chem.BondType.SINGLE,Chem.BondType.DOUBLE,
            Chem.BondType.TRIPLE,Chem.BondType.AROMATIC) for b in m.GetBonds()):
        return missing("unsupported")
    m = Chem.RemoveHs(m)
    if len(Chem.GetMolFrags(m)) != 1:
        return missing("multipleComponents")
    atoms = list(m.GetAtoms())
    if any(a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery()
           or a.GetAtomicNum() not in ft.ELEMENTS for a in atoms) or m.GetStereoGroups():
        return missing("unsupported")
    if not (1 <= m.GetNumHeavyAtoms() <= 75 and any(a.GetAtomicNum()==6 for a in atoms)):
        return missing("composition")
    state = Chem.MolToSmiles(m)
    if Chem.MolToSmiles(Chem.MolFromSmiles(state,parser)) != state:
        return missing("roundTrip")
    p, g = ft.identity(m)
    keys = {"p:"+p,skeleton(state)}
    if g:
        keys.add("g:"+g)
    reason = None
    try:
        taut, scaffold = family(state)
        keys.add("p:"+taut)
        if scaffold:
            keys.add("g:"+scaffold)
    except (ValueError,RuntimeError):
        reason = "incompleteTautomers"
    if any(t.specified != Chem.StereoSpecified.Specified or t.type not in
           (Chem.StereoType.Atom_Tetrahedral,Chem.StereoType.Bond_Double)
           for t in Chem.FindPotentialStereo(m)):
        reason = reason or "unresolvedStereo"
    return dict(reason=reason,state=state,parent=p,charge=Chem.GetFormalCharge(m),
                hydrogens=sum(a.GetTotalNumHs() for a in atoms),keys=sorted(keys))


def roots(keys):
    reps = components(keys)
    least = {}
    for rep,row in zip(reps,keys,strict=True):
        least[rep] = min(least.get(rep,rep),min(row))
    return [digest(least[rep]) for rep in reps]


def split_zinc(zinc, dev, chemistry):
    """Build components before eligibility decisions and parent collapse."""
    tag, keys, groups = [], [], {}
    rejected = Counter()
    for kind, source in (("dev",dev),("chembl",chemistry),("zinc",zinc)):
        for k,r in sorted(source.items()):
            if r["keys"]:
                tag.append((kind,k))
                keys.append(r["keys"])
            if kind=="zinc" and r["reason"]:
                rejected[r["reason"]]+=1
    groups.update(zip(tag,roots(keys),strict=True))
    forbidden = {groups["dev",k] for k in dev}
    chem = {v for (kind,_),v in groups.items() if kind=="chembl"}
    seen, out = set(), []
    for k,r in sorted(zinc.items()):
        if r["reason"]:
            continue
        group=groups["zinc",k]
        if group in forbidden:
            rejected["developmentLink"]+=1
        elif group in chem:
            rejected["exposureLink"]+=1
        elif r["parent"] in seen:
            rejected["duplicateParent"]+=1
        else:
            seen.add(r["parent"])
            out.append([k,r["state"],group,int(group,16)%5==0])
    check(len(out)+sum(rejected.values()) == len(zinc), "Unaccounted sample rows")
    linked=defaultdict(set)
    for k,r in dev.items():
        linked[groups["dev",k]].add(r.get("historicalGroup",k))
    summary=dict(sharedDevelopmentComponents=sum(len(v)>1 for v in linked.values()),
                 requested=10000, received=len(zinc), excluded=dict(rejected),
                 knownScope="Only usable grouping keys in the approved public inputs were screened.")
    for side,name in enumerate(("fit","held")):
        part=[row for row in out if row[3]==side]
        summary[name]=dict(n=len(part),groups=len({r[2] for r in part}),
                           membership=sha256(packed(part)).hexdigest())
    return out,summary


def screen(r, assay):
    if r["standard_type"] not in KINDS:
        return "otherType"
    if r["standard_value"] is None or r["value"] is None:
        return ("missing" if r["standard_value"] is None and r["value"] is None
                and r["relation"] is None and r["standard_relation"] is None else "inconsistentMissing")
    if r["standard_relation"]!="=" or r["relation"]!="=" or any(
            r[k] is not None for k in ("upper_value","standard_upper_value")):
        return "qualified"
    if r["units"] is not None or r["standard_units"] is not None or r["type"]!=r["standard_type"]:
        return "unitOrType"
    values = r["value"],r["standard_value"]
    if any(not isinstance(v,str) or len(v)>64 or not re.fullmatch(
            r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?",v) for v in values):
        return "invalidNumeric"
    x,y = map(float,values)
    if any(v==0 and not Decimal(s).is_zero() for s,v in zip(values,(x,y),strict=True)):
        return "underflow"
    if not (math.isfinite(x) and math.isfinite(y)):
        return "nonfinite"
    if not math.isclose(x,y,rel_tol=1e-12):
        return "discordantValue"
    if y<=0:
        return "zero" if y==0 else "negative"
    if r["src_id"]!=1 or r["assay_type"]!="A" or r["activity_comment"] or \
            r["data_validity_comment"] or r["potential_duplicate"]!=0:
        return "sourceOrFlag"
    if (assay["assay_organism"],assay["assay_tax_id"]) not in ((RAT,10116),(MOUSE,10090)):
        return "species"
    desc = str(assay["description"]).casefold()
    if not ("brain" in desc and "plasma" in desc):
        return "matrix"
    if any(k in desc for k in ("csf","cerebrospinal","auc","predicted","simulated","in silico",
                                "cmax","logbb","log bb","blood-to-plasma","blood to plasma")):
        return "otherContext"
    if ("unbound" in desc or "free drug" in desc) != (r["standard_type"]=="K(p,uu,brain)"):
        return "definition"
    return "screened"


def ledger(a, refs):
    molecules, out, seen, duplicate = {}, [], defaultdict(list), Counter()
    for r in sorted(a,key=lambda v:v["activity_id"]):
        doc,mid,sid = (r[k+"_chembl_id"] for k in ("document","molecule","assay"))
        assay = refs["assay"][sid]
        check(assay["document_chembl_id"]==doc and r["assay_description"]==assay["description"]
              and r["assay_type"]==assay["assay_type"],"Activity method mismatch")
        parent=r["parent_molecule_chembl_id"]
        smi=r["canonical_smiles"]
        check(parent and molecules.setdefault(mid,(parent,smi))==(parent,smi),"Identity drift")
        ref=refs["document"][doc]
        row=dict(activity=r["activity_id"],source=r["src_id"],document=doc,doi=ref["doi"],
                 pubmed=ref["pubmed_id"],assay=sid,method=assay["description"],
                 species=assay["assay_organism"],strain=assay["assay_strain"],
                 molecule=mid,reportedParent=parent,record=r["record_id"],structure=smi,
                 endpoint=KINDS[r["standard_type"]],qualifier=r["standard_relation"],
                 units=r["standard_units"],value=r["standard_value"],comment=r["activity_comment"],
                 status=screen(r,assay), training=False)
        row["sourceFields"] = {k:r[k] for k in ("type","standard_type","relation","value","units",
            "upper_value","standard_upper_value","data_validity_comment","potential_duplicate",
            "standard_flag","assay_type","activity_properties")}
        if doc in refs["compound"]:
            rec=refs["compound"][doc][row["record"]]
            check((rec["document_chembl_id"],rec["molecule_chembl_id"],rec["src_id"])==
                  (doc,mid,r["src_id"]),"Compound crosswalk mismatch")
            row["compoundKey"]=rec["compound_key"].split(";")[0].strip()
        seen[doc,sid,mid,row["endpoint"],row["units"]].append(row)
        out.append(row)
    for rows in seen.values():
        if len(rows)>1:
            kind="repeat" if len({(r["qualifier"],r["value"]) for r in rows})==1 else "discordant"
            if any(r["value"] is None for r in rows):
                kind="missingAmongRepeats"
            duplicate[kind]+=1
            for r in rows:
                r["withinAssay"]=kind
                if r["status"]=="screened":
                    r["status"]="repeatReview"
    return out, {k:molecule(s) for k,(_,s) in molecules.items()},dict(duplicate)


def describe(values):
    return dict(n=len(values),minimum=min(values),median=median(values),maximum=max(values)) if values else dict(n=0)


def paired_example(rows, key):
    doc,doi,t,u=TARGETS[key]
    records={sid:[x for x in rows if x["assay"]==sid] for sid in (t,u)}
    measured={}
    for sid,items in records.items():
        distinct(items,"molecule")
        for x in items:
            origin = x["sourceFields"]
            method = x["method"].lower()
            check(x["status"] in ("screened","missing") and x["species"]==RAT and
                  x["document"]==doc and x["doi"].lower()==doi and x["units"] is None
                  and x["source"]==1 and origin["assay_type"]=="A" and origin["units"] is None
                  and not origin["data_validity_comment"] and origin["potential_duplicate"]==0
                  and origin["type"]==origin["standard_type"]==("BPR" if sid==t else "K(p,uu,brain)")
                  and not any(origin[k] is not None for k in ("upper_value","standard_upper_value"))
                  and (x["status"]!="missing" or x["comment"]=="ND(Unstable)" or
                       (key=="B" and sid==u and x["comment"] is None))
                  and "sprague-dawley" in method and "brain" in method and "plasma" in method
                  and ("unbound" in method)==(sid==u)
                  and ("4 hr constant rate intravenous" if key=="A" else "0.2 mg/kg, iv measured after 0.25 hrs") in method,
                  "Unverified anchor conditions")
        measured[sid]={x["molecule"]:float(x["value"]) for x in items if x["status"]=="screened"}
    common=set(measured[t])&set(measured[u])
    total,free=({x["molecule"]:x for x in records[s]} for s in (t,u))
    check(all(total[m]["record"]==free[m]["record"] for m in total.keys() & free.keys()),"Material mismatch")
    if key=="B":
        check(len(total)==9 and total.keys()==free.keys() and len(measured[u])==4, "Rat B coverage drift")
        cells=sorted([x["compoundKey"],measured[t].get(m),measured[u].get(m)] for m,x in total.items())
        check(sha256(packed(cells)).hexdigest()==TABLE2,"Table 2 discrepancy")
    else:
        check((len(total),len(free),len(measured[t]),len(measured[u]),len(common))==(43,42,42,41,41)
              and free.keys() <= total.keys(),"Rat infusion inventory drift")
    return dict(document=doc,doi=doi,totalId=t,unboundId=u,
                absentUnbound=len(total.keys()-free.keys()),explicitMissingUnbound=len(free)-len(measured[u]),
                interpretation=("Conditions from ChEMBL. Abstract does not verify individual values." if key=="A"
                    else "Table 2 matched by compound key. Binding-adjusted unbound ratios. Five undetermined."),
                protocol=("4 h constant IV infusion" if key=="A" else "15 min after 0.2 mg/kg IV"),
                pairs=len(common),pairedTotal=describe([measured[t][i] for i in common]),
                pairedUnbound=describe([measured[u][i] for i in common]),
                lower=sum(measured[u][i]<measured[t][i] for i in common),
                totalRows=len(records[t]),unboundRows=len(records[u]),
                total=describe(list(measured[t].values())),unbound=describe(list(measured[u].values())),
                structureReadyPairs=sum(x["molecule"] in common and x["identityReview"]=="screened"
                                        for x in records[t]))


def summarize(rows, chemistry, dev):
    def counts(sub):
        return dict(n=len(sub),assays=len({r["assay"] for r in sub}),
                    documents=len({r["document"] for r in sub}),molecules=len({r["molecule"] for r in sub}),
                    reportedParents=len({r["reportedParent"] for r in sub}))
    for r in rows:
        m=chemistry[r["molecule"]]
        r.update(identityReview=m["reason"] or ("reportedParentDiffers" if
                 r["molecule"]!=r["reportedParent"] else "screened"),
                 groupingParent=m.get("parent"),suppliedCharge=m.get("charge"),
                 parsedHydrogens=m.get("hydrogens"))
    ids={k for k,m in dev.items() if m['keys']}
    check(len(ids)==132,"Unresolved development identity")
    views=[]
    for outcome in ("total","unbound"):
        subset=[r for r in rows if r["endpoint"]==outcome]
        exact=[r for r in subset if r["status"]=="screened"]
        matched=[r for r in exact if r["identityReview"]=="screened"]
        views.append(dict(endpoint=outcome,inventory=counts(subset),
                          reasons=dict(Counter(r["status"] for r in subset)),screen=counts(exact),
                          chemicalReview=dict(Counter(r["identityReview"] for r in exact)),
                          structure=counts(matched),parentOverlap=len({r["groupingParent"] for r in matched}&ids),
                          rat=counts([r for r in matched if r["species"]==RAT]),
                          mouse=counts([r for r in matched if r["species"]==MOUSE])))
    return dict(inventory=counts(rows),unkeyedMolecules=sum(not m["keys"] for m in chemistry.values()),views=views,examples=[paired_example(rows,k) for k in TARGETS],
                binaryLabelsAdded=0,admittedForTraining=0)


def publish(dest,cohort,rows,result):
    check(not dest.exists() and not dest.is_symlink(), "Choose an unused evidence directory")
    # An interrupted write must leave no usable comparison input.
    with tempfile.TemporaryDirectory(dir=dest.parent,prefix=".exposure-") as tmp:
        for fn,obj in [("zinc-local.json",cohort),("assays-local.json",rows),("exposure.json",result)]:
            with (Path(tmp)/fn).open("xb") as f:
                f.write(packed(obj)+b"\n")
        Path(tmp).rename(dest)


def run(folder,audit,dest):
    manifest,a,refs,z=load(folder)
    records=json.loads(pinned(audit,AUDIT))["records"]
    dev={r[2]:dict(molecule(r[0]),historicalGroup=g) for r,g in records}
    check(len(records)==len(dev)==132 and all(m["reason"] is None and m.get("parent")==k for k,m in dev.items()),"Development parent mismatch")
    rows,chem,dup=ledger(a,refs)
    inventory=summarize(rows,chem,dev)
    zinc={key:molecule(smiles) for key,(smiles,_) in z.items()}
    cohort,split=split_zinc(zinc,dev,chem)
    check(split["fit"]["n"]>=500 and split["held"]["n"]>=100,"Insufficient pretraining support")
    result=dict(schema="oxiranyl-brain-exposure/1",plan=PLAN,manifest=MANIFEST,rdkit=rdBase.rdkitVersion,
                release=manifest["release"],accessUTC=manifest["accessUTC"],license=manifest["attribution"],
                repeatGroups=dup,chemistry=inventory,zinc=split,recordChecks=CROSSWALK,tableCheck=TABLE2)
    publish(dest,cohort,rows,result)
    print(inventory["inventory"],split,flush=True)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
