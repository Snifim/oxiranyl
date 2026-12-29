"""Opt-in, offline preparation audit. Run only via receptor_coverage_0111.sh with approval."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json
import math
import sys


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def records(block, category):
    data = block.get_mmcif_category(category)
    if data:
        keys = [k.lower() for k in data]
        for values in zip(*data.values(), strict=True):
            yield dict(zip(keys, [v or "" for v in values], strict=True))


def point(atom):
    return tuple(float(atom["cartn_"+axis]) for axis in "xyz")


def identifier(a):
    return (a["auth_asym_id"], int(a["auth_seq_id"]), a["pdbx_pdb_ins_code"], a["auth_comp_id"])


def connection_inventory(block, target, copies):
    links = Counter()
    concerns = []
    for link in records(block, "_struct_conn."):
        category = link["conn_type_id"]
        links[category] += 1
        for partner in ("1","2"):
            key = "ptnr"+partner+"_"
            if target not in (link.get(key+"label_comp_id"), link.get(key+"auth_comp_id")):
                continue
            def match(atom):
                for field in ("label_asym_id","label_atom_id","label_comp_id","label_seq_id",
                              "auth_asym_id","auth_seq_id","auth_comp_id"):
                    if link.get(key+field) and link[key+field]!=atom[field]:
                        return False
                alt = link.get("pdbx_"+key+"label_alt_id")
                return (not alt or atom["label_alt_id"]==alt) and (
                    atom["pdbx_pdb_ins_code"]==link.get("pdbx_"+key+"pdb_ins_code",""))
            hits = [a for aa in copies.values() for a in aa if match(a)]
            concerns.append(dict(type=category, partner=partner, matches=len(hits),
                                 symmetry=link.get(key+"symmetry","")))
    return dict(types=dict(links), targetPartner=concerns)


def inventory(block, target):
    protein, ligands = defaultdict(list), defaultdict(list)
    flags = set()
    model = None
    for atom in records(block,"_atom_site."):
        model = model or atom["pdbx_pdb_model_num"]
        if atom["pdbx_pdb_model_num"] != model:
            continue
        element = atom["type_symbol"]
        atom_id = identifier(atom)
        if element.upper() in ("H","D","T"):
            if atom["group_pdb"]=="ATOM":
                flags.add("protein hydrogen")
            continue
        if atom["group_pdb"]=="ATOM":
            protein[atom_id].append(atom)
        elif atom["label_comp_id"]==target:
            ligands[atom_id].append(atom)
        elif gemmi.Element(element).is_metal:
            flags.add("metal")
        if atom["label_comp_id"]==target:
            require(atom_id[3]==target and atom["group_pdb"]=="HETATM","ambiguous target")
    require(protein and ligands, "missing protein or target")
    links = connection_inventory(block, target, ligands)
    if links["types"]:
        flags.add("connection")
    chains = defaultdict(list)
    counts = Counter()
    for (chain, number, insertion, residue), group in protein.items():
        chains[chain].append((number, group))
        counts[chain] += len(group)
        names = [atom["auth_atom_id"] for atom in group]
        if insertion:
            flags.add("insertion")
        if len(set(names))!=len(names) or any(a["label_alt_id"] for a in group):
            flags.add("alternate or duplicate")
        if any(abs(float(a["occupancy"])-1)>1e-4 for a in group):
            flags.add("partial protein occupancy")
        if not {"N","CA","C","O"}.issubset(names):
            flags.add("missing backbone")
        if residue not in rigid_receptor.STANDARD:
            flags.add("nonstandard ATOM residue")
    for chain, groups in chains.items():
        if not any(a["auth_atom_id"]=="OXT" for a in groups[-1][1]):
            flags.add("OXT absent on last observed ATOM residue")
        for (prev, left),(current,right) in zip(groups,groups[1:]):
            if current!=prev+1:
                flags.add("number discontinuity")
            c = [a for a in left if a["auth_atom_id"]=="C"]
            n = [a for a in right if a["auth_atom_id"]=="N"]
            if len(c)==len(n)==1 and not 1.15<math.dist(point(c[0]),point(n[0]))<1.55:
                flags.add("peptide gap")
    return dict(proteinHeavyByAuthorChain=dict(counts), connections=links, flags=sorted(flags)), protein, ligands


def diagnostic(block, protein, ligands):
    """Post-hoc explanation. No repair, selection of alternates or replacement of a measurement."""
    from scipy.spatial import cKDTree
    tree = cKDTree([point(a) for g in ligands.values() for a in g])
    by_chain = defaultdict(list)
    issues = defaultdict(list)
    first = None
    for identity, group in protein.items():
        c, n, ins, aa = identity
        label = f"{c}:{n}{ins} {aa}"
        by_chain[c].append((n,label,group))
        names = Counter(a["auth_atom_id"] for a in group)
        required = ("N","CA","C","O")
        missing = [k for k in required if not names[k]]
        repeated = [k for k in required if names[k]>1]
        if missing:
            issues["incomplete backbone"].append((label,group))
        if repeated:
            issues["multiple backbone positions"].append((label,group))
        if (missing or repeated) and first is None:
            first = dict(residue=label,missing=missing,repeated=repeated)
        if any(a["label_alt_id"] for a in group):
            issues["alternate positions"].append((label,group))
        if any(float(a["occupancy"])<=0 for a in group):
            issues["zero occupancy"].append((label,group))
        if ins:
            issues["insertion code"].append((label,group))
    for groups in by_chain.values():
        _,label,group=groups[-1]
        if not any(a["auth_atom_id"]=="OXT" for a in group):
            issues["no OXT on last observed ATOM residue"].append((label,group))
    summary = {}
    for name, entries in issues.items():
        distance,label=min((min(tree.query([point(a) for a in group])[0]),label)
                           for label,group in entries)
        summary[name]=dict(residueCount=len(entries),nearestResidue=label,minObservedDistance=round(distance,3))
    # A last observed residue can be internal to the deposited construct.
    seq = defaultdict(set)
    for row in records(block,"_entity_poly_seq."):
        seq[row["entity_id"]].add(int(row["num"]))
    observed = defaultdict(set)
    for group in protein.values():
        for atom in group:
            if atom["label_seq_id"]:
                observed[atom["auth_asym_id"],atom["label_asym_id"],atom["label_entity_id"]].add(
                    int(atom["label_seq_id"]))
    spans = []
    for (auth, asym, entity), seen in sorted(observed.items()):
        require(seq[entity] and seen.issubset(seq[entity]),"sequence crosswalk")
        spans.append(dict(chain=auth,asym=asym,entity=entity,
                          before=sum(i<min(seen) for i in seq[entity]),
                          after=sum(i>max(seen) for i in seq[entity]),
                          internal=sum(min(seen)<i<max(seen) and i not in seen for i in seq[entity])))
    return dict(firstBackboneIssue=first,overlapping=summary,sequenceOutsideATOM=spans)


def verify_proposal(proposal, protein, ligands):
    atoms = {(c,n,r,a["auth_atom_id"]):point(a) for (c,n,ins,r),group in protein.items() for a in group}
    require(len(atoms)==sum(map(len,protein.values()))==proposal["heavy"],"source atom count")
    receptor = proposal["receptor"]
    require(sha256(receptor.encode()).hexdigest()==proposal["receptorSHA256"],"proposal digest")
    charges, polar = [], 0
    for line in receptor.splitlines():
        if line.startswith("REMARK "):
            continue
        require(line.startswith("ATOM  "),"unexpected output")
        charges.append(float(line[70:76]))
        if line[77:].strip()=="HD":
            polar += 1
        else:
            key = (line[21],int(line[22:26]),line[17:20].strip(),line[12:16].strip())
            expected = atoms.pop(key)
            xyz = [float(line[i:i+8]) for i in (30,38,46)]
            require(math.dist(xyz,expected)<=.001,"heavy coordinate mismatch")
    require(not atoms and polar==proposal["polar"]>0 and all(math.isfinite(v) for v in charges)
            and abs(math.fsum(charges)-proposal["partialChargeSum"])<.0001,"atom or charge mismatch")
    from scipy.spatial import cKDTree
    tree = cKDTree([point(a) for group in protein.values() for a in group])
    return dict(heavy=proposal["heavy"],polar=polar,chargeSum=proposal["partialChargeSum"],
                nearestByCopy=[round(min(tree.query([point(a) for a in g])[0]),4) for g in ligands.values()])


def collect(text, record, protein, ligands):
    job = dict(action="study_structure",protein="cif",coordinates=text,modelIndex=0)
    record.update(stage="import", histidines=None, prepared=None)
    model = None
    try:
        preview = mac_study.process(job)
        record["stage"]="chains"
        job["receptorSelection"] = dict(modelSHA256=preview["sha256"],
                                       roles={k:"retain" for k in record["proteinHeavyByAuthorChain"]})
        candidate = mac_study.process(job)
        observed = {p["chain"]:p["heavy"] for p in candidate["receptorScope"]["chains"]}
        require(observed==record["proteinHeavyByAuthorChain"] and
                candidate["heavyAtoms"]==sum(observed.values()),"chain inventory mismatch")
        model = candidate
        record["stage"]="preparation"
        if record["connections"]["targetPartner"]:
            raise ValueError("Target connection requires separate review")
        forms = {f"{r[0]}:{r[1]}":"HIE" for r,names in zip(model["rows"],model["labels"],strict=True)
                 if names[0]=="HIS"}
        record["histidines"] = len(forms)
        proposal = mac_study.process(dict(job,action="study_prepare_receptor",histidines=forms,request=1))
    except ValueError as exc:
        record["reason"]=str(exc)[:240]
    else:
        record["prepared"]=verify_proposal(proposal,protein,ligands)
        record["stage"]="proposal"
    return model


def site_results(model, native, ligands):
    import numpy as np
    sites = {s["index"]:(rank,s) for rank,s in enumerate(native["suggested"],1)}
    results = []
    for (chain,number,insertion,name), group in ligands.items():
        hits = [i for i,c in enumerate(model["components"]) if
                (c["chain"],c["number"],c["insertion"],c["name"])==(chain,number,insertion,name)]
        item = dict(chain=chain,number=number,insertion=insertion,label=sorted({a["label_asym_id"] for a in group}),
                    heavy=len(group),passGeometry=False)
        results.append(item)
        if len(hits)!=1 or len(item["label"])!=1:
            item["reason"]="ambiguous component"
            continue
        index = hits[0]
        component = model["components"][index]
        item["suggestionRank"]=sites.get(index,(None,))[0]
        if any(a["label_alt_id"] or float(a["occupancy"])!=1 for a in group):
            item["reason"]="alternate or partial ligand"
            continue
        xyz = np.array(list(map(point,group)))
        require(component["heavy"]==len(group) and len({a["label_atom_id"] for a in group})==len(group),
                "inconsistent ligand inventory")
        center = np.array(component["center"],dtype=np.float32).astype(float)
        error = math.dist(center,xyz.mean(axis=0))
        item["centroidError"]=round(error,6)
        require(error<=.001,"ligand center mismatch")
        if index not in sites:
            item["reason"]="not suggested"
            continue
        _, site = sites[index]
        padding = site["size"]/2-float(abs(xyz-center).max())
        item.update(size=site["size"],minPadding=round(padding,5),nearby=site["nearby"],nearbyChains=site["chains"])
        item["passGeometry"]=len(group)>=6 and padding>=5.999 and site["size"]<=32 and site["nearby"]>0
        if not item["passGeometry"]:
            item["reason"]="insufficient fit"
    return results


def save(path, data):
    with path.open("x") as f:
        json.dump(data,f,sort_keys=True,allow_nan=False,indent=2)
        f.write("\n")


def main():
    require(sys.flags.isolated and len(sys.argv)==3,"Use isolated wrapper")
    step, root = sys.argv[1], Path(sys.argv[2])
    require(step in ("collect","summarize"),"unknown stage")
    folder = root/"models"
    spec = json.loads(Path(__file__).with_name("receptor-panel-0111.json").read_bytes())
    require(len(spec["panel"])==12 and spec["revision"]==json.loads(
        (Path(mac_study.__file__).parent/"build.json").read_bytes())["gitCommit"],"different runtime")
    output = {}
    for pdb, source in spec["panel"].items():
        raw = (root.parent/"public"/(pdb+".cif")).read_bytes()
        require(sha256(raw).hexdigest()==source["sha256"],"changed input")
        text = raw.decode()
        block = gemmi.cif.read_string(text).sole_block()
        require(block.name.upper()==pdb,"source identifier")
        info, protein, ligands = inventory(block,source["target"])
        path = folder/(pdb+".json")
        if step=="collect":
            model = collect(text,info,protein,ligands)
            save(path,model)
        else:
            prior = json.loads((folder/"stages.json").read_bytes())[pdb]
            require(all(prior[k]==v for k,v in info.items()),"input inventory changed")
            info = prior
            model = json.loads(path.read_bytes())
            summary = json.loads((folder/"sites.json").read_bytes()).get(pdb)
            require((summary is None)==(model is None),"missing native result")
            info.update(copies=len(ligands),sites=None,geometry=None,
                        exploratory=diagnostic(block,protein,ligands))
            if model is not None:
                items = site_results(model,summary,ligands)
                info.update(sites=items,geometry=any(i["passGeometry"] for i in items))
            info["combined"]=bool(info["geometry"] and info["prepared"] is not None)
            print(pdb,info["stage"],info["geometry"],info.get("reason","")[:92])
        output[pdb]=info
    save(folder/"stages.json" if step=="collect" else root/"coverage.json",output)


if __name__=="__main__":
    require(sys.flags.isolated,"Requires -I")
    sys.path.insert(0,str(Path(sys.executable).resolve().parents[3]/"properties"))
    import gemmi
    from chemflow import mac_study, rigid_receptor
    main()
