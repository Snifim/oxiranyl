"""Offline only. With approved local files use receptor_panel_0112.sh. No automatic redocking."""
from hashlib import sha256
from pathlib import Path
import json
import math
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
import receptor_coverage_0111 as baseline
from receptor_coverage_0111 import records, require, point

PANEL = json.loads((ROOT/"benchmarks/receptor-panel-0111.json").read_bytes())["panel"]
PINS = json.loads((ROOT/"benchmarks/component-pins-0112.json").read_bytes())
LAB = ROOT/"build/lab0112"


def pinned(path, expected):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == expected, "Unexpected input revision")
    return data.decode()


def ccd_graph(block, ccd, target, group):
    """Compare the deposited component dictionary to the CCD and observed atom identities."""
    def entries(b, name):
        return [r for r in records(b, "_chem_comp_"+name+".") if r["comp_id"] == target]

    def bonds(b):
        return sorted((sorted((a["atom_id_1"],a["atom_id_2"])),a["value_order"].upper())
                      for a in entries(b,"bond"))

    atoms = entries(ccd, "atom")
    expected = {a["atom_id"]:a["type_symbol"].upper() for a in atoms}
    measured = {a["label_atom_id"]:a["type_symbol"].upper() for a in group}
    heavy = {k:v for k,v in expected.items() if v not in ("H","D","T")}
    charge = int(ccd.find_value("_chem_comp.pdbx_formal_charge"))
    return dict(charge=charge, heavy=len(heavy), measuredLabels=measured==heavy,
                distinct=len(measured)==len(group), dictionaryMatch=bool(atoms)
                and expected=={a["atom_id"]:a["type_symbol"].upper() for a in entries(block,"atom")}
                and len(atoms)==len(expected) and bool(bonds(ccd)) and bonds(block)==bonds(ccd)
                and charge==sum(int(a["charge"]) for a in atoms))


def ligand(block, ccd, target, group):
    from rdkit import Chem
    audit = ccd_graph(block,ccd,target,group)
    require(audit["measuredLabels"] and audit["distinct"] and audit["dictionaryMatch"]
            and all(not a["label_alt_id"] and float(a["occupancy"])==1 for a in group),
            "Incomplete, disordered or inconsistent reference")
    require(target=="JQ1" and audit["charge"]==1 and any(
        r["id"]==target and r["formula"]=="C23 H26 Cl N4 O2 S 1" for r in records(block,"_chem_comp.")),
        "Check the deposited ion assignment")
    require(any({r["atom_id_1"],r["atom_id_2"]}=={"NAP","HNAP"} for r in
                records(block,"_chem_comp_bond.") if r["comp_id"]==target),"Check proton assignment")
    graph = Chem.RWMol()
    mapping = {}
    for row in records(ccd,"_chem_comp_atom."):
        atom = Chem.Atom(row["type_symbol"].title())
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(int(row["charge"]))
        atom.SetProp("ccd",row["atom_id"])
        mapping[row["atom_id"]] = graph.AddAtom(atom)
    for b in records(ccd,"_chem_comp_bond."):
        order = {"SING":1,"DOUB":2,"TRIP":3}[b["value_order"].upper()]
        graph.AddBond(mapping[b["atom_id_1"]],mapping[b["atom_id_2"]],Chem.BondType.values[order])
    mol = Chem.RemoveHs(graph.GetMol())
    positions = {a["label_atom_id"]:point(a) for a in group}
    conf = Chem.Conformer(len(positions))
    for atom in mol.GetAtoms():
        conf.SetAtomPosition(atom.GetIdx(),positions[atom.GetProp("ccd")])
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol)
    smiles = Chem.MolToSmiles(mol)
    descriptors = [Chem.MolFromSmiles(v["descriptor"]) for v in records(ccd,"_pdbx_chem_comp_descriptor.")
                   if v["type"]=="SMILES_CANONICAL"]
    require(len(descriptors)>=2 and all(x and Chem.MolToSmiles(x)==smiles for x in descriptors)
            and Chem.GetFormalCharge(mol)==audit["charge"],"CCD stereo or charge disagrees with reference")
    # The graph sent to ETKDG comes solely from a text descriptor, with no coordinates.
    return Chem.MolToSmiles(descriptors[0]), Chem.MolToMolBlock(mol)


def tested(j, proposal, coords, states, tail):
    resolved = study.process(dict(j,action="study_resolve",states=states,tail=tail))
    require(resolved["coordinates"].startswith(coords), "Lost original text")
    preview = resolved["model"]
    job = dict(action="study_structure", coordinates=resolved["coordinates"],protein="cif",
               modelIndex=0,originalSHA256=j["source"],receptorSelection=dict(
                   modelSHA256=preview["sha256"], roles={r[0]:"retain" for r in preview["rows"]}))
    model = study.process(job)
    proposal.update(imported=True, heavy=model["heavyAtoms"])
    return resolved, job, model


def sample(code, out, secondary=False):
    record = PANEL[code]
    target = record["target"]
    raw = pinned(ROOT/"build/lab0111/public"/(code+".cif"), record["sha256"])
    ccd = gemmi.cif.read_string(pinned(LAB/"components"/(target+".cif"),PINS[target])).sole_block()
    block = gemmi.cif.read_string(raw).sole_block()
    info, protein, ligands = baseline.inventory(block,target)
    request = dict(action="study_inspect", protein="cif",coordinates=raw,source=record["sha256"],
                   request=1,modelIndex=0)
    review = study.process(request)
    states = {g["residue"]:min((o for o in g["options"] if o["usable"]),
              key=lambda x:(-x["occupancy"],x["state"]))["state"] for g in review["groups"] if any(o["usable"] for o in g["options"])}
    tail = "A:141 LYS" if secondary else ""
    require(not secondary or code=="3MXF", "Unplanned secondary challenge")
    row = dict(target=target,issues=len(review["issues"]),observed=review["residues"],
               contacts=[s["chains"] for s in review["sites"] if s["component"].endswith(" "+target)],
               alternates=len(review["groups"]),selected=len(states),stateHash=sha256(json.dumps(states,sort_keys=True).encode()).hexdigest(),
               dictionaries=[ccd_graph(block,ccd,target,g) for g in ligands.values()],
               imported=False,prepared=None)
    if not secondary:
        try:
            study.process(dict(request,action="study_structure"))
            row["rawImport"]=True
        except ValueError:
            row["rawImport"]=False
    if len(states)!=len(review["groups"]):
        row["stop"]="Incomplete alternate sets or occupancy totals at " + ", ".join(
            g["residue"] for g in review["groups"] if g["residue"] not in states)
        return row,None,None
    try:
        resolved, job, model = tested(request,row,raw,states,tail)
    except ValueError as e:
        row["stop"]=str(e)
        return row,None,None
    observed = {}
    for key, atoms in protein.items():
        c,n,ins,name = key
        choice = states.get(f"{c}:{n}{ins} {name}")
        observed[key] = [a for a in atoms if not a["label_alt_id"] or a["label_alt_id"]==choice]
    if tail:
        modeled = resolved["modeled"]
        row["lysine"]={k:v for k,v in modeled.items() if k!="added"}
        nearest = min(math.dist(x,point(a)) for x in modeled["added"] for g in ligands.values() for a in g)
        row["lysine"]["targetDistance"]=round(nearest,4)
        require(nearest>=6, "Modeled atom inside target shell")
        for name, xyz in zip(("CD","CE","NZ"),modeled["added"],strict=True):
            observed[("A",141,"","LYS")].append(dict(auth_atom_id=name,
                **dict(zip(("cartn_x","cartn_y","cartn_z"),xyz))))
    source = {(c,n,r,a["auth_atom_id"]):point(a) for (c,n,_,r),group in observed.items() for a in group}
    require(study.model_for(job)[1]=={k:list(v) for k,v in source.items()}
            and len(source)==sum(map(len,observed.values())),"Measured coordinates changed")
    forms = {f"{r[0]}:{r[1]}":"HIE" for r,labels in zip(model["rows"],model["labels"],strict=True)
             if labels[0]=="HIS"}
    try:
        require(not info["connections"]["targetPartner"],"Target linked")
        prep = study.process(dict(job,action="study_prepare_receptor",histidines=forms,request=2))
    except ValueError as e:
        row["stop"]=str(e)
        return row,model,None
    row["prepared"] = baseline.verify_proposal(prep,observed,ligands)
    if code=="1FKJ":
        row["hold"]="HIS A:87 NE2 is within 4 Å. The test HIE assignment is unresolved."
        return row,model,None
    if not secondary:
        row["hold"]="Requires separate state review."
        return row,model,None
    group = next(iter(ligands.values()))
    require(len(ligands)==1 and not any(math.dist(p,point(a))<6 for (_,_,r,_),p in source.items()
            if r=="HIS" for a in group), "Review component or pocket histidines")
    try:
        smiles,reference = ligand(block,ccd,target,group)
    except ValueError as e:
        row["hold"]=str(e)
        return row,model,None
    index = next(i for i,x in enumerate(model["components"]) if x["name"]==target)
    job.update(action="study_review",receptor=prep["receptor"],ligand=smiles,suffix=".smi",
               record=0,reference=reference,sameFrame=True,site="component",anchor=index,portable=True,
               center=model["components"][index]["center"],settings=dict(runs=3,seed=1701,effort=4,modes=5,cpu=2))
    return row,model,job


def breakdown(data, pose, rms):
    """Independent check of the selected-pose inspector on archived rows."""
    import numpy as np
    from scipy.spatial import cKDTree
    fixed = np.array(data["review"]["reference"]["xyz"])
    mobile = np.array([a[1] for a in pose["atoms"]])
    shift = float(np.linalg.norm(fixed.mean(axis=0)-mobile.mean(axis=0)))
    def neighbors(points):
        tree = cKDTree(points)
        return {i for i,r in enumerate(data["model"]["rows"])
                if min(tree.query(np.array(r[3:]).reshape((-1,3))*.001)[0])<=4}
    ref, current = neighbors(fixed), neighbors(mobile)
    return dict(shift=round(shift,4),centered=round(math.sqrt(max(0,rms*rms-shift*shift)),4),
                kept=len(ref&current),lost=len(ref-current),gained=len(current-ref))


def summarize(out,step):
    sites=json.loads((out/"models/sites.json").read_bytes())
    rows=json.loads((out/"results.json").read_bytes())
    for code,row in rows.items():
        if not row["imported"]:
            continue
        key="3MXF" if code=="secondary" else code
        model=json.loads((out/f"models/{code}.json").read_bytes())
        block=gemmi.cif.read_string(pinned(ROOT/f"build/lab0111/public/{key}.cif",
                                         PANEL[key]["sha256"])).sole_block()
        _,_,groups=baseline.inventory(block,row["target"])
        row["sites"]=baseline.site_results(model,sites[code],groups)
    sec=rows["secondary"]
    if (out/"secondary.json").exists():
        job=json.loads((out/"secondary.json").read_bytes())
        # Confirm the same suggestion in the modified model, using its own native result.
        require(sec["sites"][0]["passGeometry"],"Check reference geometry")
        job["size"]=sec["sites"][0]["size"]
        plan=study.process(job)
        require(plan["charge"]==1 and plan["reference"] and plan["permutations"],"Reference unavailable")
        sec.update(search=plan["searchSHA256"],maps=len(plan["permutations"]))
        if step=="dock":
            require(not (out/"archive.json").exists(),"Refuse to overwrite a previous search")
            (out/"search-started").touch(exist_ok=False)
            result=study.process(dict(job,action="study_dock",confirmed=True,review=plan["review"]))
            baseline.save(out/"archive.json",result)
        if (out/"archive.json").exists():
            data=study.restore((out/"archive.json").read_text())
            require(data["review"]["searchSHA256"]==plan["searchSHA256"] and
                    data["review"]["reference"]==plan["reference"],"Search changed")
            from rdkit import Chem
            from rdkit.Chem import rdMolAlign
            ref=Chem.MolFromMolBlock(job["reference"])
            for p,x in zip(data["poses"],data["analysis"]["rows"],strict=True):
                probe=Chem.Mol(ref)
                for i,(_,point_) in enumerate(p["atoms"]):
                    probe.GetConformer().SetAtomPosition(plan["reference"]["poseToReference"][i],point_)
                rms=rdMolAlign.CalcRMS(probe,ref,symmetrizeConjugatedTerminalGroups=False)
                require(p["id"]==x["id"] and abs(x["rmsd"]-rms)<1e-6,"Independent RMSD mismatch")
            sec["runs"]=data["analysis"]["runs"]
            sec["leaderDetails"]=[breakdown(data,p,x["rmsd"])
                                  for p,x in zip(data["poses"],data["analysis"]["rows"],strict=True)
                                  if p["rank"]==1]
    baseline.save(out/(step+".json"),rows)


if __name__=="__main__":
    require(sys.flags.isolated,"Use isolated interpreter")
    step,directory=sys.argv[1:]
    require(step in ("collect","verify","dock","replay"),"Unknown operation")
    sys.path.append(str(Path(sys.executable).resolve().parents[3]/"properties"))
    import gemmi
    from chemflow import mac_study as study, rigid_receptor
    baseline.gemmi,baseline.rigid_receptor=gemmi,rigid_receptor
    out=Path(directory)
    if step=="replay":
        require((out/"archive.json").is_file(),"Missing original search archive")
    if step=="collect":
        rows={}
        for code in [*PANEL,"secondary"]:
            row,model,job=sample("3MXF" if code=="secondary" else code,out,code=="secondary")
            rows[code]=row
            print(code,row.get("stop",row.get("hold",row["imported"])),flush=True)
            baseline.save(out/f"models/{code}.json",model)
            if job:
                baseline.save(out/"secondary.json",job)
        baseline.save(out/"results.json",rows)
    else:
        summarize(out,step)
