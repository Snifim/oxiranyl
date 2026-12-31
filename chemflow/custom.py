"""One explicit local study per request. Never modifies the fixed pilot reports."""
from collections import Counter
from hashlib import sha256
from importlib.metadata import version
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Lock

from . import studies
from .contracts import check

PUBLIC = studies.HOME/"public-v1"
LOCK = Lock()
PRESETS = {"8p0t":studies.MANIFEST["8p0t.cif.gz"]["sha256"],
           "9rkz":"b2af89bcef23b97308dfbd2be8944bdd6a7b419db7c9c90fdb64d45164ed3f79",
           "1iep":studies.MANIFEST["1iep.cif.gz"]["sha256"]}
TOOLS = {"structure":"tv-prep-313","dock":"tv-prep-313","bbb":"bbb-313","sar":"bbb-313"}


def component_extent(points, center):
    """Largest axis displacement from the displayed heavy-atom center, in Å."""
    return max(abs(x-c) for point in points for x, c in zip(point, center, strict=True))


def digest(text):
    return sha256(text.encode()).hexdigest()


def execute(raw):
    job=json.loads(raw)
    check(isinstance(job,dict) and isinstance(job.get("action"),str) and job["action"] in TOOLS,
          "Unknown study.")
    check(job.get("confirmed") is True,"Review the study inputs before running.")
    folder=studies.HOME/TOOLS[job["action"]]
    exe=folder/("Scripts/python.exe" if sys.platform=="win32" else "bin/python")
    check(exe.is_file(),"Required isolated study environment unavailable.")
    check(LOCK.acquire(blocking=False),"Another custom study is running.")
    try:
        worker=subprocess.run([exe,"-m","chemflow.custom"],input=raw,capture_output=True,
                              cwd=Path(__file__).resolve().parents[1],timeout=390)
        check(worker.returncode==0,"Study worker stopped. Check the local environment.")
        data=json.loads(worker.stdout)
        if "error" in data:
            raise ValueError(data["error"])
        return worker.stdout
    except subprocess.TimeoutExpired as exc:
        raise ValueError("Study exceeded the local time limit.") from exc
    finally:
        LOCK.release()


def _residue_problem(chain, residue, atoms):
    """Explain a strict import refusal without choosing, deleting or moving atoms."""
    names = set()
    identities = Counter()
    alternates, invalid = set(), set()
    for atom in atoms:
        names.add(atom.name)
        alt = atom.altloc.strip("\0 ")
        identities[atom.name, alt] += 1
        if alt:
            alternates.add(alt)
        if not atom.occ > 0:
            invalid.add(f"{atom.name} {alt}".strip() + f" ({atom.occ:g})")
    reasons = []
    missing = [k for k in ("N", "CA", "C", "O") if k not in names]
    if missing:
        reasons.append("missing backbone " + ", ".join(missing))
    if alternates:
        reasons.append("alternate positions " + "/".join(sorted(alternates)))
    duplicates = [f"{name} {alt}".strip() for (name, alt), n in identities.items() if n > 1]
    for label, values in (("duplicate", duplicates), ("invalid occupancy", sorted(invalid))):
        if values:
            reasons.append(label + " " + ", ".join(values[:3]) + (f" and {len(values)-3} more" if len(values)>3 else ""))
    detail = " · ".join(reasons) or "ambiguous atom identity"
    return f"{chain or '–'}:{residue.seqid} {residue.name} · {detail}. Review the original structure."


def coordinates(job):
    import gemmi
    key=job["protein"]
    if key in PRESETS:
        path=PUBLIC/(key+".cif.gz")
        check(path.exists() and studies.digest(path)==PRESETS[key],"Missing or changed preset coordinates.")
        structure=gemmi.read_structure(str(path))
        sha=PRESETS[key]
    else:
        text=job["coordinates"]
        check(key in ("cif","pdb") and 0<len(text)<=24000000,"Use a single PDB or mmCIF coordinate model up to 24 MB.")
        sha=digest(text)
        from .structure_review import read
        structure, block = read(text, key, job.get("modelIndex", 0))
    count = len(structure)
    index = job.get("modelIndex", 0)
    if count != 1:
        check(key in ("pdb", "cif") and "modelIndex" in job,
              "Select exactly one coordinate model before import.")
    check(type(index) is int and 0 <= index < count, "Invalid conformation number.")
    model = structure[index]
    source_sha = sha
    if count > 1:
        sha = digest(f"oxiranyl-model/1:{source_sha}:{index}")
    rows,ranges,other,lookup=[],[],Counter(),{}
    names=set()
    components, partial = [], []
    protein_segments = {}
    for segment,chain in enumerate(model):
        for res in chain:
            if res.het_flag!="A":
                other[res.name]+=1
                if job.get("action","").startswith("study_"):
                    atoms=[a for a in res if not a.element.is_hydrogen]
                    usable=bool(atoms) and all(
                        a.occ>0 and not a.altloc.strip("\0 ") and
                        all(math.isfinite(x) and abs(x)<100000 for x in a.pos.tolist())
                        for a in atoms)
                    center=([round(sum(a.pos.tolist()[i] for a in atoms)/len(atoms), 4)
                             for i in range(3)] if usable else None)
                    components.append(dict(chain=chain.name, number=res.seqid.num, name=res.name,
                        insertion=res.seqid.icode.strip(), heavy=len(atoms), center=center,
                        alt=sorted({a.altloc.strip("\0 ") for a in atoms if a.altloc.strip("\0 ")}),
                        occupancy=sorted({round(a.occ, 4) for a in atoms if math.isfinite(a.occ)})))
                    # Preview-only metadata. Do not change frozen study inventories.
                    if usable and len(atoms) > 1 and job["action"] == "study_structure":
                        components[-1]["extent"] = component_extent(
                            (a.pos.tolist() for a in atoms), center)
                continue
            if job.get("action","").startswith("study_"):
                part = (segment, res.subchain)
                check(protein_segments.setdefault(chain.name,part)==part,
                      "Several polymer segments share a chain ID. Separate them before review.")
            num=res.seqid.num
            check((chain.name,num) not in names and not res.seqid.icode.strip(),
                  f"Resolve insertion code or duplicate at {chain.name} {res.name} {num}{res.seqid.icode.strip()} before import.")
            names.add((chain.name,num))
            atoms=[a for a in res if not a.element.is_hydrogen]
            atoms.sort(key=lambda a:{"N":0,"CA":1,"C":2,"O":3}.get(a.name,4))
            if [a.name for a in atoms[:4]] != ["N","CA","C","O"]:
                raise ValueError(_residue_problem(chain.name, res, atoms))
            points=[]
            symbols=[]
            for a in atoms:
                k=(chain.name,num,res.name,a.name)
                if a.altloc.strip("\0 ") or not a.occ > 0 or k in lookup:
                    raise ValueError(_residue_problem(chain.name, res, atoms))
                if abs(a.occ-1)>1e-4:
                    partial.append([*k,round(a.occ,4)])
                xyz=a.pos.tolist()
                check(all(math.isfinite(x) and abs(x)<100000 for x in xyz),"Invalid protein coordinates.")
                lookup[k]=xyz
                symbols.append(a.element.name)
                points.extend(round(x*1000) for x in xyz)
            rows.append([chain.name,num,symbols,*points])
    check(2<=len(rows)<=15000,"Choose a protein with 2 to 15,000 complete residues.")
    for part,kind in [(h,"H") for h in structure.helices]+[(s,"E") for sh in structure.sheets for s in sh.strands]:
        a,b=part.start,part.end
        start,end=a.res_id.seqid.num,b.res_id.seqid.num
        if a.chain_name==b.chain_name and 0<=end-start<=15000:
            ranges.append([a.chain_name,start,end,kind])
    inventory = {}
    if job.get("action","").startswith("study_"):
        check(len(components)<=50000, "Choose a model with at most 50,000 excluded components.")
        inventory=dict(components=components,partialOccupancy=partial)
        if job["action"]=="study_structure" and key in ("pdb","cif"):
            from .receptor_scope import chain_annotations
            from .site_annotations import annotations
            from .structure_review import MARK
            inventory.update(annotations(model, block if key == "cif" else None, text))
            if MARK in text and ("fileSites" in inventory or "uniProtMap" in inventory):
                inventory["siteNotice"] = "Source annotations on a reviewed derivative. Verify altered positions."
            inventory["chainAnnotations"]=chain_annotations(
                protein_segments, block if key=="cif" else None, text if key=="pdb" else "")
    return dict(**inventory,rows=rows,ranges=ranges,sha256=sha,source=key,excluded=dict(other),
                modelIndex=index,modelCount=count,fileSHA256=source_sha,
                chains=len(set(r[0] for r in rows)),residues=len(rows),heavyAtoms=len(lookup),
                resolution=structure.resolution or None),lookup


def molecule(text, *, source_order=False):
    from rdkit import Chem
    check(isinstance(text,str) and 0<len(text)<=300000,"Choose one ligand or supply one SMILES.")
    if "M  END" in text:
        block=text.replace("\r\n","\n")
        check(block.count("M  END")==1 and block.count("$$$$")<=1 and
              ("$$$$" not in block or block.rstrip().endswith("$$$$")),"Use one MOL or SDF record.")
        mol=Chem.MolFromMolBlock(block,strictParsing=True)
    else:
        check(len(text.strip().split())==1 and len(text)<4096,"Use a single SMILES without a name.")
        mol=Chem.MolFromSmiles(text.strip())
    canonical = checked_ligand(mol)
    return mol if source_order else canonical


def checked_ligand(mol):
    from rdkit import Chem
    check(mol and not mol.GetStereoGroups(), "Check the ligand and resolve enhanced stereo groups first.")
    check(mol and 1<=mol.GetNumHeavyAtoms()<=200 and len(Chem.GetMolFrags(mol))==1 and
          not any(not a.GetAtomicNum() or a.HasQuery() or a.GetNumRadicalElectrons() or a.GetIsotope()
                  for a in mol.GetAtoms()) and not any(b.HasQuery() for b in mol.GetBonds()) and
          not Chem.GetMolSubstanceGroups(mol),"Use one defined organic molecule without radicals, queries or isotopes.")
    check(any(a.GetAtomicNum()==6 for a in mol.GetAtoms()),"Use an organic ligand.")
    check(all(t.specified==Chem.StereoSpecified.Specified for t in Chem.FindPotentialStereo(mol)),
          "Specify unresolved stereochemistry before a study.")
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolFromSmiles(Chem.MolToSmiles(mol))


def classify(mol, smiles):
    import torch
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_MODELS_DIR
    from .benchmark_bbb import BACKBONE
    if len(mol.GetSubstructMatches(BACKBONE))>=2:
        return dict(status="Withheld",reason="Peptide-like subgroup had too few BBB+ examples for evaluation.")
    approved=studies.latest("bbb")
    check(approved is not None,"No BBB benchmark is available to verify the model weights.")
    weights={str(p.relative_to(DEFAULT_MODELS_DIR)):studies.digest(p)
             for p in sorted(Path(DEFAULT_MODELS_DIR).rglob("*.pt"))}
    check(weights and weights==json.loads(approved.read_bytes())["results"]["weights"],
          "Model weights differ from the last completed public evaluation.")
    torch.set_num_threads(2)
    torch.manual_seed(17)
    engine=ADMETModel(drugbank_path=None,include_physchem=False,num_workers=0)
    frame=engine.predict(smiles=[smiles])
    check(list(frame.index)==[smiles],"The classifier could not retain this structure.")
    score=float(frame["BBB_Martins"].iloc[0])
    check(0<=score<=1,"Invalid BBB output.")
    return dict(status="Exploratory",score=score,model="ADMET-AI BBB_Martins",weights=weights,
                version=version("admet-ai"),benchmark=studies.digest(approved),
                limit="Training overlap and domain membership unknown. No brain concentration or clinical inference.")


def xyz(line):
    return [float(line[i:i+8]) for i in (30,38,46)]


def validate_receptor(text,lookup,center,size,*,inventory=None,complete=False):
    check(isinstance(text,str) and len(text)<=12000000,"Provide a reviewed rigid PDBQT.")
    check(len(center)==3 and all(math.isfinite(x) for x in center) and 8<=size<=32,
          "Specify X, Y and Z and a box side between 8 and 32 Å.")
    seen=set()
    serials=set()
    named_atoms=set()
    retained_residues={k[:3] for k in lookup} if complete else set()
    close=0
    for line in text.splitlines():
        if not line.strip() or line.startswith(("REMARK","TER","END","#")):
            continue
        check(line.startswith(("ATOM  ","HETATM")),"Rigid receptor atoms only. Review the PDBQT.")
        point=xyz(line)
        check(all(math.isfinite(v) for v in point),"Invalid PDBQT coordinates.")
        if inventory is not None:
            check(not line[26:27].strip() and not line[16:17].strip(),
                  "Resolve alternate or insertion identifiers in the prepared receptor.")
        if complete:
            serial=int(line[6:11])
            identity=(line[21].strip(),int(line[22:26]),line[17:20].strip())
            check(identity in retained_residues,
                  "The PDBQT includes an excluded chain, component or unmatched residue. Review the source.")
            check(serial>0 and serial not in serials and line[12:16].strip(),
                  "Use unique atom serials and named atoms in the prepared receptor.")
            atom_id=(*identity,line[12:16].strip())
            check(atom_id not in named_atoms, "Duplicate prepared atom name within a residue.")
            named_atoms.add(atom_id)
            serials.add(serial)
        if line.split()[-1] in ("HD","H","HS"):
            if complete:
                check((*identity,line[12:16].strip()) not in lookup,
                      "A source heavy atom is typed as hydrogen in the prepared receptor.")
            if inventory is not None:
                inventory["hydrogens"] += 1
            continue
        k=(line[21].strip(),int(line[22:26]),line[17:20].strip(),line[12:16].strip())
        check(k in lookup and k not in seen and math.dist(point,lookup[k])<=.02,
              "Prepared receptor heavy atoms must match the model by chain, residue, name and position within 0.02 Å.")
        if inventory is not None:
            expected=inventory["elements"][k]
            actual=line.split()[-1]
            element={"A":"C","NA":"N","NS":"N","OA":"O","OS":"O","SA":"S"}.get(actual,actual)
            check(element.upper()==expected.upper(),"Prepared receptor atom type differs from the model.")
        seen.add(k)
        close+=int(math.dist(point,center)<=size/2+4)
    if complete:
        check(len(seen)==len(lookup),
              "The PDBQT omits a retained heavy atom. Check the entire chain, including atoms outside the box.")
    check(close>=5,"No substantial protein near the search center.")
    missing=sum(1 for k,p in lookup.items() if k not in seen and
                all(abs(x-c)<=size/2+5 for x,c in zip(p,center)))
    check(not missing,"The PDBQT omits protein heavy atoms in or near the search box.")
    if inventory is not None:
        inventory.pop("elements")
        inventory["omitted"]=[list(k) for k in lookup if k not in seen]
        inventory["matched"]=len(seen)
    return len(seen)


def pose_bonds(result,mol):
    block=result.split("ENDMDL")[0].splitlines()
    mapping={}
    for line in block:
        if line.startswith("REMARK INDEX MAP "):
            data=list(map(int,line.split()[3:]))
            mapping.update(zip(data[::2],data[1::2]))
    order=[int(line[6:11]) for line in block if line.startswith(("ATOM  ","HETATM"))
           and line.split()[-1] not in ("HD","H","HS")]
    ids=[order.index(mapping[i+1]) for i in range(mol.GetNumAtoms())]
    check(len(set(ids))==len(order),"Ambiguous ligand atom map.")
    return [[ids[b.GetBeginAtomIdx()],ids[b.GetEndAtomIdx()]] for b in mol.GetBonds()]


MAC_VINA_SHA = "823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1"


def engine():
    if sys.platform == "darwin" and sys.flags.isolated:
        path = Path(__file__).resolve().parents[3] / "MacOS" / "vina"
        expected = MAC_VINA_SHA
    else:
        path = PUBLIC / "vina.exe"
        expected = studies.MANIFEST["vina.exe"]["sha256"]
    check(path.is_file() and studies.digest(path) == expected, "Missing or changed Vina executable.")
    return path


def verify_geometry(ligand):
    """Check the spatial configuration before Meeko without editing the source tags."""
    from rdkit import Chem
    copy = Chem.Mol(ligand)
    Chem.RemoveStereochemistry(copy)
    Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)
    check(Chem.MolToSmiles(copy)==Chem.MolToSmiles(ligand),
          "Minimized coordinates disagree with source stereochemistry. Check the specified state.")


def starting_geometry(mol, seed=1700):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ligand=Chem.AddHs(mol)
    params=AllChem.ETKDGv3()
    params.randomSeed=seed
    check(AllChem.EmbedMolecule(ligand,params)==0 and AllChem.MMFFOptimizeMolecule(ligand,maxIters=3000)==0,
          "Ligand embedding or MMFF minimization failed.")
    verify_geometry(ligand)
    return ligand


def prepare_ligand(mol, seed=1700):
    import meeko
    ligand = starting_geometry(mol, seed)
    setup,=meeko.MoleculePreparation().prepare(ligand)
    body,ok,_=meeko.PDBQTWriterLegacy.write_string(setup,add_index_map=True)
    check(ok,"Ligand PDBQT preparation failed.")
    return body


def dock(job,mol):
    info,lookup=coordinates(job)
    receptor=job["receptor"]
    center,size=list(map(float,job["center"])),float(job["size"])
    retained=validate_receptor(receptor,lookup,center,size)
    vina=engine()
    body=prepare_ligand(mol)
    with TemporaryDirectory(prefix="oxiranyl-study-") as folder:
        work=Path(folder)
        (work/"receptor.pdbqt").write_text(receptor,encoding="utf8")
        (work/"ligand.pdbqt").write_text(body,encoding="utf8")
        cmd=[str(vina),"--receptor","receptor.pdbqt","--ligand","ligand.pdbqt","--out","poses.pdbqt",
             "--cpu","2","--seed","1701","--exhaustiveness","4","--num_modes","5"]
        for axis,val in zip("xyz",center):
            cmd.extend(["--center_"+axis,str(val),"--size_"+axis,str(size)])
        try:
            done=subprocess.run(cmd,cwd=work,capture_output=True,timeout=300)
        except subprocess.TimeoutExpired as exc:
            raise ValueError("The docking process reached its five-minute limit.") from exc
        check(done.returncode==0,"Vina did not complete. Check receptor, ligand and search box.")
        result=(work/"poses.pdbqt").read_text()
    poses=[]
    for chunk in result.split("ENDMDL"):
        score=next((float(line.split()[3]) for line in chunk.splitlines() if line.startswith("REMARK VINA RESULT:")),None)
        if score is None:
            continue
        pts=[(line.split()[-1],xyz(line)) for line in chunk.splitlines()
             if line.startswith(("ATOM  ","HETATM")) and line.split()[-1] not in ("H","HD","HS")]
        check(math.isfinite(score) and all(math.isfinite(v) for _,p in pts for v in p),
              "Invalid score or coordinates.")
        check(len(pts)==mol.GetNumHeavyAtoms(),"Unexpected pose atom count.")
        check(not poses or [a[0] for a in poses[0]["atoms"]] == [a[0] for a in pts],
              "Pose atom order changed.")
        poses.append(dict(score=score,atoms=pts))
    check(poses,"No poses were returned.")
    info.pop("rows")
    info.pop("ranges")
    return dict(status="Exploratory",poses=poses,pdbqt=result,bonds=pose_bonds(result,mol),source=info,retained=retained,
                receptorSHA256=digest(receptor),ligandPDBQTSHA256=digest(body),vinaSHA256=studies.digest(vina),
                meeko=version("meeko"),command=cmd[1:],center=center,size=size,
                limit="Single noncovalent rigid-receptor search. No binding or selectivity validation.")


def run(job):
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    action=job["action"]
    base=dict(action=action,python=platform.python_version(),rdkit=version("rdkit"))
    if action in ("structure","dock"):
        base["gemmi"]=version("gemmi")
    if action=="structure":
        return {**base,**coordinates(job)[0]}
    mol = molecule(job["ligand"])
    smiles=Chem.MolToSmiles(mol)
    base.update(smiles=smiles,formula=CalcMolFormula(mol),ligandSHA256=digest(job["ligand"]))
    if action=="bbb":
        result=classify(mol,smiles)
    elif action=="sar":
        from .sar import fit_panel,withheld
        base.update(numpy=version("numpy"),scipy=version("scipy"))
        result=(fit_panel(job["panel"],mol) if job.get("panel") else
                withheld("No eligible training series in the built-in evidence. Supply a reviewed public assay panel."))
    else:
        result=dock(job,mol)
    return {**base,**result}


if __name__=="__main__":
    from contextlib import redirect_stdout
    with redirect_stdout(sys.stderr):
        try:
            output=run(json.loads(sys.stdin.buffer.read()))
        except ValueError as exc:
            output={"error":str(exc)[:240]}
        except Exception:
            output={"error":"Processing failed. Verify the supported file formats and isolated tools."}
    sys.stdout.buffer.write(json.dumps(output,allow_nan=False).encode())
