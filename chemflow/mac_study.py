"""Offline desktop adapter. Read immutable library originals only after selection."""
from contextlib import closing
import gzip
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sqlite3

from . import custom
from .sar import check

LIMIT = 24_000_000
EXTENSIONS = (".pdb", ".cif", ".mmcif")


def library(job, root):
    db = root/"library.sqlite3"
    if not db.is_file():
        return {"entries": []}
    with closing(sqlite3.connect(db.as_uri()+"?mode=ro", uri=True)) as conn:
        rows = conn.execute("""select f.name, f.sha, o.path from files f join original o
                               on f.sha=o.sha order by f.rowid desc""")
        entries = []
        for name, sha, path in rows:
            suffix = Path(name.lower().removesuffix(".gz")).suffix
            if suffix not in EXTENSIONS:
                continue
            if job["action"] == "study_library":
                entries.append(dict(name=name, sha=sha))
            elif job["sha"] == sha and name == job["name"]:
                p = Path(path)
                check(p.is_file() and p.stat().st_size <= LIMIT, "Choose a local model up to 24 MB.")
                data = p.read_bytes()
                check(hashlib.sha256(data).hexdigest() == sha, "Library checksum mismatch.")
                if name.lower().endswith(".gz"):
                    from io import BytesIO
                    with gzip.GzipFile(fileobj=BytesIO(data)) as stream:
                        data = stream.read(LIMIT+1)
                check(len(data) <= LIMIT, "Decompressed model exceeds 24 MB.")
                return dict(coordinates=data.decode("utf8"), protein="pdb" if suffix==".pdb" else "cif",
                            name=name, originalSHA256=sha)
    check(job["action"] == "study_library", "Library entry is no longer available.")
    return dict(entries=entries)


def graph(job):
    from rdkit import Chem
    from .molecules import read
    raw = job["ligand"]
    suffix = job["suffix"].lower()
    if suffix == ".smi":
        return custom.molecule(raw)
    _, graphs = read(raw.encode(), suffix)
    index = job.get("record", 0)
    check(isinstance(index, int) and 0 <= index < len(graphs), "Select a valid Workspace record.")
    mol = Chem.Mol(graphs[index])
    check(not Chem.SanitizeMol(mol, catchErrors=True), "Check valence and charges before continuing.")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def conformer(mol):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    check(1 <= mol.GetNumHeavyAtoms() <= 200 and len(Chem.GetMolFrags(mol)) == 1,
          "Generate 3D for one connected molecule up to 200 heavy atoms.")
    check(not mol.GetStereoGroups(), "Resolve enhanced stereochemistry before generating 3D.")
    stereo = Chem.FindPotentialStereo(mol)
    check(all(t.specified == Chem.StereoSpecified.Specified for t in stereo),
          "Unassigned stereochemistry. Specify the center or double bond in the drawing first.")
    check(all(t.type in (Chem.StereoType.Atom_Tetrahedral, Chem.StereoType.Bond_Double) for t in stereo),
          "Unsupported stereochemistry. Original coordinates retained.")
    work = Chem.AddHs(mol)
    work.RemoveAllConformers()
    params = AllChem.ETKDGv3()
    params.randomSeed = 1700
    params.enforceChirality = True
    params.maxIterations = 80
    params.timeout = 25
    check(AllChem.EmbedMolecule(work, params) == 0,
          "3D embedding failed. Original coordinates retained.")
    # Re-read the actual spatial configuration independently of the input tags.
    verify = Chem.Mol(work)
    Chem.RemoveStereochemistry(verify)
    Chem.AssignStereochemistryFrom3D(verify, replaceExistingTags=True)
    check(Chem.MolToSmiles(verify) == Chem.MolToSmiles(work),
          "Generated coordinates disagree with source stereochemistry. Preview withheld.")
    xyz = work.GetConformer().GetPositions().tolist()[:mol.GetNumAtoms()]
    Chem.AssignCIPLabels(mol)
    labels = []
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels.append([atom.GetIdx(), atom.GetIdx(), atom.GetProp("_CIPCode")])
    for bond in mol.GetBonds():
        if bond.HasProp("_CIPCode"):
            labels.append([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetProp("_CIPCode")])
    return dict(xyz=xyz, checked=len(stereo), labels=labels, method="ETKDGv3", rdkit=version("rdkit"))


def model_for(job):
    check(job["protein"] in ("pdb", "cif"), "Choose local PDB or mmCIF coordinates.")
    check(len(job["coordinates"].encode()) <= LIMIT, "Coordinate file exceeds 24 MB.")
    model, lookup = custom.coordinates(job)
    names = {}
    for chain, number, residue, atom in lookup:
        names.setdefault((chain, number), [residue]).append(atom)
    model["labels"] = [names[(r[0], r[1])] for r in model["rows"]]
    check(all(len(r[2])+1 == len(labels) for r, labels in zip(model["rows"], model["labels"])),
          "Incomplete receptor labels.")
    return model, lookup


def process(job):
    action = job["action"]
    if action in ("study_library", "study_select"):
        return library(job, Path.home()/"Library/Application Support/Oxiranyl/Structure Library")
    if action == "study_restore":
        return restore(job["saved"])
    if action == "study_panel":
        from .pose_audit import evaluate
        return evaluate(job["plan"].encode(), job["expected"], job["ranked"].encode())
    if action == "study_pose_edit":
        from .atom_preview import pose_preview
        return pose_preview(job)
    if action == "study_edit":
        from .atom_preview import preview
        return preview(job)
    if action == "study_bbb":
        from .local_bbb import predict
        return predict(job)
    if action == "study_conformer":
        return conformer(graph(job))
    check(action in ("study_structure", "study_review", "study_dock"), "Unsupported study operation.")
    model, lookup = model_for(job)
    if action == "study_structure":
        return dict(model, action="structure")
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    mol = custom.checked_ligand(graph(job))
    center = list(map(float, job["center"]))
    size = float(job["size"])
    retained = custom.validate_receptor(job["receptor"], lookup, center, size)
    custom.engine()
    summary = dict(modelSHA256=model["sha256"], receptorSHA256=custom.digest(job["receptor"]),
                   ligandSHA256=custom.digest(job["ligand"]), record=job.get("record", 0),
                   smiles=Chem.MolToSmiles(mol), formula=CalcMolFormula(mol),
                   charge=Chem.GetFormalCharge(mol), heavyAtoms=mol.GetNumHeavyAtoms(),
                   retained=retained, excluded=model["excluded"], center=center, size=size,
                   vinaSHA256=custom.MAC_VINA_SHA, rdkit=version("rdkit"), meeko=version("meeko"),
                   python=platform.python_version(), gemmi=version("gemmi"))
    if model["modelCount"] > 1:
        summary.update(modelIndex=model["modelIndex"], fileSHA256=model["fileSHA256"])
    summary["review"] = custom.digest(json.dumps(summary, sort_keys=True, allow_nan=False))
    if action == "study_review":
        return summary
    check(job.get("confirmed") is True and job.get("review") == summary["review"],
          "Review the current inputs and explicitly authorize this run.")
    import signal
    def cancelled(*_):
        raise ValueError("Docking cancelled.")
    signal.signal(signal.SIGTERM, cancelled)
    result = custom.dock(job, mol)
    check(result["source"]["sha256"] == model["sha256"], "Source frame changed.")
    result.update(action="dock", schema="oxiranyl-mac-study/1", model=model,
                review=summary, engine="AutoDock Vina 1.2.7",
                formula=summary["formula"], smiles=summary["smiles"],
                ligandSHA256=summary["ligandSHA256"], outputSHA256=custom.digest(result["pdbqt"]),
                originalSHA256=job.get("originalSHA256") or model["fileSHA256"])
    result["viewSHA256"]=view_digest(result)
    return result


def restore(raw):
    """Limit saved studies to the view data shape. Never execute saved commands."""
    import math

    result = json.loads(raw)
    message = "Invalid or inconsistent Oxiranyl 0.5 study."
    def point(p):
        return (isinstance(p,list) and len(p)==3 and
                all(isinstance(x,(int,float)) and not isinstance(x,bool)
                    and math.isfinite(x) and abs(x)<100000 for x in p))

    check(result["schema"] == "oxiranyl-mac-study/1" and result["action"]=="dock", message)
    check(result["outputSHA256"] == custom.digest(result["pdbqt"]), message)
    check(point(result["center"]) and 8 <= result["size"] <= 32, message)
    poses=result["poses"]
    n=len(poses[0]["atoms"])
    check(1<=len(poses)<=5 and 1<=n<=200 and len(result["bonds"])<=1000, message)
    for edge in result["bonds"]:
        check(len(edge)==2 and edge[0]!=edge[1] and all(type(i) is int and 0<=i<n for i in edge),message)
    for pose in poses:
        check(len(pose["atoms"])==n and type(pose["score"]) in (int,float)
              and math.isfinite(pose["score"]) and abs(pose["score"])<1e6 and "xyz" not in pose,message)
        for label, xyz in pose["atoms"]:
            check(isinstance(label,str) and point(xyz),message)
    model=result["model"]
    check(2 <= len(model["rows"]) == len(model["labels"]) <= 15000, message)
    check(model["sha256"] == result["source"]["sha256"] == result["review"]["modelSHA256"],message)
    for row,names in zip(model["rows"],model["labels"]):
        chain,number,elements,*packed=row
        check(isinstance(chain,str) and type(number) is int and abs(number)<10000000
              and isinstance(elements,list) and 4<=len(elements)<=256 and len(names)==len(elements)+1
              and all(isinstance(s,str) and s for s in elements+names)
              and names[1:5]==["N","CA","C","O"] and len(packed)==3*len(elements)
              and all(type(i) is int and abs(i)<=100000000 for i in packed),message)
    for chain,start,end,kind in model["ranges"]:
        check(isinstance(chain,str) and type(start) is int and type(end) is int
              and abs(start)<10000000 and abs(end)<10000000 and kind in ("H","E"),message)
    check(len(model["ranges"])<=15000,message)
    check(result["viewSHA256"] == view_digest(result),message)
    return result


def view_digest(result):
    # Hash the rendering inputs too, including the complete residue / atom labels.
    data={key:result[key] for key in ("model","poses","bonds","center","size","outputSHA256")}
    return custom.digest(json.dumps(data,sort_keys=True,allow_nan=False))
