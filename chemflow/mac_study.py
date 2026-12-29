"""Offline desktop adapter. Read immutable library originals only after selection."""
from contextlib import closing
import gzip
import hashlib
from importlib.metadata import version
import json
import math
import time
from pathlib import Path
import sqlite3

from . import custom, study_plan, study_record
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


def graph(job, binding=None):
    from rdkit import Chem
    from .molecules import read
    raw = job["ligand"]
    suffix = job["suffix"].lower()
    index = job.get("record", 0)
    check(type(index) is int and index >= 0, "Select a valid Workspace record.")
    if suffix == ".smi":
        check(index == 0, "SMILES has only one record.")
        graphs = [custom.molecule(raw, source_order=True)]
    else:
        _, graphs = read(raw.encode(), suffix)
    check(index < len(graphs), "Select a valid Workspace record.")
    if binding is not None:
        from .molecules import identity
        binding.update(identity(raw.encode(), suffix, index, graphs[index]))
    if suffix == ".smi":
        return graphs[0]
    mol = Chem.Mol(graphs[index])
    check(not Chem.SanitizeMol(mol, catchErrors=True), "Check valence and charges before continuing.")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


# The first profile is also used by atom editing. Recovery is opt-in for previews.
_PREVIEW_ATTEMPTS = ((1700, False, 80), (1701, False, 160), (1702, True, 240))


def _embed(tagged, recover):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    deadline = time.monotonic() + 25
    attempts = []
    for seed, random_start, iterations in (_PREVIEW_ATTEMPTS if recover else _PREVIEW_ATTEMPTS[:1]):
        work = Chem.AddHs(tagged)
        check(all(work.GetAtomWithIdx(i).GetIntProp("_sourceIndex") == i
                  for i in range(tagged.GetNumAtoms())), "Atom order changed during preparation.")
        work.RemoveAllConformers()
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.enforceChirality = True
        params.maxIterations = iterations
        params.useRandomCoords = random_start
        if recover:
            remaining = int(deadline - time.monotonic())
            if remaining < 1:
                break
            params.timeout = min(remaining, 10)
        else:
            params.timeout = 25
        params.numThreads = 1
        params.trackFailures = True
        attempts.append(dict(seed=seed, randomStart=random_start, iterations=iterations))
        if AllChem.EmbedMolecule(work, params) == 0:
            return work, attempts
        attempts[-1]["failures"] = list(params.GetFailureCounts())
    if not recover:
        raise ValueError("3D embedding failed. Original coordinates retained.")
    reason = "Time limit reached" if time.monotonic() + 1 > deadline else "No conformer found"
    noun = "attempt" if len(attempts) == 1 else "attempts"
    raise ValueError(f"{reason} after {len(attempts)} {noun}. Original retained. "
                     "Check ring connections and stereo, or open an independently checked 3D SDF.")


def conformer(mol, *, recover=False):
    from rdkit import Chem
    check(1 <= mol.GetNumHeavyAtoms() <= 200 and len(Chem.GetMolFrags(mol)) == 1,
          "Generate 3D for one connected molecule up to 200 heavy atoms.")
    check(not mol.GetStereoGroups(), "Resolve enhanced stereochemistry before generating 3D.")
    stereo = Chem.FindPotentialStereo(mol)
    missing = [t for t in stereo if t.specified != Chem.StereoSpecified.Specified]
    if missing:
        if not recover:
            raise ValueError("Unassigned stereochemistry. Specify the center or double bond in the drawing first.")
        sites = []
        for t in missing[:4]:
            if t.type == Chem.StereoType.Atom_Tetrahedral:
                sites.append(f"atom {t.centeredOn + 1}")
            elif t.type == Chem.StereoType.Bond_Double:
                bond = mol.GetBondWithIdx(t.centeredOn)
                sites.append(f"bond {bond.GetBeginAtomIdx()+1}–{bond.GetEndAtomIdx()+1}")
        detail = ", ".join(sites) if sites else "the input drawing"
        if len(missing) > len(sites) and sites:
            detail += " and other sites"
        raise ValueError(f"Unassigned stereochemistry. Review {detail} in the source. "
                         "Specify only known configurations before generating 3D.")
    check(all(t.type in (Chem.StereoType.Atom_Tetrahedral, Chem.StereoType.Bond_Double) for t in stereo),
          "Unsupported stereochemistry. Original coordinates retained.")
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetIntProp("_sourceIndex", atom.GetIdx())
    work, attempts = _embed(tagged, recover)
    check(all(math.isfinite(c) for row in work.GetConformer().GetPositions() for c in row),
          "Nonfinite generated coordinates. Original retained.")
    # Re-read the actual spatial configuration independently of the input tags.
    verify = Chem.Mol(work)
    Chem.RemoveStereochemistry(verify)
    Chem.AssignStereochemistryFrom3D(verify, replaceExistingTags=True)
    check(Chem.MolToSmiles(verify) == Chem.MolToSmiles(work),
          "Generated coordinates disagree with source stereochemistry. Preview withheld.")
    xyz = work.GetConformer().GetPositions().tolist()[:mol.GetNumAtoms()]
    from .molecules import stereo_labels
    labels = stereo_labels(mol)
    check(len(labels) == len(stereo), "Incomplete stereochemical assignment.")
    result = dict(xyz=xyz, checked=len(stereo), labels=labels, method="ETKDGv3", rdkit=version("rdkit"))
    if recover:
        check(stereo_labels(verify) == labels, "Generated atom or bond stereo changed. Preview withheld.")
        result["embedding"] = attempts
    return result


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
    from . import receptor_scope
    selection = job.get("receptorSelection")
    if selection is not None:
        return receptor_scope.select(model,lookup,selection)
    if job["action"]=="study_structure":
        model["chainPreview"]=receptor_scope.inventory(model)
    elif model["chains"]>1:
        raise ValueError("Review each chain on the Protein step before using a multi-chain receptor.")
    return model, lookup


def process(job):
    action = job["action"]
    if action in ("study_library", "study_select"):
        return library(job, Path.home()/"Library/Application Support/Oxiranyl/Structure Library")
    if action == "study_starts":
        from .ligand_starts import survey
        result = survey(custom.checked_ligand(graph(job)))
        result.update(request=job["request"],source=custom.digest(job["ligand"]),
                      suffix=job["suffix"],record=job["record"])
        return result
    if action in ("study_inspect", "study_resolve"):
        from .structure_review import process as inspect_structure
        return inspect_structure(job)
    if action == "study_prepare_receptor":
        from .rigid_receptor import prepare
        return prepare(job, *model_for(job))
    if action == "study_restore":
        return restore(job["saved"])
    if action == "study_regroup":
        return study_record.regroup(restore(job["saved"]), job["cutoff"])
    if action == "study_replay":
        return study_record.review_again(restore(job["saved"]))
    if action == "study_panel":
        from .pose_audit import evaluate
        return evaluate(job["plan"].encode(), job["expected"], job["ranked"].encode())
    if action == "study_pose_edit":
        from .atom_preview import pose_preview
        return pose_preview(job)
    if action == "study_edit":
        from .atom_preview import preview
        return preview(job)
    if action == "study_strain":
        from .ligand_review import review
        return review(job)
    if action == "study_bbb":
        from .local_bbb import predict
        return predict(job)
    if action == "study_conformer":
        binding = {}
        molecule = graph(job, binding)
        if "request" in job or "identity" in job:
            check(type(job.get("request")) is int and job["request"] > 0 and
                  job.get("identity") == binding, "Structure changed. Reopen the selected record.")
        return dict(conformer(molecule, recover=True), identity=binding, request=job.get("request"))
    check(action in ("study_structure", "study_review", "study_dock", "study_cavities"), "Unsupported study operation.")
    model, lookup = model_for(job)
    if action == "study_structure":
        return dict(model, action="structure")
    if action=="study_cavities":
        from .pocket_search import search
        return dict(search(model, job, inspect=True, compare=job.get("compareNearby") is True),
                    request=job["request"])
    source = graph(job)
    mol = custom.checked_ligand(source)
    plan, prepared, exe = study_plan.resolve(job, model, lookup, mol, source)
    if action == "study_review":
        return plan
    return study_plan.execute(job, plan, prepared, exe, model)


def restore(raw):
    """Limit saved studies to the view data shape. Never execute saved commands."""
    import math

    check(len(raw.encode())<=study_plan.ARCHIVE_BYTES, "Saved study exceeds 64 MB.")
    def unique(pairs):
        record = dict(pairs)
        check(len(record)==len(pairs), "Duplicate archive field.")
        return record
    result = json.loads(raw, object_pairs_hook=unique)
    message = "Invalid or inconsistent Oxiranyl study."
    multi = result["schema"] in study_record.READERS
    def point(p):
        return (isinstance(p,list) and len(p)==3 and
                all(isinstance(x,(int,float)) and not isinstance(x,bool)
                    and math.isfinite(x) and abs(x)<100000 for x in p))

    check((multi or result["schema"] == "oxiranyl-mac-study/1") and result["action"]=="dock", message)
    check(result["outputSHA256"] == custom.digest(result["pdbqt"]), message)
    check(point(result["center"]) and 8 <= result["size"] <= 32, message)
    if result["schema"] != study_record.SCHEMA:
        check("receptorScope" not in result["model"] and "receptorScopeSHA256" not in result["review"],message)
    if multi:
        result = study_plan.restore(result)
    else:
        check(not any(k in result for k in ("analysis", "attempts", "reference")) and
              "reference" not in result["review"], message)
        poses=result["poses"]
        parts = result["pdbqt"].split("ENDMDL")
        check(not parts.pop().strip() and 1 <= len(parts) == len(poses) <= 5, message)
        for rank, (chunk, pose) in enumerate(zip(parts, poses, strict=True), 1):
            lines = chunk.strip().splitlines()
            scores = [float(line.split()[3]) for line in lines if line.startswith("REMARK VINA RESULT:")]
            atoms = [[line.split()[-1], custom.xyz(line)] for line in lines
                     if line.startswith(("ATOM  ","HETATM")) and line.split()[-1] not in ("H","HD","HS")]
            check(lines and lines[0].split() == ["MODEL",str(rank)] and
                  sum(line.startswith("MODEL") for line in lines) == 1 and
                  scores == [pose["score"]] and atoms == pose["atoms"], message)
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
    residue_ids = set()
    for row,names in zip(model["rows"],model["labels"]):
        chain,number,elements,*packed=row
        check(isinstance(chain,str) and type(number) is int and abs(number)<10000000
              and isinstance(elements,list) and 4<=len(elements)<=256 and len(names)==len(elements)+1
              and all(isinstance(s,str) and s for s in elements+names)
              and names[1:5]==["N","CA","C","O"] and len(packed)==3*len(elements)
              and all(type(i) is int and abs(i)<=100000000 for i in packed),message)
        check((chain, number) not in residue_ids, "Ambiguous residue number within a chain.")
        residue_ids.add((chain, number))
    for chain,start,end,kind in model["ranges"]:
        check(isinstance(chain,str) and type(start) is int and type(end) is int
              and abs(start)<10000000 and abs(end)<10000000 and kind in ("H","E"),message)
    check(len(model["ranges"])<=15000,message)
    check(result["viewSHA256"] == view_digest(result),message)
    return result


def view_digest(result):
    # Hash the rendering inputs too, including the complete residue / atom labels.
    data={key:result[key] for key in ("model","poses","bonds","center","size","outputSHA256")}
    if result.get("viewVersion")==2:
        data["viewVersion"] = 2
    return custom.digest(json.dumps(data,sort_keys=True,allow_nan=False))
