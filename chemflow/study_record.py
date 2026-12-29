"""Portable Mac study records. Imported content is data, never executable arguments."""
import json
import math
from pathlib import Path
from . import custom
from .contracts import check

SCHEMA = "oxiranyl-mac-study/3"
PROTOCOL = "oxiranyl-plan/2"
# Historic readers use their own policy, independent of future execution settings.
READERS = {
    "oxiranyl-mac-study/2": "oxiranyl-plan/1",
    SCHEMA: PROTOCOL,
}
VINA_127 = "823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1"


def release():
    manifest = Path(__file__).with_name("build.json")
    if manifest.is_file():
        return json.loads(manifest.read_text())
    # Source-tree development only. Packaged builds must carry the manifest.
    import plistlib
    info = Path(__file__).resolve().parents[1]/"native/macos/Info.plist"
    meta = plistlib.loads(info.read_bytes())
    return dict(application=meta["CFBundleShortVersionString"], build=meta["CFBundleVersion"])


def fingerprint(p):
    """The engine inputs are independent of display, references and clustering."""
    return custom.digest(json.dumps({k:p[k] for k in (
        "receptorSHA256", "ligandPDBQTSHA256", "engine", "vinaSHA256", "runs",
        "timeoutSeconds", "platform")}, sort_keys=True, separators=(",", ":")))


def source_mapping(source, mol, mapping):
    # Canonicalization can reorder atoms. Never infer a unique correspondence
    # from a single match when symmetry permits several.
    matches = source.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=2)
    check(matches and len(matches[0]) == len(mapping), "Cannot map source ligand to prepared graph.")
    return dict(graphToSource=list(matches[0]), unique=len(matches)==1,
                basis="Parsed ligand before canonicalization · zero-based · symmetry may give equivalent maps")


def ligand_roles(mol, mapping, topology):
    """Record the specified formal charges and aromatic ring atoms in pose order."""
    charges = [0]*len(mapping)
    for atom in mol.GetAtoms():
        charges[mapping[atom.GetIdx()]] = atom.GetFormalCharge()
    rings = [[mapping[i] for i in ring] for ring in mol.GetRingInfo().AtomRings()
             if len(ring) in (5,6) and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)]
    from rdkit import Chem
    with_h = Chem.AddHs(mol)
    donors = {}
    hd = {serial for serial, _, t in topology["atoms"] if t=="HD"}
    for atom, serial in topology["indexMap"]:
        if serial not in hd:
            continue
        a = with_h.GetAtomWithIdx(atom-1)
        check(a.GetAtomicNum()==1 and a.GetDegree()==1, "Unmapped donor hydrogen.")
        parent = a.GetNeighbors()[0]
        if parent.GetSymbol() in ("O","N"):
            donors[str(serial)] = mapping[parent.GetIdx()]
    return dict(charges=charges, rings=rings, donorSlots=donors)


def ligand_display(mol, mapping, connections):
    """Copy annotations from the reviewed graph into the existing heavy-atom order."""
    n = mol.GetNumAtoms()
    check(sorted(mapping) == list(range(n)), "Unmapped ligand annotations.")
    atoms, labels, edges = [None]*n, [None]*n, []
    for a in mol.GetAtoms():
        slot = mapping[a.GetIdx()]
        atoms[slot] = a.GetSymbol()
        labels[slot] = dict(charge=a.GetFormalCharge(), isotope=a.GetIsotope(),
                            hybridization=str(a.GetHybridization()), aromatic=a.GetIsAromatic(),
                            stereo=str(a.GetChiralTag()))
    for b in mol.GetBonds():
        edges.append([mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()],
                      b.GetBondTypeAsDouble(), str(b.GetStereo()), str(b.GetBondDir())])
    check([edge[:2] for edge in edges] == connections, "Ligand display graph mismatch.")
    return dict(atoms=atoms, labels=labels, bonds=edges)


def package(job, prepared):
    return dict(protein=job["protein"], coordinates=job["coordinates"],
                receptor=job["receptor"], ligand=job["ligand"],
                prepared=prepared, reference=job.get("reference",""))


def check_inputs(p, data):
    message = "Study inputs are missing, altered or oversized."
    check(type(p["portable"]) is bool, message)
    if not p["portable"]:
        check(data is None, message)
        return
    check(isinstance(data, dict) and set(data)=={"protein", "coordinates", "receptor",
        "ligand", "prepared", "reference"} and data["protein"] in ("pdb","cif"), message)
    for key, limit, expected in (
        ("coordinates",24_000_000,p["fileSHA256"]), ("receptor",12_000_000,p["receptorSHA256"]),
        ("ligand",8*1024*1024,p["ligandSHA256"]), ("prepared",4_000_000,p["ligandPDBQTSHA256"]),
        ("reference",300_000,p["reference"]["sha256"] if p["reference"] else custom.digest(""))):
        s = data[key]
        check(type(s) is str and len(s.encode())<=limit and custom.digest(s)==expected, message)
    from .structure_review import MARK, read, unpack
    if "coordinateReview" in p:
        check(unpack(data["coordinates"], data["protein"], p["modelIndex"])[1] == p["coordinateReview"], message)
    if MARK in data["coordinates"]:
        read(data["coordinates"], data["protein"], p["modelIndex"])


def review_again(result):
    """Reprepare from source with the current worker. No stored commands or approval."""
    from .mac_study import process
    p = result["review"]
    files = result.get("inputs")
    check(result["schema"]==SCHEMA and files, "A portable study with verified inputs is required.")
    check_inputs(p, files)
    draft = {k:p[k] for k in ("modelIndex","originalSHA256","record","suffix","center",
                               "size","site","anchor","settings","portable")}
    draft.update({k:files[k] for k in ("protein","coordinates","receptor","ligand","reference")})
    if p["site"]=="cavity":
        draft["cavityID"]=p["cavityID"]
    if p["site"] == "atom":
        draft["atomIndex"] = p["atomIndex"]
    if "receptorScope" in result["model"]:
        draft["receptorSelection"] = result["model"]["receptorScope"]["selection"]
    draft.update(action="study_review", embeddingSeed=p.get("embeddingSeed",1700), sameFrame=bool(files["reference"]))
    new = process(draft)
    check(new["searchSHA256"] == p["searchSHA256"] and new["modelDigest"]==p["modelDigest"]
          and new["smiles"]==p["smiles"] and new["topology"]==p["topology"],
          "Repreparation or runtime differs. Review the inputs in a new study.")
    return dict(archive=result["archiveSHA256"], review=new)


def regroup(result, cutoff):
    from .pose_families import families
    check(result["schema"] in READERS and type(cutoff) in (float,int)
          and math.isfinite(cutoff) and 0.5<=cutoff<=5, "Use a family cutoff of 0.5–5 Å.")
    p = result["review"]
    params = dict(p, settings=dict(p["settings"],cutoff=float(cutoff)))
    report = families(result["poses"], result["attempts"], params)
    return dict(schema="oxiranyl-regroup/1", archive=result["archiveSHA256"],
                outputSHA256=result["outputSHA256"], originalCutoff=p["settings"]["cutoff"],
                analysis=report)
