"""Build display annotations from the pinned public SDF. Never infer orders from distances."""
import hashlib
import json
import math
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import Lipinski

from chemflow import study_record
from chemflow.dynamics.records import require


def build(sdf):
    sources = json.loads(Path("chemflow/public-inputs.json").read_text())
    sha = hashlib.sha256(sdf.read_bytes()).hexdigest()
    require(sha == sources["1iep_ligand.sdf"]["sha256"], "Wrong SDF.")
    source = Path("native/data/docking.json").read_bytes()
    docking = json.loads(source)["results"]
    model = json.loads(Path("chemflow/dynamics/abl16.json").read_text())
    mol = Chem.MolFromMolFile(str(sdf))
    require(mol and model["ligandSHA"] == sha and mol.GetNumAtoms() == len(docking["atoms"]) == 37,
            "Inconsistent ligand identity.")
    mapped = []
    for pos, symbol in zip(docking["reference"], docking["atoms"], strict=True):
        hits = [i for i, point in enumerate(mol.GetConformer().GetPositions())
                if math.dist(point, pos) < .01 and symbol == mol.GetAtomWithIdx(i).GetSymbol()]
        require(len(hits) == 1, "Ambiguous SDF atom.")
        mapped.append(hits[0])
    require(len(set(mapped)) == 37 and len(set(model["ccdNames"])) == 37, "Repeated atom.")
    mol = Chem.RenumberAtoms(mol, mapped)
    require(Chem.GetFormalCharge(mol) == 1 and model["reference"] == docking["reference"],
            "Reference chemistry mismatch.")
    for row in model["poses"]:
        pose = docking["runs"][row["run"]-1]["poses"][row["rank"]-1]
        require(pose["xyz"] == row["xyz"][:37] and pose["score"] == row["score"], "Pose drift.")
    graph = study_record.ligand_display(mol, list(range(37)),
            [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()])
    edges = {tuple(sorted(b[:2])):b for b in graph["bonds"]}
    require(len(edges) == len(docking["bonds"]) == 41 and
            set(edges) == {tuple(sorted(b[:2])) for b in docking["bonds"]}, "Bond mismatch.")
    graph["bonds"] = [[i,j,*edges[tuple(sorted([i,j]))][2:]] for i,j,*_ in docking["bonds"]]
    smi = Chem.MolToSmiles(mol)
    mapping = list(mol.GetSubstructMatch(Chem.MolFromSmiles(smi), useChirality=True))
    require(sorted(mapping) == list(range(37)), "Canonical identity mismatch.")
    roles = study_record.ligand_roles(mol, list(range(37)), dict(atoms=[],indexMap=[]))
    return dict(graph, names=model["ccdNames"], roles=roles, smiles=smi, graphToPose=mapping,
                rotors=mol.GetSubstructMatches(Lipinski.RotatableBondSmarts), sourceSHA=sha,
                archive=hashlib.sha256(source).hexdigest(), rdkit=rdBase.rdkitVersion)


if __name__ == "__main__":
    Path(sys.argv[2]).write_text(json.dumps(build(Path(sys.argv[1])), indent=1)+"\n")
