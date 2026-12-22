"""Convert a verified Mac study snapshot to fixed, local, noncovalent preparation inputs."""
import math
import re

import numpy as np

from .records import require


STANDARD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


def receptor(model, review, histidines):
    rows, labels = model["rows"], model["labels"]
    require(3 <= len(rows) <= 500 and len(rows) == len(labels) and model["heavyAtoms"] <= 4200,
            "Use a complete 3–500 residue protein chain with at most 4200 heavy atoms.")
    chain = rows[0][0]
    require(re.fullmatch("[A-Za-z0-9]", chain) and all(row[0] == chain for row in rows),
            "Prepare one continuous protein chain with a one-character chain ID.")
    require(not model["partialOccupancy"] and not review["inventory"]["omitted"]
            and review["inventory"]["matched"] == model["heavyAtoms"],
            "Full receptor coverage required. Check occupancy and missing PDBQT atoms.")
    require(all(k in ("HOH", "WAT") for k in model["excluded"]),
            "Review excluded components. Metals, cofactors, bound ligands and modified residues are unsupported.")
    require(isinstance(histidines, dict) and
            set(histidines) == {str(r[1]) for r, names in zip(rows, labels) if names[0] == "HIS"},
            "Confirm a protonation state for each histidine.")
    lines, sequence, sulfur, heavy = [], [], [], []
    last = None
    for idx, ((_, number, elements, *coords), (name, *names)) in enumerate(zip(rows, labels)):
        require(name in STANDARD and 1 <= number <= 9999 and number == rows[0][1]+idx,
                "Use standard amino acids, positive consecutive residue numbers and no chain gaps.")
        if name == "HIS":
            name = histidines[str(number)]
            require(name in ("HIE", "HID", "HIP"), "Select HIE, HID or HIP.")
        sequence.append([number, name])
        points = np.asarray(coords, float).reshape(-1, 3)/1000
        require(len(names) == len(set(names)) == len(points) == len(elements)
                and np.max(np.abs(points)) < 999 and names[:4] == ["N","CA","C","O"],
                "Unresolved backbone or duplicate atoms.")
        aa = dict(zip(names, points))
        if last is not None:
            require(1.15 < math.dist(last, aa["N"]) < 1.55, f"Broken peptide before residue {number}.")
        last = aa["C"]
        if name != "GLY":
            require("CB" in aa and np.linalg.det([aa[k]-aa["CA"] for k in ("N","C","CB")]) > .5,
                    f"Missing CB or unresolved L stereochemistry at {number}.")
        if name == "CYS":
            require("SG" in aa and all(math.dist(aa["SG"], s) > 2.5 for s in sulfur),
                    "Missing sulfur or possible disulfide. A reviewed linked model is required.")
            sulfur.append(aa["SG"])
        for atom, el, (x,y,z) in zip(names, elements, points):
            require(re.fullmatch("[CNOS][A-Z0-9]{0,2}", atom) and el == atom[0]
                    and (atom != "OXT" or idx == len(rows)-1), "Unexpected protein atom or terminus.")
            heavy.append([number, atom, el, [x,y,z]])
            lines.append(f"ATOM  {len(lines)+1:5d} {(' '+atom):4s} {name} A{number:4d}    "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}")
    require(len(heavy) == model["heavyAtoms"], "Protein inventory mismatch.")
    ca = np.asarray([point for _, name, _, point in heavy if name == "CA"])
    require(np.linalg.matrix_rank(ca-ca.mean(0)) >= 2, "Degenerate protein alignment.")
    return "\n".join(lines)+"\nTER\nEND\n", dict(chain=chain, sequence=sequence, protein=heavy)


def pose_ligand(review, pose):
    """Rebuild the reviewed canonical graph in Vina heavy-atom order, preserving coordinates."""
    from rdkit import Chem
    from rdkit.Chem import Lipinski, rdMolDescriptors
    from .. import custom, study_record
    mol = custom.checked_ligand(Chem.MolFromSmiles(review["smiles"]))
    n = mol.GetNumAtoms()
    mapping = review["topology"]["graphToPose"]
    require(2 <= n == review["heavyAtoms"] <= 80 and sorted(mapping) == list(range(n))
            and all(type(i) is int for i in mapping)
            and all(a.GetSymbol() in ("C","N","O","F","S","Cl","Br") for a in mol.GetAtoms()),
            "Use a mapped 2–80 heavy atom C, N, O, F, S, Cl or Br organic ligand.")
    require(Chem.GetFormalCharge(mol) == review["charge"] and abs(review["charge"]) <= 2
            and rdMolDescriptors.CalcMolFormula(mol) == review["formula"]
            and Chem.MolToSmiles(mol) == review["smiles"]
            and study_record.ligand_display(mol, mapping, review["bonds"]) == review["ligandDisplay"]
            and study_record.ligand_roles(mol, mapping, review["topology"]) == review["ligandRoles"],
            "Ligand charge, stereo, atom map or bond orders differ from the docking record.")
    ordered = Chem.RenumberAtoms(mol, [mapping.index(i) for i in range(n)])
    conf = Chem.Conformer(n)
    conf.Set3D(True)
    for i, (kind, xyz) in enumerate(pose["atoms"]):
        el = ordered.GetAtomWithIdx(i).GetSymbol()
        require({"A":"C","NA":"N","NS":"N","OA":"O","OS":"O","SA":"S"}.get(kind, kind).upper()
                == el.upper(), "PDBQT element differs from the reviewed ligand.")
        conf.SetAtomPosition(i, xyz)
    ordered.AddConformer(conf)
    check = Chem.Mol(ordered)
    Chem.RemoveStereochemistry(check)
    Chem.AssignStereochemistryFrom3D(check)
    require(Chem.MolToSmiles(check) == review["smiles"],
            "Pose geometry and specified stereochemistry disagree. Review the original ligand.")
    full = Chem.AddHs(ordered, addCoords=True)
    require(full.GetNumAtoms() <= 220 and full.GetNumAtoms() > n, "Unsupported hydrogen inventory.")
    # Cut only non-ring rotatable bonds. The partition must cover each heavy atom exactly once.
    cuts = [ordered.GetBondBetweenAtoms(i,j).GetIdx()
            for i,j in ordered.GetSubstructMatches(Lipinski.RotatableBondSmarts)]
    split = Chem.FragmentOnBonds(ordered, cuts, addDummies=False) if cuts else ordered
    groups = {f"Group {i} · {len(ids)} heavy": list(ids)
              for i, ids in enumerate(Chem.GetMolFrags(split), 1)}
    acceptors = [int(hit[0]) for hit in Lipinski._HAcceptors(ordered)
                 if ordered.GetAtomWithIdx(hit[0]).GetSymbol() in ("N","O")]
    atoms = [[a.GetSymbol(), list(full.GetConformer().GetAtomPosition(a.GetIdx()))]
             for a in full.GetAtoms()]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in full.GetBonds()]
    require(all(.65 < math.dist(atoms[i][1], atoms[j][1]) < 2.25 for i,j,_ in bonds),
            "Unusable ligand bond length. Check pose mapping.")
    return full, dict(ligand=atoms, orders=bonds, groups=groups, acceptors=sorted(set(acceptors)))


def prepare(study, index, histidines):
    from .. import mac_study, study_record
    from .dock_amber import parameterize, rebuild
    import json
    require(study.get("schema") == study_record.SCHEMA, "Open a current Mac docking study with atom maps.")
    data = mac_study.restore(json.dumps(study, allow_nan=False))
    require(type(index) is int and 0 <= index < len(data["poses"]), "Select a completed docking pose.")
    p, pose = data["review"], data["poses"][index]
    pdb, rec = receptor(data["model"], p, histidines)
    mol, lig = pose_ligand(p, pose)
    source = dict(archive=data["archiveSHA256"], output=data["outputSHA256"], model=p["modelSHA256"],
                  receptor=p["receptorSHA256"], ligand=p["ligandSHA256"], pose=pose["id"],
                  run=pose["run"], rank=pose["rank"], score=pose["score"], smiles=p["smiles"],
                  formula=p["formula"], charge=p["charge"], graphToPose=p["topology"]["graphToPose"],
                  histidines=histidines, excluded=p["excluded"])
    package = dict(source=source, **rec, **lig, **parameterize(pdb, mol, p["charge"]))
    _, _, report = rebuild(package)
    return dict(package=package, review=report)
