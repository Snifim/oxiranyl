"""Single neutral substitution and trace of an isolated-ligand minimization."""
import math

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors

from .mac_study import graph, conformer
from .sar import check

ELEMENTS = ("C", "N", "O", "F", "Cl", "Br")


def _validate(mol):
    check(2 <= mol.GetNumAtoms() <= 200 and len(Chem.GetMolFrags(mol)) == 1,
          "Choose one connected molecule with 2 to 200 atoms.")
    check(not mol.GetStereoGroups() and not Chem.GetMolSubstanceGroups(mol)
          and not any(a.GetIsotope() or a.HasQuery() or a.GetNumRadicalElectrons()
                      or a.GetAtomMapNum() or a.GetAtomicNum() <= 1 for a in mol.GetAtoms())
          and not any(b.HasQuery() for b in mol.GetBonds()),
          "Use a defined structure with implicit hydrogens and no groups, radicals, maps or isotopes.")
    stereo = Chem.FindPotentialStereo(mol)
    check(all(t.specified == Chem.StereoSpecified.Specified and
              t.type in (Chem.StereoType.Atom_Tetrahedral, Chem.StereoType.Bond_Double)
              for t in stereo), "Resolve stereochemistry before previewing this change.")
    return {(str(t.type), t.centeredOn) for t in stereo}


def preview(job, *, start_points=None):
    mol = graph(job)
    original = _validate(mol)
    index, symbol = job["atom"], job["element"]
    check(type(index) is int and 0 <= index < mol.GetNumAtoms(), "Select an atom first.")
    site = mol.GetAtomWithIdx(index)
    before = site.GetSymbol()
    check(symbol in ELEMENTS and before in ELEMENTS and before != symbol,
          "Choose a different supported element.")
    check(not site.GetFormalCharge() and not site.GetIsAromatic() and not site.GetNumExplicitHs()
          and not site.GetNoImplicit() and site.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
          and all(b.GetBondType() == Chem.BondType.SINGLE for b in site.GetBonds()),
          "Choose a neutral, non-aromatic atom with single bonds and no stereo tag or fixed hydrogens.")
    check(site.GetDegree() <= dict(C=4, N=3, O=2, F=1, Cl=1, Br=1)[symbol],
          "That element cannot retain these bonds in a neutral structure.")
    parent_formula = rdMolDescriptors.CalcMolFormula(mol)
    if start_points is not None:
        start = start_points
    elif mol.GetNumConformers() and mol.GetConformer().Is3D():
        start = mol.GetConformer().GetPositions().tolist()
    else:
        start = conformer(mol)["xyz"]
    site.SetAtomicNum(Chem.GetPeriodicTable().GetAtomicNumber(symbol))
    mol.ClearComputedProps()
    check(not Chem.SanitizeMol(mol, catchErrors=True), "Invalid substitution. Check valence.")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    check(_validate(mol) == original, "This change creates or removes stereochemistry. Review the drawing first.")
    expected = Chem.MolToSmiles(mol)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, xyz in enumerate(start):
        conf.SetAtomPosition(i, xyz)
    conf.Set3D(True)
    mol.AddConformer(conf)
    work = Chem.AddHs(mol, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(work, mmffVariant="MMFF94")
    check(props is not None, "MMFF94 parameters unavailable for this structure.")
    ff = AllChem.MMFFGetMoleculeForceField(work, props)
    check(ff is not None, "Unable to construct the isolated force field.")
    ff.Initialize()
    frames = []
    for step in range(101):
        done = step > 0 and ff.Minimize(maxIts=10) == 0
        energy = ff.CalcEnergy()
        pts = work.GetConformer().GetPositions().tolist()[:mol.GetNumAtoms()]
        check(math.isfinite(energy) and all(math.isfinite(x) and abs(x)<100000 for p in pts for x in p),
              "Unstable geometry. Preview withheld.")
        frames.append(dict(xyz=pts, energy=energy))
        if done:
            break
    check(done, "MMFF94 did not converge. Original retained.")
    spatial = Chem.Mol(work)
    Chem.RemoveStereochemistry(spatial)
    Chem.AssignStereochemistryFrom3D(spatial, replaceExistingTags=True)
    check(Chem.MolToSmiles(Chem.RemoveHs(spatial)) == expected,
          "Spatial stereo check failed. Original retained.")
    for i, xyz in enumerate(pts):
        mol.GetConformer().SetAtomPosition(i, xyz)
    mol.SetProp("_Name", "Oxiranyl variant")
    block = Chem.MolToMolBlock(mol, forceV3000=True)
    back = graph(dict(ligand=block, suffix=".mol"))
    check(Chem.MolToSmiles(back) == expected and [a.GetSymbol() for a in back.GetAtoms()] ==
          [a.GetSymbol() for a in mol.GetAtoms()], "MOL round trip failed. Preview withheld.")
    return dict(atom=index, before=before, element=symbol, frames=frames, sourceFormula=parent_formula,
                formula=rdMolDescriptors.CalcMolFormula(mol), smiles=expected, block=block,
                rdkit=rdBase.rdkitVersion, method="MMFF94", converged=True)


def pose_preview(job):
    """Start the isolated edit trace at an existing pose, using its original serial map."""
    from .custom import digest, xyz
    check(digest(job["ligand"]) == job["ligandSHA256"] and
          digest(job["pdbqt"]) == job["outputSHA256"], "Choose the exact original ligand and pose file.")
    mol = graph(job)
    _validate(mol)
    check(Chem.MolToSmiles(mol) == job["smiles"], "Source ligand identity changed.")
    lines = job["pdbqt"].split("ENDMDL")[job["pose"]].splitlines()
    serials, heavy = {}, []
    for line in lines:
        if line.startswith("REMARK INDEX MAP "):
            fields = list(map(int, line.split()[3:]))
            for idx, serial in zip(fields[::2], fields[1::2], strict=True):
                check(idx not in serials, "Duplicate index map entry.")
                serials[idx] = serial
        if line.startswith(("ATOM  ", "HETATM")) and line.split()[-1] not in ("HD", "H", "HS"):
            heavy.append((int(line[6:11]), line.split()[-1], xyz(line)))
    check(len(set(serials.values())) == len(serials), "Duplicate serial number.")
    n = mol.GetNumAtoms()
    check(n == len(heavy) and [[sym, p] for _, sym, p in heavy] == job["atoms"],
          "Saved coordinates do not match the raw pose.")
    order = {serial: i for i, (serial, _, _) in enumerate(heavy)}
    check(len(order) == n and all(serials.get(i+1) in order for i in range(n)),
          "Incomplete heavy-atom mapping.")
    # Source graph index to displayed pose index.
    ids = [order[serials[i+1]] for i in range(n)]
    edges = [[ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()]] for b in mol.GetBonds()]
    check(edges == job["bonds"], "Saved connectivity changed.")
    labels = {"A":"C", "NA":"N", "NS":"N", "OA":"O", "OS":"O", "SA":"S"}
    points = []
    for i, slot in enumerate(ids):
        _, sym, p = heavy[slot]
        check(labels.get(sym, sym) == mol.GetAtomWithIdx(i).GetSymbol()
              and all(math.isfinite(x) and abs(x)<100000 for x in p), "Pose element mismatch.")
        points.append(p)
    original = Chem.Mol(mol)
    original.RemoveAllConformers()
    conf = Chem.Conformer(n)
    for i, point in enumerate(points):
        conf.SetAtomPosition(i, point)
    conf.Set3D(True)
    original.AddConformer(conf)
    Chem.RemoveStereochemistry(original)
    Chem.AssignStereochemistryFrom3D(original, replaceExistingTags=True)
    check(Chem.MolToSmiles(original) == job["smiles"], "Pose stereo differs from the source.")
    index = ids.index(job["atom"])
    result = preview(dict(job, atom=index), start_points=points)
    for frame in result["frames"]:
        frame["xyz"] = [frame["xyz"][i] for i in sorted(range(n), key=ids.__getitem__)]
    result.update(atom=job["atom"], pose=job["pose"], outputSHA256=job["outputSHA256"])
    return result
