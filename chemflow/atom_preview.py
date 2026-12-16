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


def preview(job):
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
    if mol.GetNumConformers() and mol.GetConformer().Is3D():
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
