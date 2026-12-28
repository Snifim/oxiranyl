"""Shared features for offline development and prediction. Input is a checked graph."""
import hashlib
import math

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdDistGeom, rdFingerprintGenerator, rdMolDescriptors as md
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
COLUMNS = ("mass", "cLogP", "TPSA", "donors", "acceptors", "rotors", "charge", "fractionSp3",
           "aromaticRings", "heavyAtoms", "NPR1", "NPR2", "radiusGyrationA", "asphericity")
ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def identity(mol):
    # Only matching ignores stereo and neutralizes charges. Features use the original state.
    parent = rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol))
    key = Chem.MolToSmiles(parent, isomericSmiles=False)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=parent, includeChirality=False)
    return hashlib.sha256(key.encode()).hexdigest(), scaffold


def descriptors2d(mol):
    return [Descriptors.MolWt(mol), Crippen.MolLogP(mol), md.CalcTPSA(mol),
              Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol),
              Lipinski.NumRotatableBonds(mol), Chem.GetFormalCharge(mol),
              md.CalcFractionCSP3(mol), md.CalcNumAromaticRings(mol), mol.GetNumHeavyAtoms()]


def features(smiles):
    # Canonical atom order prevents a different input order/orientation changing the embed.
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not 1 <= mol.GetNumHeavyAtoms() <= 75 or any(
            atom.GetAtomicNum() not in ELEMENTS for atom in mol.GetAtoms()):
        raise ValueError("Outside the supported elements or 75 heavy atom limit.")
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = 250
    params.maxIterations = 12
    params.numThreads = 1
    graph = Chem.AddHs(mol)
    if rdDistGeom.EmbedMolecule(graph, params) < 0:
        raise ValueError("Unable to generate a reproducible conformer.")
    values = descriptors2d(mol) + [md.CalcNPR1(graph), md.CalcNPR2(graph), md.CalcRadiusOfGyration(graph),
              md.CalcAsphericity(graph)]
    if not all(map(math.isfinite, values)):
        raise ValueError("Invalid molecular descriptors.")
    return FP.GetFingerprint(mol), values
