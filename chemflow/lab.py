"""Offline reference lookup for an already sanitized single molecule."""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from zipfile import BadZipFile, ZipFile

LIBRARY = Path(__file__).with_name("lab-reference.zip")
SOURCES = {
    "solubility": "https://doi.org/10.5281/zenodo.22648301",
    "boiling": "https://doi.org/10.5281/zenodo.14392754",
}


def key_for(mol):
    from rdkit import Chem
    # Never equate salts, tautomers, isotopologues or unresolved stereoisomers.
    if (mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or
            any(a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetFormalCharge()
                for a in mol.GetAtoms()) or
            any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol))):
        return None
    smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    return sha256(smiles.encode()).hexdigest()


@lru_cache(maxsize=1)
def library():
    return ZipFile(LIBRARY)


def lookup(key):
    if not key:
        return {"status": "review"}
    try:
        archive = library()
        if key not in archive.NameToInfo:
            return {"status": "no_match"}
        return {"status": "matched", **json.loads(archive.read(key))}
    except (OSError, BadZipFile, ValueError, KeyError):
        return {"status": "unavailable"}
