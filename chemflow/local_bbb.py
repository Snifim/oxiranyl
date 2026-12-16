"""Offline, single-record BBB classification. Model files contain data only."""
import gzip
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

from .custom import checked_ligand, check

MODEL = Path(__file__).with_name("bbb-forest.json.gz")
SHA256 = "459471e03d007af59f6d005457f46987a3dfedaa3d1d1ee1b4e4682a806964ea"
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
BACKBONE = Chem.MolFromSmarts("[#7]-[C;X4]-[C](=[O])")


def parent_id(key):
    return hashlib.sha256(key.encode()).hexdigest()


def load_model():
    raw = MODEL.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == SHA256, "BBB model checksum failed. Reinstall the verified app.")
    model = json.loads(gzip.decompress(raw))
    check(model["format"] == 1 and len(model["trees"]) == 300 and model["rdkit"] == rdBase.rdkitVersion,
          "BBB model or RDKit version mismatch.")
    return model


def score(trees, fingerprint):
    # A Morgan bit is zero or one. The left child immediately follows its parent.
    total = 0.
    for tree in trees:
        node = tree[0]
        i = 0
        while isinstance(node, list):
            bit, right = node
            i = right if fingerprint[bit] else i + 1
            node = tree[i]
        total += node
    value = total / len(trees)
    check(math.isfinite(value) and 0 <= value <= 1, "Invalid model result.")
    return value


def predict(job):
    from .mac_study import graph
    from .properties import _describe
    mol = graph(job)
    values, _, _ = _describe(None, None, mol)
    mol = Chem.RemoveHs(checked_ligand(mol))
    smiles = Chem.MolToSmiles(mol)
    result = dict(schema="oxiranyl-bbb/1", record=job.get("record", 0) + 1,
                  sha256=hashlib.sha256(job["ligand"].encode()).hexdigest(), smiles=smiles,
                  values=values, model="Martins random forest · 300 trees", modelSHA256=SHA256,
                  rdkit=rdBase.rdkitVersion, threshold=0.5,
                  limit="Exploratory class score. Does not determine brain concentration, transport, efficacy or safety.")
    if len(mol.GetSubstructMatches(BACKBONE)) >= 2:
        return dict(result, status="Withheld", reason="Too few positive peptide-like examples in the benchmark.")
    model = load_model()
    parent = rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol))
    seen = parent_id(Chem.MolToSmiles(parent, isomericSmiles=False)) in model["parents"]
    s = score(model["trees"], FP.GetFingerprint(mol))
    return dict(result, status="Exploratory", score=s, label="BBB+" if s >= 0.5 else "BBB−",
                trainingParent=seen, benchmark=model["benchmark"])
