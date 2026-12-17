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


REPORT_SHA256 = "943ad247b37e4a256762b8c57d77c56e4cff54f5751cdc97de093e19c89b063b"
THRESHOLD = 0.5


def archived_errors():
    """Read frozen aggregates only. Never choose a cutoff using this comparison."""
    path = MODEL.with_name("mac-bbb.json")
    if not path.exists():
        path = MODEL.parents[1] / "benchmarks" / path.name
    raw = path.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == REPORT_SHA256, "BBB comparison checksum failed.")
    archive = json.loads(raw)
    check(archive["sha256"] == SHA256 and archive["rdkit"] == rdBase.rdkitVersion,
          "BBB comparison version mismatch.")
    result = dict(source="B3DB", sha256=REPORT_SHA256, threshold=THRESHOLD,
                  scope="Archived counts. Proxy exclusion omits only peptide-like records. "
                        "Coverage of the full app eligibility policy is unknown.")
    for key in ("all", "excludingPeptideProxy"):
        data = archive[key]
        c = data["confusion"]
        tp, tn, fp, fn = (c[k] for k in ("tp", "tn", "fp", "fn"))
        check(tp + fn == data["positive"] and tn + fp == data["negative"]
              and tp + fn + tn + fp == data["n"], "Invalid BBB counts.")
        result[key] = dict(data, falsePositiveRate=fp/(fp+tn), precision=tp/(tp+fp),
                           sensitivity=tp/(tp+fn), specificity=tn/(tn+fp),
                           positiveCallRate=(tp+fp)/data["n"], prevalence=data["positive"]/data["n"])
    return result


def predict(job):
    from .mac_study import graph
    from .properties import _describe
    mol = graph(job)
    values, _, _ = _describe(None, None, mol)
    mol = Chem.RemoveHs(checked_ligand(mol))
    smiles = Chem.MolToSmiles(mol)
    result = dict(schema="oxiranyl-bbb/2", record=job.get("record", 0) + 1,
                  sha256=hashlib.sha256(job["ligand"].encode()).hexdigest(), smiles=smiles,
                  values=values, model="Martins random forest · 300 trees", modelSHA256=SHA256,
                  rdkit=rdBase.rdkitVersion, threshold=THRESHOLD, comparison=archived_errors(),
                  endpoint="Historical binary BBB class", calibrated=False,
                  fingerprint=dict(type="Morgan", radius=2, bits=2048, chirality=False),
                  policy=dict(version=1, domain="Unassessed", domainThreshold=None,
                              uncertaintyBand=None, peptideProxy="Withhold at two or more backbone matches"),
                  overlap=dict(sourceParent=None, usedForFit=None, nearestSimilarity=None),
                  profile="Descriptive context only. The forest uses the fingerprint alone.",
                  limit="Exploratory class score. Does not determine brain concentration, transport, efficacy or safety.")
    result["backboneMatches"] = len(mol.GetSubstructMatches(BACKBONE))
    if result["backboneMatches"] >= 2:
        return dict(result, status="Withheld", reason="At least two backbone matches. "
                    "Too few positive peptide-like examples in the archived comparison.")
    model = load_model()
    parent = rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol))
    seen = parent_id(Chem.MolToSmiles(parent, isomericSmiles=False)) in model["parents"]
    s = score(model["trees"], FP.GetFingerprint(mol))
    result["overlap"]["sourceParent"] = seen
    result["overlap"]["parentSHA256"] = parent_id(Chem.MolToSmiles(parent, isomericSmiles=False))
    return dict(result, status="Exploratory", score=s, label="BBB+" if s >= THRESHOLD else "BBB−",
                reason="Score meets the fixed cutoff." if s >= THRESHOLD else "Score below the fixed cutoff.",
                trainingParent=seen, benchmark=model["benchmark"])
