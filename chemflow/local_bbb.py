"""Offline, single-record BBB classification. Model files contain data only."""
import base64
import gzip
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem, rdBase, DataStructs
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


POLICY_SHA = "9376a6fc930ddd264347b307c82cf0a9e7eaac706abb148a959af79bf4bd3f44"
CHECK_SHA = "fb11ba95d356d317af8a1ff754cac9fd48b67b1fbc47b7d258f19e61f6bf7c70"


def load_policy(model):
    raw = MODEL.with_name("bbb-policy.json.gz").read_bytes()
    path = MODEL.with_name("mac-bbb-024.json")
    report = (path if path.exists() else MODEL.parents[1]/"benchmarks"/path.name).read_bytes()
    check(hashlib.sha256(raw).hexdigest() == POLICY_SHA and hashlib.sha256(report).hexdigest() == CHECK_SHA,
          "BBB decision evidence changed.")
    index, evidence = json.loads(gzip.decompress(raw)), json.loads(report)
    check(index["forest"] == evidence["forest"] == SHA256 and index["rdkit"] == rdBase.rdkitVersion
          and evidence["policySHA256"] == POLICY_SHA and index["rule"] == evidence["rule"]
          and index["sources"] == evidence["inputs"] == model["sources"]
          and len(index["parents"]) == len(index["fingerprints"]) == model["train"],
          "BBB decision evidence incompatible.")
    return index, evidence


def decision(score, similarity, rule):
    check(all(math.isfinite(x) and 0 <= x <= 1 for x in (score, similarity)) and
          0 <= rule["negative"] < rule["positive"] <= 1 and 0 <= rule["similarity"] <= 1,
          "Invalid BBB decision.")
    if similarity < rule["similarity"]:
        return "Uncertain", "Low similarity to the fitting cohort. The score alone cannot support a call."
    if score >= rule["positive"]:
        return "Likely BBB+", "Above or at the exploratory positive cutoff."
    if score <= rule["negative"]:
        return "Likely BBB−", "Below or at the exploratory negative cutoff."
    return "Uncertain", "Between the two score cutoffs."


def matching_parents(mol, query, model, index):
    """Reconstruct support from the pinned bank without rerunning any predictor."""
    parent = rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol))
    key = parent_id(Chem.MolToSmiles(parent, isomericSmiles=False))
    bank = [DataStructs.CreateFromBinaryText(base64.b64decode(a, validate=True))
            for a in index["fingerprints"]]
    return dict(sourceParent=key in model["parents"], parentSHA256=key,
                usedForFit=key in index["parents"],
                nearestSimilarity=max(DataStructs.BulkTanimotoSimilarity(query, bank)))


def supplementary(job, result):
    from .contracts import bbb_extras
    smiles = result["smiles"]

    def part(key):
        from .bbb_panel import panel
        data = panel(smiles, key)
        check(data["status"] == "Exploratory", "Optional features unavailable.")
        return {key: data}

    def research():
        from . import bbb_research
        return dict(research091=bbb_research.predict(smiles), logD74=bbb_research.logd(smiles))

    providers = {k: (lambda k=k: part(k)) for k in ("neighbors","candidate","transport")}
    bbb_extras(result, job.get("components", []), dict(providers, research=research))
    if job.get("drawReferences") is True and "neighbors" in result:
        from .bbb_panel import drawings
        result["drawings"] = drawings(result["neighbors"]["neighbors"])
    return result


def predict(job):
    from .mac_study import graph
    from .properties import _describe
    mol = graph(job)
    values, _, _ = _describe(None, None, mol)
    mol = Chem.RemoveHs(checked_ligand(mol))
    smiles = Chem.MolToSmiles(mol)
    result = dict(schema="oxiranyl-bbb/5", record=job.get("record", 0) + 1,
                  sha256=hashlib.sha256(job["ligand"].encode()).hexdigest(), smiles=smiles,
                  values=values, model="Martins random forest · 300 trees", modelSHA256=SHA256,
                  rdkit=rdBase.rdkitVersion, baselineThreshold=THRESHOLD, comparison=archived_errors(),
                  endpoint="Historical binary BBB class", calibrated=False,
                  fingerprint=dict(type="Morgan", radius=2, bits=2048, chirality=False),
                  policy=dict(version=2, domain="Unassessed", domainThreshold=None,
                              uncertaintyBand=None, peptideProxy="Withhold at two or more backbone matches"),
                  overlap=dict(sourceParent=None, usedForFit=None, nearestSimilarity=None),
                  profile="Descriptive context only. The forest uses the fingerprint alone.",
                  limit="Exploratory class score. Does not determine brain concentration, transport, efficacy or safety.")
    result["backboneMatches"] = len(mol.GetSubstructMatches(BACKBONE))
    if result["backboneMatches"] >= 2:
        return supplementary(job, dict(result, status="Withheld", reason="At least two backbone matches. "
                    "Too few positive peptide-like examples in the archived comparison."))
    model = load_model()
    index, comparison = load_policy(model)
    query = FP.GetFingerprint(mol)
    result["overlap"] = matching_parents(mol, query, model, index)
    seen = result["overlap"]["sourceParent"]
    sim = result["overlap"]["nearestSimilarity"]
    rule = index["rule"]
    s = score(model["trees"], query)
    category, reason = decision(s, sim, rule)
    result["policy"].update(domain="Exploratory Tanimoto screen", domainThreshold=rule["similarity"],
                            uncertaintyBand=[rule["negative"],rule["positive"]], sha256=POLICY_SHA,
                            reportSHA256=CHECK_SHA)
    return supplementary(job, dict(result, status="Exploratory", score=s, label=category, reason=reason,
                baselineLabel="BBB+" if s >= THRESHOLD else "BBB−", policyComparison=comparison,
                trainingParent=seen, benchmark=model["benchmark"]))
