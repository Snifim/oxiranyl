"""Optional 0.91 academic research bundle. No downloaded code or network access."""
import base64
import functools
import gzip
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize as std

from . import bbb_features as ft, bbb_panel
from .custom import check

BUNDLE = Path(__file__).with_name("bbb-research-091.json.gz")
DIGEST = "a80661b759306e78e3c30d37a836d2d8985f970a7777535e7e80c844ead22285"
COLUMNS = list(ft.COLUMNS[:10])


def family(s):
    mol = std.Uncharger().uncharge(Chem.MolFromSmiles(s))
    Chem.RemoveStereochemistry(mol)
    engine = std.TautomerEnumerator()
    engine.SetMaxTautomers(256)
    engine.SetMaxTransforms(4096)
    result = engine.Enumerate(mol)
    check(result.status == std.TautomerEnumeratorStatus.Completed, "Incomplete tautomer family")
    return ft.identity(engine.PickCanonical(result))


def encode(smiles):
    mol = Chem.MolFromSmiles(smiles)
    check(mol and 1 <= mol.GetNumHeavyAtoms() <= 75 and
          all(a.GetAtomicNum() in ft.ELEMENTS for a in mol.GetAtoms()),
          "Outside the 2D model's element or size limits.")
    values = ft.descriptors2d(mol)
    check(all(map(math.isfinite, values)), "Invalid 2D descriptors.")
    return ft.FP.GetFingerprint(mol), values


@functools.lru_cache(maxsize=1)
def _read(raw):
    check(hashlib.sha256(raw).hexdigest() == DIGEST, "Research checksum mismatch.")
    data = json.loads(gzip.decompress(raw))
    model = data["model"]
    check(data["format"] == "oxiranyl-academic/1" and data["rdkit"] == rdBase.rdkitVersion
          and data["columns"] == COLUMNS and len(model["parents"]) == len(model["bank"]) == data["fit"],
          "Incompatible research bundle.")
    bank = [DataStructs.CreateFromBinaryText(base64.b64decode(s, validate=True)) for s in model["bank"]]
    return data, bank


def predict(smiles):
    # Called only after the shared single-structure eligibility check.
    try:
        if not BUNDLE.exists():
            return dict(status="Unavailable", reason="Optional academic bundle is absent.")
        data, bank = _read(BUNDLE.read_bytes())
        family(smiles)
        fp, values = encode(smiles)
        similarity = max(DataStructs.BulkTanimotoSimilarity(fp, bank))
        score = bbb_panel.estimate(data["model"], list(fp) + values)
        label, reason = bbb_panel.classify(score, similarity, data["rule"])
        slope, model_bias = data["model"]["calibration"]
        parent = ft.identity(Chem.MolFromSmiles(smiles))[0]
        return dict(status="Exploratory", modelSHA256=DIGEST, score=score, nearestSimilarity=similarity,
                    historicalCall=label, decisionEnabled=False, reason=reason, rule=data["rule"], algorithm=data["model"]["algorithm"],
                    scoreRange=[bbb_panel.sigmoid(model_bias + slope * x) for x in (0, 1)],
                    usedForFit=parent in data["model"]["parents"], usedForCalibration=parent in data["calParents"],
                    fit=data["fit"], calibration=data["calibration"], source=data["source"],
                    endpoint="Historical BBB class, 2D. Academic research only. No human exposure estimate.")
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError):
        return dict(status="Withheld", reason="Research bundle or input failed checks. Primary is unchanged.")


LOGD = BUNDLE.with_name("logd-091.json.gz")
LOGD_DIGEST = "b52224072a92ca64f78c4a93f7b343b51e854da9fcd593b009fafaeac08bebde"


@functools.lru_cache(maxsize=1)
def _lipophilicity(raw):
    check(hashlib.sha256(raw).hexdigest() == LOGD_DIGEST, "LogD checksum mismatch.")
    data = json.loads(gzip.decompress(raw))
    check(data["rdkit"] == rdBase.rdkitVersion and data["floor"] == .35, "Incompatible logD model.")
    return data, [DataStructs.CreateFromBinaryText(base64.b64decode(r[3], validate=True))
                  for r in data["refs"]]


def logd(smiles):
    try:
        if not LOGD.exists():
            return dict(status="Unavailable", reason="Optional logD bundle is absent.")
        data, bank = _lipophilicity(LOGD.read_bytes())
        family(smiles)
        q, values = encode(smiles)
        sims = DataStructs.BulkTanimotoSimilarity(q, bank)
        best = sorted(range(len(sims)),key=lambda i:-sims[i])[:3]
        parent = ft.identity(Chem.MolFromSmiles(smiles))[0]
        result = dict(modelSHA256=LOGD_DIGEST, status="Outside domain", pH=7.4,
                      source="AstraZeneca · ChEMBL via MoleculeNet", sourceSHA256=data["source"],
                      endpoint="Experimental octanol/water logD at pH 7.4", units="log10 ratio",
                      similarity=max(sims), floor=data["floor"], fit=len(bank),
                      usedForFit=any(r[2]==parent for r in data["refs"]),
                      neighbors=[dict(chembl=data["refs"][i][0], observed=data["refs"][i][1],
                                      similarity=sims[i]) for i in best])
        if result["similarity"] >= data["floor"]:
            result.update(status="Exploratory", estimate=bbb_panel.estimate(data["params"],list(q)+values))
        return result
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError):
        return dict(status="Withheld", reason="LogD bundle or input failed checks.")

def validate_report(report):
    """Verify the 0.91 report contract without evaluating a saved molecule."""
    message = "Inconsistent 0.91 research report."
    def numeric(x):
        return type(x) in (float, int) and math.isfinite(x)
    def rate(x):
        return numeric(x) and 0 <= x <= 1
    def present(v):
        check(type(v) is dict, message)
        if v.get("status") in ("Withheld", "Unavailable"):
            check(set(v) == {"status","reason"} and isinstance(v["reason"],str), message)
            return False
        return True
    check(report["status"] == "Exploratory", message)
    b, d = report.get("research091"), report.get("logD74")
    if present(b):
        rule = dict(similarity=0.2298856548856549, negative=.35, positive=.85)
        check(b.get("status") == "Exploratory" and b.get("modelSHA256") == DIGEST
              and b.get("algorithm") == "linear" and b.get("rule") == rule
              and b.get("fit") == 2464 and b.get("calibration") == 274
              and b.get("source") == "BBBP-Atlas · CADD Research Group, College of Pharmaceutical Sciences, Zhejiang University"
              and b.get("endpoint") == "Historical BBB class, 2D. Academic research only. No human exposure estimate."
              and type(b.get("usedForFit")) is bool and type(b.get("usedForCalibration")) is bool
              and not (b["usedForFit"] and b["usedForCalibration"])
              and b.get("decisionEnabled") is False and rate(b.get("score")) and rate(b.get("nearestSimilarity"))
              and b.get("scoreRange") == [0.4364968351032391, 0.891895069980636]
              and b["scoreRange"][0] <= b["score"] <= b["scoreRange"][1]
              and (b.get("historicalCall"), b.get("reason")) ==
                  bbb_panel.classify(b["score"], b["nearestSimilarity"], rule), message)
    if present(d):
        check(d.get("modelSHA256") == LOGD_DIGEST and d.get("fit") == 2776
              and d.get("sourceSHA256") == "aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd"
              and d.get("source") == "AstraZeneca · ChEMBL via MoleculeNet"
              and d.get("endpoint") == "Experimental octanol/water logD at pH 7.4"
              and d.get("units") == "log10 ratio" and d.get("pH") == 7.4 and d.get("floor") == .35
              and type(d.get("usedForFit")) is bool and rate(d.get("similarity"))
              and isinstance(d.get("neighbors"),list) and len(d["neighbors"]) == 3, message)
        supported = d["similarity"] >= d["floor"]
        check((d.get("status") == "Exploratory" and numeric(d.get("estimate"))) if supported
              else (d.get("status") == "Outside domain" and "estimate" not in d), message)
        prev = d["similarity"]
        for item in d["neighbors"]:
            check(type(item) is dict and isinstance(item.get("chembl"),str)
                  and item["chembl"].startswith("CHEMBL") and item["chembl"][6:].isdigit()
                  and numeric(item.get("observed")) and rate(item.get("similarity"))
                  and item["similarity"] <= prev, message)
            prev = item["similarity"]
        check(d["neighbors"][0]["similarity"] == d["similarity"], message)
