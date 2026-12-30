"""Pure inference on a digest-locked data bundle. No training dependency or network."""
import base64
from heapq import nsmallest
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from . import bbb_features as ft
from .custom import check

BUNDLE = Path(__file__).with_name("bbb-panel.json.gz")
SHA = "f304f8f6c687c2f2364a3c5b533d254f106060310bbc2434dc6e426e9813ab0b"
ENDPOINTS = ("bbb", "pampa", "pgp", "bcrp", "logBB", "kpuu")


def load():
    raw = BUNDLE.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == SHA, "BBB panel checksum failed. Reinstall this build.")
    data = json.loads(gzip.decompress(raw))
    check(data["format"] == 1 and data["rdkit"] == rdBase.rdkitVersion and
          list(ft.COLUMNS) == data["columns"] and set(data["models"]) == set(ENDPOINTS),
          "Incompatible BBB panel.")
    return data


def sigmoid(x):
    return 1 / (1 + math.exp(-max(-500., min(500., x))))


def estimate(model, x):
    """Match scikit-learn float32 tree decisions. Linear models use raw float64 inputs."""
    if "trees" in model:
        values = []
        for tree in model["trees"]:
            i = 0
            while isinstance(tree[i], list):
                col, threshold, right = tree[i]
                i = right if float(np.float32(x[col])) > threshold else i+1
            values.append(tree[i])
        value = sum(values)/len(values)
    else:
        value = float(np.dot(x, model["weights"]) + model["bias"])
        if "calibration" in model:
            value = sigmoid(value)
    check(math.isfinite(value), "Invalid BBB panel estimate.")
    if "calibration" in model:
        slope, bias = model["calibration"]
        value = sigmoid(slope*value + bias)
    return value


def classify(value, similarity, rule):
    check(all(math.isfinite(v) and 0 <= v <= 1 for v in (value, similarity, rule["similarity"]))
          and 0 <= rule["negative"] < rule["positive"] <= 1, "Invalid BBB panel decision.")
    if similarity < rule["similarity"]:
        return "Uncertain", "Low structural similarity to the fitting set."
    if value >= rule["positive"]:
        return "Likely BBB+", "At or above the exploratory positive cutoff."
    if value <= rule["negative"]:
        return "Likely BBB−", "At or below the exploratory negative cutoff."
    return "Uncertain", "Between the two decision cutoffs."


def neighbors(q, refs):
    # The desktop spawns a fresh worker per query. Do not keep a process
    # cache or persist fingerprints on disk for this single-use lookup.
    bank = [ft.FP.GetFingerprint(Chem.MolFromSmiles(r[0])) for r in refs]
    sims = DataStructs.BulkTanimotoSimilarity(q, bank)
    rows = []
    for i in nsmallest(3, range(len(refs)), key=lambda j: (-sims[j], j)):
        s, name, value, row = refs[i]
        rows.append(dict(smiles=s, name=name, logBB=value, row=row, similarity=sims[i]))
    return rows


def drawings(rows):
    try:
        from rdkit.Chem import Draw
    except (ImportError, OSError):
        return [None] * len(rows)
    pictures = []
    for row in rows:
        try:
            image = Draw.MolToImage(Chem.MolFromSmiles(row["smiles"]), size=(360, 216))
            pictures.append(base64.b64encode(image.convert("RGB").tobytes()).decode())
        except (ImportError, OSError, RuntimeError, ValueError):
            pictures.append(None)
    return pictures


def panel(smiles, component=None):
    data = load()
    result = dict(sha256=SHA, schema="oxiranyl-bbb-panel/1", evidence=data["evidence"],
                  rule=data["rule"], sources=data["sources"], status="Exploratory")
    try:
        q, desc = ft.features(smiles)
    except (ValueError, RuntimeError) as exc:
        return dict(result, status="Withheld", reason=str(exc))
    result["descriptors"] = dict(zip(ft.COLUMNS,desc,strict=True))
    if component in (None, "neighbors"):
        result["neighbors"] = neighbors(q,data["references"])
        for ref in result["neighbors"]:
            ref["sameGraph"] = ref["smiles"] == smiles
        if component == "neighbors":
            return dict(result, outputs={})
    parent = ft.identity(Chem.MolFromSmiles(smiles))[0]
    x = np.concatenate((np.asarray(q,dtype=float),desc))
    outputs = {}
    for name, model in data["models"].items():
        if component is not None and (name == "bbb") != (component == "candidate"):
            continue
        bank = [DataStructs.CreateFromBinaryText(base64.b64decode(s,validate=True)) for s in model["bank"]]
        sim = max(DataStructs.BulkTanimotoSimilarity(q,bank))
        supported = sim >= model["floor"]
        item = dict(similarity=sim, floor=model["floor"], overlap=parent in model["parents"],
                    supported=supported, algorithm=model["algorithm"], n=len(bank))
        if supported or name == "bbb":
            value = estimate(model,x)
            item["value"] = 10**value if name == "kpuu" else value
            if name == "bbb":
                result["label"],result["reason"] = classify(value,sim,data["rule"])
        outputs[name] = item
    result["method"] = dict(fingerprint="Morgan radius 2, 2048 bits, chiral",
        conformer="ETKDGv3, seed 250, one conformer", calibration="Sigmoid on scaffold out-of-fold classifier scores",
        units=dict(bbb="Historical label score", pampa="GI PAMPA High class score (unitless). NCATS AID 1508612, gastrointestinal membrane, pH 7.4, 30 min, >100 × 10⁻⁶ cm/s",
                   pgp="P-gp substrate score", bcrp="BCRP substrate score",
                   logBB="log10 total brain/blood", kpuu="Unbound brain/plasma ratio in rats"),
        limits="Exploratory research only. Auxiliary test errors precede similarity screening. "
               "References include held-out logBB measurements and never enter the BBB classifier.")
    result["outputs"] = outputs
    return result
