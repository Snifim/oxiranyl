"""Check saved --check-084 artifacts only. Does not run the predictor."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(folder):
    frames = [(folder / f"{name}.png").read_bytes()
              for name in ("import", "worksheet", "measured", "bbb", "withheld")]
    require(len(set(frames)) == len(frames) and
            all(f.startswith(b"\x89PNG\r\n\x1a\n") and len(f) > 4096 for f in frames),
            "Missing or repeated app frame")
    source = Path(__file__).resolve().parents[1] / "examples/worksheet/complete.cdxml"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    data = json.loads((folder / "worksheet.json").read_bytes())
    step, = data["steps"]
    require(data["schema"] == "oxiranyl-worksheet/1" and step["source"]["sha256"] == digest,
            "Wrong source or worksheet version")
    with (folder / "worksheet.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    require(len(rows) == 4 and all(None not in r and None not in r.values() for r in rows),
            "Wrong CSV dimensions")
    require([r["Record"] for r in rows] == ["10", "20", "30", "50"], "Unexpected records")
    require([r["Role"] for r in rows] == ["Reactant", "Reactant", "Product", "Byproduct"],
            "Unexpected roles")
    require([r["Reference"] for r in rows] == ["true", "false", "false", "false"]
            and [r["Limiting"] for r in rows] == ["false", "true", "", ""],
            "Reference confused with limiting input")
    require(math.isclose(float(rows[2]["Theoretical (mg)"]), 1.2 * 88.106, rel_tol=1e-12),
            "Wrong theoretical mass")
    for row, saved in zip(rows, step["rows"], strict=True):
        require(row["Input SHA256"] == digest and row["Record"] == saved["origin"]["record"]
                and row["SMILES"] == saved["origin"]["smiles"], "Participant changed")
        require(not row["Purity (%)"] and not row["Yield (%)"]
                and not saved["purity"] and not saved["isolated"], "Invented quantity")
    print("Five distinct frames, source, roles, limiting input, mass and unknown fields verified")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
