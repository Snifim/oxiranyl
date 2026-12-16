"""Opt-in paired software check. Two searches, one fixed synthetic fixture only.

Requires fresh approval. Never run during test discovery, builds or app startup.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import subprocess

from verify_mac_study import fixture, worker

# Fixed synthetic.mol preparation, kept independent of the worker under test.
PREPARED = (
    "REMARK SMILES CO\nREMARK SMILES IDX 1 1 2 2\nREMARK H PARENT 2 3\n"
    "REMARK INDEX MAP 1 1 2 2 6 3\nROOT\n"
    "ATOM      1  C   UNL     1      -0.371  -0.004  -0.003  1.00  0.00    +0.190 C \n"
    "ATOM      2  O   UNL     1       0.927  -0.160  -0.547  1.00  0.00    -0.400 OA\n"
    "ATOM      3  H   UNL     1       1.560   0.059   0.158  1.00  0.00    +0.210 HD\n"
    "ENDROOT\nTORSDOF 0\n"
)
ARGS = ("--receptor receptor.pdbqt --ligand ligand.pdbqt --out poses.pdbqt "
        "--cpu 2 --seed 1701 --exhaustiveness 4 --num_modes 5 "
        "--center_x 0.0 --size_x 12.0 --center_y 0.0 --size_y 12.0 "
        "--center_z 0.0 --size_z 12.0").split()
EXPECTED = {
    "coordinates": "8d5bcf4d0db2df50837bd51ba181077ab5fdfb9c081ad3171a4abf0c26946293",
    "receptor": "4378fca4c51924ca19319351f18c4ba9c2b02caf06881e0d3b1442496e729f14",
    "ligand": "274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f",
    "prepared": "b76a63eda17c050b0b91a19fcf575e058e0b3bfc1a2ae54e7e7f67d44a179f60",
    "vina": "823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(result, direct):
    require(result["command"] == ARGS, "Settings differ")
    require(result["pdbqt"].encode() == direct, "Raw output differs")
    require(result["outputSHA256"] == sha256(direct).hexdigest(), "Output digest differs")
    # Independent readback of this tiny fixture's ranked scores and two heavy atoms.
    blocks = direct.decode("ascii").split("MODEL ")[1:]
    require(1 <= len(blocks) == len(result["poses"]) <= 5, "Rank count differs")
    for rank, (block, pose) in enumerate(zip(blocks, result["poses"]), 1):
        lines = block.splitlines()
        require(int(lines[0]) == rank and lines[-1] == "ENDMDL", "Invalid model")
        score, = [float(x.split()[3]) for x in lines if x.startswith("REMARK VINA RESULT:")]
        atoms = [[x.split()[-1], list(map(float, x[30:54].split()))]
                 for x in lines if x.startswith("ATOM") and x.split()[-1] != "HD"]
        require(math.isfinite(score) and pose["score"] == score, "Score differs")
        require([a[0] for a in atoms] == ["C", "OA"] and atoms == pose["atoms"],
                "Displayed atom types or coordinates differ")


def run(app, out):
    app = app.resolve()
    exe = app / "Contents/MacOS/vina"
    data = fixture()
    hashes = {key: sha256(data[key].encode()).hexdigest()
              for key in ("coordinates", "receptor", "ligand")}
    hashes.update(prepared=sha256(PREPARED.encode()).hexdigest(), vina=sha256(exe.read_bytes()).hexdigest())
    require(hashes == EXPECTED, "Unexpected fixture or engine")
    out.mkdir(exist_ok=False)
    plan = dict(scope="Synthetic software comparison only", sha256=hashes, settings=ARGS,
                host=platform.platform(), criteria="Identical prepared hashes, arguments, PDBQT bytes, ranked scores and heavy-atom coordinates. Reject a changed score.")
    (out/"plan.json").write_text(json.dumps(plan, indent=2))
    (out/"ligand.pdbqt").write_bytes(PREPARED.encode())
    (out/"receptor.pdbqt").write_bytes(data["receptor"].encode())
    review = worker(app, dict(data, action="study_review"))
    require(review["formula"] == "CH4O" and review["retained"] == 8, "Review mismatch")
    result = worker(app, dict(data, action="study_dock", confirmed=True, review=review["review"]))
    (out/"study.json").write_text(json.dumps(result, indent=2))
    require(result.get("review") == review and result["vinaSHA256"] == hashes["vina"]
            and result["receptorSHA256"] == hashes["receptor"]
            and result["ligandPDBQTSHA256"] == hashes["prepared"], "Worker inputs differ")
    # Use fixed arguments, never replay a command from a result file.
    run2 = subprocess.run([exe, *ARGS], cwd=out, capture_output=True, timeout=300)
    (out/"direct.log").write_bytes(run2.stdout + run2.stderr)
    run2.check_returncode()
    direct = (out/"poses.pdbqt").read_bytes()
    compare(result, direct)
    altered = json.loads(json.dumps(result))
    altered["poses"][0]["score"] += 1
    try:
        compare(altered, direct)
    except ValueError as error:
        require(str(error) == "Score differs", "Unexpected negative control")
    else:
        raise ValueError("Accepted a changed score")
    report = dict(plan, poses=len(result["poses"]), outputSHA256=result["outputSHA256"],
                  identical=True, alteredScoreRejected=True)
    (out/"comparison.json").write_text(json.dumps(report, indent=2))
    print(report["poses"], "matched ranks", report["outputSHA256"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("app", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--approved-synthetic-pair", action="store_true", required=True)
    opts = cli.parse_args()
    run(opts.app, opts.output)
