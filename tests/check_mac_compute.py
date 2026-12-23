"""Opt-in Mac solvent benchmark. Run only with explicit approval in a fresh directory."""
import argparse
import json
from pathlib import Path
import subprocess
import time


def worker(bundle, scratch, **op):
    resources = bundle / "Contents/Resources"
    command = [resources/"library/python/bin/python3.12", "-I", "-B", "-X", "utf8",
               resources/"properties/worker.py", "--solvent-check"]
    request = dict(v=1, seq=1, sid="gpu-control", **op)
    start = time.perf_counter()
    task = subprocess.run(command, cwd=scratch, input=json.dumps(request)+"\n",
                          text=True, capture_output=True, timeout=600, check=True)
    packets = [json.loads(line) for line in task.stdout.splitlines()]
    if "error" in packets[-1]:
        raise RuntimeError(packets[-1]["error"])
    assert packets[-1]["more"] is False
    return packets[-1]["data"], [p["data"]["preview"] for p in packets[:-1]], time.perf_counter()-start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--authorize-synthetic", action="store_true", required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks need assertions enabled.")
    app, scratch = args.bundle.resolve(), args.scratch.resolve()
    scratch.mkdir(mode=0o700, parents=True, exist_ok=False)
    result, _, _ = worker(app, scratch, op="benchmark", confirmed=True)
    report = result["compute"]
    assert report == worker(app, scratch, op="devices")[0]["compute"]
    print(json.dumps(report, indent=2), flush=True)
    assert any(r["platform"] == "OpenCL" and r["passed"] for r in report["rows"])
    timing = {}
    for choice in ("CPU", "OpenCL"):
        plan = dict(model="helix", run=1, rank=1, threads=4, temperatures=[298], seed=42,
                    replicates=1, salt=150, equil=250, steps=500, intervals=10)
        result, ticks, seconds = worker(app, scratch, op="start", confirmed=True, plan=plan,
                                        compute=choice, comparison=report["checksum"])
        assert result["leg"] == 1 and result["info"]["platform"] == choice
        assert result["info"]["system"] == report["system"]
        assert result["info"]["positionsSHA"] == report["positions"]
        assert len(result["runs"][0]["traces"]["ps"]) == 11
        assert {"NVT", "NPT", "Sampling", "Run complete"} <= {p["phase"] for p in ticks}
        assert all(p["thermal"] in ("Nominal", "Fair", "Unknown") for p in ticks)
        saved = worker(app, scratch, op="load", key=result["key"])[0]
        assert saved["viewRevision"] == result["viewRevision"]
        assert saved["runs"] == result["runs"]
        timing[choice] = dict(seconds=seconds, samples=11, precision=result["info"].get("precision","CPU"),
                              peakWorkerCPU=max((t["cpuPercent"] or 0 for t in ticks)),
                              peakDeviceGPU=max((t["gpuPercent"] or 0 for t in ticks)),
                              thermal=sorted({t["thermal"] for t in ticks}))
        print(choice, timing[choice], flush=True)
    (scratch/"workflow.json").write_text(json.dumps(timing, indent=2)+"\n")


if __name__ == "__main__":
    main()
