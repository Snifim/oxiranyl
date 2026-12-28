"""Offline software checks. Run python tests/verify_phase1.py from the repository root."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import tomllib
from datetime import datetime, timezone

# Input bytes and canonical report with only the separately checked Python version removed.
FIXTURES = {
    "synthetic.mol": ("274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f",
                      "98e76d396393ca81ed4d603974493f86c8bceeefa8217dece2835d1dfc3411b6"),
    "pair.sdf": ("0938ce99b05ff74b53f0dd86d754b7716fa8aa9e2ee73f2dfd265b48f5abad8d",
                 "1d672ec64e2f85fe91e1260d37414aa78d74098617bdb34931c9ba6d67f22ee3"),
}
MIN_PASS = 75
SPECIALIST_RULES = {
    "ml_statistics": (
        "Do not train, install, execute, evaluate or benchmark scientific models without fresh explicit approval.",
        "Distinguish development performance, retrospective comparisons and prospective validation.",
    ),
    "qa": (
        "The lead implements tests and runs authorized verification commands.",
        "Never run tests, change files or grant release approval.",
    ),
    "visualization": (
        "Inspect tracked source and approved public mockups only.",
        "Do not run GPU workloads, capture private screens or access confidential structures.",
    ),
}
ROLES = {"lead", "chemistry", "structure", "evidence", "engineering", "ux", "reviewer", *SPECIALIST_RULES}
SPECIALIST_LIMITS = (
    "Follow AGENTS.md and agents/README.md.", "Accept a direct assignment from the native Codex lead.",
    "Read-only findings only.", "No delegation.", "No independent approval.", "No confidential data access.",
    "No external structure uploads.", "No publication.", "No unauthorized environment changes.",
    "No unapproved scientific workloads.", "Use the concise result fields in agents/handoff.json.",
    "Report missing evidence and stop on ambiguity.",
)
ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, timeout=60)


def snapshot():
    revision = git("rev-parse", "--verify", "HEAD").decode().strip()
    status = git("status", "--porcelain", "-z", "--untracked-files=all").split(b"\0")
    dirty = any(s and not (s.startswith(b"?? ") and Path(os.fsdecode(s[3:])).name == ".DS_Store")
                for s in status)
    return {"revision": revision, "dirty": dirty}


def profiles(base):
    require(not any(path.is_symlink() for path in (base, base / "config.toml", base / "agents")),
            "Expected repository-local configuration")
    config = tomllib.loads((base / "config.toml").read_text("utf-8"))
    require(config == {"agents": {"max_concurrent_threads_per_session": 3}}
            and type(config["agents"]["max_concurrent_threads_per_session"]) is int, "Review Codex settings")
    files = sorted((base / "agents").glob("*.toml"))
    require({file.stem for file in files} == ROLES, "Incomplete or unexpected role set")
    for file in files:
        require(not file.is_symlink() and file.is_file(), "Expected repository-local role")
        data = tomllib.loads(file.read_text("utf-8"))
        required = {"name", "description", "developer_instructions"}
        require(required <= data.keys() <= required | {"model_reasoning_effort"}, "Unsupported profile fields")
        require(all(isinstance(data[k], str) and data[k].strip() for k in required)
                and data["name"] == file.stem, "Missing or duplicate role")
        require(data.get("model_reasoning_effort", "medium") in ("medium", "high"), "Invalid effort")
        text = data["developer_instructions"]
        if file.stem != "lead":
            require("Read-only" in text and "No delegation" in text,
                    "Missing specialist boundary")
        if file.stem not in {"lead", "reviewer"}:
            require("direct assignment from the native Codex lead" in text
                    and "No independent approval" in text and "automatic independent" not in text,
                    "Invalid native specialist routing")
        if file.stem in SPECIALIST_RULES:
            require(data.get("model_reasoning_effort") == "high", f"{file.stem} requires high effort")
            for rule in (*SPECIALIST_LIMITS, *SPECIALIST_RULES[file.stem]):
                require(rule in text, f"Missing {file.stem} instruction: {rule}")
        if file.stem == "reviewer":
            require(all(word in text for word in ("automatic independent", "fresh context", "INCOMPLETE", "BLOCK",
                                                    "Never edit", "controller job ID")), "Review rule missing")
    return sorted(ROLES)


def report_files(dest, source, raw):
    files = [dest / ("source" + source.suffix), dest / "report.json", dest / "report.md"]
    require(not dest.is_symlink() and set(dest.iterdir()) == set(files)
            and all(not p.is_symlink() for p in files), "Unexpected output")
    archive, report, md = blobs = [p.read_bytes() for p in files]
    require(raw == archive, "Archived bytes changed")
    data = json.loads(report)
    require(data["sha256"] == sha(raw) and data.pop("python") == platform.python_version(), "Invalid provenance")
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    require(sha(canonical) == FIXTURES[source.name][1], "Unexpected inspection result")
    require(b"~~~json\n" + report + b"~~~\n" in md, "Embedded JSON mismatch")
    return {p.name: sha(b) for p, b in zip(files, blobs)}, blobs


def routine_env(root):
    # No provider opt-in, plugin path, active virtual environment, or supplied Python options.
    env = {k: v for k, v in os.environ.items() if k.upper() in
           {"PATH", "SYSTEMROOT", "WINDIR", "PATHEXT", "COMSPEC", "SYSTEMDRIVE"}}
    env.update({k: str(root) for k in ("HOME", "USERPROFILE", "TMPDIR", "TMP", "TEMP")})
    env.update(PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    return env


def checks(root, evidence, native):
    env = routine_env(root)
    python = [sys.executable, "-B", "-S", "-m"]

    def run(args, *, cargo=False):
        command = " ".join(args if cargo else ["python", *args[1:]])
        result = subprocess.run(args, env=None if cargo else env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=1200 if cargo else 180)
        evidence["commands"].append({"command": command.replace(root.relative_to(ROOT).as_posix(), "<run>"),
                                     "exit": result.returncode})
        output = result.stdout.decode("utf-8", errors="replace")
        for path in (str(ROOT), str(Path.home()), str(Path(sys.executable).parent)):
            output = output.replace(path, "<local>")
        with (root / "checks.txt").open("a", encoding="utf-8") as log:
            log.write(f"{command} exited {result.returncode}\n{output}\n")
        require(result.returncode == 0, f"{command} failed. See checks.txt")
        return output

    require(sys.version_info >= (3, 11) and __debug__, "Python 3.11+ with assertions required")
    require(tomllib.loads(Path("pyproject.toml").read_text("utf-8"))["project"]["dependencies"] == [],
            "Unexpected runtime dependencies")
    evidence["profiles"] = profiles(Path(".codex"))
    pinned = [Path("pyproject.toml"), Path("native/Cargo.toml"), Path("native/Cargo.lock"),
              *sorted(Path("environments").glob("*.txt"))]
    require({p.name for p in pinned[3:]} == {name + "-win-amd64-py313.txt" for name in
            ("rdkit", "dock", "bbb", "tv-prep")}, "Dependency records changed")
    lock = tomllib.loads(Path("native/Cargo.lock").read_text("utf-8"))
    package = tomllib.loads(Path("native/Cargo.toml").read_text("utf-8"))["package"]
    require(any(p["name"] == package["name"] and p["version"] == package["version"]
                for p in lock["package"]), "Cargo version mismatch")
    evidence["dependencies"] = {p.as_posix(): sha(p.read_bytes()) for p in pinned}
    for name, (expected, _) in FIXTURES.items():
        source = Path("examples", name)
        require(not source.is_symlink() and sha(source.read_bytes()) == expected, "Unexpected fixture")
    output = run([*python, "unittest", "discover", "-s", "tests", "-v"])
    passed = sum(line.rstrip().endswith(" ... ok") for line in output.splitlines())
    skipped = [line.split(" ... ")[0] for line in output.splitlines() if " ... skipped " in line]
    optional = ("test_lab.IdentityTests.", "test_library.PublicTests.", "test_properties.Properties.",
                "test_sar.IdentityTests.", "test_sar.PanelTests.", "test_scheme.ImportTests.")
    require(passed >= MIN_PASS and len(skipped) == 17 and all(any(tag in test for tag in optional) for test in skipped)
            and all(name in output for name in ("test_repeat_both_formats", "test_protect_existing",
                                                "test_failed_controller", "test_stale_revision",
                                                "test_profiles_and_role_separation", "test_specialist_limits",
                                                "test_expanded_profile_set", "test_profile_configuration"))
            and re.search(r"^OK \(skipped=17\)\s*$", output, re.M), "Unexpected tests or skips")
    evidence.update(passed=passed, skipped=skipped)
    print(f"{passed} passed, {len(skipped)} optional tests skipped")
    run([*python, "chemflow", "--help"])
    run([*python, "oxiranyl", "--help"])
    for name, (expected, _) in FIXTURES.items():
        source = Path("examples", name)
        raw = source.read_bytes()
        copies = []
        for i in (1, 2):
            dest = root / f"{source.stem}{i}"
            run([*python, "chemflow", "inspect", source.as_posix(), "--output", dest.relative_to(ROOT).as_posix()])
            hashes, data = report_files(dest, source, raw)
            evidence["outputs"][dest.name] = hashes
            copies.append(data)
        require(copies[0] == copies[1] and sha(raw) == expected, "Reproduction failed")
        print(f"{name} archives, embedded JSON and repeated reports matched {expected}")
    if native:
        for tool in ("rustc", "cargo"):
            evidence[tool] = run([tool, "--version"], cargo=True).strip()
        run(["cargo", "test", "--offline", "--locked", "--release", "--manifest-path", "native/Cargo.toml"],
            cargo=True)


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False, description=__doc__)
    parser.add_argument("--native", action="store_true", help="Also use existing offline Rust dependencies")
    args = parser.parse_args()
    require(Path.cwd() == ROOT and not Path("build").is_symlink(), "Use the project root and local build directory")
    Path("build").mkdir(exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="verify-", dir="build")).resolve()
    print(root.relative_to(ROOT), flush=True)
    evidence = dict(schema=1, status="BLOCK", kind="software", python=platform.python_version(),
                    platform=[platform.system(), platform.release(), platform.machine()],
                    utc=datetime.now(timezone.utc).isoformat(), commands=[], outputs={})
    (root / "checks.txt").touch(exist_ok=False)
    try:
        revision = snapshot()
        evidence.update(revision)
        checks(root, evidence, args.native)
        require(snapshot() == revision, "Revision or checkout status changed during checks")
        evidence["status"] = "PASS"
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        evidence["failure"] = str(exc) if isinstance(exc, ValueError) else type(exc).__name__
        print("BLOCK", evidence["failure"], file=sys.stderr)
        return 1
    finally:
        evidence["log_sha256"] = sha((root / "checks.txt").read_bytes())
        with (root / "evidence.json").open("x", encoding="utf-8") as f:
            json.dump(evidence, f, sort_keys=True, indent=2)
    print("PASS · software checks only" + (" · working changes present" if revision["dirty"] else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
