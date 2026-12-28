"""Verify signed release or science evidence. The benchmark action is separate and opt-in."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from verify_phase1 import FIXTURES, MIN_PASS, ROOT, ROLES, git, report_files, require, sha, snapshot

# Trusted host policy is deliberately outside the repository and has no CLI override.
TRUST = Path("/private/etc" if sys.platform == "darwin" else "/etc") / "oxiranyl/allowed_signers"
AUDIT = Path("benchmarks/pose_audit.py")
GATES = ("chemical_identity", "receptor", "covalent_model", "benchmark")
REVIEWS = ("final_diff", "implementation", "science", "controls", "regressions", "reproduction")
PURPOSES = ("release", "science", "benchmark")


class Incomplete(Exception):
    pass


def unique(items):
    d = dict(items)
    require(len(d) == len(items), "Duplicate JSON key")
    return d


def read(path):
    require(not any(p.is_symlink() for p in (path, *path.parents)), "Linked evidence forbidden")
    data = path.read_bytes()
    require(data.strip(), "Empty evidence")
    return data


def record(raw):
    def invalid(_):
        raise ValueError("Non-finite JSON number")
    value = json.loads(raw, object_pairs_hook=unique, parse_constant=invalid)
    require(isinstance(value, dict), "Expected a JSON object")
    return value


def identifier(name):
    require(isinstance(name, str) and re.fullmatch(r"[a-z0-9][a-z0-9_.-]{0,79}", name),
            "Invalid identity or job ID")
    return name


def authenticate(directory, message, signers):
    # One Ed25519 public key per role and identity. No wildcards, certificate authorities or key reuse.
    if sys.platform == "win32" or not TRUST.exists():
        raise Incomplete("Trusted POSIX verifier unavailable")
    for path in (TRUST, TRUST.parent, TRUST.parent.parent):
        info = path.lstat()
        require(not path.is_symlink() and info.st_uid == 0 and not info.st_mode & 0o022,
                "Unsafe authority registry")
    keys = {}
    for line in read(TRUST).decode("ascii").splitlines():
        principal, kind, key = line.split()
        require(kind == "ssh-ed25519" and re.fullmatch(r"[A-Za-z0-9+/]{68}", key)
                and principal not in keys and key not in keys.values(),
                "Invalid or reused key")
        require(re.fullmatch(r"(controller|reviewer|researcher)/[a-z0-9_.-]+", principal),
                "Invalid principal")
        keys[principal] = key
    for role, name in signers.items():
        principal = role + "/" + identifier(name)
        require(principal in keys, "Unauthorized signer")
        signature = directory / (role + ".sig")
        read(signature)
        result = subprocess.run(["/usr/bin/ssh-keygen", "-Y", "verify", "-f", str(TRUST),
                                 "-I", principal, "-n", "oxiranyl-" + role + "-v1",
                                 "-s", str(signature)], input=message, capture_output=True, timeout=10)
        require(result.returncode == 0, "Invalid signature")


def software(root, rev):
    raw = read(root / "evidence.json")
    run = record(raw)
    require(run["schema"] == 1 and run["kind"] == "software" and run["revision"] == rev
            and run["dirty"] is False and run["status"] == "PASS", "Stale or failed software checks")
    log = read(root / "checks.txt")
    require(sha(log) == run["log_sha256"], "Log changed")
    require(run["profiles"] == sorted(ROLES) and run["passed"] >= MIN_PASS and len(run["skipped"]) == 17,
            "Incomplete test suite")
    import standard_suite
    standard_suite.recorded(log.decode("utf-8"),run)
    required = ["python -B -S -m unittest discover -s tests -v",
                "python -B -S -m chemflow --help", "python -B -S -m oxiranyl --help"]
    required.extend(f"python -B -S -m chemflow inspect examples/{name} --output <run>/{Path(name).stem}{i}"
                    for name in FIXTURES for i in (1, 2))
    native = ["rustc --version", "cargo --version",
              "cargo test --offline --locked --release --manifest-path native/Cargo.toml"]
    require([c["command"] for c in run["commands"]] in (required, required + native) and
            all(type(c["exit"]) is int and c["exit"] == 0 for c in run["commands"]),
            "Failed or missing command")
    require(run["dependencies"] and run["platform"] and run["python"], "Missing environment")
    for name, (digest, _) in FIXTURES.items():
        source = ROOT / "examples" / name
        original = read(source)
        require(sha(original) == digest, "Fixture changed")
        for i in (1, 2):
            dest = root / f"{source.stem}{i}"
            hashes, _ = report_files(dest, source, original)
            require(run["outputs"][dest.name] == hashes, "Reproduction artifacts changed")
        require(run["outputs"][source.stem + "1"] == run["outputs"][source.stem + "2"],
                "Different outputs")
    return run, sha(raw)


def verdict(data, purpose, rev):
    require(data["schema"] == 1 and data["purpose"] == purpose and data["revision"] == rev,
            "Stale revision or wrong purpose")
    require(isinstance(data["scope"], str) and data["scope"].strip(), "Missing scope")
    expiry = datetime.fromisoformat(data["expires"])
    require(expiry.tzinfo and expiry > datetime.now(timezone.utc), "Expired decision")
    if purpose == "benchmark":
        require(data["scope"] == "saved-public-pose-audit" and data["approved"] is True,
                "Benchmark not authorized")
        return {"researcher": identifier(data["researcher"])}
    for key in ("controller", "reviewer", "implementer", "job_id", "review_id"):
        identifier(data[key])
    require(data["assignment"] == "codex-automatic" and data["job_id"] != data["review_id"]
            and data["fresh_context"] is True, "Missing independent assignment")
    require(type(data["outer_exit"]) is int and data["outer_exit"] == 0, "Controller failed")
    if data["verdict"] == "INCOMPLETE":
        raise Incomplete("Review incomplete")
    require(data["verdict"] == "PASS" and data["unresolved"] == [], "Blocking review findings")
    require(all(data["review"][k] == "PASS" for k in REVIEWS), "Incomplete review")
    roles = {k: data[k] for k in ("controller", "reviewer")}
    if purpose == "science":
        roles["researcher"] = identifier(data["researcher"])
        require(data["approved"] is True and all(data["gates"][k] == "PASS" for k in GATES),
                "Researcher approval and all applicable scientific evidence required")
    require(len({*roles.values(), data["implementer"]}) == len(roles) + 1, "Self-approval or role reuse")
    return roles


def review(directory, data, purpose, rev):
    base = data["base"]
    require(re.fullmatch("[0-9a-f]{40}", base) and base != rev, "Invalid review base")
    git("merge-base", "--is-ancestor", base, rev)
    diff = git("diff", "--no-ext-diff", "--no-textconv", "--binary", "--full-index", base, rev)
    require(diff and sha(diff) == data["diff_sha256"], "Final diff changed")
    files = ["controller.log", "review.md"]
    if purpose == "science":
        files += ["protocol.md", "sources.md", "controls.json", "uncertainty.md", "researcher.md"]
    for filename in files:
        require(sha(read(directory / filename)) == data["files"][filename], "Evidence changed")
    a, b = (directory / name for name in ("controller", "independent"))
    require(not a.is_symlink() and not b.is_symlink() and not a.samefile(b), "Independent rerun missing")
    run, first = software(a, rev)
    rerun, second = software(b, rev)
    require(first != second and run["utc"] != rerun["utc"] and
            [first, second] == data["runs"], "Missing or stale rerun")
    for field in ("dependencies", "python", "outputs", "passed", "skipped", "commands"):
        require(run[field] == rerun[field], "Reproduction mismatch")


def benchmark(data):
    # Exactly one fixed saved-data audit, no user paths, engine invocation, or model fitting.
    require(data["script_sha256"] == sha(read(AUDIT)), "Audit changed")
    require(not any((ROOT / p).is_symlink() for p in ("benchmarks", "native", "native/data", "chemflow", "chemflow/web")), "Linked input directory")
    target = Path("build") / ("audit-" + data["revision"])
    target.mkdir(exist_ok=False)
    result = subprocess.run([sys.executable, "-I", "-B", "-S", str(AUDIT)],
                            capture_output=True, timeout=180)
    (target / "stdout.json").write_bytes(result.stdout)
    (target / "stderr.log").write_bytes(result.stderr)
    (target / "result.json").write_text(json.dumps(dict(exit=result.returncode,
        stdout=sha(result.stdout), stderr=sha(result.stderr), revision=data["revision"],
        python=sys.version, script=data["script_sha256"])), encoding="utf-8")
    require(result.returncode == 0, "Audit failed")
    record(result.stdout)


def check(purpose):
    state = snapshot()
    require(Path.cwd() == ROOT and not state["dirty"] and purpose in PURPOSES,
            "Clean checkout and supported action required")
    rev = state["revision"]
    directory = Path("build/attestations") / rev / purpose
    require(not any(p.is_symlink() for p in (directory, *directory.parents)), "Linked directory")
    raw = read(directory / "decision.json")
    data = record(raw)
    roles = verdict(data, purpose, rev)
    authenticate(directory, raw, roles)
    if purpose == "benchmark":
        benchmark(data)
    else:
        review(directory, data, purpose, rev)
    require(snapshot() == state, "Checkout changed")
    print("PASS", purpose, rev)


def ci(payload, rev, app_id, now):
    # The protected controller App alone can publish this check after verifying signed evidence.
    require(app_id.isdecimal() and int(app_id) > 0 and re.fullmatch("[a-f0-9]{40}", rev), "Untrusted CI settings")
    require(payload["total_count"] == 1 and len(payload["check_runs"]) == 1, "Missing or ambiguous check")
    item = payload["check_runs"][0]
    require(item["name"] == "oxiranyl/release" and item["head_sha"] == rev
            and item["app"]["id"] == int(app_id) and item["status"] == "completed"
            and item["conclusion"] == "success", "Release check failed")
    ticket = item["external_id"]
    require(isinstance(ticket, str) and re.fullmatch(f"oxiranyl-release-v1/{rev}/[0-9]+", ticket)
            and int(ticket.split("/")[-1]) > now, "Expired or unbound check")


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False, description=__doc__)
    parser.add_argument("purpose", choices=(*PURPOSES, "ci"))
    args = parser.parse_args()
    try:
        if args.purpose == "ci":
            ci(record(sys.stdin.buffer.read()), os.environ["GITHUB_SHA"],
               os.environ["OXIRANYL_REVIEW_APP_ID"], datetime.now(timezone.utc).timestamp())
        else:
            check(args.purpose)
    except (Incomplete, FileNotFoundError, KeyError) as exc:
        print("INCOMPLETE", args.purpose, str(exc) if isinstance(exc, Incomplete) else "Required evidence missing")
        return 2
    except (ValueError, TypeError, OSError, subprocess.SubprocessError) as exc:
        print("BLOCK", args.purpose, str(exc) if type(exc) is ValueError else "Invalid evidence or failed check")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
