"""Produce an unsigned CI request or reconcile it with a controller's own software run.

Run only in isolated, credential-free scratch. The external host owns authenticated
events, the job ledger and automatic assignment. No mode signs or authorizes a release.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

if __name__ == "__main__" and sys.flags.isolated:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import review_gate as gate
from verify_phase1 import ROOT, git, require, sha, snapshot

REPO = "Snifim/oxiranyl"
WORKFLOW = ".github/workflows/validation.yml"
REF = "refs/heads/codex/integrated-research-0900"
LIMIT = 4096


def binding(revision, run_id, attempt):
    require(re.fullmatch("[0-9a-f]{40}", revision) and
            all(type(v) is int and v > 0 for v in (run_id, attempt)), "Invalid hosted job")
    return dict(schema="oxiranyl-review-request/1", repository=REPO, workflow=WORKFLOW,
                event="push", ref=REF, revision=revision, run=run_id, attempt=attempt,
                tree=git("rev-parse", "HEAD^{tree}").decode().strip(),
                roster=sha(gate.read(ROOT/"tests/standard_suite.txt")),
                workflowSHA256=sha(gate.read(ROOT/WORKFLOW)),
                approved=False, scientificPromotion=False)


def clean(revision):
    require(Path.cwd() == ROOT and not (ROOT/"build").is_symlink() and
            snapshot() == dict(revision=revision, dirty=False), "Expected the exact clean source")


def evidence(path, revision):
    require(path.parent == ROOT/"build" and re.fullmatch("verify-[a-z0-9_-]+", path.name),
            "Expected an original software directory")
    result, digest = gate.software(path, revision)
    require(len(result["commands"]) == 7, "Use the base software run")
    import standard_suite
    standard_suite.recorded(gate.read(path/"checks.txt").decode(), result,
                            path.relative_to(ROOT).as_posix())
    return dict(evidence=digest, log=result["log_sha256"])


def request(env):
    require(env["GITHUB_REPOSITORY"] == REPO and env["GITHUB_EVENT_NAME"] == "push" and
            env["GITHUB_REF"] == REF and
            env["GITHUB_WORKFLOW_REF"] == f"{REPO}/{WORKFLOW}@{REF}", "Unexpected workflow")
    rev = env["GITHUB_SHA"]
    clean(rev)
    roots = list((ROOT/"build").glob("verify-*"))
    require(len(roots) == 1, "Expected one fresh worker result")
    job = binding(rev, int(env["GITHUB_RUN_ID"]), int(env["GITHUB_RUN_ATTEMPT"]))
    result = evidence(roots[0], rev)
    clean(rev)
    return dict(job, **result)


def corroborate(hosted, record):
    """Check the archived worker files. The remote interpreter may differ from the host."""
    import standard_suite
    gate.inventory(hosted)
    raw = gate.read(hosted/"evidence.json")
    log = gate.read(hosted/"checks.txt")
    require(record["evidence"] == sha(raw) and record["log"] == sha(log), "Hosted file mismatch")
    run = gate.record(raw)
    require(run["revision"] == record["revision"] and run["dirty"] is False and
            run["status"] == "PASS" and run["kind"] == "software" and run["log_sha256"] == sha(log)
            and run["dependencies"] == gate.dependencies() and len(run["commands"]) == 7
            and all(type(c["exit"]) is int and c["exit"] == 0 for c in run["commands"]),
            "Incomplete hosted software run")
    standard_suite.recorded(log.decode(), run, "build/"+hosted.name)
    outputs = {folder.name:{f.name:sha(gate.read(f)) for f in folder.iterdir()}
               for folder in hosted.iterdir() if folder.is_dir()}
    require(run["outputs"] == outputs, "Hosted archives changed")


def prepare(raw, *, run_id, attempt, revision, base, job_id, outer_exit, hosted, result, rehearsal, hosted_repeat=None):
    # Metadata arguments must come from the controller, never from candidate JSON.
    require(type(outer_exit) is int and outer_exit == 0, "Controller process did not succeed")
    require(type(rehearsal) is bool and len(raw) <= LIMIT, "Invalid request")
    gate.identifier(job_id)
    clean(revision)
    expected = binding(revision, run_id, attempt)
    record = gate.record(raw)
    for key in ("evidence", "log"):
        require(re.fullmatch("[0-9a-f]{64}", record[key]), "Invalid prior digest")
        expected[key] = record[key]
    # Exact JSON types matter for approval flags and integer job identifiers.
    require(json.dumps(record, sort_keys=True) == json.dumps(expected, sort_keys=True),
            "Request does not match the expected event or source")
    corroborate(hosted, record)
    require(re.fullmatch("[0-9a-f]{40}", base) and base != revision, "Distinct review base required")
    git("merge-base", "--is-ancestor", base, revision)
    diff = git("diff", "--no-ext-diff", "--no-textconv", "--binary", "--full-index", base, revision)
    require(diff, "Empty change")
    own = evidence(result, revision)
    require(all(own[k] != record[k] for k in own), "Hosted evidence cannot be reused as controller output")
    require(rehearsal or hosted_repeat is not None, "A complete hosted artifact is required")
    if hosted_repeat is not None:
        require(set(hosted_repeat) == set(own) and all(
            re.fullmatch("[0-9a-f]{64}", hosted_repeat[k]) and hosted_repeat[k] not in (own[k], record[k])
            for k in own), "Rehearsal evidence cannot be reused as controller output")
    clean(revision)
    # A stable key permits the trusted scheduler to atomically suppress duplicate deliveries.
    key = sha(f"{rehearsal}/{REPO}/{WORKFLOW}/{run_id}/{attempt}/{revision}/{base}".encode())
    return dict(schema="oxiranyl-review-intake/1", mode="rehearsal" if rehearsal else "pending",
                deduplicationKey=key, source=record, base=base, diff_sha256=sha(diff),
                requestSHA256=sha(raw), job_id=job_id, outer_exit=outer_exit, controllerRun=own,
                requires="automatic independent review", freshContextRequired=True,
                assigned=False, approved=False, scientificPromotion=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_subparsers(dest="op", required=True)
    mode.add_parser("request")
    for name in ("rehearse", "prepare", "rehearse-archive"):
        p = mode.add_parser(name, allow_abbrev=False)
        for arg in (("request","hosted") if name == "rehearse" else ("archive","metadata")):
            p.add_argument("--"+arg, type=Path, required=True)
        p.add_argument("--result", type=Path, required=True)
        for arg in ("base", "revision", "job-id", "run-id", "attempt", "outer-exit"):
            p.add_argument("--"+arg, type=int if arg in ("run-id","attempt","outer-exit") else str,
                           required=True)
    args = parser.parse_args()
    try:
        if args.op == "request":
            out = request(os.environ)
        else:
            job = dict(run_id=args.run_id, attempt=args.attempt, revision=args.revision, base=args.base,
                       job_id=args.job_id, outer_exit=args.outer_exit, result=ROOT/args.result,
                       rehearsal=args.op != "prepare")
            if args.op == "rehearse":
                require(args.request.stat().st_size <= LIMIT, "Oversized request")
                out = prepare(gate.read(args.request), hosted=args.hosted, **job)
            else:
                import controller_archive
                out = controller_archive.reconcile(sys.modules[__name__], args.archive, args.metadata, **job)
        print(json.dumps(out, sort_keys=True, separators=(",", ":"), allow_nan=False))
        return 0
    except (OSError, ValueError, TypeError, KeyError, AttributeError, RecursionError, subprocess.SubprocessError):
        print("INCOMPLETE · check event, source, worker outcome and retained evidence", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
