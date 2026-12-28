"""Frozen offline unittest roster. Changing it requires explicit review of the diff."""
from collections import Counter
from pathlib import Path
import re

from verify_phase1 import require, sha

MANIFEST = Path(__file__).with_name("standard_suite.txt")
IDENTITY = re.compile(r"test_\w+\.\w+\.test_\w+")


def roster():
    require(not MANIFEST.is_symlink(), "Linked test manifest")
    raw = MANIFEST.read_bytes()
    expected = {}
    for line in raw.decode("ascii").splitlines():
        status, _, name = line.partition(" ")
        require(status in ("required", "optional") and IDENTITY.fullmatch(name) and name not in expected,
                "Malformed test manifest or duplicate test")
        expected[name] = status
    require("required" in expected.values() and list(expected.values()).count("optional") == 17,
            "Incomplete suite manifest")
    return expected, sha(raw)


def match_tests(expected, passed, skipped):
    """Compare identity *and* disposition, even if the total number is unchanged."""
    passed, skipped = tuple(passed), tuple(skipped)
    counts = Counter(passed)
    counts.update(skipped)
    actual = set(counts)
    errors = {
        "missing": set(expected) - actual,
        "extra": actual - set(expected),
        "duplicate": {name for name, count in counts.items() if count != 1},
        "unexpected skip": {name for name in skipped if expected.get(name) == "required"},
        "unexpected pass": {name for name in passed if expected.get(name) == "optional"},
    }
    problems = [key + " " + ", ".join(sorted(names)[:5]) for key, names in errors.items() if names]
    require(not problems, "Offline test identities changed · " + " · ".join(problems))


def results(text):
    """Check actual verbose unittest output, including skips chosen at runtime."""
    lines = text.splitlines()
    totals = [i for i, line in enumerate(lines) if line.startswith("Ran ")]
    require(len(totals) == 1, "Unexpected suite summary")
    total, = totals
    passed, skipped, identities = [], [], []
    for line in lines[:total]:
        match = re.fullmatch(r"(test_\w+) \((test_[\w.]+)\) \.\.\. (ok|skipped .+)",line)
        if not match:
            require(not line.startswith(("test_", "OK", "FAILED", "ERROR", "FAIL")), "Incomplete test result")
            continue
        name, identity, status = match.groups()
        require(identity.endswith("."+name), "Ambiguous test identity")
        if status == "ok":
            passed.append(identity)
        else:
            identities.append(identity)
            skipped.append(f"{name} ({identity})")
    size = len(passed) + len(skipped)
    require(re.fullmatch(rf"Ran {size} tests in [0-9]+(?:\.[0-9]+)?s",lines[total]) and
            [line for line in lines[total+1:] if line] == [f"OK (skipped={len(skipped)})"],
            "Test totals disagree")
    expected, digest = roster()
    match_tests(expected, passed, identities)
    return set(passed), skipped, digest


def recorded(text, run, relative_root=None):
    """Match the complete command sequence, even when the evidence was copied."""
    lines = text.splitlines()
    require(type(run.get("passed")) is int and type(run.get("schema")) is int and run["schema"]==1,
            "Invalid suite metadata")
    require(sum(s.startswith("Ran ") for s in lines)==1,"Unexpected suite summary")
    headers=[s for s in lines if s.startswith(("python ","rustc ","cargo ")) and " exited " in s]
    if relative_root is None:
        # Controller copies retain the original build/verify-* path in their logs.
        roots = set(re.findall(r" --output (build/verify-[a-z0-9_-]+)/", "\n".join(headers)))
        require(len(roots)==1, "Expected a single original output directory")
        relative_root = next(iter(roots), "")
    require(headers == [c["command"].replace("<run>",relative_root)+" exited 0" for c in run["commands"]],
            "Unexpected or truncated command log")
    require(lines and lines[0] == "python -B -S -m unittest discover -s tests -v exited 0",
            "Missing suite start")
    end = next((i for i,s in enumerate(lines[1:],1) if s.startswith("python ") and " exited " in s),None)
    require(end is not None and lines[end] == "python -B -S -m chemflow --help exited 0",
            "Missing or reordered second command")
    passed, skipped, digest = results("\n".join(lines[1:end]))
    require(run["passed"] == len(passed) and run["skipped"] == skipped, "Test identities or counts disagree")
    return passed, digest
