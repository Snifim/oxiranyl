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
