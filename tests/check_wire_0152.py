"""Approved public panel only. Send in-memory replies to the local native test."""
import json
import sys
from pathlib import Path
from unittest.mock import patch


def main():
    if not sys.flags.isolated or "--packaged" not in sys.argv:
        raise RuntimeError("Use the staged, isolated Mac interpreter")
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / "benchmarks"))
    import nearby_0152 as replay

    replies = []
    worker = replay.mac_study.process

    def capture(job):
        response = worker(job)
        if job["action"] == "study_cavities":
            replies.append(dict(input=job["coordinates"], response=response))
        return response

    with patch.object(replay.mac_study, "process", capture):
        predictions = replay.predict()
    replay.check(predictions == replay.read(replay.PRED), "Staged predictions changed")
    replay.check(len(replies) == 8, "Expected six completed primary and two repeat searches")
    # Only consumed via a pipe by the Rust test. No files are written.
    json.dump(replies, sys.stdout, allow_nan=False)


if __name__ == "__main__":
    main()
