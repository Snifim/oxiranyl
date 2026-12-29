"""Compatibility replay only. No changes to the original protocol or its predictions."""
import hashlib
import json
from pathlib import Path
import sys
from unittest.mock import patch

REPLAY = Path("benchmarks/nearby-replay-0160.json")
ORIGINAL = Path("benchmarks/nearby-lock-0152.json")
OLD_LOCK_SHA = "4cb87df86da4ccb6813492e936207a9cf43f6cee32463a0a35a864905115726e"
OLD_REPLY_SHA = "09163adfcf9368f59b5023d1f9f8953b2cab0757ff720038219706f1ddd8d609"


def main():
    if not sys.flags.isolated or "--packaged" not in sys.argv:
        raise RuntimeError("Use the isolated Mac interpreter")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
    import nearby_0152 as replay

    old, new = replay.read(ORIGINAL), replay.read(REPLAY)
    expected = replay.read(replay.PRED)
    replay.check(replay.sha(ORIGINAL.read_bytes()) == expected["lock"] == OLD_LOCK_SHA, "Historical lock changed")
    replay.check(new["schema"] == "oxiranyl-nearby-replay/1" and
                 new["versions"] == old["versions"] and new["original"] == OLD_LOCK_SHA, "Protocol changed")
    for name, sha in old["files"].items():
        replay.check(name in new["files"], "Missing comparison input")
        if not name.startswith("chemflow/"):
            replay.check(new["files"][name] == sha, "Changed protocol or reference")

    replies = []
    worker = replay.mac_study.process

    def capture(job):
        response = worker(job)
        if job["action"] == "study_cavities":
            replies.append(dict(input=job["coordinates"], response=response))
        return response

    # Run the same algorithm and source checks with the candidate file digests.
    # Compare every result field, validating each revision's lock separately.
    with patch.object(replay, "LOCK", REPLAY), patch.object(replay.mac_study, "process", capture):
        actual = replay.predict()
    replay.check(actual == dict(expected, lock=replay.sha(REPLAY.read_bytes())), "Site prediction changed")
    payload = json.dumps(replies).encode("ascii")
    replay.check(len(replies) == 8 and hashlib.sha256(payload).hexdigest() == OLD_REPLY_SHA,
                 "Native display replies differ from the frozen replay")
    sys.stdout.buffer.write(payload)


if __name__ == "__main__":
    main()
