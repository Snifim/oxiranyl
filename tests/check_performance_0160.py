"""Optional bounded allocation control. No files, real studies or science workers."""
import gc
import json
from pathlib import Path
import sys
import time
import tracemalloc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from chemflow import projects


def measure(count, retain):
    # Each record has a different live payload. Duplicate identities must
    # always produce ambiguity regardless of how many headers match.
    payload = 128 * 1024
    visited = 0

    def load(key):
        nonlocal visited
        visited += 1
        return {"archived": False, "id": key, "data": bytearray(payload),
                "results": [{"kind": "study", "summary": {"archive": "mock"}}]}

    def catalog():
        return [{"id": str(i)} for i in range(count)]

    gc.collect()
    start = time.perf_counter()
    tracemalloc.start()
    try:
        if retain:
            # Intentional materialization, a control for growth with duplication.
            matches = [load(h["id"]) for h in catalog()]
            assert len(matches) == count
        else:
            try:
                projects._resolve("mock", None, load, catalog)
            except ValueError as exc:
                assert "More than one" in str(exc)
            else:
                raise AssertionError("Duplicate archive accepted")
        assert visited == count
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    return dict(records=count, payloadBytes=payload, peakBytes=peak,
                elapsedMs=round((time.perf_counter()-start)*1000, 3))


if __name__ == "__main__":
    small = measure(8, False)
    large = measure(128, False)
    control = measure(128, True)
    print(json.dumps(dict(eight=small, streaming=large, materializedControl=control)))
    assert large["peakBytes"] < small["peakBytes"] + 4*large["payloadBytes"]
    assert large["peakBytes"] * 8 < control["peakBytes"]
