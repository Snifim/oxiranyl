"""Check Oxiranyl's --check-083 app frames in a fresh test folder."""
from hashlib import sha256
from pathlib import Path
import struct
import sys


def verify(folder):
    def frame(name):
        data = (folder / f"{name}-model.png").read_bytes()
        if data[:8] != b"\x89PNG\r\n\x1a\n" or len(data) < 4096:
            raise ValueError(f"Missing or empty model in {name}")
        size = struct.unpack(">II", data[16:24])
        if min(size) < 200:
            raise ValueError(f"Unexpected model dimensions in {name}")
        return size, sha256(data).hexdigest()

    def same(*names):
        results = [frame(n) for n in names]
        if len(set(results)) != 1:
            raise ValueError(f"Image changed across {names}")
        print("Identical model images", ", ".join(names), results[0][1])

    def distinct(*names):
        results = [frame(n) for n in names]
        if len(set(results)) != len(names) or len({r[0] for r in results}) != 1:
            raise ValueError(f"Missing visual change or resized viewer across {names}")
        print("Distinct renders at fixed size", ", ".join(names), results[0][0])

    same("rotated", "shown", "labels-on")
    same("hidden", "labels-off")
    distinct("rotated", "hidden")
    distinct("cloud-off", "cloud-max")
    distinct("cloud-focus", "light")
    same("compact", "retracted")
    distinct("compact", "peek", "inspect", "commands")
    if frame("present")[0][1] <= frame("compact")[0][1]:
        raise ValueError("Presentation did not enlarge the model")
    for name in ("tutorial", "recovered"):
        frame(name)
    print("Presentation enlarged the model and both study frames were captured")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
