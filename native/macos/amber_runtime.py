"""Stage a local Apple Silicon development runtime from an existing AmberTools prefix.

No package installation, activation hooks, or downloads. Keep this local to the Mac.
"""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys


def stage(prefix, dest):
    meta = prefix / "conda-meta/ambertools-24.8-cuda_None_nompi_py312hfba97dc_104.json"
    if not meta.is_file() or json.loads(meta.read_text())["version"] != "24.8":
        raise ValueError("Expected the tested arm64 AmberTools 24.8 build.")
    dest.mkdir(parents=True, exist_ok=False)
    manifest = {}

    def copy(path, binary=False):
        if path in manifest:
            return
        src, dst = prefix / path, dest / path
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        manifest[path] = hashlib.sha256(dst.read_bytes()).hexdigest()
        if binary:
            deps = subprocess.check_output(["otool", "-L", str(src)], text=True)
            for line in deps.splitlines()[1:]:
                lib = line.strip().split(" (compatibility")[0]
                if lib.startswith(("/usr/lib/", "/System/Library/")):
                    continue
                if not lib.startswith(("@rpath/", "@loader_path/")):
                    raise ValueError("Non-relocatable runtime dependency")
                copy("lib/" + Path(lib).name, True)

    for name in ("antechamber", "am1bcc", "atomtype", "bondtype", "parmchk2"):
        copy("bin/wrapped_progs/" + name, True)
        (dest / "bin" / name).symlink_to("wrapped_progs/" + name)
    for name in ("teLeap", "sqm"):
        copy("bin/" + name, True)
    for name in ("cmd/leaprc.protein.ff14SB", "cmd/leaprc.gaff2", "lib/amino12.lib",
                 "lib/aminoct12.lib", "lib/aminont12.lib", "parm/parm10.dat",
                 "parm/frcmod.ff14SB", "parm/gaff2.dat"):
        copy("dat/leap/" + name)
    for f in sorted((prefix / "dat/antechamber").glob("*")):
        if f.is_file():
            copy("dat/antechamber/" + f.name)
    (dest / "manifest.json").write_text(json.dumps(manifest, sort_keys=True))
    print("AmberTools 24.8 ·", len(manifest), "files")


if __name__ == "__main__":
    stage(*map(Path, sys.argv[1:]))
