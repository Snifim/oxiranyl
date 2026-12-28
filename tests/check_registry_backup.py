"""Exercise the trusted staged Mac worker only in two disposable, empty homes."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def exercise(bundle, root):
    assets = bundle.resolve()/"Contents/Resources"
    worker = assets/"properties/worker.py"
    python = assets/"library/python/bin/python3.12"
    original, restored = root/"original", root/"restored"
    relative = Path("Library/Application Support/Oxiranyl/Projects")
    for home in (original,restored):
        home.mkdir(mode=0o700)

    def request(home, op, **fields):
        # Check inside each worker interpreter before dispatching, including on macOS.
        run = """import pathlib,runpy,sys
if pathlib.Path.home().resolve()!=pathlib.Path(sys.argv[2]).resolve():
    raise SystemExit("Synthetic worker home unavailable")
runpy.run_path(sys.argv[1],run_name="__main__")"""
        env = {"HOME":str(home), "TMPDIR":str(root), "PATH":"/usr/bin:/bin"}
        data = json.dumps(dict(action="project", op=op, **fields)).encode()
        out = subprocess.run([str(python),"-I","-B","-c",run,str(worker),str(home)],
                             env=env,cwd=root,input=data,capture_output=True,timeout=15,check=True)
        reply = json.loads(out.stdout)
        if reply.get("op") != op or "error" in reply:
            raise ValueError(f"Unexpected worker response to {op}")
        return reply

    def require(condition):
        if not condition:
            raise ValueError("Registry backup check failed")

    require(request(restored, "catalog")["catalog"]==[] and not (restored/relative).exists())
    p = request(original,"create",name="First")["current"]
    pid = p["id"]
    request(original,"edit",name="Second",project=pid,rev=1)
    request(original,"archive",project=pid,rev=2)
    request(original,"create",name="Other")
    before = (original/relative/"registry.sqlite3").read_bytes()
    record = request(original,"backup_registry")["backup"]
    require((record["projects"],record["revisions"],record["schema"]) == (2,4,2))
    name = record["name"]
    require(Path(name).name == name and name.startswith("registry-"))
    require(request(original,"list_backups")["backups"]==[name])
    path = original/relative/"Backups"/name
    require(hashlib.sha256(path.read_bytes()).hexdigest()==record["sha256"])
    folder = restored/relative/"Backups"
    folder.mkdir(parents=True)
    shutil.copyfile(path,folder/name)
    require(request(restored,"check_backup",name=name)["backup"]==record)
    require(not (restored/relative/"registry.sqlite3").exists())
    shutil.copyfile(folder/name,restored/relative/"registry.sqlite3")
    require(len(request(restored,"catalog")["catalog"])==2)
    request(restored,"archive",project=pid,rev=3)
    old = request(restored,"recover",project=pid,rev=4,version=1)["current"]
    require((old["name"],old["rev"])==("First",5))
    require(before==(original/relative/"registry.sqlite3").read_bytes())
    print(json.dumps(dict(scope="Temporary Mac registries", projects=2, savedRevisions=4,
                          recovered=1, newRevision=5, originalUnchanged=True)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app",type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        exercise(args.app,Path(tmp).resolve())
