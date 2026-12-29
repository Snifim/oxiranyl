"""Explicitly authorized, two-lock development pilot. Only fetch commands access RCSB."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import time

HERE = Path("benchmarks")
WORK = Path("build/apopairs")
RAW = WORK / "raw"
PLAN = HERE / "unbound-0150.json"
PRED = HERE / "unbound-predictions-0150.json"
LOCK = "f6cbb039605c4c91dc38fa26460a77e0cd55e5d1332a4fe835144a39ab388dc3"
METHOD = [PLAN, HERE/"unbound_0150.py", HERE/"unbound_score_0150.py",
          HERE/"unbound_metadata_0150.py", HERE/"unbound-screen-0150.csv",
          Path("docs/unbound-0150.md"), HERE/"test_unbound_0150.py"]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args])


def frozen(files):
    check(git("rev-parse","HEAD") == git("rev-parse","@{u}"), "publish the lock first")
    for path in files:
        check(path.read_bytes() == git("show", "HEAD:"+str(path)), "uncommitted "+str(path))


def validate(plan):
    rows = plan["pairs"]
    ids = [r[k] for r in rows for k in ("apo","holo")]
    fam = [k for r in rows for k in r["family"]]
    check(len(rows) == 12 and len(set(ids)) == 24 and not set(ids).intersection(plan["development"])
          and all(re.fullmatch("[0-9][A-Z0-9]{3}", i) for i in ids), "panel boundary")
    check(len(set(fam)) == len(fam) and len({r["uniprot"] for r in rows}) == 12
          and all(r["family"] and re.fullmatch("[A-Z0-9]{3}", r["ccd"]) for r in rows), "family or CCD")


def path(key, code):
    return RAW / (key+"-"+code+".cif")


def acquire(key, code):
    dest = path(key, code)
    if dest.is_file():
        return
    prefix = "ligands/download" if key == "ccd" else "download"
    url = f"https://files.rcsb.org/{prefix}/{code}.cif"
    try:
        data = subprocess.check_output(["curl","-fsS","--max-time","90","--retry","2",
                                        "--max-filesize","24000000",url])
        check(data.split(None,1)[0].upper() == b"DATA_"+code.encode(), "wrong block")
        with dest.open("xb") as out:
            out.write(data)
        print(key, code, len(data), sha(data), flush=True)
    except (ValueError, IndexError, subprocess.CalledProcessError) as exc:
        print(key,code,"retrieval failed",type(exc).__name__,flush=True)
    time.sleep(.35)


def runtime(plan):
    app = Path("/Applications/Oxiranyl.app")
    props = app/"Contents/Resources/properties"
    build = json.loads((props/"chemflow/build.json").read_text())
    check(build["gitCommit"] == plan["source"] and build["dirty"] is False, "different Mac build")
    check(Path(sys.executable).resolve().is_relative_to(app) and sys.flags.isolated, "use isolated Mac runtime")
    subprocess.run(["codesign","--verify","--strict",str(app)], check=True)
    sys.path[:0] = [str(props), str(HERE.resolve())]
    import gemmi, numpy, scipy, meeko, rdkit
    versions = [gemmi.__version__,numpy.__version__,scipy.__version__,meeko.__version__,rdkit.__version__]
    check(versions == ["0.7.5","2.5.5","1.18.1","0.8.0","2026.09.3"], "runtime drift")
    return versions


def err(e):
    # Preserve known application checks. Do not persist raw structures or local paths.
    if type(e) is ValueError and "/" not in str(e) and "\n" not in str(e):
        return str(e)[:200]
    return type(e).__name__


def predict(code, chain):
    from chemflow.mac_study import process
    from unbound_score_0150 import baseline
    row = dict(apo=code, candidates=[], automatic=False)
    p = path("apo",code)
    if not p.is_file():
        return dict(row, failure="missing file")
    raw = p.read_bytes()
    row["file"] = sha(raw)
    try:
        row["baseline"] = baseline(raw.decode(), chain)
    except UnicodeDecodeError:
        return dict(row, failure="invalid encoding")
    except Exception as e:
        row["baselineFailure"] = err(e)
    job = dict(action="study_structure", protein="cif", modelIndex=0, request=1, coordinates=raw.decode())
    start = time.monotonic()
    try:
        model = process(job)
        check({r[0] for r in model["rows"]} == {chain}, "unexpected chain")
        row.update(model=model["sha256"], residues=model["residues"], chainDecisions=1)
        job["receptorSelection"] = dict(modelSHA256=model["sha256"],roles={chain:"retain"})
    except Exception as e:
        return dict(row, failure=err(e))
    try:
        result = process(dict(job,action="study_cavities"))
        row.update(clusters=result["clusters"], candidates=[
            {k:c[k] for k in ("rank","center","side","sourceBlocked","boxEligible","issues","identity")}
            for c in result["candidates"]])
    except Exception as e:
        row["regionFailure"] = err(e)
    row["searchSeconds"] = round(time.monotonic()-start,4)
    his = {f"{r[0]}:{r[1]}":"HIE" for r,l in zip(model["rows"],model["labels"],strict=True) if l[0]=="HIS"}
    row["histidines"] = len(his)
    for label, choice in [("automatic",{})] + ([("allHIE",his)] if his else []):
        try:
            prepared = process(dict(job,action="study_prepare_receptor",histidines=choice))
            row[label] = True
            row[label+"SHA256"] = prepared["receptorSHA256"]
        except Exception as e:
            row[label+"Failure"] = err(e)
    return row


def verify(plan, predictions):
    check(predictions["plan"] == LOCK and predictions["methods"] == methods(), "lock changed")
    check([p["apo"] for p in predictions["rows"]] == [r["apo"] for r in plan["pairs"]], "incomplete predictions")
    for row in predictions["rows"]:
        p = path("apo",row["apo"])
        check(row.get("file") == (sha(p.read_bytes()) if p.exists() else None), "apo changed")
        check(("failure" in row and not row["candidates"]) or ("file" in row and "model" in row and "histidines" in row and
              ("clusters" in row or "regionFailure" in row)), "missing outcome")
        check("clusters" not in row or (0<=len(row["candidates"])<=min(12,row["clusters"]) and
              ("automaticFailure" in row or row["automatic"])), "missing preparation outcome")
        check([c["rank"] for c in row["candidates"]] == list(range(len(row["candidates"]))), "candidate order")


def methods():
    return {str(p):sha(p.read_bytes()) for p in METHOD}


def write(p, data):
    with p.open("x") as out:
        out.write(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n")


def verify_history(reference):
    check(git("rev-parse","--is-shallow-repository").strip()==b"false", "incomplete history")
    revisions = git("log","--full-history","--format=%H","--",str(PRED)).decode().splitlines()
    check(len(revisions)==int(reference), "missing or replaced prediction lock")
    if not reference:
        return
    rev = revisions[0]
    for path in METHOD:
        check(git("show",rev+"^:"+str(path)) == path.read_bytes(), "protocol must precede prediction")
    check(not git("ls-tree",rev+"^","--",str(PRED)), "prediction rewrite")


def run(action):
    check(sha(PLAN.read_bytes()) == LOCK, "allowlist changed")
    plan = json.loads(PLAN.read_bytes())
    validate(plan)
    check(action in ("fetch-apo","predict","fetch-holo","score"), "unknown action")
    reference = action in ("fetch-holo","score")
    frozen(METHOD + ([PRED] if reference else []))
    verify_history(reference)
    if reference:
        predictions = json.loads(PRED.read_bytes())
        verify(plan,predictions)
    else:
        check(not PRED.exists() and not list(RAW.glob("holo-*")) and not list(RAW.glob("ccd-*")),
              "prediction phase closed")
    if action.startswith("fetch"):
        for pair in plan["pairs"]:
            for key in (["holo","ccd"] if reference else ["apo"]):
                acquire(key,pair[key])
        return
    versions = runtime(plan)
    if action == "predict":
        rows = [predict(r["apo"],r["chain"]) for r in plan["pairs"]]
        data = dict(plan=LOCK, methods=methods(), versions=versions, rows=rows)
        verify(plan,data)
        write(PRED,data)
    else:
        from unbound_score_0150 import report
        write(WORK/"results.json", report(plan,predictions,sha(PRED.read_bytes())))


if __name__ == "__main__":
    run(sys.argv[1])
