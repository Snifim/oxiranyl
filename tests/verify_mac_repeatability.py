"""Opt-in test of two synthetic batches through the actual packaged Mac worker."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from verify_mac_study import fixture, worker
from verify_mac_vina import EXPECTED


def verify(condition, message):
    if not condition:
        raise ValueError(message)


def call(app, payload):
    response = worker(app, payload)
    verify("error" not in response, response.get("error"))
    return response


def run(app, out):
    inputs = fixture()
    out.mkdir(exist_ok=False)
    hashes = {k:sha256(inputs[k].encode()).hexdigest() for k in ("coordinates","ligand","receptor")}
    verify(all(h==EXPECTED[k] for k,h in hashes.items()),"Changed fixture")
    settings = dict(runs=3,seed=1701,effort=4,cpu=2,modes=10,cutoff=2.0)
    job = dict(inputs,settings=settings,site="residue",anchor=1)
    review = call(app,dict(job,action="study_review"))
    verify(review["vinaSHA256"]==EXPECTED["vina"] and
           review["ligandPDBQTSHA256"]==EXPECTED["prepared"],"Unexpected preparation")
    verify(review["settings"]==settings and review["inventory"]["matched"]==8 and
           [row["seed"] for row in review["runs"]]==[1701,1702,1703],"Review mismatch")
    (out/"plan.json").write_text(json.dumps(dict(review=review,hashes=hashes,
        criteria="Three completed searches per batch, distinct attempts, identical ranks, per-seed raw data and analysis, exact readback."),indent=2))
    dock = dict(job,action="study_dock",review=review["review"],confirmed=True)
    # Exercise invalidation through review only. A failed negative control must not launch a search.
    for change in (dict(settings=dict(settings,seed=120)),dict(size=15),dict(ligand=inputs["ligand"]+"\n")):
        updated=call(app,dict(job,action="study_review",**change))
        verify(updated["review"]!=review["review"],"Review survived a changed input")
    for change in (dict(anchor=0),dict(reference=job["ligand"],sameFrame=True)):
        verify("error" in worker(app,dict(job,action="study_review",**change)),"Invalid anchor or reference accepted")
    batches = []
    for i in (1,2):
        result=call(app,dock)
        path=out/f"study-{i}.json"
        path.write_text(json.dumps(result))
        a=result["analysis"]
        verify(result["review"]==review and a["completed"]==3 and a["planned"]==3 and
               a["reference"] is False and a["families"],"Incomplete batch")
        verify(sum(row["count"] for row in a["runs"])==len(result["poses"]),"Lost poses")
        verify(all(g["support"]<=3 and g["diameter"]<=2.0 for g in a["families"]),"Bad family")
        verify(call(app,dict(action="study_restore",saved=path.read_text()))==result,"Readback mismatch")
        batches.append(result)
    one,two=batches
    verify(one["batch"]!=two["batch"],"Reused batch ID")
    for k in ("outputSHA256","poses","analysis"):
        verify(one[k]==two[k],f"Repeated {k} differs")
    digests=[r["outputSHA256"] for r in one["attempts"]]
    verify(digests==[r["outputSHA256"] for r in two["attempts"]],"Per-seed output changed")
    report=dict(scope="Synthetic software check only",hashes=digests,
                poses=len(one["poses"]),families=len(one["analysis"]["families"]),identical=True)
    (out/"report.json").write_text(json.dumps(report,indent=2))
    print(report)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--approved-two-synthetic-batches",action="store_true",required=True)
    args=parser.parse_args()
    run(args.app,args.output)
