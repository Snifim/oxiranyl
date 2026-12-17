"""Opt-in, offline packaging checks on the synthetic tutorial. Never run on import."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import plistlib
from verify_mac_study import fixture, worker
from verify_mac_vina import EXPECTED


def verify(condition, detail):
    if not condition:
        raise ValueError(detail)


def check(app, output, run_twice):
    output.mkdir(exist_ok=False)
    info = plistlib.loads((app/"Contents/Info.plist").read_bytes())
    src = fixture()
    for key in ("coordinates", "ligand", "receptor"):
        verify(sha256(src[key].encode()).hexdigest()==EXPECTED[key], "Changed tutorial")
    inputs = dict(src, portable=True, settings=dict(runs=1, seed=1701, modes=5, cpu=2))
    def call(action, **args):
        result = worker(app,dict(args,action=action))
        verify("error" not in result,result.get("error"))
        return result

    review = call("study_review", **inputs)
    verify(review["application"]==info["CFBundleShortVersionString"]
           and review["build"]==info["CFBundleVersion"],"Incorrect app identity")
    verify(review["ligandPDBQTSHA256"]==EXPECTED["prepared"] and
           review["vinaSHA256"]==EXPECTED["vina"], "Unexpected preparation or engine")
    verify(review["sourceMap"]["unique"] and review["ligandRoles"]["donorSlots"],
           "Missing mapping or donor hydrogen")
    (output/"plan.json").write_text(json.dumps(review,indent=2))
    for changes, same in ((dict(portable=False),True),(dict(settings=dict(cutoff=1.5)),True),
                          (dict(settings=dict(seed=1702)),False),(dict(size=14),False)):
        second=call("study_review",**{**inputs,**changes})
        verify(review["review"]!=second["review"] and
               (review["searchSHA256"]==second["searchSHA256"])==same, "Incorrect input identity")
    for name in ["04-saved-study.json","07-repeated-study.json"]:
        text=(Path("examples/tutorial")/name).read_text()
        verify(call("study_restore",saved=text)==json.loads(text),"Changed legacy result")
        verify("error" in worker(app,dict(action="study_replay",saved=text)),"Legacy replay enabled")
    old=json.loads(text)
    grouped=call("study_regroup",saved=text,cutoff=0.75)
    verify(grouped["analysis"]["cutoff"]==0.75 and grouped["archive"]==old["archiveSHA256"]
           and grouped["analysis"]["runs"]!=[] and grouped["outputSHA256"]==old["outputSHA256"],
           "Regroup failed")
    print("Build, source mapping, input hashes, historic readers and independent regrouping passed.")
    if not run_twice:
        return
    records=[]
    for i in range(2):
        result=call("study_dock",**inputs,confirmed=True,review=review["review"])
        saved=json.dumps(result)
        (output/f"run-{i+1}.json").write_text(saved)
        verify(result["analysis"]["completed"]==1 and result["attempts"][0]["exit"]==0,
               "Incomplete single search")
        verify(result["schema"]=="oxiranyl-mac-study/3" and result["poses"][0]["donorH"],
               "No donor coordinates")
        verify(call("study_restore",saved=saved)==result,"Readback drift")
        verify(call("study_replay",saved=saved)["review"]==review,"Replay review mismatch")
        for key in ("ligand","prepared","receptor","coordinates"):
            corrupt=json.loads(saved)
            corrupt["inputs"][key]+=" "
            verify("error" in worker(app,dict(action="study_restore",saved=json.dumps(corrupt))),
                   "Invalid inputs accepted")
        records.append(result)
    a,b=records
    verify(a["batch"]!=b["batch"] and all(a[k]==b[k] for k in
           ("poses","inputs","outputSHA256","pdbqt","analysis")), "Different synthetic results")
    print("Two separate attempts matched",len(a["poses"]),"ranks",a["outputSHA256"])


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("app",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--approved-two-synthetic-searches",action="store_true")
    args=parser.parse_args()
    check(args.app,args.output,args.approved_two_synthetic_searches)
