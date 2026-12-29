"""Offline secondary challenge. Mechanical feasibility only, no docking or new inputs."""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from jq1_0113 import OUT, ROOT, panel_setup, panel, study, point, save, require, gemmi


def case(code, record, directory, sites):
    raw = panel.pinned(ROOT/"build/lab0111/public"/(code+".cif"),record["sha256"])
    request = dict(action="study_inspect", protein="cif",coordinates=raw,source=record["sha256"],
                   request=1,modelIndex=0)
    review = study.process(request)
    row = dict(issues=len(review["issues"]),target=record["target"],prepared=None)
    if "fragmentEnds" not in review:
        row["stop"] = review.get("fragmentReason", "No missing N-terminal sequence identified")
        if sites is None:
            save(directory/(code+".json"),None)
        return row
    ends = review["fragmentEnds"]
    row["fragmentEnds"] = [{k:v for k,v in e.items() if k!="oxygen"} for e in ends]
    block = gemmi.cif.read_string(raw).sole_block()
    info, observed, ligands = panel.baseline.inventory(block,record["target"])
    require(ligands and not info["connections"]["targetPartner"],"No unlinked target")
    resolved,job,model = panel.tested(dict(request,fragmentEnds=ends),row,raw,{},"")
    require(resolved["fragmentEnds"]==ends,"Receipt mismatch")
    for e in ends:
        chain, n, _, aa = key = max((k for k in observed if k[0]==e["chain"]), key=lambda k:k[1])
        require(f"{chain}:{n} {aa}"==e["last"], "Unexpected segment boundary")
        observed[key].append(dict(auth_atom_id="OXT", **dict(zip(("cartn_x","cartn_y","cartn_z"),e["oxygen"]))))
    source = {(c,n,r,a["auth_atom_id"]):point(a) for (c,n,_,r),group in observed.items() for a in group}
    require(study.model_for(job)[1]=={k:list(v) for k,v in source.items()}
            and len(source)==sum(map(len,observed.values())),"Measured coordinates changed")
    if sites is None:
        save(directory/(code+".json"),model)
    else:
        require(json.loads((directory/(code+".json")).read_bytes()) == model,"Site model changed")
        row["targets"] = panel.baseline.site_results(model,sites[code],ligands)
    forms = {f"{r[0]}:{r[1]}":"HIE" for r,labels in zip(model["rows"],model["labels"],strict=True)
             if labels[0]=="HIS"}
    try:
        proposal = study.process(dict(job,action="study_prepare_receptor",histidines=forms,request=2))
    except ValueError as e:
        row["stop"]=str(e)
        return row
    row["prepared"]=panel.baseline.verify_proposal(proposal,observed,ligands)
    return row


if __name__ == "__main__":
    require(sys.flags.isolated and len(sys.argv)==3 and sys.argv[1] in ("collect","verify")
            and sys.argv[2].isalnum(), "Use -I with collect or verify and a local test identifier")
    panel_setup()
    dest = OUT/sys.argv[2]
    directory = dest/"models"
    sites = None
    if sys.argv[1]=="collect":
        directory.mkdir(parents=True,exist_ok=False)
    else:
        sites = json.loads((directory/"sites.json").read_bytes())
    rows = {}
    for code,record in panel.PANEL.items():
        rows[code]=case(code,record,directory,sites)
        print(code,rows[code].get("stop",rows[code]["prepared"]),flush=True)
    require(len(rows)==12,"Incomplete panel")
    if sites is not None:
        save(dest/"fragments.json",rows)
