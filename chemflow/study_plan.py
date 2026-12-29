"""Versioned Mac study protocol. Only fresh, confirmed plans can start the engine."""
from datetime import datetime, timezone
from importlib.metadata import version
import json
import math
from pathlib import Path
import platform
import signal
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic
from uuid import uuid4

from . import custom
from .pose_families import families, REFERENCE_ANGSTROMS
from . import study_record
from .contracts import check

ARCHIVE_BYTES = 64_000_000
SCHEMA = "oxiranyl-mac-study/2"
DEFAULTS = dict(runs=1, seed=1701, effort=4, modes=5, cpu=2, cutoff=2.0)
LIMITS = dict(runs=(1,8), seed=(1,2_000_000_000), effort=(1,32), modes=(1,20),
              cpu=(1,4), cutoff=(0.5,5.0))
TIMEOUT = 300
ENGINE = "AutoDock Vina 1.2.7"
BAD = "Inconsistent study. Reopen the original archive."


def digest(value):
    return custom.digest(json.dumps(value, sort_keys=True, allow_nan=False, separators=(",",":")))


def settings(data):
    check(type(data) is dict and set(data) <= set(DEFAULTS), "Unknown search setting.")
    selected = {**DEFAULTS, **data}
    for name, (low,high) in LIMITS.items():
        v = selected[name]
        check(type(v) in ((int,float) if name=="cutoff" else (int,)) and low<=v<=high,
              f"Invalid {name}. Use {low} to {high}.")
    selected["cutoff"] = float(selected["cutoff"])
    return selected


def schedule(opts, center, side):
    check(len(center)==3 and all(math.isfinite(x) and abs(x)<100000 for x in center)
          and 8<=side<=32, "Invalid search box.")
    runs = []
    for i in range(opts["runs"]):
        seed = opts["seed"]+i
        args = ["--receptor","receptor.pdbqt","--ligand","ligand.pdbqt","--out","poses.pdbqt",
                "--cpu",str(opts["cpu"]),"--seed",str(seed),
                "--exhaustiveness",str(opts["effort"]),"--num_modes",str(opts["modes"])]
        for axis,x in zip("xyz",center):
            args.extend(["--center_"+axis,str(x),"--size_"+axis,str(side)])
        runs.append(dict(run=i+1,seed=seed,args=args))
    return runs


def topology(raw, n):
    """Map canonical graph indices to heavy-atom PDBQT slots, checking each serial."""
    pairs, atoms = [], []
    for line in raw.splitlines():
        if line.startswith("REMARK INDEX MAP "):
            items = list(map(int,line.split()[3:]))
            check(len(items)%2==0, "Incomplete ligand map.")
            pairs.extend(zip(items[::2],items[1::2]))
        if line.startswith(("ATOM  ","HETATM")):
            atoms.append([int(line[6:11]),line[12:16].strip(),line.split()[-1]])
    check(not any(a[2].startswith("G") and a[2][1:].isdigit() for a in atoms),
          "Ring-opening pseudoatoms cannot be mapped to this ligand. This study requires a supported closed-ring preparation.")
    lookup = dict(pairs)
    serials = [a[0] for a in atoms]
    heavy = [a[0] for a in atoms if a[2] not in ("HD","HS","H")]
    check(len(lookup)==len(pairs)==len(set(lookup.values())) and
          len(serials)==len(set(serials)) and len(heavy)==n and
          all(lookup.get(i+1) in heavy for i in range(n)), "Ambiguous ligand atom mapping.")
    return dict(atoms=atoms, indexMap=[list(p) for p in pairs],
                graphToPose=[heavy.index(lookup[i+1]) for i in range(n)])


def permutations(mol, mapping, opts):
    count = opts["runs"]*opts["modes"]
    budget = min(128, 8_000_000//(len(mapping)*count*(count+1)//2))
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=budget+1)
    if len(matches)>budget:
        return []
    check(matches, "Unable to establish ligand correspondence.")
    order = sorted(range(len(mapping)), key=mapping.__getitem__)
    return sorted([mapping[m[i]] for i in order] for m in matches)


def comparison(job, mol, mapping):
    from rdkit import Chem
    raw = job.get("reference","")
    if not raw:
        return None
    check(job.get("sameFrame") is True and len(raw.encode())<=300000 and
          raw.count("M  END")==1 and raw.count("$$$$")<=1,
          "Review one 3D reference in the receptor frame.")
    ref = Chem.MolFromMolBlock(raw, strictParsing=True)
    check(ref and ref.GetNumConformers()==1 and ref.GetConformer().Is3D(),
          "Use a single 3D MOL or SDF reference.")
    for atom in ref.GetAtoms():
        atom.SetAtomMapNum(0)
    check(Chem.MolToSmiles(ref)==Chem.MolToSmiles(mol),
          "Reference chemistry or stereochemistry differs from the ligand.")
    match = ref.GetSubstructMatch(mol,useChirality=True)
    check(len(match)==len(mapping)==ref.GetNumAtoms(), "Reference atom map is incomplete.")
    order = [match[mapping.index(i)] for i in range(len(mapping))]
    xyz = [list(ref.GetConformer().GetAtomPosition(i)) for i in order]
    check(all(math.isfinite(x) and abs(x)<100000 for p in xyz for x in p), "Invalid reference.")
    return dict(sha256=custom.digest(raw), xyz=xyz, poseToReference=order,
                origin="User-supplied, same frame confirmed. Independence unverified.", threshold=REFERENCE_ANGSTROMS)


def check_site_atom(model, center, row_id, atom_id):
    """Resolve a zero-based heavy atom in the unfiltered coordinate model."""
    check(type(row_id) is int and 0 <= row_id < len(model["rows"]), "Invalid site residue.")
    row = model["rows"][row_id]
    check(type(atom_id) is int and 0 <= atom_id < len(row[2]), "Invalid site atom.")
    start = 3 + 3 * atom_id
    target = [x * .001 for x in row[start:start+3]]
    check(len(target) == 3 and math.dist(center, target) < .02,
          "The selected atom and box center disagree.")


def check_site(model,center,job):
    site = job.get("site","manual")
    check(site in ("model","manual","residue","component","atom","cavity"), "Unknown box source.")
    anchor = job.get("anchor")
    if site=="cavity":
        check(type(anchor) is int and 0<=anchor<12, "Choose a void again.")
    elif site == "atom":
        check_site_atom(model, center, anchor, job.get("atomIndex"))
    elif site in ("residue","component"):
        entries = model["rows" if site=="residue" else "components"]
        check(type(anchor) is int and 0<=anchor<len(entries), "Select a site again.")
        row = entries[anchor]
        target = ([x*.001 for x in row[6:9]] if site=="residue" else row["center"])
        check(isinstance(target,list) and len(target)==3 and all(type(v) in (float,int) for v in target)
              and math.dist(center,target)<0.02, "The selected site and box no longer match.")
    else:
        check(anchor is None, "Clear the previous site selection.")
    return site, anchor


def resolve(job, model, lookup, mol, source):
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    check(not any(c.get("name")=="X5C" for c in model.get("components",[])),
          "X5C adduct present. Review free receptor chemistry before docking.")
    opts = settings(job.get("settings",{}))
    center = list(map(float,job["center"]))
    side = float(job["size"])
    runs = schedule(opts, center, side)
    site, anchor = check_site(model,center,job)
    inventory = dict(hydrogens=0,elements={k:e for k,e in zip(lookup,(
        e for row in model["rows"] for e in row[2]))})
    retained = custom.validate_receptor(job["receptor"],lookup,center,side,inventory=inventory,
                                         complete=True)
    check(not model["partialOccupancy"], "Resolve partial occupancy in the protein before docking.")
    exe = custom.engine()
    check(custom.studies.digest(exe)==custom.MAC_VINA_SHA, "Unexpected Vina build.")
    seed = job.get("embeddingSeed", 1700)
    check(type(seed) is int and 1700 <= seed <= 1715, "Invalid starting conformer seed.")
    prepared = custom.prepare_ligand(mol, seed)
    n = mol.GetNumHeavyAtoms()
    topo = topology(prepared,n)
    mapping = topo["graphToPose"]
    ref = comparison(job,mol,mapping)
    plan = dict(protocol=study_record.PROTOCOL, modelSHA256=model["sha256"],
        modelIndex=model["modelIndex"], fileSHA256=model["fileSHA256"],
        originalSHA256=job.get("originalSHA256") or model["fileSHA256"],
        modelDigest=digest(model), inventory=inventory, retained=retained,
        receptorSHA256=custom.digest(job["receptor"]), excluded=model["excluded"],
        ligandSHA256=custom.digest(job["ligand"]), record=job.get("record",0), suffix=job["suffix"],
        ligandPDBQTSHA256=custom.digest(prepared), topology=topo,
        bonds=custom.pose_bonds(prepared,mol), permutations=permutations(mol,mapping,opts),
        smiles=Chem.MolToSmiles(mol), formula=CalcMolFormula(mol), heavyAtoms=n,
        charge=Chem.GetFormalCharge(mol), stereo=len(Chem.FindPotentialStereo(mol)),
        preparation=f"Canonical graph · ETKDGv3 seed {seed} · MMFF94 ≤3000 iterations · Meeko",
        settings=opts, runs=runs, timeoutSeconds=TIMEOUT, center=center, size=side, site=site,
        anchor=anchor, reference=ref, engine=ENGINE, vinaSHA256=custom.MAC_VINA_SHA,
        rdkit=version("rdkit"), meeko=version("meeko"), python=platform.python_version(),
        gemmi=version("gemmi"), platform=platform.system()+" "+platform.mac_ver()[0]+" "+platform.machine(),
        analysis="frame-heavy-complete-link/1", **study_record.release())
    from .structure_review import unpack
    _, recipe = unpack(job["coordinates"], job["protein"], model["modelIndex"])
    if recipe:
        if recipe.get("fragmentEnds"):
            from .fragment_ends import check_site as check_fragment_site
            check_fragment_site(model, site, anchor)
        plan["coordinateReview"] = recipe
    if "receptorScope" in model:
        plan["receptorScopeSHA256"] = digest(model["receptorScope"])
    if seed != 1700:
        plan["embeddingSeed"] = seed
    plan["portable"] = job.get("portable",False)
    if site=="cavity":
        from .pocket_search import verify
        plan["cavityID"]=job["cavityID"]
        plan["cavity"]=verify(model, job, job, center)
    plan["sourceMap"] = study_record.source_mapping(source, mol, mapping)
    plan["ligandRoles"] = study_record.ligand_roles(mol, mapping, topo)
    plan["ligandDisplay"] = study_record.ligand_display(mol, mapping, plan["bonds"])
    plan["searchSHA256"] = study_record.fingerprint(plan)
    inputs = study_record.package(job, prepared) if plan["portable"] else None
    study_record.check_inputs(plan, inputs)
    if inputs:
        check(len(json.dumps([plan,model,inputs],ensure_ascii=False).encode()) < 46_000_000,
              "Portable study too large. Disable input storage or reduce the model.")
    if site == "atom":
        plan["atomIndex"] = job["atomIndex"]
    plan["review"] = digest(plan)
    return plan, prepared, exe


def parse_output(raw, plan, run):
    check(0<len(raw)<=4_000_000 and raw.isascii(), "Missing or oversized Vina output.")
    parts = raw.split("ENDMDL")
    check(not parts.pop().strip() and 1<=len(parts)<=plan["settings"]["modes"],
          "Truncated or unexpected Vina models.")
    poses = []
    for rank,block in enumerate(parts,1):
        lines = block.strip().splitlines()
        check(lines and lines[0].split()==["MODEL",str(rank)] and
              sum(line.startswith("MODEL") for line in lines)==1,
              "Invalid original rank.")
        check(topology(block,plan["heavyAtoms"])==plan["topology"],
              "Returned ligand identifiers or atom order changed.")
        scores = [float(line.split()[3]) for line in lines if line.startswith("REMARK VINA RESULT:")]
        atoms = [[line.split()[-1],custom.xyz(line)] for line in lines if
                 line.startswith(("ATOM  ","HETATM")) and line.split()[-1] not in ("H","HD","HS")]
        check(len(scores)==1 and abs(scores[0])<1e6 and
              all(abs(x)<100000 for _,p in atoms for x in p), "Invalid score or coordinates.")
        pose = dict(id=f"{run}.{rank}",run=run,rank=rank,score=scores[0],atoms=atoms)
        if plan.get("protocol")==study_record.PROTOCOL:
            donors = plan["ligandRoles"]["donorSlots"]
            pose["donorH"] = []
            for line in lines:
                if line.startswith(("ATOM  ","HETATM")) and line.split()[-1]=="HD":
                    slot = donors.get(str(int(line[6:11])))
                    if slot is not None:
                        xyz = custom.xyz(line)
                        check(type(slot) is int and 0<=slot<len(atoms) and
                              0.6 < math.dist(xyz, atoms[slot][1]) < 1.4,
                              "Invalid donor geometry.")
                        pose["donorH"].append([slot,xyz])
        poses.append(pose)
    return poses


def clock():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def execute(job, plan, prepared, exe, model):
    check(job.get("confirmed") is True and job.get("review")==plan["review"],
          "Review the current inputs and explicitly authorize this run.")
    check(custom.studies.digest(exe)==plan["vinaSHA256"], "Vina changed after review.")
    cancelled = False
    def stop(*_):
        nonlocal cancelled
        cancelled = True
        if callable(job.get("_cancelCampaign")):
            job["_cancelCampaign"]()
    previous = signal.signal(signal.SIGTERM,stop)
    attempts, outputs = [], []
    batch = uuid4().hex
    try:
        if callable(job.get("_campaignStop")) and job["_campaignStop"]():
            cancelled = True
        for spec in plan["runs"]:
            record = dict(run=spec["run"], seed=spec["seed"], plan=plan["review"],
                          id=f'{batch}.{spec["run"]}', status="skipped", count=0, bytes=0,
                          started=None, seconds=None, exit=None, log="", error="", outputSHA256=None)
            attempts.append(record)
            if cancelled:
                record["error"] = "Cancelled before start."
                continue
            start = monotonic()
            record.update(started=clock(),status="failed")
            try:
                with TemporaryDirectory(prefix="oxiranyl-study-") as folder:
                    root = Path(folder)
                    (root/"receptor.pdbqt").write_bytes(job["receptor"].encode())
                    (root/"ligand.pdbqt").write_bytes(prepared.encode())
                    if cancelled:
                        record.update(status="cancelled",error="Cancelled before engine launch.")
                        continue
                    with subprocess.Popen([str(exe),*spec["args"]],cwd=root,stdout=subprocess.PIPE,
                                          stderr=subprocess.PIPE) as engine:
                        while True:
                            if cancelled or monotonic()-start >= TIMEOUT:
                                engine.kill()
                                stdout, stderr = engine.communicate()
                                record.update(status="cancelled" if cancelled else "failed",
                                              error="Cancelled." if cancelled else "Time limit reached.")
                                break
                            try:
                                stdout, stderr = engine.communicate(timeout=.25)
                                break
                            except subprocess.TimeoutExpired:
                                continue
                        record.update(exit=engine.returncode, log=stdout.decode(errors="replace")[:65536],
                                      stderr=stderr.decode(errors="replace")[:65536],
                                      logTruncated=max(len(stdout),len(stderr))>65536)
                    if record["error"]:
                        continue
                    if cancelled:
                        record.update(status="cancelled",error="Cancelled.")
                        continue
                    check(record["exit"]==0,"Vina exited without a complete result.")
                    target = root/"poses.pdbqt"
                    check(target.is_file() and target.stat().st_size<=4_000_000,"Missing or oversized output.")
                    raw = target.read_bytes().decode("ascii")
                    poses = parse_output(raw,plan,spec["run"])
                record.update(count=len(poses), bytes=len(raw), status="complete",
                              outputSHA256=custom.digest(raw))
                outputs.append(raw)
            except (ValueError,OSError,IndexError,KeyError) as error:
                record["error"] = str(error)[:200] if isinstance(error,ValueError) else "Invalid engine output or file error."
            finally:
                record["seconds"] = round(monotonic()-start,3)
        inputs = study_record.package(job, prepared) if plan.get("portable") else None
        return archive(plan,model,batch,attempts,"".join(outputs),inputs)
    finally:
        signal.signal(signal.SIGTERM,previous)


def archive(plan, model, batch, attempts, raw, inputs=None):
    from .contracts import view_digest
    check(len(batch)==32 and all(c in "0123456789abcdef" for c in batch),BAD)
    check(len(attempts)==len(plan["runs"]) and len(raw)<=32_000_000,BAD)
    poses, offset = [], 0
    for a, spec in zip(attempts,plan["runs"]):
        check(all(type(a[k]) is int for k in ("run","seed","count"))
              and type(spec["run"]) is int and type(spec["seed"]) is int
              and (a.get("exit") is None or type(a["exit"]) is int), BAD)
        check(a["id"]==f'{batch}.{spec["run"]}' and a["run"]==spec["run"] and
              a["seed"]==spec["seed"] and a["plan"]==plan["review"] and
              type(a["bytes"]) is int and 0<=a["bytes"]<=4_000_000,BAD)
        if a["status"]!="complete":
            check(a["status"] in ("failed","cancelled","skipped") and a["bytes"]==a["count"]==0
                  and a["outputSHA256"] is None and a["error"],BAD)
            continue
        part = raw[offset:offset+a["bytes"]]
        check(len(part)==a["bytes"] and custom.digest(part)==a["outputSHA256"] and a["exit"]==0,BAD)
        observed = parse_output(part,plan,spec["run"])
        check(len(observed)==a["count"],BAD)
        poses.extend(observed)
        offset += a["bytes"]
    check(offset==len(raw),BAD)
    data = {key:plan[key] for key in ("center","size","ligandSHA256","receptorSHA256",
            "originalSHA256","ligandPDBQTSHA256","vinaSHA256","formula","smiles",
            "meeko","retained","bonds","engine")}
    data.update(schema=SCHEMA, action="dock", batch=batch, attempts=attempts, review=plan,
                source=dict(sha256=model["sha256"]), model=model, poses=poses,
                status="Exploratory" if all(a["status"]=="complete" for a in attempts) else "Incomplete",
                pdbqt=raw,outputSHA256=custom.digest(raw),command=plan["runs"][0]["args"],
                analysis=families(poses,attempts,plan), viewVersion=2)
    if plan["protocol"] == study_record.PROTOCOL:
        data["schema"] = study_record.SCHEMA
        study_record.check_inputs(plan, inputs)
        if inputs is not None:
            data["inputs"] = inputs
    data["viewSHA256"] = view_digest(data)
    data["archiveSHA256"] = digest(data)
    check(len(json.dumps(data,ensure_ascii=False,separators=(",", ":")).encode())<=ARCHIVE_BYTES,
          "Study exceeds the 64 MB archive limit.")
    return data


def restore(data):
    """Recompute rows and families from raw output. Never dispatch stored instructions."""
    p = data["review"]
    model = data["model"]
    check(data["archiveSHA256"]==digest({k:v for k,v in data.items() if k!="archiveSHA256"})
          and p["review"]==digest({k:v for k,v in p.items() if k!="review"})
          and p["modelDigest"]==digest(model) and p["modelSHA256"]==model["sha256"]
          and p["modelIndex"]==model["modelIndex"] and p["excluded"]==model["excluded"]
          and p["engine"]=="AutoDock Vina 1.2.7" and p["vinaSHA256"]==study_record.VINA_127
          and p["protocol"]==study_record.READERS[data["schema"]] and p["analysis"]=="frame-heavy-complete-link/1"
          and p["timeoutSeconds"]==300,BAD)
    if data["schema"]==study_record.SCHEMA:
        check(p["modelIndex"]==model["modelIndex"] and p["fileSHA256"]==model["fileSHA256"]
              and p["record"] in range(1_000_001) and type(p["record"]) is int
              and p["suffix"] in (".mol",".sdf",".smi",".cdxml")
              and p["site"] in ("manual","model","component","residue","atom","cavity"),BAD)
        if "embeddingSeed" in p:
            seed = p["embeddingSeed"]
            check(type(seed) is int and 1701 <= seed <= 1715 and
                  p["preparation"] == f"Canonical graph · ETKDGv3 seed {seed} · MMFF94 ≤3000 iterations · Meeko", BAD)
        check_site(model,p["center"],p)
        check(p["searchSHA256"]==study_record.fingerprint(p) and
              (not p.get("reference") or p["reference"].get("threshold")==REFERENCE_ANGSTROMS),BAD)
        study_record.check_inputs(p,data.get("inputs"))
        from .receptor_scope import prepared
        prepared(model,p,data.get("inputs"))
        if p["site"]=="cavity":
            from .pocket_search import verify
            check("cavity" in p,BAD)
            verify(model,data.get("inputs"),p,p["center"])
        else:
            check("cavityID" not in p and "cavity" not in p,BAD)
    opts = settings(p["settings"])
    check(opts==p["settings"] and p["runs"]==schedule(opts,p["center"],p["size"]),BAD)
    graph = p["topology"]["graphToPose"]
    n = p["heavyAtoms"]
    check(type(n) is int and 1<=n<=200 and all(type(i) is int for i in graph)
          and sorted(graph)==list(range(n))
          and len(p["bonds"])<=1000 and all(len(b)==2 and b[0]!=b[1] and
              all(type(i) is int and 0<=i<n for i in b) for b in p["bonds"]),BAD)
    if data["schema"]==study_record.SCHEMA:
        roles = p["ligandRoles"]
        check(len(roles["charges"])==n and all(type(x) is int for x in roles["charges"])
              and len(roles["rings"]) <= 3*n and all(len(ring) in (5,6)
              and len(set(ring))==len(ring) and all(type(x) is int and 0<=x<n for x in ring)
              for ring in roles["rings"]),BAD)
    check(len(p["permutations"])*n*len(data["poses"])*(len(data["poses"])+1)//2<=8_000_000,BAD)
    verified = archive(p,model,data["batch"],data["attempts"],data["pdbqt"],data.get("inputs"))
    check(verified==data,BAD)
    return verified
