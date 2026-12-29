"""Opt-in development challenge. No downloads. Only 'search' can launch the frozen JQ1 jobs."""
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "build/lab0112"
OUT = ROOT / "build/lab0113"
sys.path.insert(0, str(ROOT/"benchmarks"))
sys.path.append(str(Path(sys.executable).resolve().parents[3]/"properties"))
import receptor_panel_0112 as panel
from receptor_coverage_0111 import require, save, records, point
import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign, rdMolDescriptors
from chemflow import mac_study as study, custom, rigid_receptor, ligand_starts

# Structural Genomics Consortium (+)-JQ1, accessed 2026-12-29
SGC = "CC1=NN=C2N1C3=C(C(C4=CC=C(C=C4)Cl)=N[C@H]2CC(OC(C)(C)C)=O)C(C)=C(S3)C"
ARCHIVE = "1d33f1c84d0aba8fb40a23aa17a7cb1759784a2095e2fb8bbc53b10e62d5a3fc"


def panel_setup():
    panel.gemmi = panel.baseline.gemmi = gemmi
    panel.study = study
    panel.baseline.rigid_receptor = rigid_receptor


def states(job):
    """Construct references in CCD order. No coordinates enter the ligand generation graph."""
    ccd = gemmi.cif.read_string(panel.pinned(BASE/"components/JQ1.cif",panel.PINS["JQ1"])).sole_block()
    labels = [a["atom_id"] for a in records(ccd,"_chem_comp_atom.") if a["type_symbol"]!="H"]
    ref = Chem.MolFromMolBlock(job["reference"])
    require(Chem.MolToInchiKey(ref)=="DNVXATUJJDPFDM-KRWDZBQOSA-O", "Unexpected ion")
    neutral = Chem.Mol(ref)
    nap, nbd = [neutral.GetAtomWithIdx(labels.index(k)) for k in ("NAP","NBD")]
    require(nap.GetTotalNumHs()==1 and nbd.GetFormalCharge()==1, "Unexpected hydrogen or charge")
    nap.SetNumExplicitHs(0)
    nap.SetNoImplicit(True)
    nbd.SetFormalCharge(0)
    Chem.SanitizeMol(neutral)
    Chem.AssignStereochemistryFrom3D(neutral)
    graph = Chem.MolFromSmiles(SGC)
    require(Chem.MolToSmiles(neutral)==Chem.MolToSmiles(graph) and
            Chem.MolToInchiKey(graph)=="DNVXATUJJDPFDM-KRWDZBQOSA-N" and
            Chem.GetFormalCharge(neutral)==0 and rdMolDescriptors.CalcMolFormula(neutral)=="C23H25ClN4O2S"
            and np.array_equal(ref.GetConformer().GetPositions(),neutral.GetConformer().GetPositions()),
            "Neutral graph, identity or reference mismatch")
    block = gemmi.cif.read_string(panel.pinned(ROOT/"build/lab0111/public/3MXF.cif",
                                              panel.PANEL["3MXF"]["sha256"])).sole_block()
    by_id = {a["label_atom_id"]:point(a) for a in records(block,"_atom_site.")
             if a["label_comp_id"]=="JQ1" and a["type_symbol"]!="H"}
    xyz = np.array([by_id[k] for k in labels])
    require(np.allclose(xyz,ref.GetConformer().GetPositions(),rtol=0,atol=.0001),"Label mismatch")
    return labels,[("ccd",job,ref),("sgc",dict(job,ligand=Chem.MolToSmiles(graph),
                                               reference=Chem.MolToMolBlock(neutral)),neutral)]


def independent_maps(raw, ref):
    # Use the SMILES serials instead of the primary INDEX MAP and graphToPose.
    lines = raw.splitlines()
    smiles, = [s.split()[2] for s in lines if s.startswith("REMARK SMILES ") and " IDX " not in s]
    mol = Chem.MolFromSmiles(smiles)
    require(Chem.MolToSmiles(mol)==Chem.MolToSmiles(ref), "Meeko SMILES mismatch")
    pairs = [int(x) for s in lines if s.startswith("REMARK SMILES IDX ") for x in s.split()[3:]]
    reverse = dict(zip(pairs[1::2],pairs[::2],strict=True))
    serials = [int(s[6:11]) for s in lines if s.startswith(("ATOM  ","HETATM")) and
               s.split()[-1] not in ("HD","HS","H")]
    order = [reverse[s]-1 for s in serials]
    require(sorted(order)==list(range(31)) and len(serials)==len(reverse)==len(pairs)//2,
            "Incomplete independent mapping")
    matches = ref.GetSubstructMatches(mol,uniquify=False,useChirality=True,maxMatches=129)
    require(0<len(matches)<129,"Unbounded symmetry")
    return [[match[i] for i in order] for match in matches]


def correspondence(plan, maps, ref):
    base = plan["reference"]["poseToReference"]
    require(base in maps and sorted([[base[j] for j in m] for m in plan["permutations"]])==sorted(maps)
            and np.allclose(ref.GetConformer().GetPositions()[base],plan["reference"]["xyz"],
                            atol=.0001,rtol=0),"Inconsistent primary correspondence")


def ring(mol):
    cycle, = [list(t) for t in mol.GetRingInfo().AtomRings() if len(t)==7]
    return cycle


def analyze(result, ref, labels):
    plan = result["review"]
    raw = result["inputs"]["prepared"]
    maps = independent_maps(raw,ref)
    correspondence(plan,maps,ref)
    order = maps[0]
    xyz = ref.GetConformer().GetPositions()
    cycle = ring(ref)
    start = np.array([custom.xyz(line) for line in raw.splitlines()
                      if line.startswith(("ATOM  ","HETATM")) and line.split()[-1] not in ("HD","HS","H")])
    require(all([m.index(i) for i in cycle]==[order.index(i) for i in cycle] for m in maps),
            "Ambiguous ring")
    idx = [order.index(i) for i in cycle]
    def shape(coords):
        return ligand_starts.fitted(coords[idx],xyz[cycle])
    detail = []
    for p,x in zip(result["poses"],result["analysis"]["rows"],strict=True):
        mobile=np.array([a[1] for a in p["atoms"]])
        rms=min(float(np.sqrt(np.mean(np.sum((mobile-xyz[m])**2,axis=1)))) for m in maps)
        probe=Chem.Mol(ref)
        for k,j in enumerate(order):
            probe.GetConformer().SetAtomPosition(j,mobile[k].tolist())
        independent=rdMolAlign.CalcRMS(probe,ref,symmetrizeConjugatedTerminalGroups=False)
        require(p["id"]==x["id"] and max(abs(rms-x["rmsd"]),abs(independent-rms))<1e-6,
                "Independent RMSD failure")
        neighbors=panel.breakdown(result,p,rms)
        detail.append(dict(id=p["id"],rmsd=round(rms,5),score=p["score"],ring=round(shape(mobile),5),
                           **neighbors))
    runs = result["analysis"]["runs"]
    return dict(search=plan["searchSHA256"],input=plan["ligandPDBQTSHA256"],
                startRing=round(shape(start),5),runs=runs,poses=detail,
                rankOne=sum(r.get("leaderRmsd",math.inf)<=2 for r in runs),
                anyRank=sum(r.get("bestRmsd",math.inf)<=2 for r in runs))


def setup():
    panel_setup()
    old = study.restore(panel.pinned(BASE/"shipped/archive.json",ARCHIVE))
    rec,model,job = panel.sample("3MXF",OUT,True)
    require(job and rec["prepared"],"Missing frozen receptor")
    job["size"]=21.5
    labels, cases=states(job)
    rows, queue={},{}
    for tag, source, ref in cases:
        report=study.process(dict(source,action="study_starts",request=1))
        rows[tag]={k:report[k] for k in ("selected","pool","failed","ringAtoms")}
        for seed in report["selected"]:
            case=f"{tag}-{seed}"
            payload=dict(source,embeddingSeed=seed)
            proposed=study.process(payload)
            before=old["review"]
            require(all(proposed[k]==before[k] for k in ("receptorSHA256","vinaSHA256","runs",
                    "center","size","settings","modelSHA256")),"Unmatched conditions")
            raw=custom.prepare_ligand(custom.checked_ligand(study.graph(payload)),seed)
            require(custom.digest(raw)==proposed["ligandPDBQTSHA256"],"Starting shape changed")
            independent=independent_maps(raw,ref)
            correspondence(proposed,independent,ref)
            queue[case]=(payload,proposed,ref)
    require(queue["ccd-1700"][1]["searchSHA256"]==old["review"]["searchSHA256"]
            and len(queue)==6,"Frozen control has changed")
    return old,labels,rows,queue


def main(step):
    require(step in ("plan","search","replay"),"Unknown operation")
    old,labels,pools,queue=setup()
    frozen=dict(pools=pools,searches={k:v[1]["searchSHA256"] for k,v in queue.items()})
    if step=="plan":
        save(OUT/"frozen.json",frozen)
        print("Starting seeds",[(k,v["selected"]) for k,v in pools.items()])
        return
    require(json.loads((OUT/"frozen.json").read_bytes())==frozen,"Changed search plan")
    cases={}
    for key,(payload,plan,ref) in queue.items():
        path=OUT/(key+".json")
        if key=="ccd-1700":
            result=old
        else:
            if step=="search":
                # One reservation per planned input. Never launch an already started search.
                (OUT/(key+".started")).touch(exist_ok=False)
                result=study.process(dict(payload,action="study_dock",confirmed=True,review=plan["review"]))
                save(path,result)
            result=study.restore(path.read_text())
        require(result["review"]["searchSHA256"]==plan["searchSHA256"] and
                result["review"]["reference"]==plan["reference"],"Archive differs from plan")
        cases[key]=analyze(result,ref,labels)
        print(key,cases[key]["rankOne"],cases[key]["anyRank"],len(cases[key]["poses"]),flush=True)
    report = dict(pools=pools,cases=cases)
    target = OUT/("comparison-"+step+".json")
    if step == "replay":
        require(report==json.loads((OUT/"comparison-search.json").read_bytes()),"Search and replay disagree")
        if target.exists():
            require(report==json.loads(target.read_bytes()),"Earlier replay changed")
            return
    save(target,report)


if __name__=="__main__":
    require(sys.flags.isolated,"Use -I")
    main(sys.argv[1])
