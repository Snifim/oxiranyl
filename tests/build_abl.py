"""Explicit offline preparation for the pinned 1IEP example. Requires scientific approval.
Run from the repo root using the bundled RDKit/gemmi and an isolated AmberTools 24.8.
Inputs are the pinned 1iep.cif.gz and protonated tutorial 1iep_ligand.sdf.
"""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import gemmi
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def prepare(cif, sdf, dest):
    manifest = json.loads(Path("chemflow/public-inputs.json").read_text())
    for file, name in [(cif, "1iep.cif.gz"), (sdf, "1iep_ligand.sdf")]:
        check(sha(file) == manifest[name]["sha256"], "Unexpected 1IEP input")
    saved = json.loads(Path("native/data/docking.json").read_text())["results"]
    chain = gemmi.read_structure(str(cif))[0]["A"]
    protein = [r for r in chain if r.het_flag == "A"]
    check([r.seqid.num for r in protein] == list(range(225,499)), "Unexpected chain A")
    check(all(a.altloc == "\0" and a.occ == 1 for r in protein for a in r), "Alternate or partial atom")
    sti, = [r for r in chain if r.name == "STI"]
    check(sti.seqid.num == 201 and len(sti)==37, "Incorrect ligand")
    ligand = Chem.MolFromMolFile(str(sdf),removeHs=False)
    check(rdMolDescriptors.CalcMolFormula(ligand)=="C29H32N7O+" and Chem.GetFormalCharge(ligand)==1,
          "Expected tutorial monocation")
    heavy = Chem.RemoveHs(ligand)
    check(Chem.MolToSmiles(heavy)=="Cc1ccc(NC(=O)c2ccc(CN3CC[NH+](C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
          "Imatinib graph or protonation changed")
    ref = saved["reference"]
    idx = []
    names = []
    for sym, pt in zip(saved["atoms"],ref,strict=True):
        i, = [a.GetIdx() for a in heavy.GetAtoms() if a.GetSymbol()==sym and
              math.dist(heavy.GetConformer().GetAtomPosition(a.GetIdx()),pt)<.01]
        atom, = [a for a in sti if a.element.name==sym and math.dist(a.pos.tolist(),pt)<.01]
        idx.append(i)
        names.append(atom.name)
    check(len(set(idx))==len(set(names))==len(idx)==37,"Non-bijective STI map")
    mol = Chem.RenumberAtoms(heavy,idx)
    check({tuple(sorted(b[:2])) for b in saved["bonds"]} ==
          {tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds()},
          "Ligand connectivity mismatch")
    full = Chem.AddHs(mol,addCoords=True)
    check(full.GetNumAtoms()==69, "Hydrogen count")
    # Preserve the explicit single/double bond graph through GAFF atom typing.
    kek = Chem.Mol(full)
    Chem.Kekulize(kek,clearAromaticFlags=True)
    Chem.MolToMolFile(kek,str(dest/"sti.mol"))
    lines=[]
    for res in protein:
        aa = "HIE" if res.name=="HIS" else res.name
        for a in res:
            serial=len(lines)+1
            x,y,z=a.pos.tolist()
            lines.append(f"ATOM  {serial:5d} {(' '+a.name):4s} {aa} A{res.seqid.num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {a.element.name:>2s}")
    check(len(lines)==2229, "Unexpected protein atom inventory")
    (dest/"chain.pdb").write_text("\n".join(lines)+"\nTER\nEND\n")
    def run(*args):
        with (dest/(args[0]+".log")).open("w") as f:
            subprocess.run(args,check=True,cwd=dest,stdout=f,stderr=subprocess.STDOUT)
    run("antechamber","-i","sti.mol","-fi","mdl","-o","sti.mol2","-fo","mol2",
        "-at","gaff2","-c","bcc","-nc","1","-rn","STI","-s","2","-pf","y")
    run("parmchk2","-i","sti.mol2","-f","mol2","-o","sti.frcmod","-s","gaff2")
    check("ATTN" not in (dest/"sti.frcmod").read_text(), "Unassigned parameter")
    # Verify atom order before setting the terminal residue labels.
    text=(dest/"sti.mol2").read_text()
    pre,rest=text.split("@<TRIPOS>ATOM\n")
    body,post=rest.split("@<TRIPOS>BOND\n")
    rows=body.strip().splitlines()
    check(len(rows)==69, "Atom loss during GAFF typing")
    charges=[]
    clean=[]
    for i,(a,line) in enumerate(zip(full.GetAtoms(),rows,strict=True)):
        cols=line.split()
        check(int(cols[0])==i+1 and cols[1][0]==a.GetSymbol() and
              math.dist([float(v) for v in cols[2:5]],full.GetConformer().GetAtomPosition(i))<.001,
              "Atom order changed during GAFF typing")
        cols[1]=a.GetSymbol()+str(i+1)
        charges.append(float(cols[8]))
        clean.append(" ".join(cols))
    # AM1 charge export is decimal-limited. Normalize only the verified +1 state,
    # using the equal-offset convention. Record the unmodified total as evidence.
    sqm=(dest/"sqm.out").read_text()
    check("geometry converged" in sqm and "Total Mulliken Charge =       1.000" in sqm
          and abs(sum(charges)-1)<.0011, "Ligand charge mismatch")
    offset=(1-sum(charges))/len(charges)
    for i,line in enumerate(clean):
        cols=line.split()
        cols[8]=f"{charges[i]+offset:.10f}"
        clean[i]=" ".join(cols)
    print("AM1-BCC original charge and per-atom offset",sum(charges),offset)
    check(abs(sum(float(line.split()[8]) for line in clean)-1)<1e-7, "Charge precision")
    (dest/"named.mol2").write_text(pre+"@<TRIPOS>ATOM\n"+"\n".join(clean)+"\n@<TRIPOS>BOND\n"+post)
    (dest/"make.in").write_text("""source leaprc.protein.ff14SB
source leaprc.gaff2
loadamberparams sti.frcmod
lig = loadmol2 named.mol2
rec = loadpdb chain.pdb
complex = combine {rec lig}
check complex
saveamberparm complex full.prmtop full.inpcrd
quit
""")
    run("tleap","-f","make.in")
    return full, names, saved, protein



def package(full, names, saved, protein, dest):
    import base64
    import zlib
    from chemflow.dynamics.complexes import attach
    # Neutralize LEaP's clock header, retain the original unmodified files in the build record.
    top=(dest/"full.prmtop").read_text()
    top=top.split("DATE =",1)[0]+"DATE = 01/01/00  00:00:00                  \n"+top.split("\n",1)[1]
    crd=(dest/"full.inpcrd").read_text()
    doc,(system,info)=attach(dict(topology=top,coordinates=crd,ligand="STI",
                                  source="1IEP",reviewed=True,confirmed=True))
    graph=doc['topology']
    n=graph['split']
    atoms=graph['atoms']
    check(n==4411 and len(atoms)==4480 and abs(sum(info['partialCharges_e'][n:])-1)<1e-6
          and abs(sum(info['partialCharges_e'])+8)<1e-5, "Unexpected AMBER model")
    remaining={(r.seqid.num,r.name,a.name,a.element.name):a.pos.tolist() for r in protein for a in r}
    check(len(remaining)==2229, "Duplicate atom")
    for i,a in enumerate(atoms[:n]):
        if a['element']=='H': continue
        _,k,name=a['id'].split(':')
        if i==n-1:
            check((k,name,a['element'])==('274','OXT','O'), "Missing modeled OXT")
            continue
        check(math.dist(remaining.pop((int(k)+224,a['residue'],name,a['element'])),doc['xyz'][i])<.0001,
              "Deposited coordinate moved")
    check(not remaining, "Protein heavy atom loss")
    orders=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),int(b.GetBondTypeAsDouble())] for b in full.GetBonds()]
    check({tuple(sorted([i-n,j-n])) for i,j,_ in graph['bonds'] if i>=n and j>=n}==
          {tuple(sorted([i,j])) for i,j,_ in orders}, "Ligand bond map")
    for i,a in enumerate(atoms[n:]):
        check(a['id'].split(':')[-1]==full.GetAtomWithIdx(i).GetSymbol()+str(i+1)
              and math.dist(doc['xyz'][i+n],full.GetConformer().GetAtomPosition(i))<.001,
              "AMBER ligand atom mismatch")
    # Nitrogen candidates limited to neutral pyridine-like ring N and tertiary aliphatic amine.
    accept=[i for i,a in enumerate(full.GetAtoms()) if a.GetSymbol()=="N" and a.GetFormalCharge()==0
            and (a.GetIsAromatic() or a.GetHybridization()==Chem.HybridizationType.SP3)
            and all(b.GetSymbol()!="H" for b in a.GetNeighbors())]
    check(34 in accept and 16 not in accept,"Ligand nitrogen typing")
    poses=[]
    heavy=Chem.RemoveHs(full)
    for ir,run in enumerate(saved['runs']):
        for ip,pose in enumerate(run['poses']):
            for i,point in enumerate(pose['xyz']):
                heavy.GetConformer().SetAtomPosition(i,point)
            with_h=Chem.AddHs(heavy,addCoords=True)
            check(orders==[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),int(b.GetBondTypeAsDouble())]
                           for b in with_h.GetBonds()],"Changed ligand topology")
            coords=with_h.GetConformer().GetPositions()
            check(np.array_equal(coords[:37],pose['xyz']),"Changed heavy coordinates")
            poses.append(dict(run=ir+1,rank=ip+1,score=pose['score'],xyz=coords.round(7).tolist()))
    def pack(text):
        return base64.b64encode(zlib.compress(text.encode("ascii"),9)).decode()
    payload=dict(topology=pack(top),coordinates=pack(crd),orders=orders,nitrogen=accept,ccdNames=names,
                 poses=poses,reference=saved['reference'],rdkit=rdBase.rdkitVersion,
                 archive=json.loads(Path("native/data/labels.json").read_text())["1iep"]["archive"],
                 receptor=json.loads(Path("native/data/abl.json").read_text())["sha256"],
                 frcmod=(dest/"sti.frcmod").read_text(),ambertools="24.8",
                 ligandSHA=json.loads(Path("chemflow/public-inputs.json").read_text())["1iep_ligand.sdf"]["sha256"])
    target=dest/'abl16.json'
    target.write_text(json.dumps(payload,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
    print("Package",target.name,sha(target),"N acceptors",accept,"poses",len(poses))

if __name__=="__main__":
    cif,sdf,out=map(Path,sys.argv[1:])
    out.mkdir()
    package(*prepare(cif,sdf,out),out)
