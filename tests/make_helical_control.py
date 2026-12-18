"""Regenerate the synthetic helical receptor with the approved bundled RDKit."""
from pathlib import Path
import json
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms as trans


def helix():
    seq = "AASAAAGAAAASAASAAAAGASAA"
    mol = Chem.MolFromSequence(seq)
    mol.GetAtomWithIdx(0).SetFormalCharge(1)
    mol.GetAtomWithIdx(mol.GetNumAtoms()-1).SetFormalCharge(-1)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    options = AllChem.ETKDGv3()
    options.randomSeed = 8641
    options.useRandomCoords = True
    options.maxIterations = 10
    if AllChem.EmbedMolecule(mol, options) != 0:
        raise ValueError("Could not generate synthetic helix")
    atoms, ids = [], {}
    for a in mol.GetAtoms():
        h = a.GetSymbol()=="H"
        parent = a.GetNeighbors()[0] if h else a
        r = parent.GetPDBResidueInfo()
        name = "H"+str(a.GetIdx()) if h else r.GetName().strip()
        ids[r.GetResidueNumber(), name] = a.GetIdx()
        atoms.append([r.GetResidueNumber(),r.GetResidueName(),name,a.GetSymbol(),a.GetFormalCharge(),str(a.GetChiralTag())])
    conf = mol.GetConformer()
    for i in range(1,len(seq)+1):
        n, ca, c = [ids[i,s] for s in ("N","CA","C")]
        if i>1:
            trans.SetDihedralDeg(conf,ids[i-1,"CA"],ids[i-1,"C"],n,ca,180.)
            trans.SetDihedralDeg(conf,ids[i-1,"C"],n,ca,c,-57.)
        if i<len(seq):
            trans.SetDihedralDeg(conf,n,ca,c,ids[i+1,"N"],-47.)
    if AllChem.MMFFOptimizeMolecule(mol,maxIters=3000) != 0:
        raise ValueError("Synthetic preparation failed")
    x=conf.GetPositions()
    ax=np.linalg.svd(x-x.mean(0),full_matrices=False)[2].T
    ax[:,2]=np.cross(ax[:,0],ax[:,1])
    x=(x-x.mean(0))@ax
    bonds=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),int(b.GetBondTypeAsDouble())] for b in mol.GetBonds()]
    return dict(source="RDKit "+rdBase.rdkitVersion,seed=8641,sequence=seq,atoms=atoms,bonds=bonds,xyz_A=x.round(7).tolist())


if __name__=="__main__":
    result=helix()
    with (Path(__file__).resolve().parents[1]/"chemflow/dynamics/helix.json").open("x") as f:
        json.dump(result,f,separators=(",",":"))
        f.write("\n")
