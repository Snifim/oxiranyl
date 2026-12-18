"""Offline synthetic source generator. No structure downloads, only run with approval."""
from pathlib import Path
import json
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

def generate():
    m = Chem.MolFromSequence("GCG")
    m.GetAtomWithIdx(0).SetFormalCharge(1)
    m.GetAtomWithIdx(m.GetNumAtoms()-1).SetFormalCharge(-1)
    Chem.SanitizeMol(m)
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=8641, enforceChirality=True) != 0:
        raise ValueError("embedding failed")
    atoms = []
    for a in m.GetAtoms():
        h = a.GetSymbol() == "H"
        parent = a.GetNeighbors()[0] if h else a
        res = parent.GetPDBResidueInfo()
        name = res.GetName().strip()
        if h:
            name = "H"+str(a.GetIdx()) if name != "SG" else "HG"
        atoms.append([res.GetResidueNumber(),res.GetResidueName(),name,a.GetSymbol(),
                      a.GetFormalCharge(),str(a.GetChiralTag())])
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())]
             for b in m.GetBonds()]
    xyz = m.GetConformer().GetPositions()
    sg, cb = [next(i for i,a in enumerate(atoms) if a[2]==name) for name in ("SG","CB")]
    x = xyz[cb]-xyz[sg]
    x /= np.linalg.norm(x)
    z = np.cross(x,xyz[1]-xyz[sg])
    z /= np.linalg.norm(z)
    xyz = (xyz-xyz[sg])@np.array([x,np.cross(z,x),z]).T
    return dict(source="RDKit "+rdBase.rdkitVersion,seed=8641,sequence="GCG",
                atoms=atoms,bonds=bonds,xyz_A=xyz.round(7).tolist())

if __name__ == "__main__":
    dest = Path(__file__).resolve().parents[1]/"chemflow/dynamics/gcg.json"
    model = generate()
    with dest.open("x") as f:
        json.dump(model,f,separators=(",",":"))
        f.write("\n")
