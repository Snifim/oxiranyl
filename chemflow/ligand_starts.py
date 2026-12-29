"""Deterministic, receptor-blind choice of starting conformers for the current ligand."""
import math

from . import custom
from .contracts import check


def fitted(a, b):
    """Proper rotation only, in the supplied atom order. No reflection or symmetry relabeling."""
    import numpy as np
    x, y = a - a.mean(axis=0), b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return float(np.sqrt(np.mean(np.sum((x @ u @ vt - y)**2, axis=1))))


def choose(valid):
    check(1700 in valid and len(valid)>=3, "Need the default start and two other converged conformers.")
    first = 1700
    low = min((s for s in valid if s != first), key=lambda s:(valid[s][0],s))
    def separation(s):
        return min(fitted(valid[s][1],valid[t][1]) for t in (first, low))
    different = min((s for s in valid if s not in (first,low)),key=lambda s:(-separation(s),s))
    return first, low, different


def survey(mol):
    from rdkit.Chem import AllChem
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()]
    check(len(idx)>=3, "Ring survey requires a ligand with a ring. Use the default or a manual seed.")
    valid, failed = {}, []
    for seed in range(1700,1716):
        try:
            ligand = custom.starting_geometry(mol,seed)
            props = AllChem.MMFFGetMoleculeProperties(ligand, mmffVariant="MMFF94")
            check(props is not None,"MMFF94 parameters unavailable.")
            field = AllChem.MMFFGetMoleculeForceField(ligand,props)
            energy = float(field.CalcEnergy())
            check(math.isfinite(energy),"Nonfinite conformer energy.")
            valid[seed] = energy, ligand.GetConformer().GetPositions()[idx]
        except (ValueError, RuntimeError) as exc:
            failed.append(dict(seed=seed,reason=str(exc)[:160]))
    selected = choose(valid)
    best = min(energy for energy, _ in valid.values())
    pool = []
    for seed,(e,xyz) in valid.items():
        delta = min(fitted(xyz,valid[s][1]) for s in selected[:2] if s != seed)
        pool.append(dict(seed=seed, energy=round(e,6), relative=round(e-best,5),
                         fromDefault=round(fitted(xyz,valid[1700][1]),6),
                         separation=round(delta,6)))
    return dict(pool=pool, failed=failed, selected=list(selected), ringAtoms=len(idx))
