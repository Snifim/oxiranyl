"""Uniform harmonic Cα springs. Arbitrary amplitude and phase, no simulation clock."""
import numpy as np
from scipy.linalg import eigh
from scipy.spatial import cKDTree

from .records import data, digest, pdb_models, require
from .poses import abl_rows


def network(job):
    cutoff, amplitude, mode = job.get("cutoff",15), job.get("amplitude",2), job.get("index",1)
    require(8 <= cutoff <= 20 and .1 <= amplitude <= 5 and type(mode) is int and 1 <= mode <= 6,
            "Use an 8–20 Å cutoff, 0.1–5 Å excursion and mode 1–6.")
    pocket = []
    if "text" in job:
        atoms, _, frames = pdb_models(job["text"], ca_only=True)
        require(len(frames)==1, "Choose one protein model for the elastic network.")
        xyz = np.asarray(frames[0])
        source = digest(job["text"])
    else:
        atoms, points = [], []
        for res, row in abl_rows():
            point, = [pt for name,el,pt in row if name=="CA" and el=="C"]
            atoms.append([res+" · CA","C",res])
            points.append(point)
        xyz = np.asarray(points)
        ref = data("docking.json")["results"]["reference"]
        pocket = np.where(cKDTree(ref).query(xyz)[0]<=8)[0].tolist()
        source = digest([data("abl.json"),ref])
    n = len(atoms)
    require(6<=n<=600, "Use 6–600 Cα nodes in a single connected protein network.")
    pairs = cKDTree(xyz).query_pairs(cutoff, output_type="ndarray")
    lap, h = np.zeros((n,n)), np.zeros((3*n,3*n))
    links = []
    for i,j in pairs:
        v = xyz[j]-xyz[i]
        length = np.linalg.norm(v)
        require(length>1., "Overlapping Cα nodes.")
        k = np.outer(v,v)/length**2
        for a,b in ((i,j),(j,i)):
            s = slice(3*a,3*a+3)
            h[s,s] += k
            h[s,3*b:3*b+3] -= k
            lap[a,a] += 1
            lap[a,b] -= 1
        ri,rj = (atoms[t][2].split() for t in (i,j))
        if ri[0]==rj[0] and abs(int(ri[-1])-int(rj[-1]))==1 and length<=4.5:
            links.append([int(i),int(j)])
    w, vectors = eigh(lap)
    require(w[1]>1e-8,"Disconnected network. Check chain selection and cutoff.")
    gnm = np.sqrt((vectors[:,1:]**2) @ (1/w[1:]))
    values, axes = eigh(h,subset_by_index=[0,11])
    require(np.max(np.abs(values[:6]))<1e-7 and values[6]>1e-7,
            "Additional free motions. Check missing residues and spring cutoff.")
    j = 5+mode
    v = axes[:,j]
    residual = float(np.linalg.norm(h@v-values[j]*v))
    require(residual < 1.e-7, "Mode residual too large.")
    delta = v.reshape(n,3)*np.sign(v[np.argmax(np.abs(v))])
    delta *= amplitude/np.linalg.norm(delta,axis=1).max()
    frames = [(xyz+np.sin(p*np.pi/24)*delta).round(6).tolist() for p in range(48)]
    minimum = min(np.min(cKDTree(frame).query(frame,k=2)[0][:,1]) for frame in frames)
    groups = {"All Cα":list(range(n))}
    if pocket:
        groups["Pocket Cα within 8 Å"] = pocket
    return dict(minimumCA=float(minimum), kind="mode", title=f"Cα elastic network · mode {mode}", units="angstrom", atoms=atoms,
                bonds=sorted(links), groups=groups, frames=frames, inputSHA256=source,
                gnm=(gnm/gnm.mean()).round(6).tolist(), spectrum=values.tolist(), residual=residual,
                settings=dict(cutoff=cutoff,amplitude=amplitude,index=mode,springs=len(pairs)),
                basis=f"ANM · {len(pairs)} unit springs ≤ {cutoff:g} Å · imposed peak {amplitude:g} Å. "
                      "GNM relative RMS normalized to mean 1. No solvent, ligand, masses or physical time.")
