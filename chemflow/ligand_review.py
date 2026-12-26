"""Opt-in isolated-ligand MMFF94 analysis. Fixed atom IDs, no receptor or file writes."""
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Lipinski, rdMolTransforms as transform

from .dynamics.records import require


def imatinib():
    return json.loads(Path(__file__).with_name("imatinib-graph.json").read_text())


def input_pose(job):
    index = job["index"]
    require(type(index) is int and index >= 0, "Select a pose.")
    if job.get("saved") is not None:
        from .mac_study import restore
        from .dynamics.dock_prepare import pose_ligand
        r = restore(json.dumps(job["saved"], allow_nan=False))
        require(index < len(r["poses"]), "Pose unavailable.")
        pose, review = r["poses"][index], r["review"]
        m, _ = pose_ligand(review, pose)
        ref = (review.get("reference") or {}).get("xyz")
        key = f'{r["archiveSHA256"]}/{index}'
        names = [f"{a.GetSymbol()}{a.GetIdx()+1}" for a in m.GetAtoms() if a.GetAtomicNum()>1]
        source = dict(archive=r["archiveSHA256"], run=pose["run"], rank=pose["rank"], ligand=review["ligandSHA256"])
    else:
        meta = imatinib()
        file = Path(__file__).parent/"dynamics/data/docking.json"
        if not file.exists():
            file = Path(__file__).parents[1]/"native/data/docking.json"
        raw = file.read_bytes()
        require(hashlib.sha256(raw).hexdigest()==meta["archive"], "Imatinib source changed.")
        d = json.loads(raw)["results"]
        run = job["trial"]
        require(type(run) is int and 0<=run<len(d["runs"]) and index<len(d["runs"][run]["poses"]),
                "Invalid run or pose.")
        pose = d["runs"][run]["poses"][index]
        mapping = meta["graphToPose"]
        m = Chem.RenumberAtoms(Chem.MolFromSmiles(meta["smiles"]), [mapping.index(i) for i in range(len(mapping))])
        require([a.GetSymbol() for a in m.GetAtoms()]==d["atoms"]==meta["atoms"]
                and all(m.GetBondBetweenAtoms(i,j).GetBondTypeAsDouble()==v for i,j,v,*_ in meta["bonds"]),
                "Ligand graph changed.")
        m.AddConformer(conformer(pose["xyz"]))
        m = Chem.AddHs(m, addCoords=True)
        ref, names = d["reference"], meta["names"]
        key = f"1iep/{run}/{index}"
        source = dict(archive=meta["archive"], run=run+1, rank=index+1, ligand=meta["sourceSHA"])
    require(job["key"] == key, "Selection changed.")
    return m, names, ref, source


def conformer(x):
    conf = Chem.Conformer(len(x))
    for i, p in enumerate(x):
        require(len(p)==3 and all(math.isfinite(v) for v in p), "Invalid coordinates.")
        conf.SetAtomPosition(i,p)
    return conf


def field(m):
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    require(props is not None, "Incomplete MMFF94 coverage.")
    ff = AllChem.MMFFGetMoleculeForceField(m, props, nonBondedThresh=100.)
    require(ff is not None, "Force field unavailable.")
    return props, ff


def angle(conf, path):
    a = transform.GetDihedralDeg(conf,*path)
    require(math.isfinite(a), "Undefined torsion plane.")
    return a


def term(m, props, path):
    """Sum MMFF proper torsion terms sharing one central bond, including H."""
    _, i, j, _ = path
    total = 0.
    for a in m.GetAtomWithIdx(i).GetNeighbors():
        for b in m.GetAtomWithIdx(j).GetNeighbors():
            q = (a.GetIdx(),i,j,b.GetIdx())
            if len(set(q)) != 4:
                continue
            params = props.GetMMFFTorsionParams(m,*q)
            if params is None:
                return None
            rad = math.radians(angle(m.GetConformer(),q))
            total += .5*sum(v*(1-(-1)**k*math.cos(k*rad)) for k,v in enumerate(params[1:],1))
    return total


def axes(m, n):
    for i,j in m.GetSubstructMatches(Lipinski.RotatableBondSmarts):
        def outer(k, other):
            return sorted(a.GetIdx() for a in m.GetAtomWithIdx(k).GetNeighbors()
                          if a.GetIdx()<n and a.GetIdx()!=other)
        a,b = outer(i,j),outer(j,i)
        if a and b and m.GetBondBetweenAtoms(i,j).GetBondTypeAsDouble()==1:
            yield [a[0],i,j,b[0]]


def scan(m, path):
    rows = []
    for target in range(-180,180,15):
        work = Chem.Mol(m)
        conf = work.GetConformer()
        transform.SetDihedralDeg(conf,*path,float(target))
        _, ff = field(work)
        ff.MMFFAddTorsionConstraint(*path,False,target-.05,target+.05,100.)
        ff.Initialize()
        converged = ff.Minimize(maxIts=1200)==0
        actual = angle(conf,path)
        ok = converged and abs((actual-target+180)%360-180)<.5
        # Evaluate the physical terms without the restraint.
        energy = field(work)[1].CalcEnergy() if ok else None
        if energy is not None and not math.isfinite(energy):
            energy = None
        rows.append(dict(target=target, actual=actual, energy=energy))
    good = [r["energy"] for r in rows if r["energy"] is not None]
    if good:
        for r in rows:
            if r["energy"] is not None:
                r["relative"] = r["energy"]-min(good)
    return rows


def review(job):
    require(job.get("confirmed") is True, "Confirm the local ligand calculation.")
    m, names, reference, source = input_pose(job)
    n = len(names)
    require(1<n<=80 and all((a.GetAtomicNum()!=1)==(a.GetIdx()<n) for a in m.GetAtoms()),
            "Unsupported hydrogen mapping.")
    initial = m.GetConformer().GetPositions().copy()
    props, ff = field(m)
    for i in range(n):
        ff.AddFixedPoint(i)
    ff.Initialize()
    require(ff.Minimize(maxIts=1000)==0 and (initial[:n]==m.GetConformer().GetPositions()[:n]).all(),
            "Hydrogen relaxation failed.")
    docked = field(m)[1].CalcEnergy()
    relaxed = Chem.Mol(m)
    _, free = field(relaxed)
    require(free.Minimize(maxIts=3000)==0, "Ligand minimization did not converge.")
    final = free.CalcEnergy()
    require(math.isfinite(docked+final) and docked >= final-1e-5, "Review minimization.")
    if reference is not None:
        require(len(reference)==n, "Incomplete reference.")
        ref = conformer(reference)
    rotors = []
    for path in axes(m,n):
        a = angle(m.GetConformer(),path)
        r = angle(ref,path) if reference is not None else None
        first, last = term(m,props,path), term(relaxed,props,path)
        rotors.append(dict(path=path, name="–".join(names[i] for i in path),
            docked=a, reference=r, delta=(a-r+180)%360-180 if r is not None else None,
            relaxed=angle(relaxed.GetConformer(),path), torsion=first,
            difference=first-last if first is not None and last is not None else None))
    selected = job.get("scan")
    curve = []
    if selected is not None:
        require(type(selected) is int and 0<=selected<len(rotors), "Invalid torsion.")
        curve = scan(m,rotors[selected]["path"])
    return dict(key=job["key"],source=source,rdkit=rdBase.rdkitVersion,atoms=names, charge=Chem.GetFormalCharge(m),
                method="MMFF94 kcal/mol. Fixed heavy pose with relaxed H minus released local minimum. "
                       "Torsion differences sum proper terms per central bond only. Degrees. Fixed mapping. "
                       "Constrained scans omit the restraint energy. No solvent, receptor or affinity.",
                energy=docked,minimum=final,strain=docked-final,rotors=rotors,selected=selected,curve=curve,
                hydrogens=[[a.GetNeighbors()[0].GetIdx(),list(m.GetConformer().GetAtomPosition(a.GetIdx()))]
                           for a in m.GetAtoms() if a.GetAtomicNum()==1])
