"""Short explicit, non-periodic CPU experiments. No automatic system preparation."""
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .records import MAX_SAMPLES, digest, require, residue_groups


def demo(app, unit):
    # Synthetic water trimer in Å. Each molecule donates toward its neighbour.
    top, points = app.Topology(), []
    chain = top.addChain("A")
    for i in range(3):
        residue = top.addResidue("HOH",chain)
        o = top.addAtom("O",app.element.oxygen,residue)
        theta = i*2*math.pi/3
        origin = np.array([math.cos(theta), math.sin(theta), 0])*1.67
        points.append(origin)
        for j in range(2):
            top.addBond(o,top.addAtom("H"+str(j+1),app.element.hydrogen,residue))
            a = theta+math.radians(150-104.52*j)
            points.append(origin+.9572*np.array([math.cos(a),math.sin(a),0]))
    ff = app.ForceField("tip3p.xml")
    system = ff.createSystem(top,nonbondedMethod=app.NoCutoff,rigidWater=True)
    xyz = np.array(points)
    return top, system, xyz*unit.angstrom, {"synthetic":digest(xyz.tolist())}


def prepared(app, job, *, refinement=False):
    prm, xyz = job["topology"], job["coordinates"]
    require(0<len(prm)<=8_000_000 and 0<len(xyz)<=1_000_000 and prm.isascii() and xyz.isascii()
            and prm.startswith("%VERSION") and "%FLAG ATOMIC_NUMBER" in prm,
            "Choose ASCII AMBER prmtop with atomic numbers and matching ASCII inpcrd.")
    lines = xyz.splitlines()
    n = int(lines[1].split()[0])
    require(3<=n<=(8192 if refinement else 2048) and len(lines[1].split())==1 and len(lines)==2+(n+1)//2,
            "Use a coordinates-only AMBER file within the session limit.")
    # Check the declared system size before asking OpenMM to create any topology.
    pointers = prm.split("%FLAG POINTERS")
    require(len(pointers)==2 and int(pointers[1].strip().splitlines()[1][:8])==n,
            "AMBER atom count mismatch.")
    with TemporaryDirectory() as tmp:
        p, c = Path(tmp)/"model.prmtop", Path(tmp)/"model.inpcrd"
        p.write_text(prm)
        c.write_text(xyz)
        a, b = app.AmberPrmtopFile(str(p)), app.AmberInpcrdFile(str(c))
        require(b.velocities is None and b.boxVectors is None and a.topology.getPeriodicBoxVectors() is None,
                "Periodic cells and restarts with velocities are unsupported.")
        require(a.topology.getNumAtoms()==len(b.positions)==n, "Topology and position count mismatch.")
        system = a.createSystem(nonbondedMethod=app.NoCutoff, constraints=None if refinement else app.HBonds, rigidWater=not refinement)
        return a.topology, system, b.positions, {"prmtop":digest(prm),"inpcrd":digest(xyz)}


def run(job):
    require(job.get("confirmed") is True, "Review the system and explicitly confirm each dynamics run.")
    source = job["source"]
    require(source in ("demo","amber"), "Choose the synthetic example or a prepared AMBER pair.")
    steps, stride, seed = job["steps"], job["stride"], job["seed"]
    temp = job["temperature"]
    require(all(type(i) is int for i in (steps,stride,seed,temp)) and 1<=seed<=2147483646
            and 10<=steps<=10000 and 1<=stride<=steps and steps%stride==0 and steps//stride<=1200
            and 50<=temp<=400, "Check seed, temperature and stride. Use ≤1200 evenly spaced intervals.")
    os.environ.pop("OPENMM_PLUGIN_DIR",None)
    import openmm as mm
    from openmm import app, unit
    require(mm.__version__=="8.6.1", "The pinned OpenMM runtime is required.")
    top, system, pos, inputs = demo(app,unit) if source=="demo" else prepared(app,job)
    n = top.getNumAtoms()
    require(n==system.getNumParticles() and n*(1+steps//stride)<=MAX_SAMPLES and steps*n*n<=8e9,
            "System too large. Reduce steps or use a larger output stride.")
    require(not system.usesPeriodicBoundaryConditions() and all(
        not system.isVirtualSite(i) and system.getParticleMass(i)>0*unit.dalton for i in range(n)),
        "Only nonperiodic massive atoms are supported.")
    atoms, ca = [], []
    for a in top.atoms():
        require(a.element is not None, "Unresolved element.")
        res = f"{a.residue.name} {a.residue.index+1}"
        atoms.append([f"{res} · {a.name}",a.element.symbol,res])
        if a.name=="CA" and a.element==app.element.carbon:
            ca.append(a.index)
    bonds = [[a.index,b.index] for a,b in top.bonds()]
    require(any(el=="H" for _,el,_ in atoms) and len(set(a[0] for a in atoms))==n and bonds,
            "Require explicit H, unique atom names and bonded parameters.")
    ids = []
    code = job.get("ligand","").strip()
    if code:
        matches = [r for r in top.residues() if r.name==code]
        require(len(matches)==1, "Ligand code must match exactly one residue.")
        ids = [a.index for a in matches[0].atoms()]
        require(not any((i in ids)!=(j in ids) for i,j in bonds), "Covalent ligand is unsupported.")
    require(not job.get("align") or (len(ca)>=3 and not set(ids).intersection(ca)),
            "Alignment requires three distinct protein Cα atoms.")
    params = dict(source=source, integrator="LangevinMiddle", frictionPerPs=1, stepFs=1,
                  steps=steps, stride=stride, seed=seed, kelvin=temp, threads=1, platform="CPU",
                  openmm=mm.version.full_version, release=mm.__version__, git=mm.version.git_revision, minimizationIterations=100, toleranceKJMolNm=10,
                  forceField="TIP3P" if source=="demo" else "AMBER user parameters",
                  boundary="NoCutoff, nonperiodic", constraints="rigid water and H bonds",
                  systemSHA256=digest(mm.XmlSerializer.serialize(system)))
    integrator = mm.LangevinMiddleIntegrator(temp*unit.kelvin,1/unit.picosecond,.001*unit.picoseconds)
    integrator.setRandomNumberSeed(seed)
    ctx = mm.Context(system,integrator,mm.Platform.getPlatformByName("CPU"),
                     {"Threads":"1","DeterministicForces":"true"})
    initial = np.array(pos.value_in_unit(unit.angstrom))
    require(np.isfinite(initial).all() and np.abs(initial).max()<1.e5,
            "Invalid input coordinates.")
    from scipy.spatial import cKDTree
    require(not cKDTree(initial).query_pairs(.3), "Overlapping input atoms. Verify atom order.")
    require(all(.4<np.linalg.norm(initial[i]-initial[j])<3. for i,j in bonds),
            "Check atom order and initial bond lengths.")
    ctx.setPositions(pos)
    mm.LocalEnergyMinimizer.minimize(ctx,10.,100)
    ctx.setVelocitiesToTemperature(temp*unit.kelvin, seed+1)
    frames, energies, times, kinetic = [], [], [], []
    for step in range(0,steps+1,stride):
        if step:
            integrator.step(stride)
        state = ctx.getState(getPositions=True,getEnergy=True)
        frame = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        pe = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ke = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        require(np.isfinite(frame).all() and math.isfinite(pe+ke), "Unstable system. No result retained.")
        frames.append(frame.round(6).tolist())
        energies.append(pe)
        kinetic.append(ke)
        times.append(round(state.getTime().value_in_unit(unit.picosecond),9))
    r = dict(kind="md",title="Synthetic water trimer" if source=="demo" else "Prepared AMBER system",
             atoms=atoms, bonds=bonds, frames=frames, units="angstrom", energy=energies,
             kinetic=kinetic, timePs=times, groups=residue_groups(atoms,ids), inputs=inputs, settings=params,
             basis="OpenMM CPU · isolated vacuum system · starts after limited minimization. "
                   "Exploratory, no equilibration or binding free energy.")
    if ids:
        r["ligand"] = ids
    if job.get("align"):
        r["fit"] = ca
    return r
