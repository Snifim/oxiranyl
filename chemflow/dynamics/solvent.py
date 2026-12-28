"""Periodic explicit water for pinned examples and reviewed docking complexes."""
import os
import random

import numpy as np

from . import abl
from .records import digest, require


def cpu_threads(plan):
    # Plans made before CPU selection always used a four-thread context.
    threads = plan.get("threads", 4)
    require(type(threads) is int and threads in (2, 4), "Select Quiet or Standard CPU mode.")
    return threads


def solute(plan):
    from .refinement import build, fixture
    if plan["model"] == "helix":
        doc = fixture("helix")
        system, _ = build(doc)
    else:
        require(plan["model"] == "1IEP", "Unsupported solute.")
        doc, (system, _) = abl.open_abl(dict(confirmed=True, run=plan["run"], rank=plan["rank"]))
    return doc, system


def nonbonded(system):
    import openmm as mm
    force, = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    return force


def repartition(system, elements, links, target=3.0):
    """Transfer mass only along verified solute X-H bonds. Rigid water is unchanged."""
    from openmm import unit
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(elements))]
    total = sum(masses)
    hydrogens = {i for i, e in enumerate(elements) if e == "H"}
    seen = set()
    for a, b in links:
        h, heavy = (a,b) if a in hydrogens else (b,a)
        require(h in hydrogens and h not in seen and heavy not in hydrogens and
                0.95 < masses[h] < 1.1, "Ambiguous hydrogen mass or connectivity.")
        seen.add(h)
        masses[heavy] -= target - masses[h]
        masses[h] = target
    require(seen == hydrogens and bool(seen) and min(masses) > 0 and
            abs(sum(masses)-total) < 1e-6, "Invalid hydrogen mass transfer.")
    for i, mass in enumerate(masses):
        system.setParticleMass(i, mass * unit.dalton)


def topology(doc):
    from openmm import app
    top = app.Topology()
    particles, residues, chains = [], {}, {}
    for atom in doc["topology"]["atoms"]:
        chain, index, name = atom["id"].split(":")
        if chain not in chains:
            chains[chain] = top.addChain(chain)
        if (chain, index) not in residues:
            residues[chain, index] = top.addResidue(atom["residue"], chains[chain], index)
        particles.append(top.addAtom(name, app.element.get_by_symbol(atom["element"]),
                                     residues[chain, index]))
    for i, j, _ in doc["topology"]["bonds"]:
        top.addBond(particles[i], particles[j])
    return top


def prepare(plan, custom=None):
    """Preserve solute particle order and force terms. Append only rigid TIP3P and ions."""
    os.environ.pop("OPENMM_PLUGIN_DIR", None)
    import openmm as mm
    from openmm import app, unit
    from scipy.spatial.distance import pdist
    require(mm.__version__ == "8.6.1", "Use the pinned OpenMM runtime.")
    require((custom is not None) == (plan["model"] == "docking"), "Missing reviewed complex.")
    doc, system = custom[:2] if custom else solute(plan)
    top = topology(doc)
    n = top.getNumAtoms()
    xyz = np.asarray(doc["xyz"]) * .1
    # Keep at least 1.2 nm between solute images in any initial orientation.
    side = max(3., np.ceil((pdist(xyz).max() + 1.2)*10)/10)
    require(not custom or side <= 10., "Use a smaller receptor. Custom CPU solvent box exceeds 10 nm.")
    nb = nonbonded(system)
    require(n == system.getNumParticles() and system.getNumConstraints() == 0
            and nb.getNumParticles() == n, "Unexpected solute inventory.")

    class Placement:
        # Modeller queries the original LJ radii, then the total charge after
        # adding neutral waters. Neither query requires retyping the solute.
        def createSystem(self, t, **kwargs):
            require(all(r.name == "HOH" for r in t.residues() if r.index >= top.getNumResidues()),
                    "Unexpected residue during solvent placement.")
            return system

    model = app.Modeller(top, xyz*unit.nanometer)
    old = random.getstate()
    try:
        random.seed(170017)
        model.addSolvent(Placement(), model="tip3p", boxSize=mm.Vec3(side, side, side)*unit.nanometer,
                         neutralize=True, ionicStrength=plan["salt"]*unit.millimolar)
    finally:
        random.setstate(old)
    positions = np.array(model.positions.value_in_unit(unit.nanometer))
    require(np.array_equal(positions[:n], xyz), "Solute moved during placement.")
    model.delete(list(model.topology.residues())[:top.getNumResidues()])
    require(np.array_equal(positions[n:], model.positions.value_in_unit(unit.nanometer)),
            "Solvent order changed.")
    water = app.ForceField("amber14/tip3p.xml").createSystem(
        model.topology, constraints=app.HBonds, rigidWater=True, removeCMMotion=False)
    params = nonbonded(water)
    waters = sum(r.name == "HOH" for r in model.topology.residues())
    sodium = sum(a.element.symbol == "Na" for a in model.topology.atoms())
    chloride = sum(a.element.symbol == "Cl" for a in model.topology.atoms())
    require(waters > 0 and water.getNumParticles() == 3*waters+sodium+chloride
            and water.getNumConstraints() == params.getNumExceptions() == 3*waters,
            "Unexpected solvent constraints or exclusions.")
    for f in water.getForces():
        require(isinstance(f, mm.NonbondedForce)
                or isinstance(f, mm.HarmonicBondForce) and f.getNumBonds() == 0
                or isinstance(f, mm.HarmonicAngleForce) and f.getNumAngles() == 0
                or isinstance(f, mm.PeriodicTorsionForce) and f.getNumTorsions() == 0,
                "Unsupported solvent force.")
    for i in range(water.getNumParticles()):
        system.addParticle(water.getParticleMass(i))
        nb.addParticle(*params.getParticleParameters(i))
    for i in range(params.getNumExceptions()):
        a, b, *p = params.getExceptionParameters(i)
        nb.addException(n+a, n+b, *p)
    for i in range(water.getNumConstraints()):
        a, b, length = water.getConstraintParameters(i)
        system.addConstraint(n+a, n+b, length)
    # Constrain solute X-H at the force field's equilibrium distance.
    elements = [a["element"] for a in doc["topology"]["atoms"]]
    bonds, = [f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce)]
    links = []
    for i in range(bonds.getNumBonds()):
        a, b, length, _ = bonds.getBondParameters(i)
        if "H" in (elements[a], elements[b]):
            system.addConstraint(a, b, length)
            links.append((a,b))
    if plan.get("timestepFs") == 4:
        require(plan.get("hmr") is True, "Experimental mass change requires review.")
        repartition(system, elements, links)
    require(system.getNumConstraints() == 3*waters+elements.count("H"),
            "Unmatched hydrogen constraint.")
    total = system.getNumParticles()
    charge = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                 for i in range(total))
    require(total == len(positions) and abs(charge) < 1e-4, "Solvated box is not neutral.")
    system.setDefaultPeriodicBoxVectors(*(np.eye(3)*side))
    nb.setNonbondedMethod(mm.NonbondedForce.PME)
    nb.setCutoffDistance(1.*unit.nanometer)
    nb.setEwaldErrorTolerance(.0005)
    nb.setUseDispersionCorrection(True)
    if not any(isinstance(f, mm.CMMotionRemover) for f in system.getForces()):
        system.addForce(mm.CMMotionRemover())
    # The same periodic system is reused for all legs with frequency zero in NVT.
    system.addForce(mm.MonteCarloBarostat(1*unit.bar, 298*unit.kelvin, 0))
    if plan.get("fullTrajectory"):
        doc["_periodic"] = dict(atoms=[dict(index=a.index+n, name=a.name, element=a.element.symbol,
            residue=a.residue.name, residueIndex=a.residue.index, chain=a.residue.chain.index)
            for a in model.topology.atoms()],
            bonds=[[a.index+n,b.index+n] for a,b in model.topology.bonds()])
    doc["_solvent"] = [(a.index+n,a.element.symbol) for a in model.topology.atoms()
                       if a.element.symbol in ("O","Na","Cl")]
    info = dict(solute=n, particles=total, water=waters, sodium=sodium, chloride=chloride,
                field="ff14SB" if plan["model"] == "helix" else "ff14SB + GAFF2 / AM1-BCC",
                waterModel="TIP3P", method="PME", cutoffNm=1., tolerance=.0005, boxNm=side,
                charge=charge, placementSeed=170017, system=digest(mm.XmlSerializer.serialize(system)),
                soluteSHA=doc["revision"], positionsSHA=digest(positions.tolist()),
                openmm=mm.version.full_version, platform="CPU", threads=cpu_threads(plan))
    return doc, system, positions, info
