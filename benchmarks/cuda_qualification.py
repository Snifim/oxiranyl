"""Opt-in synthetic OpenMM execution check. No study input or external checkpoint."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import statistics
import time


def accept(energy_per_particle, relative_force, restart_delta):
    errors = (energy_per_particle, relative_force, restart_delta)
    return all(math.isfinite(x) and 0 <= x <= limit
               for x, limit in zip(errors, (.01,.01,1e-5), strict=True))


def probe(index=0):
    import numpy as np
    import openmm as mm
    from openmm import unit
    if mm.__version__ != "8.6.1" or type(index) is not int or not 0 <= index <= 31:
        raise ValueError("Use OpenMM 8.6.1 and a valid device index.")
    platforms={mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())}
    report = dict(schema="oxiranyl-synthetic-device/1", system=platform.system(),
                  arch=platform.machine(), version=mm.version.full_version,
                  worker=sha256(Path(__file__).read_bytes()).hexdigest(), runs=[],
                  scope="Synthetic only. No authorization for study execution.", status="Unavailable")
    # A small lattice with charged particles, van der Waals terms and harmonic bonds.
    system=mm.System()
    bonds=mm.HarmonicBondForce()
    pairs=mm.NonbondedForce()
    xyz=[(.34*i,.34*j,.34*k) for i in range(6) for j in range(6) for k in range(6)]
    for i in range(len(xyz)):
        system.addParticle(16.)
        pairs.addParticle(.05*(-1)**i,.30,.4)
        if i%6:
            bonds.addBond(i-1,i,.33,950.)
    system.addForce(bonds)
    system.addForce(pairs)
    report["protocol"]=sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()
    report["particles"]=len(xyz)
    report["dtFs"]=1
    report["stepsPerWindow"]=20
    for name,props in (("CPU",{"Threads":"1"}),("CUDA",{"DeviceIndex":str(index),"Precision":"mixed"})):
        if name not in platforms:
            report["missing"]=name
            return report
        device=mm.Platform.getPlatformByName(name)
        integrator=mm.VerletIntegrator(.001)
        context=mm.Context(system,integrator,device,props)
        actual={k:device.getPropertyValue(context,k) for k in device.getPropertyNames()
                if k in ("DeviceIndex","DeviceName","Precision","Threads")}
        if context.getPlatform().getName()!=name or any(actual.get(k)!=v for k,v in props.items()):
            raise ValueError("OpenMM device properties differ from request.")
        context.setPositions(xyz)
        context.setVelocities(np.zeros((len(xyz),3)))
        initial=context.getState(getEnergy=True,getForces=True)
        energy=initial.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        force=initial.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        if not (np.isfinite(force).all() and math.isfinite(energy) and np.linalg.norm(force)>0):
            raise ValueError("Invalid baseline energy or forces.")
        if name=="CPU":
            reference=energy,force.copy()
        delta=abs(energy-reference[0])/len(xyz)
        relative=float(np.linalg.norm(force-reference[1])/np.linalg.norm(reference[1]))
        def position():
            return context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer).copy()
        integrator.step(10)
        start=position()
        checkpoint=context.createCheckpoint()
        windows=[]
        for _ in range(3):
            now=time.perf_counter()
            integrator.step(report["stepsPerWindow"])
            moving=position()
            windows.append(time.perf_counter()-now)
            if not np.isfinite(moving).all() or context.getStepCount()!=10+len(windows)*report["stepsPerWindow"]:
                raise ValueError("Invalid synthetic progress.")
        del context,integrator
        integrator=mm.VerletIntegrator(.001)
        context=mm.Context(system,integrator,device,props)
        context.loadCheckpoint(checkpoint)
        restart=float(np.max(np.abs(position()-start)))
        ok=accept(delta,relative,restart) and context.getStepCount()==10
        report["runs"].append(dict(platform=name,properties=actual,initialKJMol=energy,
                                   energyErrorPerParticle=delta,relativeForceError=relative,
                                   restartMaxNm=restart,windowsSeconds=windows,
                                   medianSeconds=statistics.median(windows),checksPassed=ok))
        del context,integrator
        if not ok:
            report["status"]="Failed"
            return report
    report["status"]="Synthetic checks passed"
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device",default=0,type=int)
    p.add_argument("--run-synthetic",action="store_true",required=True)
    result=probe(p.parse_args().device)
    print(json.dumps(result,sort_keys=True,allow_nan=False))
    raise SystemExit({"Failed":1,"Unavailable":2,"Synthetic checks passed":0}[result["status"]])
