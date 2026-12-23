"""Opt-in local numerical controls. Only the built-in synthetic helix is used."""
import argparse
import json
from pathlib import Path
import statistics
import sys
import time


def check_saved_analysis(root, key, result):
    """Check analysis on an already completed synthetic control without integration."""
    import numpy as np
    from chemflow.dynamics import solvent_inspector as inspector, solvent_runs as runs
    assert result["plan"]["model"] == "helix"
    for sign in [1, -1]:
        trial = np.array([[0.,1.,0.], [0.,0.,0.], [1.,0.,0.], [1.,0.,sign]])
        assert abs(inspector.torsion(trial) - 90*sign) < 1e-8
        trial[1] = trial[2]
        assert inspector.torsion(trial) is None
    for r in result["runs"]:
        assert len(r["centroids"]) == len(r["traces"]["ps"])
        assert np.all(np.array(r["traces"]["migration"]) <= np.array(r["traces"]["rmsd"])+1e-4)
    with runs.study(root, key) as db:
        state, _ = runs.restore(db, key)
        doc, system = runs.solvent.solute(state["plan"])
        for residue in result["residues"][:2]:
            data = inspector.inspect(db, doc, system, state, residue)
            for row, run in zip(data["rows"], result["runs"], strict=True):
                t = row["traces"]
                assert t["ps"] == run["traces"]["ps"]
                bins = run["fp"].get(residue, {}).get("bins", [])
                for bit, spans in row["episodes"].items():
                    actual = sum(e["last"]-e["first"]+1 for e in spans)
                    assert actual == sum(bool(b & int(bit)) for b in bins)
                totals = np.add(t["coulomb"], t["lj"])
                assert np.allclose(totals, np.add(t["main"], t["side"]), atol=1e-5, rtol=0)
                means = [np.mean(t[term]) for term in ("coulomb", "lj")]
                assert np.allclose(means, run["pairMeans"][residue], atol=2e-5, rtol=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--authorize-synthetic", required=True, action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    args.out.mkdir(mode=0o700, exist_ok=False)
    sys.path.insert(0, str(args.app.resolve()/"Contents/Resources/properties"))
    import numpy as np
    from chemflow.dynamics import solvent_runs as runs, solvent_device as device
    from openmm import unit, VerletIntegrator, Context, Platform
    record = device.benchmark(args.out, print)
    choices = [r["platform"] for r in record["rows"] if r["passed"]]
    assert "CPU" in choices
    output = dict(host=record["host"], controls=[], calibration=record["checksum"])
    def check():
        assert not device.hot(device.thermal()), "Thermal pause"
    for dt in (1, 2, 4):
        check()
        candidate = dict(model="helix", run=1, rank=1, threads=4, seed=42, replicates=1,
                         temperatures=[298,350], salt=150, equil=400//dt,
                         steps=800//dt, intervals=10, timestepFs=dt)
        if dt == 4:
            candidate["hmr"] = True
        plan = runs.plan_for(candidate)
        doc, system, pos, info = runs.solvent.prepare(plan)
        n = info["particles"]
        mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n))
        if dt == 1:
            original = mass
        assert abs(original-mass) < 1e-6
        assert info["positionsSHA"] == record["positions"]
        constraints = [system.getConstraintParameters(i) for i in range(system.getNumConstraints())]
        i, j, length = zip(*constraints)
        length = np.array([a.value_in_unit(unit.nanometer) for a in length])
        for backend in choices:
            check()
            p = device.resolve(args.out, candidate, backend, record["checksum"])
            key = runs.start(args.out, p)
            # Exercise an actual mid-run checkpoint and a fresh OpenMM context.
            class Stop(Exception):
                pass
            def boundary(t):
                if t["leg"] == 0 and t["step"] == 2*plan["equil"]:
                    raise Stop
            try:
                runs.execute(args.out, key, boundary)
            except Stop:
                pass
            else:
                raise AssertionError("Missing pressure boundary")
            result = runs.execute(args.out, key, lambda _: None)
            assert len(result["runs"]) == 2 and len(result["log"]) == 40
            assert runs.load(args.out,key)["runs"] == result["runs"]
            check_saved_analysis(args.out, key, result)
            assert all(len(r["traces"]["ps"]) == 11 and r["traces"]["ps"][-1] == .8
                       and r["diagnostics"]["tailSamples"] == 5 for r in result["runs"])
            with runs.study(args.out,key) as db:
                xyz = np.frombuffer(db.execute("SELECT coords FROM minimum").fetchone()[0],
                                    dtype="<f8").reshape(-1,3)
            # Same physical window per mode. Test energy conservation separately
            # with no thermostat or pressure moves at the hotter target.
            ctx, bar = runs.context(system,350,42,False,4,backend,dt=dt)
            ctx.setPositions(xyz)
            ctx.setVelocitiesToTemperature(350,42)
            ctx.applyVelocityConstraints(1e-6)
            ctx.getIntegrator().step(400//dt)
            state = ctx.getState(energy=True)
            rates = []
            for _ in range(3):
                check()
                start = time.perf_counter()
                ctx.getIntegrator().step(800//dt)
                state = ctx.getState(energy=True)
                rates.append(.8*86.4/(time.perf_counter()-start))
            state = ctx.getState(positions=True, velocities=True, energy=True)
            x = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            err = float(np.max(abs(np.linalg.norm(x[list(i)]-x[list(j)],axis=1)/length-1)))
            assert np.isfinite(x).all() and err < .001
            del ctx
            integ = VerletIntegrator(dt*unit.femtosecond)
            ctx = Context(system,integ,Platform.getPlatformByName(backend),device.properties(backend,4))
            ctx.setPositions(state.getPositions())
            ctx.setVelocities(state.getVelocities())
            ctx.applyVelocityConstraints(1e-6)
            energies = []
            for step in range(11):
                if step:
                    integ.step(80//dt)
                s = ctx.getState(energy=True)
                energies.append((s.getKineticEnergy()+s.getPotentialEnergy()).value_in_unit(unit.kilojoule_per_mole)/n)
            excursion = float(np.ptp(energies))
            assert np.isfinite(energies).all() and excursion < 0.1
            del ctx, integ
            row = dict(backend=backend, timestepFs=dt, particles=n, massDa=mass, system=info["system"],
                       positions=info["positionsSHA"], restart=True, maxConstraintRelativeError=err,
                       energyRangePerParticle=excursion, nsDay=statistics.median(rates), rates=rates,
                       sampling=[{k:r["means"][k] for k in ("kelvin","density","rmsd","contacts")}
                                 for r in result["runs"]])
            output["controls"].append(row)
            print(backend,dt, "fs",row["nsDay"],"ns/day", "NVE range",excursion,flush=True)
            (args.out/"controls.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    assert len(output["controls"]) == len(choices)*3


if __name__ == "__main__":
    main()
