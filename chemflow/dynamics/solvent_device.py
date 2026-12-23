"""Mac solvent compute policy, local calibration and best-effort hardware readings."""
import ctypes
from datetime import datetime, timezone
import json
import math
import os
import platform
import plistlib
import statistics
import subprocess
import sys
import tempfile
import time

from .records import digest, require

CACHE = "mac-compute-020.json"
GPU = ("OpenCL", "Metal")
ENERGY_LIMIT = 0.01  # absolute total energy difference / particles, kJ/mol
FORCE_LIMIT = 0.01   # relative L2 error on all force components
WINDOWS, STEPS, WARMUP = 3, 200, 100


def hardware():
    os.environ.pop("OPENMM_PLUGIN_DIR", None)
    import openmm as mm
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    chip = "Unknown"
    if sys.platform == "darwin":
        try:
            chip = subprocess.check_output(["/usr/sbin/sysctl", "-n", "machdep.cpu.brand_string"],
                                           stderr=subprocess.DEVNULL, timeout=2, text=True).strip()
        except (OSError, subprocess.SubprocessError):
            pass
    return dict(chip=chip, os=platform.mac_ver()[0], arch=platform.machine(),
                openmm=mm.version.full_version, platforms=names, protocol="mac-solvent/1")


def thermal():
    """Use macOS thermal pressure. Missing readings must never look nominal."""
    if sys.platform != "darwin":
        return "Unknown"
    try:
        ctypes.CDLL("/System/Library/Frameworks/Foundation.framework/Foundation")
        objc = ctypes.CDLL("/usr/lib/libobjc.A.dylib")
        ptr = ctypes.c_void_p
        objc.objc_getClass.restype = objc.sel_registerName.restype = ptr
        send = ctypes.CFUNCTYPE(ptr, ptr, ptr)(("objc_msgSend", objc))
        get = ctypes.CFUNCTYPE(ctypes.c_long, ptr, ptr)(("objc_msgSend", objc))
        process = send(objc.objc_getClass(b"NSProcessInfo"), objc.sel_registerName(b"processInfo"))
        if process:
            return {0:"Nominal", 1:"Fair", 2:"Serious", 3:"Critical"}.get(
                get(process, objc.sel_registerName(b"thermalState")), "Unknown")
    except (AttributeError, ValueError, OSError):
        pass
    return "Unknown"


def gpu_load():
    if sys.platform == "darwin":
        try:
            raw = subprocess.check_output(["/usr/sbin/ioreg","-r","-d","1","-c","IOAccelerator","-a"],
                                          stderr=subprocess.DEVNULL, timeout=1)
            for entry in plistlib.loads(raw):
                value = entry.get("PerformanceStatistics", {}).get("Device Utilization %")
                if type(value) in (int, float) and 0 <= value <= 100:
                    return value
        except (OSError, subprocess.SubprocessError, ValueError, plistlib.InvalidFileException):
            pass
    return None


class Monitor:
    def __init__(self):
        self.wall, self.cpu = time.monotonic(), time.process_time()
        self.sample = dict(thermal=thermal(), gpuPercent=None, cpuPercent=None)
        self.next_gpu = self.wall

    def read(self):
        now = time.monotonic()
        if now - self.wall >= 1:
            cpu = time.process_time()
            self.sample.update(cpuPercent=round(100*(cpu-self.cpu)/(now-self.wall), 1),
                               thermal=thermal())
            self.wall, self.cpu = now, cpu
        if now >= self.next_gpu:
            self.sample["gpuPercent"] = gpu_load()
            self.next_gpu = now + 4
        return self.sample.copy()


def hot(value):
    return value in ("Serious", "Critical")


def accepted(row):
    return (row.get("restart") is True and row.get("finite") is True
            and 0 <= row["energyError"] <= ENERGY_LIMIT
            and 0 <= row["forceError"] <= FORCE_LIMIT
            and len(row["rates"]) == WINDOWS
            and all(math.isfinite(v) and v > 0 for v in row["rates"])
            and statistics.median(row["rates"]) == row["nsDay"])


def preferred(rows):
    # Prefer CPU in an exact tie. Never select an unqualified device.
    valid = [r for r in rows if accepted(r)]
    require(any(r["platform"] == "CPU" for r in valid), "CPU reference check failed.")
    return max(valid, key=lambda row: row["nsDay"])["platform"]


def comparison(root):
    host = hardware()
    empty = dict(host=host, rows=[], recommended="CPU")
    path = root / CACHE
    if not path.exists():
        return empty
    try:
        require(not path.is_symlink() and path.stat().st_size < 65536, "Invalid report.")
        doc = json.loads(path.read_text("utf-8"))
        checksum = doc.pop("checksum")
        require(digest(doc) == checksum and doc["host"] == host, "Outdated comparison.")
        rows = doc["rows"]
        require(len(rows) <= 3 and len(set(r["platform"] for r in rows)) == len(rows)
                and all(r["platform"] in host["platforms"] and r["platform"] in ("CPU", *GPU)
                        and r["passed"] is accepted(r) for r in rows)
                and preferred(rows) == doc["recommended"], "Invalid compute selection.")
        return dict(**doc, checksum=checksum)
    except (ValueError, TypeError, KeyError, OSError, AttributeError, OverflowError):
        return dict(**empty, stale=True)


def resolve(root, plan, choice, checksum):
    """Pin the actual backend before creating a study. Reject stale UI decisions."""
    require(choice in ("CPU","Auto",*GPU), "Unknown compute mode.")
    require(not {"backend","hardware","comparison","choice","device"}.intersection(plan),
            "Use the compute selector to choose a device.")
    if choice == "CPU":
        return plan
    report = comparison(root)
    require(report.get("checksum") and checksum == report["checksum"],
            "Refresh Mac compute and review the comparison first.")
    backend = report["recommended"] if choice == "Auto" else choice
    row = next((r for r in report["rows"] if r["platform"] == backend and accepted(r)), None)
    require(row is not None and plan.get("threads") == 4, "Choose a verified compute mode.")
    return dict(plan, backend=backend, choice=choice, hardware=digest(report["host"]),
                device=row["device"], comparison=checksum)


def properties(backend, threads):
    if backend == "OpenCL":
        return {"Precision":"single", "UseCpuPme":"false"}
    if backend == "Metal":
        return {"Precision":"mixed", "DeterministicForces":"true"}
    require(backend == "CPU", "Unsupported compute platform.")
    return {"Threads":str(threads), "DeterministicForces":"true"}


def check_device(ctx, backend, expected=None):
    p = ctx.getPlatform()
    require(p.getName() == backend, "Unexpected OpenMM platform.")
    name = "CPU"
    if backend in GPU:
        precision = properties(backend, 4)["Precision"]
        require(p.getPropertyValue(ctx, "Precision") == precision, "Unexpected GPU precision.")
        name = p.getPropertyValue(ctx, "DeviceName") if backend == "OpenCL" else "Apple Metal"
        require(name.startswith("Apple"), "An Apple GPU is required.")
    require(expected is None or name == expected, "Device changed. Run Mac compute again.")
    return name


def benchmark(root, emit):
    """One fixed public synthetic fixture, with no user-selected inputs."""
    import numpy as np
    from . import solvent, solvent_runs as runs
    host = hardware()
    from openmm import unit, LocalEnergyMinimizer
    require(host["arch"] == "arm64" and host["chip"].startswith("Apple M"), "Apple silicon required.")
    def check_heat():
        require(not hot(thermal()), "Thermal pressure is high. Cool the Mac before comparing.")
    check_heat()
    emit("Preparing synthetic helix")
    _, system, positions, info = solvent.prepare(dict(model="helix", threads=4, salt=150))
    n = info["particles"]
    ctx, _ = runs.context(system, 298, 42, False, 4)
    ctx.setPositions(positions)
    ctx.applyConstraints(1e-6)
    energy = unit.kilojoule_per_mole
    initial = ctx.getState(energy=True).getPotentialEnergy().value_in_unit(energy)
    LocalEnergyMinimizer.minimize(ctx, 10., 300)
    minimum = ctx.getState(positions=True, energy=True)
    require(minimum.getPotentialEnergy().value_in_unit(energy) < initial, "Control minimization failed.")
    xyz = minimum.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    ctx.setVelocitiesToTemperature(298, 42)
    ctx.applyVelocityConstraints(1e-6)
    velocities = ctx.getState(velocities=True).getVelocities(asNumpy=True)
    del ctx
    reference = None
    rows = []
    for backend in ("CPU", *GPU):
        if backend not in host["platforms"]:
            continue
        emit("Checking " + backend)
        check_heat()
        row = dict(platform=backend, passed=False, device=backend, restart=False, finite=False,
                   precision=properties(backend,4).get("Precision","CPU"), rates=[])
        rows.append(row)
        ctx = None
        try:
            begin = time.perf_counter()
            ctx, _ = runs.context(system, 298, 42, False, 4, backend)
            row["device"] = check_device(ctx, backend)
            ctx.setPositions(xyz)
            ctx.setVelocities(velocities)
            state = ctx.getState(energy=True, forces=True)
            e = state.getPotentialEnergy().value_in_unit(energy)
            f = state.getForces(asNumpy=True).value_in_unit(energy/unit.nanometer)
            require(math.isfinite(e) and np.isfinite(f).all(), "Nonfinite initial energy or forces.")
            if reference is None:
                reference = e, f
            row.update(potential=e, energyError=abs(e-reference[0])/n,
                       forceError=float(np.linalg.norm(f-reference[1])/np.linalg.norm(reference[1])))
            require(row["energyError"] <= ENERGY_LIMIT and row["forceError"] <= FORCE_LIMIT,
                    "Fixed-coordinate energy or force difference outside limits.")
            ctx.getIntegrator().step(WARMUP)
            ctx.getState(energy=True)
            row["setupSeconds"] = time.perf_counter() - begin
            for i in range(WINDOWS):
                check_heat()
                emit(f"{backend} timing {i+1} of {WINDOWS}")
                then = time.perf_counter()
                ctx.getIntegrator().step(STEPS)
                state = ctx.getState(energy=True)
                duration = time.perf_counter() - then
                require(math.isfinite(state.getPotentialEnergy().value_in_unit(energy))
                        and math.isfinite(state.getKineticEnergy().value_in_unit(energy)),
                        "Nonfinite energy during timing.")
                row["rates"].append(STEPS * 0.0864 / duration)
            row["nsDay"] = statistics.median(row["rates"])
            # Check the same NVT to NPT transition and a fresh-context restart.
            bar, = [f for f in system.getForces() if hasattr(f, "computeCurrentPressure")]
            bar.setFrequency(25)
            ctx.reinitialize(preserveState=True)
            ctx.getIntegrator().step(50)
            before = ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            snapshot = ctx.createCheckpoint()
            del ctx
            ctx, bar = runs.context(system, 298, 42, True, 4, backend)
            ctx.loadCheckpoint(snapshot)
            after = ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            row["restart"] = bool(ctx.getStepCount() == WARMUP+STEPS*WINDOWS+50
                                  and np.allclose(before, after, atol=1e-5, rtol=0))
            ctx.getIntegrator().step(25)
            mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n))
            _, metrics = runs.measure(ctx, bar, 3*n-system.getNumConstraints()-3, mass)
            row.update(finite=True, endK=metrics["kelvin"])
            row["passed"] = accepted(row)
        except Exception as exc:
            if backend == "CPU" or hot(thermal()):
                raise
            row["error"] = str(exc)[:140] if isinstance(exc, ValueError) and "/" not in str(exc) else "GPU runtime check failed."
        finally:
            ctx = None
    check_heat()
    doc = dict(host=host, rows=rows, recommended=preferred(rows), createdUTC=datetime.now(timezone.utc).isoformat(),
               system=info["system"], input=info["soluteSHA"], positions=info["positionsSHA"],
               minimum=digest(xyz.tolist()), particles=n, seed=42, kelvin=298, timestepFs=1,
               warmup=WARMUP, stepsPerWindow=STEPS, windows=WINDOWS, cpuThreads=4,
               energyLimit=ENERGY_LIMIT, forceLimit=FORCE_LIMIT)
    doc["checksum"] = digest(doc)
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=root, mode="w", delete=False) as file:
        json.dump(doc, file, allow_nan=False, indent=2)
    os.replace(file.name, root / CACHE)
    return doc
