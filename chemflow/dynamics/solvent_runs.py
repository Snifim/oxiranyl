"""Local explicit-solvent studies. Only the app's own bounded records can resume."""
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import secrets
import sqlite3
import sys
import time

import numpy as np

from . import solvent, solvent_analysis as analysis
from . import solvent_device as device
from .records import digest, require

VERSION = 'oxiranyl-solvent/1'
BUILD = "0.92.0"


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",",":"), allow_nan=False)


class RunTimer:
    """Wall time belongs to this start/resume request, never to the saved protocol."""

    def __init__(self, minutes):
        require(type(minutes) is int and minutes in (0, 5, 15, 30, 60),
                "Choose a supported pause interval.")
        self.minutes = minutes
        self.start = time.monotonic()
        self.integration = None
        self.monitor = device.Monitor()

    def begin_steps(self, done):
        self.integration = time.monotonic(), done

    def reading(self, done, total):
        now = time.monotonic()
        eta = None
        if self.integration is not None:
            start, previous = self.integration
            if previous < done < total and now - start >= 5:
                eta = math.ceil((now - start) * (total - done) / (done - previous))
        return dict(elapsedSeconds=int(now - self.start), pauseMinutes=self.minutes, etaSeconds=eta)

    def reason(self):
        if device.hot(self.monitor.read()["thermal"]):
            return "thermal"
        return "timer" if self.due() else None

    def due(self):
        return self.minutes > 0 and time.monotonic() - self.start >= self.minutes * 60


def plan_for(p):
    def check(x, a, b):
        require(type(x) is int and a <= x <= b, f"Expected an integer between {a} and {b}.")
        return x
    require(p["model"] in ("1IEP","helix","docking"), "Unsupported model.")
    temps = p["temperatures"]
    require(isinstance(temps,list) and 1<=len(temps)<=2 and len(set(temps))==len(temps),
            "Choose one or two different temperatures.")
    steps = check(p["steps"], 20, 10000000)
    intervals = check(p["intervals"], 2, 500)
    require(steps % intervals == 0, "Steps must be divisible by sampling intervals.")
    run, rank = check(p["run"],1,100), check(p["rank"],1,100)
    dt = p.get("timestepFs", 1)
    require(type(dt) is int and dt in (1, 2, 4), "Unsupported integration step.")
    extra = {}
    if dt == 4:
        require(p.get("hmr") is True, "Review experimental hydrogen mass repartitioning first.")
        require(p.get("hydrogenMassDa", 3) == 3, "Unsupported hydrogen mass.")
        extra.update(hmr=True, hydrogenMassDa=3)
    else:
        require("hmr" not in p and "hydrogenMassDa" not in p, "Unexpected mass change.")
    require("barostatSteps" not in p or (dt > 1 and p["barostatSteps"] == 24 // dt),
            "Unexpected pressure move interval.")
    if dt != 1:
        extra["barostatSteps"] = 24 // dt

    if p["model"] == "docking":
        require(re.fullmatch("[0-9a-f]{64}", p["preparation"]) and
                re.fullmatch("[A-Za-z0-9+-]{1,80}", p["formula"]), "Invalid docking identity.")
        extra.update(preparation=p["preparation"], formula=p["formula"])
    elif p["model"]=="1IEP":
        require(any((r["run"],r["rank"])==(run,rank) for r in solvent.abl.load()["poses"]),
                "Choose a saved 1IEP run and rank.")
    else:
        require((run,rank)==(1,1), "Synthetic control has no saved poses.")
    # Preserve the exact shape of older hashed plans on restore.
    if "threads" in p:
        extra["threads"] = solvent.cpu_threads(p)
    if any(k in p for k in ("backend","choice","device","hardware","comparison")):
        require(p.get("backend") in ("CPU",*device.GPU)
                and p.get("choice") in ("Auto",p["backend"])
                and p.get("threads") == 4 and isinstance(p.get("device"),str)
                and 0 < len(p["device"]) <= 128 and p["device"].isprintable()
                and all(re.fullmatch("[0-9a-f]{64}",p.get(k,"")) for k in ("hardware","comparison")),
                "Invalid saved compute mode.")
        extra.update({k:p[k] for k in ("backend","choice","device","hardware","comparison")})
    return dict(model=p["model"], run=run, rank=rank, temperatures=[check(t,275,375) for t in temps],
                seed=check(p["seed"],1,100000000), replicates=check(p["replicates"],1,4),
                salt=check(p["salt"],0,300), equil=check(p["equil"],25,1000000),
                steps=steps, intervals=intervals, timestepFs=dt, bar=1, friction=1,
                schema=VERSION, **extra)


def schedule(plan):
    return [dict(temperature=t, seed=plan["seed"]+i) for t in plan["temperatures"]
            for i in range(plan["replicates"])]


def next_diagnostic(step, start, length):
    """Next of ten evenly spaced targets, rounded up to an integration step."""
    # Anchor times to the stage, even after a 1000-step poll or a restart.
    index = (step - start) * 10 // length + 1
    return start + (index * length + 9) // 10


def verified_package(plan, package):
    from .dock_amber import rebuild
    require(isinstance(package, dict) and digest(package) == plan["preparation"],
            "Prepared complex is missing or changed. Review the selected pose again.")
    doc, system, review = rebuild(package)
    require(all(plan[k] == review[k] for k in ("run","rank","formula","preparation")),
            "Pose differs from the reviewed batch.")
    return doc, system, review


def preparation_record(db):
    row = db.execute("SELECT data FROM preparation WHERE id=1 AND length(data)<=14000000").fetchone()
    require(row and isinstance(row[0], str), "Missing or oversized parameter record.")
    return json.loads(row[0])


def catalog_source(db, plan):
    """Index a saved pose without constructing a system or reading trajectory frames."""
    package = preparation_record(db)
    require(isinstance(package, dict) and digest(package) == plan["preparation"],
            "Preparation record changed.")
    src = package["source"]
    require(isinstance(src, dict) and all(src[k] == plan[k] for k in ("run", "rank", "formula"))
            and re.fullmatch("[a-f0-9]{64}", src["archive"])
            and isinstance(src["pose"], str) and 0 < len(src["pose"]) <= 128,
            "Invalid docking link.")
    # The catalog is a locator. Loading still verifies the whole system and atom map.
    return {"archive": src["archive"], "pose": src["pose"]}


def prepared_study(db, plan):
    if plan["model"] == "docking":
        return verified_package(plan, preparation_record(db))
    return None


def start(root, p, package=None, reviewed=None):
    plan = plan_for(p)
    if plan["model"] == "docking":
        require(reviewed == plan["preparation"], "Confirm the selected pose and parameters.")
        verified_package(plan, package)
        require(len(encode(package)) <= 14000000, "Parameter record exceeds the local limit.")
    else:
        require(package is None and reviewed is None, "Unexpected docking attachment.")
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    key = datetime.now(timezone.utc).strftime("%Y%m%d-%H%M%S-")+secrets.token_hex(5)
    path = root/(key+".sqlite")
    path.touch(mode=0o600,exist_ok=False)
    state = dict(key=key, plan=plan, leg=0, step=0, log=[], info=None,
                 build=BUILD, createdUTC=datetime.now(timezone.utc).isoformat())
    with study(root,key,True) as db:
        db.executescript("""
        CREATE TABLE state(id INTEGER PRIMARY KEY, data TEXT, checkpoint BLOB, hash TEXT);
        CREATE TABLE frames(leg INTEGER, sample INTEGER, metrics TEXT, coords BLOB,
                            hash TEXT, PRIMARY KEY(leg,sample));
        CREATE TABLE minimum(id INTEGER PRIMARY KEY, coords BLOB, hash TEXT);
        """)
        if package is not None:
            db.execute("CREATE TABLE preparation(id INTEGER PRIMARY KEY, data TEXT NOT NULL)")
            db.execute("INSERT INTO preparation VALUES(1,?)", (encode(package),))
        commit(db,state)
    return key


@contextmanager
def study(root,key,write=False):
    import fcntl
    require(re.fullmatch(r"[0-9]{8}-[0-9]{6}-[a-f0-9]{10}",key) is not None,"Invalid study ID.")
    path = root/(key+".sqlite")
    require(path.is_file() and not path.is_symlink() and not root.is_symlink(),
            "Local study unavailable.")
    with path.with_suffix(".lock").open("ab") as lock:
        if write:
            try:
                fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError("Another worker is already running this study.") from None
        db = sqlite3.connect(path,timeout=5)
        try:
            db.execute("PRAGMA trusted_schema=OFF")
            if not write:
                db.execute("PRAGMA query_only=ON")
            yield db
        finally:
            db.close()


def commit(db,state,checkpoint=b""):
    text = encode(state)
    h = hashlib.sha256(text.encode()+checkpoint).hexdigest()
    db.execute("INSERT OR REPLACE INTO state VALUES(1,?,?,?)",(text,checkpoint,h))
    db.commit()


def restore(db,key):
    text, checkpoint, h = db.execute("SELECT data,checkpoint,hash FROM state WHERE id=1").fetchone()
    require(hashlib.sha256(text.encode()+checkpoint).hexdigest()==h, "Damaged checkpoint.")
    state = json.loads(text)
    require((state["build"] in ("0.21.0", "0.22.0", "0.23.0", "0.24.0", "0.25.0", "0.26.0", "0.27.0", "0.28.0", "0.90.0", "0.91.0", BUILD) or state["plan"].get("timestepFs") == 1)
            and state["key"]==key and state["plan"]==plan_for(state["plan"]) and
            state["build"] in ("0.17.0", "0.18.0", "0.19.0", "0.20.0", "0.20.1", "0.21.0", "0.22.0", "0.23.0", "0.24.0", "0.25.0", "0.26.0", "0.27.0", "0.28.0", "0.90.0", "0.91.0", BUILD), "Incompatible checkpoint.")
    return state, checkpoint


def summary(s):
    return {k:s[k] for k in ("key","leg","step","plan","info","log","createdUTC","build")}


def catalog(root):
    out = []
    for path in sorted(root.glob("*.sqlite"),reverse=True):
        try:
            with study(root,path.stem) as db:
                db.execute("BEGIN")
                state,_ = restore(db,path.stem)
                row = {k:state[k] for k in ("key","plan","leg","step")}
                if state["plan"]["model"] == "docking":
                    row["source"] = catalog_source(db, state["plan"])
            out.append(row)
        except (ValueError,OSError,sqlite3.Error,TypeError,KeyError,RecursionError,OverflowError):
            out.append(dict(key=path.stem,damaged=True))
    return out


def load(root,key,left=0,right=None,focus=None):
    with study(root,key) as db:
        db.execute("BEGIN")
        s,_ = restore(db,key)
        plan = s["plan"]
        result = summary(s)
        custom = prepared_study(db, plan)
        if custom:
            result["chemistry"] = custom[2]
        if s["leg"]==0:
            return result
        doc,system = custom[:2] if custom else solvent.solute(plan)
        require(doc["revision"]==s["info"]["soluteSHA"],"Solute identity changed.")
        rows = []
        for i, job in enumerate(schedule(plan)[:s["leg"]]):
            frames = []
            for text,coords,h in db.execute("SELECT metrics,coords,hash FROM frames WHERE leg=? ORDER BY sample",(i,)):
                require(hashlib.sha256(coords+text.encode()).hexdigest()==h, "Damaged sample.")
                f=json.loads(text)
                require(f["leg"]==i and f["sample"]==len(frames), "Frame order mismatch.")
                # The summary only reads traces and contacts. The playback
                # reader reloads selected shells from the original checked bytes.
                f.pop("shell", None)
                frames.append(f)
            require(len(frames)==plan["intervals"]+1, "Incomplete production samples.")
            rows.append((job,frames))
        result.update(analysis.report(doc,rows))
        del rows, frames
        from . import solvent_metrics
        solvent_metrics.analyze(db, doc, system, result)
        result["viewRevision"] = view_revision(db, s)
        result["views"] = view_pair(db, s, left, right, focus)
        # Keep full-grid analysis even when many contact tracks compete with
        # snapshots for the bounded worker response. Exact samples remain loadable.
        while len(encode(result).encode()) > 15 * 1024 * 1024:
            m = len(result["views"][0]["frames"])
            if m <= 3:
                break
            result["views"] = view_pair(db, s, left, right, focus, max(3, m // 2))
        return result


def view_revision(db, s):
    state = db.execute("SELECT hash FROM state WHERE id=1").fetchone()[0]
    rows = db.execute("SELECT leg,sample,hash FROM frames WHERE leg < ? ORDER BY leg,sample",
                      (s["leg"],)).fetchall()
    return digest([state, rows])


def view_pair(db, s, left, right, focus, limit=64):
    plan = s["plan"]
    if right is None:
        right = min(s["leg"] - 1, plan["replicates"] if s["leg"] > plan["replicates"] else 1)
    out = []
    for index in (left, right):
        require(type(index) is int and 0 <= index < s["leg"], "Invalid trajectory.")
        frames = analysis.views(db, index, plan["intervals"]+1, s["info"]["solute"], focus, limit)
        out.append(dict(leg=index, frames=frames))
    return out


def playback(root, key, revision, left, right, focus):
    """A view change never recalculates the batch or silently replaces its analysis."""
    with study(root, key) as db:
        db.execute("BEGIN")
        s, _ = restore(db, key)
        require(s["leg"] > 0 and revision == view_revision(db, s),
                "Study changed. Reopen it from Local studies.")
        return dict(viewRevision=revision, views=view_pair(db, s, left, right, focus))


def context(system, kelvin, seed, pressure, threads, backend="CPU", expected=None, *, dt=1):
    import openmm as mm
    from openmm import unit
    bar, = [f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat)]
    bar.setFrequency((25 if dt == 1 else 24 // dt) if pressure else 0)
    bar.setDefaultTemperature(kelvin*unit.kelvin)
    bar.setRandomNumberSeed(seed+200000000)
    integrator = mm.LangevinMiddleIntegrator(kelvin*unit.kelvin,1/unit.picosecond,dt*.001*unit.picosecond)
    integrator.setRandomNumberSeed(seed)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName(backend),
                     device.properties(backend, threads))
    if backend != "CPU":
        device.check_device(ctx,backend,expected)
    return ctx, bar


def measure(ctx,bar,dof,mass):
    from openmm import unit
    state = ctx.getState(positions=True,energy=True,enforcePeriodicBox=False)
    x = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    pot = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    k = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
    t = 2*k/(dof*unit.MOLAR_GAS_CONSTANT_R.value_in_unit(unit.kilojoule_per_mole/unit.kelvin))
    v = state.getPeriodicBoxVolume().value_in_unit(unit.nanometer**3)
    p = bar.computeCurrentPressure(ctx).value_in_unit(unit.bar)
    require(np.isfinite(x).all() and all(math.isfinite(z) for z in (pot,t,v,p))
            and 0<t<1000 and v>8, "Unstable state. Stopped at the previous checkpoint.")
    return x, dict(potential=pot,kelvin=t,bar=p,volume=v,density=mass*0.00166053906660/v)


def minimize(db,s,system,pos):
    import openmm as mm
    from openmm import unit
    row = db.execute("SELECT coords,hash FROM minimum WHERE id=1").fetchone()
    if row:
        require(hashlib.sha256(row[0]).hexdigest()==row[1]==s["info"]["minimumSHA"],
                "Changed initial minimum.")
        return np.frombuffer(row[0],dtype="<f8").reshape(pos.shape)
    require(s["step"]==0 and s["leg"]==0 and "minimumSHA" not in s["info"],"Starting minimum missing.")
    plan = s["plan"]
    ctx,_ = context(system,298,7,False,solvent.cpu_threads(plan),plan.get("backend","CPU"),plan.get("device"),dt=plan["timestepFs"])
    ctx.setPositions(pos)
    ctx.applyConstraints(1e-6)
    unit_e = unit.kilojoule_per_mole
    initial = ctx.getState(energy=True).getPotentialEnergy().value_in_unit(unit_e)
    mm.LocalEnergyMinimizer.minimize(ctx,10.,300)
    st = ctx.getState(energy=True,positions=True)
    final = st.getPotentialEnergy().value_in_unit(unit_e)
    coords = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    require(np.isfinite(coords).all() and math.isfinite(initial) and math.isfinite(final)
            and final<initial, "Minimization failed. No trajectories started.")
    blob = coords.astype("<f8").tobytes()
    h = hashlib.sha256(blob).hexdigest()
    db.execute("INSERT INTO minimum VALUES(1,?,?)",(blob,h))
    s["info"].update(minimumSHA=h, initial=initial, relaxed=final)
    commit(db,s)
    return coords


@contextmanager
def active_study(root, key):
    # Each desktop request has a dedicated worker. CPU PME can read its
    # thread setting separately at first use, before a Context is available.
    with study(root, key, True) as db:
        state, checkpoint = restore(db, key)
        threads = solvent.cpu_threads(state["plan"])
        previous = os.environ.get("OPENMM_CPU_THREADS")
        try:
            if threads == 2:
                os.environ["OPENMM_CPU_THREADS"] = "2"
            yield db, state, checkpoint, threads
        finally:
            if threads == 2:
                if previous is None:
                    os.environ.pop("OPENMM_CPU_THREADS", None)
                else:
                    os.environ["OPENMM_CPU_THREADS"] = previous


def execute(root,key,emit,timer=None):
    """A checkpoint and its new sample become visible in the same transaction."""
    if timer is None:
        timer = RunTimer(0)
    with active_study(root, key) as (db, s, checkpoint, threads):
        from openmm import unit
        p=s["plan"]
        if "hardware" in p:
            require(digest(device.hardware()) == p["hardware"], "Mac or OpenMM changed. Restart blocked.")
        backend = p.get("backend","CPU")
        jobs=schedule(p)
        require(s["leg"]<len(jobs),"Study already complete.")
        eq = p["equil"]
        dt = p["timestepFs"]
        end = 2*eq+p["steps"]
        checkpoint_span = 5000 // dt
        saved_step = s["step"]
        metrics = None
        def done():
            return s["leg"]*end+s["step"]
        def progress(phase,metrics=None):
            timing = timer.reading(done(),len(jobs)*end)
            if timing["etaSeconds"] and timer.integration:
                elapsed = time.monotonic() - timer.integration[0]
                timing["nsDay"] = (done()-timer.integration[1]) * dt * .0864 / elapsed
            emit(dict(key=key,leg=s["leg"],step=s["step"],phase=phase,
                      info=s["info"],plan=p,metrics=metrics,savedStep=saved_step,**timer.monitor.read(),**timing))
        def paused(reason):
            # Avoid full trajectory analysis after the user asked us to pause.
            return dict(**summary(s), pausedAfterMinutes=timer.minutes, pauseReason=reason)
        if reason := timer.reason():
            return paused(reason)
        progress("Building water box")
        doc,system,pos,info=solvent.prepare(p, prepared_study(db, p))
        if backend in device.GPU:
            info.update(platform=backend, threads=None, device=p["device"],
                        precision=device.properties(backend, threads)["Precision"])
        if s["info"] is not None:
            require(all(s["info"].get(k)==v for k,v in info.items()),
                    "Runtime, solvent inventory or parameters changed. Restart blocked.")
        else:
            s["info"]=info
        progress("Minimizing" if not s["step"] else "Checking restart")
        start = minimize(db,s,system,pos)
        if reason := timer.reason():
            return paused(reason)
        analyzer = analysis.Analyzer(doc)
        n = info["particles"]
        dof = 3*n-system.getNumConstraints()-3
        mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n))
        stride = p["steps"]//p["intervals"]
        while s["leg"]<len(jobs):
            job=jobs[s["leg"]]
            temp, seed=job["temperature"], job["seed"]
            args = (backend,p["device"]) if backend in device.GPU else ()
            ctx,bar=context(system,temp,seed,s["step"]>=eq,threads,*args,dt=dt)
            if s["step"]:
                require(checkpoint,"Restart state missing.")
                ctx.loadCheckpoint(checkpoint)
                require(ctx.getStepCount()==s["step"],"Step mismatch on restart.")
            else:
                ctx.setPositions(start)
                ctx.setVelocitiesToTemperature(temp,seed+100000000)
                ctx.applyVelocityConstraints(1e-6)
            if timer.integration is None:
                timer.begin_steps(done())
            while s["step"] < end:
                t=s["step"]
                if t < eq:
                    phase="NVT"
                    target=next_diagnostic(t, 0, eq)
                elif t<2*eq:
                    phase="NPT"
                    target=next_diagnostic(t, eq, eq)
                else:
                    phase="Sampling"
                    target=2*eq+((t-2*eq)//stride+1)*stride
                # Keep the progress poll separate from sampling and restart I/O.
                stop = min(t + 1000, target, saved_step + checkpoint_span)
                ctx.getIntegrator().step(stop-t)
                s["step"]=stop
                # Change ensemble only at the saved NVT boundary. The rebuilt
                # context preserves integrator state, positions, box and time.
                if stop==eq:
                    bar.setFrequency(p.get("barostatSteps",25))
                    ctx.reinitialize(preserveState=True)
                reason = timer.reason()
                save = reason or stop in (eq,2*eq) or stop-saved_step >= checkpoint_span
                if stop == target:
                    xyz,metrics=measure(ctx,bar,dof,mass)
                elif save:
                    # Validate an intermediate checkpoint without transferring coordinates.
                    state = ctx.getState(energy=True)
                    require(all(math.isfinite(e.value_in_unit(unit.kilojoule_per_mole))
                                for e in (state.getKineticEnergy(), state.getPotentialEnergy())),
                            "Unstable state. Previous checkpoint retained.")
                if phase!="Sampling" and stop==target:
                    s["log"].append(dict(leg=s["leg"],phase=phase,step=stop,**metrics))
                if stop>=2*eq and (stop-2*eq)%stride==0:
                    i=(stop-2*eq)//stride
                    measured,coords=analyzer.measure(xyz,metrics["volume"]**(1/3)*10)
                    text=encode(dict(**metrics,**measured,sample=i,leg=s["leg"],ps=(stop-2*eq)*dt*.001))
                    db.execute("INSERT INTO frames VALUES(?,?,?,?,?)",
                               (s["leg"],i,text,coords,hashlib.sha256(coords+text.encode()).hexdigest()))
                # Avoid rewriting a multi-megabyte checkpoint for each small sample.
                if stop==end:
                    saved_step = 0
                    s["step"]=0
                    s["leg"]+=1
                    checkpoint=b""
                    commit(db,s)
                    progress("Run complete",metrics)
                    if s["leg"] < len(jobs) and (reason := timer.reason()):
                        return paused(reason)
                    break
                if save:
                    commit(db,s,ctx.createCheckpoint())
                    saved_step = stop
                    if reason:
                        return paused(reason)
                progress(phase,metrics if stop == target else None)
            del ctx
    return load(root,key)


def serve(stream, out, testing=False):
    root = Path.cwd()/"smoke-studies" if testing else Path.home()/"Library"/"Application Support"/"Oxiranyl"/"SolventMD"
    os.umask(0o077)
    try:
        line = stream.readline(72*1024*1024 + 1)
        require(len(line) <= 72*1024*1024 and line.endswith(b"\n"), "Invalid or oversized solvent request.")
        req=json.loads(line)
        require(req["v"]==1 and req["seq"]==1, "Invalid solvent command.")
        revision=digest(req)
        def reply(data,more=False):
            packet=dict(v=1,seq=1,sid=req["sid"],revision=revision,more=more,
                        data=dict(revision=revision,**data))
            raw=encode(packet).encode()
            require(len(raw)<16*1024*1024-1,"Display limit exceeded. Results remain on disk.")
            out.write(raw+b"\n")
            out.flush()
        op=req["op"]
        if op == "devices":
            result = dict(compute=device.comparison(root))
        elif op == "benchmark":
            require(req.get("confirmed") is True, "Authorize the synthetic comparison.")
            result = dict(compute=device.benchmark(root,lambda phase:reply(dict(preview=dict(
                benchmark=True,phase=phase,thermal=device.thermal())),True)))
        elif op == "prepare":
            require(req.get("confirmed") is True, "Review chemistry before local preparation.")
            from .dock_prepare import prepare
            result = prepare(req["study"], req["index"], req["histidines"])
        elif op=="catalog":
            result=dict(studies=catalog(root))
        elif op in ("inspect", "motion", "probe"):
            from .solvent_inspector import inspect
            with study(root, req["key"]) as db:
                db.execute("BEGIN")
                state, _ = restore(db, req["key"])
                require(state["leg"] > 0 and req["viewRevision"] == view_revision(db, state),
                        "Study changed. Reopen it before analysis.")
                custom = prepared_study(db, state["plan"])
                doc, system = custom[:2] if custom else solvent.solute(state["plan"])
                require(doc["revision"] == state["info"]["soluteSHA"], "Solute identity changed.")
                result = dict(viewRevision=req["viewRevision"])
                if op == "inspect":
                    result["inspector"] = inspect(db, doc, system, state, req["residue"])
                else:
                    from . import ligand_motion, solvent_metrics
                    motion = ligand_motion.describe(doc, req["sample"])
                    n = state["plan"]["intervals"] + 1
                    if op == "probe":
                        from . import solvent_probe
                        result["probe"] = solvent_probe.selection(doc["topology"], req["residue"],
                                                                  req["path"], req["triple"], req["sample"])
                    for i in range(state["leg"]):
                        records = [] if op == "probe" else None
                        frames = solvent_metrics.checked_frames(db, doc["topology"]["atoms"], i, n, records)
                        if records is not None:
                            solvent_probe.measure(result["probe"], doc, frames, records)
                        ligand_motion.append(motion, doc, frames)
                    result["motion"] = motion
        elif op=="views":
            result=playback(root,req["key"],req["viewRevision"],req["left"],req["right"],req["focus"])
        elif op=="load":
            result=load(root,req["key"],req.get("left",0),req.get("right"),req.get("focus"))
        else:
            require(op in ("start","resume") and req.get("confirmed") is True,
                    "Review and authorize the solvent protocol.")
            timer = RunTimer(req.get("pauseMinutes", 0))
            require(op != "resume" or not {"threads", "plan","compute","comparison"}.intersection(req),
                    "Resume uses the original CPU mode and protocol.")
            if op == "start":
                req["plan"] = device.resolve(root,req["plan"],req.get("compute","CPU"),req.get("comparison"))
            key = (start(root, req["plan"], req.get("package"), req.get("reviewed"))
                   if op == "start" else req["key"])
            result=execute(root,key,lambda p:reply(dict(preview=p),True),timer)
        reply(result)
    except Exception as exc:
        message=str(exc) if isinstance(exc,ValueError) and "/" not in str(exc) else (
            "Could not continue the solvent study. Check the runtime, storage and saved state.")
        out.write(encode(dict(error=message[:180])).encode()+b"\n")
        out.flush()
