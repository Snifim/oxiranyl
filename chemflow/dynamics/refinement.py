"""Isolated synthetic refinement. No coordinate inputs, user force fields or reactive chemistry."""
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

from .records import digest, require

VERSION = 1
LIMIT = 262144
TYPES = ("thiols", "disulfide")
# Fixed atom identities, coordinates and bond orders are generated once by
# tests/make_refinement_fixture.py. No runtime embedding or protein preparation.
SOURCE = "bf8b6d8cbe5fe47c4647199c15e8a8407edc6ca61278472ca20a5b719cec9119"


def rotate(points, origin, axis, degrees):
    axis = np.asarray(axis, dtype=float)
    axis = axis / np.linalg.norm(axis)
    r = points - origin
    a = math.radians(degrees)
    return origin + r*math.cos(a) + np.cross(axis, r)*math.sin(a) + np.outer(
        r@axis, axis)*(1-math.cos(a))


def fixture(kind):
    require(kind in TYPES, "Unsupported system. CP-17 and imported products are blocked.")
    raw = Path(__file__).with_name('gcg.json').read_text(encoding='ascii')
    require(digest(raw)==SOURCE, "Changed synthetic input.")
    data = json.loads(raw)
    product = kind == "disulfide"
    atoms, xyz, bonds = [], [], []
    sulfur = []
    for chain in ("A", "B"):
        ids = {}
        points = np.array(data["xyz_A"])
        if product:
            # The preformed disulfide model is a distinct graph, never a transition.
            points = rotate(points, np.zeros(3), [1,0,0], 180)
            points = rotate(points, np.zeros(3), [0,1,0], 13.8)
            if chain=="B":
                points = rotate(points, np.zeros(3), [1,0,0], 180)
                points = rotate(points, np.zeros(3), [0,0,1], 90)
                points[:,2] += 2.038
        elif chain=="B":
            points[:,1] += 5.2
        for i,(num,res,name,el,charge,tag) in sorted(enumerate(data["atoms"]),key=lambda row:row[1][0]):
            if product and name=="HG":
                continue
            ids[i] = len(atoms)
            atoms.append(dict(id=f"{chain}:{num}:{name}",residue=res,element=el,
                              charge=charge,stereo=tag,sourceIndex=i))
            xyz.append(points[i].tolist())
        sulfur.append(ids[9])
        bonds.extend([ids[i],ids[j],order] for i,j,order in data["bonds"] if i in ids and j in ids)
    if product:
        bonds.append([*sulfur,1])
    graph = dict(assembly="synthetic-GCG-pair",kind=kind,source=SOURCE,atoms=atoms,
                 bonds=bonds,ligand="B",units="angstrom",frame="synthetic/1")
    return dict(topology=graph,revision=digest(graph),xyz=xyz,original=digest(xyz))


def build(doc):
    os.environ.pop("OPENMM_PLUGIN_DIR",None)
    import openmm as mm
    from openmm import app, unit
    require(mm.__version__=="8.6.1","Requires bundled OpenMM 8.6.1.")
    top = app.Topology()
    residues, chains, particles = {}, {}, []
    for a in doc["topology"]["atoms"]:
        c,n,name=a["id"].split(":")
        if c not in chains:
            chains[c]=top.addChain(c)
        if (c,n) not in residues:
            residues[c,n]=top.addResidue(a["residue"],chains[c],n)
        particles.append(top.addAtom(name,app.element.get_by_symbol(a["element"]),residues[c,n]))
    for i,j,_ in doc["topology"]["bonds"]:
        top.addBond(particles[i],particles[j])
    ff = app.ForceField("amber14/protein.ff14SB.xml")
    system = ff.createSystem(top,nonbondedMethod=app.NoCutoff, constraints=None,
                             rigidWater=False, removeCMMotion=False)
    require(system.getNumParticles()==len(particles) and system.getNumConstraints()==0,
            "Unsupported topology.")
    nb, = [f for f in system.getForces() if isinstance(f,mm.NonbondedForce)]
    info = dict(system=digest(mm.XmlSerializer.serialize(system)),field="AMBER ff14SB",
                openmm=mm.version.full_version,platform="CPU",threads=1, boundary="vacuum NoCutoff",
                partialCharges_e=[nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                                  for i in range(len(particles))])
    return system, info


def context(system):
    import openmm as mm
    # Required Context owner. No integrator steps are taken during minimization.
    return mm.Context(system,mm.VerletIntegrator(.001),mm.Platform.getPlatformByName("CPU"),
                      {"Threads":"1","DeterministicForces":"true"})


def check_geometry(doc, xyz):
    original = np.array(doc["xyz"])
    require(xyz.shape==original.shape and np.isfinite(xyz).all() and np.max(abs(xyz-original))<(20 if doc["topology"]["kind"]=="disulfide" else 10),
            "Invalid coordinates. Previous frame retained.")
    for i,j,_ in doc["topology"]["bonds"]:
        ratio = np.linalg.norm(xyz[i]-xyz[j])/np.linalg.norm(original[i]-original[j])
        require(.75 < ratio < 1.25, "Bond distortion. Reduce displacement.")
    idx = {a["id"]:i for i,a in enumerate(doc["topology"]["atoms"])}
    for chain in ("A","B"):
        n,ca,c,cb = [idx[f"{chain}:2:{name}"] for name in ("N","CA","C","CB")]
        def sign(x):
            return np.linalg.det(x[[n,c,cb]]-x[ca])
        require(sign(original)*sign(xyz)>0, "Cysteine stereochemistry changed.")


def positions(ctx):
    from openmm import unit
    return ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)


def energy(ctx, groups=-1):
    from openmm import unit
    return ctx.getState(getEnergy=True, groups=groups).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


class Relax:
    """Only the two unlinked synthetic peptides may enter interactive minimization."""
    def __init__(self, doc):
        system,self.info = build(doc)
        import openmm as mm
        require(doc["topology"]["kind"]=="thiols", "Product minimization unavailable.")
        # Huber spring, quadratic to 0.1 nm and linear beyond it. k <= 4000.
        self.tug = mm.CustomExternalForce(
            "0.5*k*(min(r,0.1)^2+0.2*max(0,r-0.1)); r=sqrt((x-tx)^2+(y-ty)^2+(z-tz)^2+1e-20)")
        self.env = mm.CustomExternalForce("0.5*k*((x-tx)^2+(y-ty)^2+(z-tz)^2)")
        for group,force in enumerate((self.env,self.tug),1):
            force.setForceGroup(group)
            for key in ("k","tx","ty","tz"):
                force.addPerParticleParameter(key)
            for i in range(len(doc["xyz"])):
                force.addParticle(i,[0.,0.,0.,0.])
            system.addForce(force)
        self.ctx = context(system)
        self.doc = doc

    def minimize(self, base, req):
        import openmm as mm
        from openmm import unit
        require(req["mode"] in ("ligand","side","all"), "Invalid flexibility.")
        k = req["k"]
        require(type(k) is int and 0<=k<=4000, "Invalid restraint.")
        ids = req["ids"]
        atoms = self.doc["topology"]["atoms"]
        require(isinstance(ids,list) and 1<=len(ids)<=len(atoms)//2 and
                all(type(i) is int and len(atoms)//2<=i<len(atoms) for i in ids)
                and len(set(ids))==len(ids), "Select ligand atoms only.")
        delta=np.asarray(req["delta"],dtype=float)
        require(delta.shape==(3,) and np.linalg.norm(delta)<=2.00001, "Move at most 2 Å.")
        x=np.array(base)
        self.ctx.setPositions(x*.1)
        for i,a in enumerate(atoms):
            chain,res,name = a["id"].split(":")
            free = req["mode"]=="all" or (req["mode"]=="side" and res=="2"
                and name not in ("N","CA","C","O","H20","H21"))
            # Keep whole surroundings, with restrained boundary and weak reference support.
            stiffness = (0 if chain=="B" else 150 if free else 15000)
            self.env.setParticleParameters(i,i,[stiffness,* (np.array(self.doc["xyz"][i])*.1)])
            self.tug.setParticleParameters(i,i,[k if i in ids else 0,*((x[i]+delta)*.1)])
        for force in (self.env,self.tug):
            force.updateParametersInContext(self.ctx)
        before = energy(self.ctx)
        trace=[]
        class Monitor(mm.MinimizationReporter):
            def report(self, iteration, coords, gradient, args):
                val = args["system energy"]
                require(math.isfinite(val), "Nonfinite energy.")
                trace.append(val)
                return len(trace)>=1500
        mm.LocalEnergyMinimizer.minimize(self.ctx, 5., 1500, Monitor())
        end = positions(self.ctx)
        check_geometry(self.doc,end)
        components=[energy(self.ctx,1<<g) for g in range(3)]
        total=energy(self.ctx)
        require(all(math.isfinite(v) for v in [before,total,*components]) and total<=before+1e-4
                and abs(sum(components)-total)<.01, "Unstable energy. Previous frame retained.")
        def forces(mask):
            state=self.ctx.getState(getForces=True,groups=mask)
            return state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        residual=float(np.sqrt(np.mean(forces(-1)**2)))
        pull=forces(4)
        require(math.isfinite(residual) and np.max(np.linalg.norm(pull,axis=1))<=400.001,
                "Force limit exceeded.")
        from .analysis import geometry
        mapped = [[a["id"], a["element"], a["id"].rsplit(":",1)[0]] for a in atoms]
        edges = [b[:2] for b in self.doc["topology"]["bonds"]]
        hits = geometry([end], mapped, edges, list(range(len(atoms)//2,len(atoms))))[1]
        hydrogen=[]
        for hit in hits:
            d,h,a=hit["atoms"]
            u,v=end[d]-end[h],end[a]-end[h]
            cos=np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v))
            hydrogen.append(dict(pair=" · ".join(atoms[i]["id"] for i in (d,h,a)),
                                 distance=float(np.linalg.norm(v)), angle=math.degrees(math.acos(np.clip(cos,-1,1)))))
        return dict(xyz=end.tolist(),parameters=self.info,hydrogen=hydrogen,iterations=len(trace),trace=[before]+trace,
                    initial=before,total=total,physical=components[0],boundary=components[1],
                    tug=components[2],pull=pull[ids].tolist(),rms=residual,converged=residual<=5.,
                    units="kJ/mol, kJ/mol/nm",method="L-BFGS",tolerance=5.,maxIterations=1500)


def scan(doc):
    """Fixed product, two torsions only. The product is a separate, closed fixture."""
    require(doc["topology"]["kind"]=="disulfide", "Preformed synthetic product required.")
    system,info=build(doc)
    ctx=context(system)
    graph=doc["topology"]
    idx={a["id"]:i for i,a in enumerate(graph["atoms"])}
    a,b,cb=[idx[s] for s in ("A:2:SG","B:2:SG","B:2:CB")]
    require([a,b,1] in graph["bonds"] and [cb,b,1] in graph["bonds"], "Missing linkage.")
    x=np.array(doc["xyz"])
    ligand=np.arange(len(x)//2,len(x))
    rows=[]
    # Never read a target pose or use an RMSD in the scoring path.
    for phi in range(0,360,30):
        y=x.copy()
        y[ligand]=rotate(x[ligand],x[b],x[b]-x[a],phi)
        for chi in range(0,360,60):
            z=y.copy()
            z[ligand]=rotate(y[ligand],y[b],y[cb]-y[b],chi)
            require(np.allclose(z[b],x[b],rtol=0,atol=1e-8), "Moving anchor.")
            check_geometry(doc,z)
            ctx.setPositions(z*.1)
            e=energy(ctx)
            require(math.isfinite(e), "Nonfinite energy.")
            rows.append(dict(phi=phi,chi=chi,total=e,xyz=z.tolist()))
    rows.sort(key=lambda row:row["total"])
    return dict(parameters=info,poses=rows[:10],evaluated=len(rows),
                rotors=[[a,b],[b,cb]],anchor=b,units="kJ/mol",reference=None,
                scope="Synthetic fixed disulfide torsion search",promotion=False)


class Session:
    def __init__(self):
        self.doc=self.engine=self.sid=None
        self.seq=0
        self.frames={}
        self.events={}

    def accept(self, request):
        op=request["op"]
        sid=request["sid"]
        seq=request["seq"]
        require(type(request["v"]) is int and request["v"]==VERSION and isinstance(sid,str) and 1<=len(sid)<=64
                and (self.sid is None or self.sid==sid) and type(seq) is int
                and seq==self.seq+1,"Stale or invalid session.")
        self.sid,self.seq=sid,seq
        if op=="replay":
            require(seq==1 and self.doc is None, "Start a fresh session.")
            record=request["record"]
            require(record["schema"]=="oxiranyl-refinement/1", "Unsupported checkpoint.")
            self.doc=fixture(record["kind"])
            require(record["revision"]==self.doc["revision"] and record["original"]==self.doc["original"],
                    "Mismatched reference.")
            result=record["result"]
            saved=result.get("sha256")
            require(result["revision"]==self.doc["revision"]
                    and digest({k:v for k,v in result.items() if k!="sha256"})==saved,
                    "Changed checkpoint.")
            if record["kind"]=="disulfide":
                frames=result["poses"]
                require(len(frames)==10 and result["evaluated"]==72 and result["reference"] is None,
                        "Invalid scan.")
            else:
                frames=[result]
                require(result["command"]["base"]==digest(result["start"])
                        and result["frame"]==digest(result["xyz"])
                        and len(result["trace"])<=1501 and len(result["events"])<=32
                        and result["events"][-1]["frame"]==result["frame"],
                        "Invalid minimization record.")
                check_geometry(self.doc,np.asarray(result["start"],dtype=float))
            for frame in frames:
                check_geometry(self.doc,np.asarray(frame["xyz"],dtype=float))
                require(math.isfinite(frame["total"]), "Invalid result.")
            self.seq=-1  # Replay never receives a computational request.
            return dict(**self.doc,replay=result,exportedBy=record["exportedBy"])
        if op=="open":
            require(self.doc is None and seq==1, "Start a fresh session.")
            self.doc=fixture(request["kind"])
            self.frames[self.doc["original"]]=self.doc["xyz"]
            self.events[self.doc["original"]]=[]
            return self.doc
        require(self.doc is not None and request["revision"]==self.doc["revision"],
                "Topology changed. Reopen the session.")
        require(seq<=33,"Session budget exhausted.")
        require(request.get("confirmed") is True, "Review and authorize this calculation.")
        if op=="scan":
            result=scan(self.doc)
            result["revision"]=self.doc["revision"]
            result["sha256"]=digest(result)
            return result
        require(op=="minimize" and self.doc["topology"]["kind"]=="thiols",
                "Only synthetic unlinked peptides support refinement.")
        base=request["base"]
        require(base in self.frames, "Expired frame. Restore original.")
        if self.engine is None:
            self.engine=Relax(self.doc)
        result=self.engine.minimize(self.frames[base],request)
        result["frame"]=digest(result["xyz"])
        result["command"]={k:request[k] for k in ("seq","ids","delta","k","mode","base")}
        result["revision"]=self.doc["revision"]
        result["start"]=self.frames[base]
        result["events"]=self.events[base]+[dict(**result["command"],frame=result["frame"],
                                              iterations=result["iterations"],simulationStep=None)]
        result["sha256"]=digest(result)
        self.frames[result["frame"]]=result["xyz"]
        self.events[result["frame"]]=result["events"]
        return result


def serve(stream, out):
    session=Session()
    while True:
        raw=stream.readline(LIMIT+1)
        if not raw or len(raw)>LIMIT or not raw.endswith(b'\n'):
            return
        try:
            job=json.loads(raw)
            data=session.accept(job)
            reply=dict(v=VERSION,sid=session.sid,seq=job["seq"],data=data,
                       revision=session.doc["revision"])
            encoded=json.dumps(reply,allow_nan=False,separators=(',',':')).encode()
            require(len(encoded)<LIMIT, "Response too large.")
        except Exception as exc:
            # Close on errors. No retry, partial frame, arbitrary exception or path in replies.
            msg=str(exc)[:180] if type(exc)==ValueError else "Session stopped. Check the packaged runtime."
            out.write(json.dumps({"error":msg}).encode()+b'\n')
            out.flush()
            return
        out.write(encoded+b'\n')
        out.flush()
