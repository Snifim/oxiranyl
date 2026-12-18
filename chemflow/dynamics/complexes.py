"""Fixed-topology, nonperiodic complexes. Geometry alone never supplies parameters."""
from collections import defaultdict
import math
import numpy as np

from .records import digest, require
from .simulate import prepared


def attach(job):
    """Verify an explicitly reviewed AMBER pair and the original heavy-atom correspondence."""
    import openmm as mm
    from openmm import app, unit
    from scipy.spatial import cKDTree
    require(job.get('reviewed') is True and job.get('confirmed') is True and mm.__version__=='8.6.1',
            'Confirm review of topology, protonation, stereochemistry, atom mapping and parameters.')
    source=job['source']
    code=job['ligand']
    require(isinstance(code,str) and code.isalnum() and 1<=len(code)<=8 and
            not any(x in (str(source)+code).upper() for x in ['8P0T','CP-17','CP17','X5C']),
            'Choose a unique noncovalent ligand. CP-17 is blocked.')
    top,system,pos,inputs=prepared(app,job,refinement=True)
    n=top.getNumAtoms()
    require(n==system.getNumParticles() and not system.usesPeriodicBoundaryConditions() and
            system.getNumConstraints()==0 and all(not system.isVirtualSite(i) and
            system.getParticleMass(i)>0*unit.dalton for i in range(n)),'Unsupported particles or constraints.')
    ligand=[r for r in top.residues() if r.name==code]
    require(len(ligand)==1,'Ligand residue must occur exactly once.')
    lig={a.index for a in ligand[0].atoms()}
    require(1<len(lig)<n and lig==set(range(n-len(lig),n)),
            'Provide a prepared complex with the single ligand last in AMBER order.')
    bonds=[[a.index,b.index,1] for a,b in top.bonds()]
    require(bonds and not any((i in lig)!=(j in lig) for i,j,_ in bonds),
            'Covalent or ambiguous ligand link.')
    x=np.array(pos.value_in_unit(unit.angstrom))
    require(np.isfinite(x).all() and abs(x).max()<1e4 and not cKDTree(x).query_pairs(.3)
            and all(.4<np.linalg.norm(x[i]-x[j])<3 for i,j,_ in bonds),
            'Overlapping atoms or incorrect AMBER bond geometry.')
    atoms=[]
    for a in top.atoms():
        require(a.element and a.name.isprintable() and ':' not in a.name and a.residue.name.upper()!='X5C',
                'Unresolved element, identity or unsupported residue.')
        chain='B' if a.index in lig else 'A'
        atoms.append(dict(id=f'{chain}:{a.residue.index+1}:{a.name}',residue=a.residue.name,
                          element=a.element.symbol,sourceIndex=a.index))
    require(len(set(a['id'] for a in atoms))==n and
            all(any(a['element']=='H' for a in group) for group in (atoms[:-len(lig)],atoms[-len(lig):])),
            'Require unique atom names and explicit receptor and ligand hydrogens.')
    # Do not reorder a ligand or infer correspondence from element alone.
    # Match by deposited residue and atom names AND positions in the unchanged protein frame.
    original=job.get('mapping')
    if original is not None:
        require(type(original) is list and original,'An empty pose map is not valid.')
        heavy=[i for i,a in enumerate(atoms) if a['element']!='H']
        require(len(heavy)==len(original),'Prepared heavy atom count differs from the selected pose.')
        used=set()
        tree=cKDTree(x[heavy])
        for row in original:
            hits=tree.query_ball_point(row['xyz'],.025)
            require(len(hits)==1,'Expected one prepared atom at each saved position (0.025 Å).')
            i=heavy[hits[0]]
            a=atoms[i]
            require(i not in used and a['element']==row['element'] and (i in lig)==row['ligand']
                    and (i in lig or (a['residue']==row['residue'] and a['id'].split(':')[-1]==row['name'])),
                    'Atom identity or ligand assignment changed. No automatic repair.')
            used.add(i)
            a['origin']=row['id']
            a['poseIndex']=row.get('index')
        inputs['mappedHeavy']=digest(original)
    nb,=[f for f in system.getForces() if isinstance(f,mm.NonbondedForce)]
    require(all(f.getForceGroup()==0 for f in system.getForces()) and
            nb.getNonbondedMethod()==mm.NonbondedForce.NoCutoff and nb.getNumParticleParameterOffsets()==0
            and all((int(a) in lig)==(int(b) in lig)
                    for a,b,*_ in (nb.getExceptionParameters(i) for i in range(nb.getNumExceptions()))),
            'Unsupported nonbonded terms or interchain exceptions.')
    info=dict(system=digest(mm.XmlSerializer.serialize(system)),field='User-reviewed AMBER',
              openmm=mm.version.full_version,platform='CPU',threads=1,boundary='vacuum NoCutoff',
              partialCharges_e=[nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(n)])
    require(isinstance(source,str) and 1<=len(source)<=500,"Invalid source.")
    graph=dict(assembly=source,source=inputs,poseEvidence=job.get('evidence'),kind='amber',atoms=atoms,bonds=bonds,ligand='B',
               units='angstrom',frame='prepared',split=n-len(lig),connectivityOnly=True)
    doc=dict(topology=graph,revision=digest(graph),xyz=x.tolist(),original=digest(x.tolist()))
    return doc,(system,info)


def region(doc, mode, selected=()):
    """Define a fixed set from the immutable original, never the dragged geometry."""
    from scipy.spatial import cKDTree
    atoms=doc['topology']['atoms']
    split=doc['topology'].get('split',len(atoms)//2)
    x=np.array(doc['xyz'])
    active=set()
    if mode in ('side','pocket'):
        ligand=[i for i in range(split,len(x)) if atoms[i]['element']!='H']
        dist=cKDTree(x[ligand]).query(x[:split])[0]
        for i in range(split):
            if dist[i]<=5. and atoms[i]['element']!='H':
                active.add(atoms[i]['id'].rsplit(':',1)[0])
    if selected:
        require(isinstance(selected,list) and set(selected)<=active,'Select residues in the original pocket.')
        active=set(selected)
    names={i for i,a in enumerate(atoms[:split]) if a['id'].split(':')[-1] in ('CA','C','O','N','OXT')}
    for i,j,_ in doc['topology']['bonds']:
        if i in names and atoms[j]['element']=='H': names.add(j)
        if j in names and atoms[i]['element']=='H': names.add(i)
    return [0 if i>=split or mode in ("free","rigid") else 150 if (mode=='all' or
            (a['id'].rsplit(':',1)[0] in active and (mode=='pocket' or i not in names))) else 15000
            for i,a in enumerate(atoms)]


def pair_terms(ctx, doc, x):
    """Direct interchain NoCutoff Coulomb + LJ terms, restricted to these additive models."""
    import openmm as mm
    from openmm import unit
    nb,=[f for f in ctx.getSystem().getForces() if isinstance(f,mm.NonbondedForce)]
    atoms=doc['topology']['atoms']
    n=doc['topology'].get('split',len(x)//2)
    def params(i):
        q,s,e=nb.getParticleParameters(i)
        return q.value_in_unit(unit.elementary_charge),s.value_in_unit(unit.nanometer),e.value_in_unit(unit.kilojoule_per_mole)
    q,s,e=np.asarray([params(i) for i in range(len(x))]).T
    sums=defaultdict(lambda:np.zeros(2))
    for start in range(0,n,128):
        ix=slice(start,min(n,start+128))
        r=np.linalg.norm(x[ix,None,:]-x[None,n:,:],axis=-1)*.1
        require(r.min()>.025,'Interchain overlap.')
        sr6=((s[ix,None]+s[None,n:])/(2*r))**6
        elec=(138.935456*q[ix,None]*q[None,n:]/r).sum(axis=1)
        lj=(4*np.sqrt(e[ix,None]*e[None,n:])*(sr6**2-sr6)).sum(axis=1)
        for j,(a,b) in enumerate(zip(elec,lj)):
            sums[atoms[start+j]['id'].rsplit(':',1)[0]]+=[a,b]
    return {k:v.tolist() for k,v in sums.items()}


class Timeline:
    """Keep first and last plus a bounded decimation of actual optimizer or MD reports."""
    def __init__(self, base, potential, emit=None, md=False):
        self.limit=min(121,360000//len(base))
        self.rows=[]
        self.stride=1
        self.emit=emit
        self.md=md
        self.add(0,np.array(base),potential,force=True)

    def add(self,index,x,energy,force=False):
        if not force and index%self.stride:return
        if len(self.rows)>=self.limit:
            self.rows=self.rows[::2]
            self.stride*=2
        require(np.isfinite(x).all() and math.isfinite(energy),'Invalid preview.')
        import base64
        row=dict(step=index,energy=energy,positions=base64.b64encode(np.array(x,dtype='<f4').tobytes()).decode())
        if self.rows and self.rows[-1]['step']==index:self.rows.pop()
        self.rows.append(row)
        if self.emit:self.emit(row)


def dynamics(engine,base,req,emit):
    import openmm as mm
    from openmm import unit
    from .refinement import positions, check_geometry, energy
    seed,temp,steps=[req[k] for k in ('seed','temperature','steps')]
    n=len(base)
    require(all(type(z) is int for z in (seed,temp,steps)) and 0<seed<2147483646
            and 50<=temp<=400 and 20<=steps<=2000 and steps*n*n<=8e9,
            'Check seed, temperature or system size. Reduce steps for large systems.')
    sys=mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(engine.ctx.getSystem()))
    # Set every restraint explicitly. No stale cursor target or velocities.
    ks=region(engine.doc,req['mode'],req.get('mobile',[]))
    for f in sys.getForces():
        if f.getForceGroup() in (1,2):
            for i,k in enumerate(ks):
                f.setParticleParameters(i,i,[k if f.getForceGroup()==1 else 0,* (np.array(engine.doc['xyz'][i])*.1)])
    integrator=mm.LangevinMiddleIntegrator(temp*unit.kelvin,1/unit.picosecond,.0005*unit.picoseconds)
    integrator.setRandomNumberSeed(seed)
    ctx=mm.Context(sys,integrator,mm.Platform.getPlatformByName("CPU"),{"Threads":"1","DeterministicForces":"true"})
    ctx.setPositions(np.asarray(base)*.1)
    ctx.setVelocitiesToTemperature(temp*unit.kelvin, seed+1)
    stride=max(1,math.ceil(steps/min(100,360000//n-2)))
    timeline=Timeline(base,energy(ctx),emit,True)
    for start in range(0,steps,stride):
        count=min(stride,steps-start)
        integrator.step(count)
        end=positions(ctx)
        check_geometry(engine.doc,end)
        if engine.rigid:
            split=engine.doc["topology"].get("split",n//2)
            require(np.allclose(end[:split],base[:split],atol=1e-5,rtol=0),"Receptor moved during rigid MD.")
        timeline.add(start+count,end,energy(ctx),True)
    from .analysis import geometry
    import base64
    graph=engine.doc['topology']
    atoms=[[a['id'],a['element'],a['id'].rsplit(':',1)[0]] for a in graph['atoms']]
    samples=np.stack([np.frombuffer(base64.b64decode(r['positions']),dtype='<f4').reshape(n,3) for r in timeline.rows])
    contacts,hb,_,_=geometry(samples,atoms,[b[:2] for b in graph['bonds']],
                             list(range(graph.get('split',n//2),n)),include_frames=True)
    for row in hb:
        row['pair']=' · '.join(atoms[i][0] for i in row['atoms'])
    return dict(xyz=end.tolist(),occupancy=dict(contacts=contacts,hydrogen=hb),parameters=engine.info,method='LangevinMiddle',timestepFs=.5,
                frictionPerPs=1,temperature=temp,seed=seed,steps=steps,units='kJ/mol',
                samples=timeline.rows,trace=[r['energy'] for r in timeline.rows],
                physical=energy(ctx,1),boundary=energy(ctx,2),tug=0.,total=energy(ctx),
                initial=timeline.rows[0]['energy'],pairTerms=pair_terms(ctx,engine.doc,end))
