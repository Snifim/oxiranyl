"""Explicit offline checks only. See docs/dynamics.md for scope and prerequisites."""
import json
import unittest
from pathlib import Path

import numpy as np
from chemflow.dynamics import process
from chemflow.dynamics.records import data, digest, reopen, check_record
from chemflow.dynamics.analysis import align, groups, geometry


def model(x):
    return "".join(f"ATOM  {i:5}  CA  ALA A{i:4}    {a:8.3f}{b:8.3f}{c:8.3f}  1.00  0.00           C  \n"
                   for i,(a,b,c) in enumerate(x,1))


def synthetic_amber():
    """Minimal synthetic three-site water, solely to exercise AMBER parsing."""
    text = "%VERSION  VERSION_STAMP = V0001.000  DATE = 01/01/01  00:00:00\n"
    def block(flag, values, kind="I"):
        nonlocal text
        fmt,k,count = {"I":("10I8","8d",10),"A":("20a4","<4",20),"E":("5E16.8","16.8E",5)}[kind]
        text += f"%FLAG {flag}\n%FORMAT({fmt})\n"
        for i in range(0,len(values),count):
            text += "".join(format(x,k) for x in values[i:i+count])+"\n"
        if not values:
            text+="\n"
    block("TITLE",["TEST"],"A")
    block("POINTERS",[3,2,2,0,1,0,0,0,0,0,4,1,0,0,0,1,1,0,2,0,0,0,0,0,0,0,0,0,3,0,0])
    block("ATOM_NAME",["O","H1","H2"],"A")
    block("ATOMIC_NUMBER",[8,1,1])
    block("MASS",[15.999,1.008,1.008],"E")
    block("CHARGE",[-15.1974,7.5987,7.5987],"E")
    block("ATOM_TYPE_INDEX",[1,2,2])
    block("AMBER_ATOM_TYPE",["OW","HW","HW"],"A")
    block("NONBONDED_PARM_INDEX",[1,2,2,3])
    block("RESIDUE_LABEL",["WAT"],"A")
    block("RESIDUE_POINTER",[1])
    block("NUMBER_EXCLUDED_ATOMS",[2,1,1])
    block("EXCLUDED_ATOMS_LIST",[2,3,3,0])
    block("BOND_FORCE_CONSTANT",[553.],"E")
    block("BOND_EQUIL_VALUE",[.9572],"E")
    block("BONDS_INC_HYDROGEN",[0,3,1,0,6,1])
    block("ANGLE_FORCE_CONSTANT",[100.],"E")
    block("ANGLE_EQUIL_VALUE",[1.824218],"E")
    block("ANGLES_INC_HYDROGEN",[3,0,6,1])
    block("LENNARD_JONES_ACOEF",[582000.,0.,0.],"E")
    block("LENNARD_JONES_BCOEF",[595.,0.,0.],"E")
    for name in ["DIHEDRAL_FORCE_CONSTANT","DIHEDRAL_PHASE","DIHEDRAL_PERIODICITY","HBOND_ACOEF","HBOND_BCOEF"]:
        block(name,[],"E")
    for name in ["BONDS_WITHOUT_HYDROGEN","ANGLES_WITHOUT_HYDROGEN","DIHEDRALS_INC_HYDROGEN","DIHEDRALS_WITHOUT_HYDROGEN"]:
        block(name,[])
    xyz = "Water\n     3\n"+"".join(f"{x:12.7f}" for x in [0,0,0,.9572,0,0])+"\n"+"".join(
        f"{x:12.7f}" for x in [-.24,.9266,0])+"\n"
    return text,xyz


JOB = dict(mode="md",source="demo",confirmed=True,temperature=298,steps=100,stride=5,seed=17001)
POINTS = np.array([[0,0,0],[3,0,0],[0,3,0],[0,0,3],[3,3,0],[3,0,3]],float)


class Motion(unittest.TestCase):
    def test_contacts_and_candidates(self):
        atoms = [["N","N","donor"],["H","H","donor"],["O","O","acceptor"],["C","C","acceptor"]]
        frames = np.array([[[0,0,0],h,[3,0,0],[4,0,0]] for h in ([1,0,0],[0,1,0])],float)
        contacts, hb, supported, _ = geometry(frames,atoms,[[0,1],[2,3]],[0,1])
        self.assertTrue(supported)
        self.assertEqual(contacts,[{"count":2,"residue":"acceptor"}])
        self.assertEqual(hb,[{"count":1,"atoms":[0,1,2]}])
        self.assertEqual(geometry(frames,atoms,[[2,3]],[0,1])[1:3],([],False))

    def test_alignment_and_deformation(self):
        x = np.array([POINTS,POINTS@np.array([[0,1,0],[-1,0,0],[0,0,1]])+5])
        x[1,5,2] += 3
        g = groups(align(x,[0,1,2,3]),{"fixed":[0,1,2,3],"mobile":[5]})
        self.assertEqual(g["fixed"]["rmsd"],[0,0])
        self.assertEqual(g["mobile"]["rmsd"],[0,3])
        self.assertAlmostEqual(g["mobile"]["meanSpread"],1.5)
        with self.assertRaises(ValueError):
            align(np.zeros_like(x),[0,1,2])

    def test_saved_leaders(self):
        d = process({"mode":"cp"})
        g = d["analysis"]["groups"]
        saved = data("tv-results.json")["variants"]["parent"]["runs"]
        np.testing.assert_allclose(g["Mapped scaffold"]["experiment"],[s["rmsd"] for s in saved],atol=.002)
        self.assertNotIn("experiment",g["Epoxyketone"])
        self.assertEqual(d["analysis"]["fragmentContacts"]["Whole ligand"],d["analysis"]["contacts"])
        for row in d["analysis"]["fragmentContacts"]["Trp 1"]:
            self.assertIn(row["count"],[1,2,3])
        self.assertNotIn("timePs",d["record"])
        self.assertTrue(set(g)>= {"Trp 1","Trp 2","Phe","Backbone"})
        self.assertEqual(process({"mode":"abl"})["analysis"]["frames"],6)
        print("CP-17",d["recordSHA256"],g["Mapped scaffold"]["experiment"])

    def test_synthetic_study(self):
        s = json.loads(Path("examples/tutorial/07-repeated-study.json").read_text())
        d = process(dict(mode="custom",study=s))
        self.assertEqual(len(d["record"]["frames"]),len(s["poses"]))
        leaders = process(dict(mode="custom",study=s,leaders=True))
        self.assertEqual(leaders["analysis"]["frames"],3)
        self.assertEqual(leaders["record"]["atoms"][1][1],"O")
        s["poses"][1]["atoms"][0][0]="X"
        with self.assertRaises(ValueError):
            process(dict(mode="custom",study=s))

    def test_pdb_and_replay(self):
        text = "".join("MODEL\n"+model(p)+"ENDMDL\n" for p in [POINTS,POINTS+3])
        d = process(dict(mode="import",text=text,align=True))
        self.assertEqual(d["analysis"]["groups"]["All atoms"]["rmsd"],[0,0])
        self.assertNotIn("timePs",d["record"])
        d["analysis"]["frames"]=77
        self.assertEqual(reopen(json.dumps(d))["analysis"]["frames"],2)
        d["record"]["frames"][1][0][0]+=1
        with self.assertRaises(ValueError):
            reopen(json.dumps(d))
        with self.assertRaises(ValueError):
            process(dict(mode="import",text=text.replace("ALA","GLY",1)))

    def test_modes(self):
        a = process(dict(mode="anm",text=model(POINTS),amplitude=2))["record"]
        self.assertAlmostEqual(np.linalg.norm(np.array(a["frames"][12])-POINTS,axis=1).max(),2,places=5)
        self.assertAlmostEqual(np.mean(a["gnm"]),1,places=5)
        self.assertNotIn("timePs",a)
        for x in (np.vstack([POINTS,POINTS+100]), np.column_stack([range(6),np.zeros((6,2))])*3):
            with self.assertRaises(ValueError):
                process(dict(mode="anm",text=model(x)))
        b=process(dict(mode="anm"))["record"]
        self.assertLess(b["residual"],1e-7)
        self.assertTrue(b["spectrum"][6]>1e-7)
        self.assertLess(max(map(abs,b["spectrum"][:6])),1e-7)
        print("1IEP",b["inputSHA256"],len(b["atoms"]),b["residual"])

    def test_run_guards(self):
        for patch in [dict(confirmed=False),dict(stride=6),dict(seed=0),dict(steps=100000),
                      dict(source="pdbqt"),dict(source="amber",topology="bad",coordinates="bad")]:
            with self.assertRaises(ValueError):
                process({**JOB,**patch})

    def test_cpu_water(self):
        a,b = [process(JOB) for _ in range(2)]
        self.assertEqual(a["recordSHA256"],b["recordSHA256"])
        self.assertEqual(a["analysisSHA256"],reopen(json.dumps(a))["analysisSHA256"])
        r=a["record"]
        x=check_record(r)
        self.assertEqual(x.shape,(21,9,3))
        np.testing.assert_allclose(r["timePs"],np.arange(21)*.005,atol=1e-10)
        np.testing.assert_allclose(np.linalg.norm(x[:,0]-x[:,1],axis=1),.9572,atol=.0001)
        self.assertTrue(a["analysis"]["hydrogenSupported"])
        print("Trimer",a["recordSHA256"],r["settings"]["openmm"],r["versions"])
        for key,val in [("timePs",[0]*21),("energy",[float("inf")]*21),("fit",[1,2]),("bonds",[[0,9]])]:
            with self.assertRaises(ValueError):
                check_record({**r,key:val})

    def test_amber_pair(self):
        prm,xyz=synthetic_amber()
        j=dict(JOB,source="amber",topology=prm,coordinates=xyz)
        r=process(j)["record"]
        self.assertEqual(check_record(r).shape,(21,3,3))
        self.assertEqual(r["inputs"]["prmtop"],digest(prm))
        with self.assertRaises(ValueError):
            process(dict(j,coordinates=xyz+"1 1 1\n"))

    def test_analytic_spring(self):
        import openmm as mm
        from openmm import unit
        system=mm.System()
        for _ in range(2):
            system.addParticle(12.)
        spring=mm.HarmonicBondForce()
        spring.addBond(0,1,.1,1000.)
        system.addForce(spring)
        v=mm.VerletIntegrator(.0002)
        c=mm.Context(system,v,mm.Platform.getPlatformByName("CPU"),{"Threads":"1"})
        c.setPositions([[0,0,0],[.15,0,0]])
        state=c.getState(getForces=True,getEnergy=True)
        e=unit.kilojoule_per_mole
        self.assertAlmostEqual(state.getPotentialEnergy().value_in_unit(e),1.25,places=6)
        self.assertAlmostEqual(state.getForces()[0][0].value_in_unit(e/unit.nanometer),50.,places=6)
        energies=[]
        for _ in range(41):
            s=c.getState(getEnergy=True)
            energies.append((s.getPotentialEnergy()+s.getKineticEnergy()).value_in_unit(e))
            v.step(10)
        drift=max(abs(np.asarray(energies)-energies[0]))/energies[0]
        print("Spring maximum relative energy drift",drift)
        self.assertLess(drift,.001)


if __name__=="__main__":
    unittest.main(verbosity=2)
