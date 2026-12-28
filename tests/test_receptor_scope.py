"""Synthetic chain roles and archive checks. No parameterization or engine."""
from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from chemflow import custom, mac_study, receptor_scope as scope, study_plan as plans, study_record
from chemflow.project_links import check_preparation

TUTORIAL = Path("examples/tutorial")


def source():
    pdb = (TUTORIAL/"01-model.pdb").read_text()
    atoms = [s for s in pdb.splitlines() if s.startswith("ATOM  ")]
    return "\n".join(atoms+[f"ATOM  {i:5}"+s[11:21]+"P"+s[22:] for i,s in enumerate(atoms,9)])+"\n"


class ChainSelection(unittest.TestCase):
    def setUp(self):
        self.old = json.loads((TUTORIAL/"07-repeated-study.json").read_text())
        self.pdbqt = (TUTORIAL/"02-receptor.pdbqt").read_text()
        m = deepcopy(self.old["model"])
        m["sha256"] = m["fileSHA256"] = custom.digest(source())
        m["rows"] += [["P",*r[1:]] for r in m["rows"]]
        m["labels"] *= 2
        m.update(chains=2,residues=4,heavyAtoms=16)
        self.lookup = {(r[0],r[1],labels[0],name): [v/1000 for v in r[3+i*3:6+i*3]]
                       for r,labels in zip(m["rows"],m["labels"]) for i,name in enumerate(labels[1:])}
        self.selection = dict(modelSHA256=m["sha256"],roles=dict(A="retain",P="exclude"))
        self.full=m
        self.model,self.kept=scope.select(m,self.lookup,self.selection)

    def test_source_and_coverage(self):
        self.assertEqual((self.model["chains"],self.model["residues"],self.model["heavyAtoms"]),(1,2,8))
        self.assertEqual(scope.inventory(self.full),self.model["receptorScope"]["chains"])
        for roles in ({},{"A":"retain"},dict(A="exclude",P="exclude"),dict(A="retain",P=True),
                      dict(A="retain",P="keep"),dict(A="retain",X="exclude")):
            with self.assertRaises(ValueError):
                scope.select(self.full,self.lookup,dict(self.selection,roles=roles))
        with self.assertRaises(ValueError):
            scope.select(self.full,self.lookup,dict(self.selection,modelSHA256="0"*64))
        with self.assertRaises(ValueError):
            scope.checked_roles([{"chain":"AB"}],{"AB":"retain"})
        duplicate=deepcopy(self.full)
        duplicate["rows"][1][1]=1
        with self.assertRaises(ValueError):
            scope.inventory(duplicate)
        with patch.object(custom,"coordinates",return_value=(self.full,self.lookup)):
            with self.assertRaisesRegex(ValueError,"multi-chain"):
                mac_study.model_for(dict(protein="pdb",coordinates=source(),action="study_review"))

    def test_excluded_peptide_and_distant_omission(self):
        def verify(text, lookup):
            return custom.validate_receptor(text,lookup,[0,0,0],12,complete=True)
        self.assertEqual(verify(self.pdbqt,self.kept),8)
        line = "ATOM      9"+self.pdbqt.splitlines()[0][11:].replace("GLY A","GLY P")
        for invalid in (self.pdbqt.rstrip()+"\n"+line,self.pdbqt.rstrip()+"\n"+line[:12]+" H  "+line[16:77]+"HD",
                        self.pdbqt.replace("-4.000","-4.021"),self.pdbqt.replace("ATOM      2","ATOM      1")):
            with self.assertRaises(ValueError):
                verify(invalid,self.kept)
        distant = dict(self.kept)
        distant[("A",99,"MSE","SE")]=[100.,0.,0.]
        with self.assertRaisesRegex(ValueError,"entire chain"):
            verify(self.pdbqt,distant)

    def test_portable_source_reconstruction(self):
        m=self.model
        p=dict(self.old["review"],receptorScopeSHA256=plans.digest(m["receptorScope"]))
        files=dict(protein="pdb",coordinates=source(),receptor=self.pdbqt)
        with patch.object(custom,"coordinates",return_value=(self.full,self.lookup)):
            scope.prepared(m,p,files)
            with self.assertRaises(ValueError):
                scope.prepared(m,p,dict(files,receptor=self.pdbqt.replace("-4.000","-4.021")))
            forged=deepcopy(m)
            forged["receptorScope"]["chains"][1]["atomsSHA256"]="e"*64
            p["receptorScopeSHA256"]=plans.digest(forged["receptorScope"])
            with self.assertRaises(ValueError):
                scope.prepared(forged,p,files)
        with self.assertRaises(ValueError):
            scope.prepared(m,p,None)

    def test_anchors_and_integer_identity(self):
        p=self.old["review"]
        self.assertEqual(plans.check_site(self.model,p["center"],p),("residue",1))
        for anchor in (0,True,1.0):
            with self.assertRaises(ValueError):
                plans.check_site(self.model,p["center"],dict(p,anchor=anchor))
        for value in (None,[],[0,0,.021],[False,0,0]):
            with self.assertRaises(ValueError):
                plans.check_site({"components":[dict(center=value)]},[0,0,0],dict(site="component",anchor=0))
        self.assertEqual(plans.check_site({"components":[dict(center=[0,0,.019])]},[0,0,0],
                                         dict(site="component",anchor=0)),("component",0))
        for key in ("run","count","seed","bytes","exit"):
            a=deepcopy(self.old)
            attempt=a["attempts"][0]
            attempt[key]=float(attempt[key])
            a["archiveSHA256"]=plans.digest({k:v for k,v in a.items() if k!="archiveSHA256"})
            with self.assertRaises(ValueError):
                plans.restore(a)

    def test_preparation_is_reported(self):
        m=deepcopy(self.model)
        m["labels"][0][0]="HIS"
        c=dict(histidines={"1":"HIP"},terms="Synthetic",field="ff14SB + GAFF2 / AM1-BCC",runtime="a"*64,
               ambertools="24.8",rdkit="2026.03.1",warnings=1,notes=["Synthetic warning"])
        check_preparation(c,m,"0.95.0")
        check_preparation({},m,"0.28.0")
        check_preparation(dict(warnings=1,notes=[""]),m,"0.28.0")
        with self.assertRaises(ValueError):
            check_preparation({},m,"0.94.0","0.95.0")
        for change in (dict(histidines={"2":"HIP"}),dict(histidines={"1":"HIS"}),dict(runtime=""),
                       dict(notes=[""]),dict(warnings=True),dict(terms="need revision")):
            with self.assertRaises(ValueError):
                check_preparation(dict(c,**change),m,"0.95.0")
        with self.assertRaises(ValueError):
            check_preparation({k:v for k,v in c.items() if k not in ("warnings","notes")},m,"0.95.0")
