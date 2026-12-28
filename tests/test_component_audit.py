"""Invented atom and component bookkeeping cases. No molecular computation or external data."""
from copy import deepcopy
import json
import unittest

from benchmarks import component_audit as audit


def pack(data):
    return json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode()


def atom(i,part,element,name=None,**kwargs):
    num={"peptide":2,"metal":3,"site":1,"modified":4}[part]
    row=dict(id=i,part=part,authSeq=num,labelSeq=num,insertion="",residue=part.upper(),name=name or i,
             alt="",occupancy=1,element=element,charge=0,isotope=0,aromatic=False,tetra="na",xyz=[num,0,0])
    row.update(kwargs)
    return row


def bond(a,b,order="single",geometry="na",refs=None):
    return dict(a=a,b=b,order=order,geometry=geometry,references=refs or [])


def invented():
    # Fragments are graph controls with invented coordinates. They are deliberately
    # not complete structures and must never be used to infer chemical plausibility.
    profile=dict(sourceSHA256=audit.digest(b"synthetic source"),reader="control-1",model=1,assembly="1",
                 frame="source",units="angstrom",hydrogens="mapped-explicit")
    retained=[dict(id=id_,operator="1",authChain="A",labelChain=label,record=tag,
                   graph="monatomic-ion" if id_=="metal" else "declared-complete")
              for id_,label,tag in (("site","X","ATOM"),("modified","X","HETATM"),("metal","M","HETATM"))]
    atoms=[atom("ca","site","C",tetra="even"),atom("n","site","N"),atom("h","site","H",isotope=2),
           atom("o","site","O"),atom("c","site","C"),atom("se","modified","Se"),
           atom("zn","metal","Zn",charge=2),atom("cb","site","C")]
    edges=[bond("n","h"),bond("n","ca"),bond("ca","o"),bond("ca","c"),bond("ca","cb"),
           bond("o","zn","coordination"),bond("c","se")]
    observed=dict(profile=profile,components=retained,atoms=atoms,bonds=edges)
    # Same author chain, different polymer, misleading ATOM classification.
    original=deepcopy(observed)
    original["components"].append(dict(id="peptide",authChain="A",labelChain="L",operator="1",record="ATOM",graph="declared-complete"))
    original["atoms"].extend([atom("pn","peptide","N"),atom("ph","peptide","H")])
    original["bonds"].append(bond("pn","ph"))
    roles=[dict(id=p["id"],action="retain",reason="Required site") for p in retained]
    roles.append(dict(id="peptide",action="exclude",reason="Reference inhibitor"))
    plan=dict(schema=audit.SCHEMA,inventory=original,roles=roles)
    return plan,observed


def wrapped(locked,mol):
    return pack(dict(schema=audit.SCHEMA,inventory=mol,planSHA256=locked,
                     exportSHA256=audit.digest(b"synthetic export")))


class Components(unittest.TestCase):
    def setUp(self):
        self.plan,self.mol=invented()
        self.raw=pack(self.plan)
        self.lock=audit.freeze(self.raw)

    def evaluate(self, mol, expected="Mismatch", issue=None):
        result=audit.compare(self.raw,self.lock,wrapped(self.lock,mol))
        self.assertEqual(result["status"],expected,result)
        if issue:
            self.assertTrue(result["issues"][issue])
        self.assertFalse(any(result[k] for k in ("graphVerified","assemblyVerified",
                                                 "scientificPromotion","releaseAuthorized")))
        return result

    def test_clean_reordered_and_threshold(self):
        for seq in ("atoms","components","bonds"):
            self.mol[seq].reverse()
        for e in self.mol["bonds"]:
            e["a"],e["b"]=e["b"],e["a"]
        self.mol["atoms"][0]["xyz"][0]=1.02
        result=self.evaluate(self.mol,"Records match")
        self.assertEqual((result["mappedAtoms"],result["maxShiftAngstrom"]),(8,"0.02"))
        self.mol["atoms"][0]["xyz"][0]=1.0200000001
        self.evaluate(self.mol,issue="displacedAtoms")
        for a in self.mol["atoms"]:
            a["xyz"][1]+=1
        self.assertEqual(len(self.evaluate(self.mol)["issues"]["displacedAtoms"]),8)

    def test_reference_peptide_marked_protein(self):
        m=self.plan["inventory"]
        out=self.evaluate(m,issue="excludedPresent")
        self.assertEqual(out["issues"]["excludedAtoms"],["ph","pn"])
        # Relabel a single reference H under an otherwise retained residue.
        self.mol["atoms"].append(atom("ph","site","H"))
        self.mol["bonds"].append(bond("n","ph"))
        self.evaluate(self.mol,issue="excludedAtoms")

    def test_retained_and_namespace(self):
        for item,id_ in (("modified","se"),("metal","zn")):
            doc=deepcopy(self.mol)
            doc["components"]=[c for c in doc["components"] if c["id"]!=item]
            doc["atoms"]=[a for a in doc["atoms"] if a["id"]!=id_]
            doc["bonds"]=[b for b in doc["bonds"] if id_ not in (b["a"],b["b"])]
            self.evaluate(doc,issue="missingComponents")
        for k in ("authChain","labelChain","operator"):
            doc=deepcopy(self.mol)
            doc["components"][0][k]="Q"
            self.evaluate(doc,issue="changedInstances")
        self.mol["profile"]["assembly"]="2"
        self.evaluate(self.mol,issue="provenance")

    def test_correspondence_and_hydrogen_parent(self):
        for idx,key,value in ((0,"tetra","odd"),(2,"isotope",0),(1,"charge",1),(1,"name","other"),
                              (1,"element","O"),(3,"insertion","a")):
            doc=deepcopy(self.mol)
            doc["atoms"][idx][key]=value
            self.evaluate(doc,"Unassessed" if key=="insertion" else "Mismatch")
        for idx,key,val in ((0,"a","o"),(6,"order","double"),(5,"order","single")):
            doc=deepcopy(self.mol)
            doc["bonds"][idx][key]=val
            self.evaluate(doc,"Unassessed" if idx==5 else "Mismatch")
        # Reversing both endpoints and mapped substituents preserves geometry.
        p,m=invented()
        for graph in (p["inventory"],m):
            graph["bonds"].append(bond("c","cb","double","same",["se","ca"]))
        self.raw=pack(p)
        self.lock=audit.freeze(self.raw)
        m["bonds"][-1]=bond("cb","c","double","same",["ca","se"])
        self.evaluate(m,"Records match")
        m["bonds"][-1]["geometry"]="opposite"
        self.evaluate(m,issue="changedBonds")

    def test_unresolved_graphs_and_malformed_data(self):
        for key in ("atoms","components","bonds"):
            m=deepcopy(self.mol)
            m[key].append(m[key][0])
            self.evaluate(m,"Unassessed")
            self.evaluate({k:v for k,v in m.items() if k!=key},"Unassessed")
        for key,value in (("alt","B"),("occupancy",.5),("charge",True),("tetra","unknown"),
                          ("xyz",[0,0,True]),("xyz",[1e-25,0,0])):
            m=deepcopy(self.mol)
            m["atoms"][0][key]=value
            self.evaluate(m,"Unassessed")
        for raw in (b"null",b'{"a":1,"a":1}',b"[]",b"\xff",b'{"n":1e9999999999}'):
            self.assertEqual(audit.compare(self.raw,self.lock,raw)["status"],"Unassessed")
        del self.plan["inventory"]["bonds"]
        with self.assertRaises(audit.Incomplete):
            audit.freeze(pack(self.plan))

    def test_unsupported_chemistry_and_decimal_range(self):
        for edit in ("empty","h_coord","aromatic","parity","missing"):
            p=deepcopy(self.plan)
            graph=p["inventory"]
            if edit=="empty":
                graph["bonds"]=[]
                for a in graph["atoms"]:
                    a["tetra"]="na"
            elif edit=="h_coord":
                graph["bonds"].append(bond("h","zn","coordination"))
            elif edit=="aromatic":
                graph["atoms"][0]["aromatic"]=True
            elif edit=="parity":
                graph["bonds"][1]["order"]="double"
            else:
                del graph["components"][0]["graph"]
            with self.assertRaises(audit.Incomplete):
                audit.freeze(pack(p))
        clean=wrapped(self.lock,self.mol)
        for key in (b'"occupancy":1',b'"xyz":[1,0,0]'):
            bad=clean.replace(key,key.replace(b'1',b'1e1000000'),1)
            self.assertNotEqual(clean,bad)
            self.assertEqual(audit.compare(self.raw,self.lock,bad)["status"],"Unassessed")
        shifted=clean.replace(b'"xyz":[1,0,0]',b'"xyz":[1.020000000000000001,0,0]',1)
        result=audit.compare(self.raw,self.lock,shifted)
        self.assertEqual(result["maxShiftAngstrom"],"0.020000000000000001")
        self.assertEqual(result["status"],"Mismatch")
        self.assertFalse(result["fileBytesVerified"])
        self.assertEqual(result["declaredSourceSHA256"],self.mol["profile"]["sourceSHA256"])

    def test_contract_and_covalent_boundary(self):
        observed=wrapped(self.lock,self.mol)
        out=audit.compare(self.raw+b" ",self.lock,observed)
        self.assertEqual(out["status"],"Unassessed")
        self.assertIn("commitment",out["reason"])
        self.assertEqual(audit.compare(self.raw,self.lock,wrapped("0"*64,self.mol))["status"],"Unassessed")
        for roles in ([],self.plan["roles"][:-1],self.plan["roles"]*2):
            with self.assertRaises(audit.Incomplete):
                audit.freeze(pack(dict(self.plan,roles=roles)))
        self.plan["inventory"]["bonds"].append(bond("pn","o"))
        with self.assertRaisesRegex(audit.Incomplete,"across exclusion"):
            audit.freeze(pack(self.plan))
