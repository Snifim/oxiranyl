"""Isolated Mac controls. Invented coordinates, local runtime, no downloads or search."""
from pathlib import Path
import json
import hashlib
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(Path(sys.executable).resolve().parents[3]/"properties"))
if not sys.flags.isolated:
    raise RuntimeError("Use isolated interpreter")
import numpy as np
from chemflow import custom, structure_review, ligand_starts
from chemflow.mac_study import process

PEPTIDE = (ROOT/"examples/tutorial/08-complete-peptide.pdb").read_text()
HEADER = """data_mock
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
3 water
loop_
_entity_poly.entity_id
_entity_poly.type
1 'polypeptide(L)'
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
C 3
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
1 2 GLY
1 3 ALA
1 4 HIS
1 5 SER
1 6 GLY
1 7 ALA
loop_
"""
TAGS = """group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id
label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy
B_iso_or_equiv auth_seq_id auth_asym_id pdbx_PDB_model_num"""


def source(water=None, height=15):
    rows = [HEADER] + ["_atom_site."+tag for tag in TAGS.split()]
    for line in PEPTIDE.splitlines():
        if line.startswith("ATOM") and "OXT" not in line:
            _,i,a,r,c,n,x,y,z,_,_,el = line.split()
            rows.append(f"ATOM {i} {el} {a} . {r} {c} 1 {int(n)+1} ? {x} {y} {z} 1 0 {n} A 1")
    for i in range(6):
        rows.append(f"HETATM {40+i} C C{i} . LIG B 2 . ? {(i-2.5)*1.5} {height} 0 1 0 41 A 1")
    if water:
        rows.append(f"HETATM 54 O O . HOH C 3 . ? {water} 1 0 54 A 1")
    raw="\n".join(rows)+"\n"
    return dict(action="study_inspect",request=1,modelIndex=0,protein="cif",coordinates=raw,
                source=custom.digest(raw))


def resolve(j,ends):
    return process(dict(j,action="study_resolve",tail="",states={},fragmentEnds=ends))


class Boundaries(unittest.TestCase):
    def test_missing_mismatched_and_overlapping(self):
        j=source()
        raw=j["coordinates"]
        ends=process(j)["fragmentEnds"]
        self.assertEqual((ends[0]["before"],ends[0]["after"]),(1,1))
        self.assertEqual(ends,process(source("28 15 26"))["fragmentEnds"])
        xyz=" ".join(map(str,ends[0]["oxygen"]))
        for altered in [raw.replace("HIS A 1 4","HIS A 1 ."),raw.replace("HIS A 1 4","HIS A 1 5",1),
                        raw.replace("1 4 HIS","1 4 MET"),raw.replace("1 7 ALA\n",""),
                        source("6.252 2.631 0.561")["coordinates"], source(xyz)["coordinates"],
                        source(height=6)["coordinates"]]:
            self.assertNotEqual(altered,raw)
            bad=dict(j,coordinates=altered,source=custom.digest(altered))
            self.assertNotIn("fragmentEnds",process(bad))
            with self.assertRaises(ValueError):
                resolve(bad,ends)
            rec=dict(format="cif",model=0,states={},source=bad["source"],tail="",fragmentEnds=ends,
                     view=structure_review.view_hash(structure_review.read(resolve(j,ends)["coordinates"],"cif",0)[0][0]))
            with self.assertRaises(ValueError):
                structure_review.read(structure_review.encode(altered,rec),"cif",0)

    def test_opt_in_and_review(self):
        j=source()
        ends=process(j)["fragmentEnds"]
        self.assertEqual(resolve(j,[])["coordinates"],j["coordinates"])
        review=resolve(j,ends)
        self.assertEqual(resolve(j,ends),review)
        self.assertEqual(review["model"]["heavyAtoms"],30)
        raw,rec=structure_review.unpack(review["coordinates"],"cif",0)
        self.assertEqual(raw,j["coordinates"])
        rec["fragmentEnds"][0]["oxygen"][1]+=1
        with self.assertRaises(ValueError):
            structure_review.read(structure_review.encode(raw,rec),"cif",0)
        job=dict(action="study_prepare_receptor",request=99,protein="cif",modelIndex=0,
                 coordinates=review["coordinates"],histidines={"A:3":"HID"},
                 receptorSelection=dict(modelSHA256=review["model"]["sha256"],roles={"A":"retain"}))
        prep=process(job)
        job.update(action="study_review",originalSHA256=j["source"],receptor=prep["receptor"],
                   ligand="c1ccccc1",suffix=".smi",record=0,center=[0.,15.,0.],site="component",
                   anchor=0,size=28.,portable=True,embeddingSeed=1715)
        plan=process(job)
        self.assertEqual(plan["coordinateReview"]["fragmentEnds"],ends)
        self.assertEqual(plan["embeddingSeed"],1715)
        with self.assertRaisesRegex(ValueError,"measured component"):
            process(dict(job,site="manual",anchor=None))
        for invalid in [1699,1716,1701.0,True]:
            with self.assertRaisesRegex(ValueError,"seed"):
                process(dict(job,embeddingSeed=invalid))


class Reporting(unittest.TestCase):
    def test_separate_preparations_and_search_denominators(self):
        report=json.loads((ROOT/"benchmarks/jq1-results-0113.json").read_bytes())
        frozen=dict(pools=report["pools"],searches={k:r["search"] for k,r in report["cases"].items()})
        hashed=hashlib.sha256((json.dumps(frozen,sort_keys=True,indent=2)+"\n").encode()).hexdigest()
        self.assertEqual(hashed,"4d932def5cbe1cb7dddcc3b5ac1f85fb85f5af54f26aa8a3031245f3f5513038")
        self.assertEqual(set(report["cases"]),{f"{k}-{s}" for k,p in report["pools"].items()
                                               for s in p["selected"]})
        count=0
        for key,r in report["cases"].items():
            self.assertEqual([row["seed"] for row in r["runs"]],[1701,1702,1703])
            first=any_rank=0
            for i,run in enumerate(r["runs"],1):
                values={p["id"]:p["rmsd"] for p in r["poses"] if p["id"].startswith(f"{i}.")}
                self.assertEqual(len(values),run["count"])
                first+=values[f"{i}.1"]<=2
                any_rank+=min(values.values())<=2
                self.assertAlmostEqual(values[f"{i}.1"],run["leaderRmsd"],delta=.000006)
                self.assertAlmostEqual(values[f"{i}.{run['bestRank']}"],min(values.values()))
                self.assertAlmostEqual(min(values.values()),run["bestRmsd"],delta=.000006)
                count+=len(values)
            self.assertEqual((first,any_rank),(r["rankOne"],r["anyRank"]),key)
        self.assertEqual(count,83)

    def test_paired_panel_coverage(self):
        rows=json.loads((ROOT/"benchmarks/fragment-results-0113.json").read_bytes())
        original=json.loads((ROOT/"benchmarks/receptor-results-0112.json").read_bytes())
        self.assertEqual(set(rows),set(original)-{"secondary"})
        self.assertEqual([k for k,v in rows.items() if v["prepared"]],["1IEP","1YET"])
        for code,row in rows.items():
            if row["prepared"]:
                self.assertTrue(row["targets"] and all(t["passGeometry"] for t in row["targets"]))
                self.assertTrue(all(e["distance"]>=10 for e in row["fragmentEnds"]))
                self.assertEqual(original[code]["heavy"]+len(row["fragmentEnds"]),row["heavy"])


class Starts(unittest.TestCase):
    def test_no_reference_and_real_seeds(self):
        job=dict(action="study_starts",request=23,record=0,ligand="C1CCCCCC1",suffix=".smi")
        r=process(job)
        self.assertEqual(r,process(dict(job,reference="ignored",receptor="ignored")))
        self.assertEqual(r["source"],custom.digest(job["ligand"]))
        self.assertEqual(len(r["pool"])+len(r["failed"]),16)
        self.assertEqual(len(set(r["selected"])),3)
        self.assertEqual(r["selected"][0],1700)
        with self.assertRaisesRegex(ValueError,"ring"):
            process(dict(job,ligand="CCO"))

    def test_rotation_not_reflection(self):
        p=np.array([[1.,0,0],[0,2.,0],[0,0,3.],[0,0,0]])
        mirror=p*[-1,1,1]
        self.assertGreater(ligand_starts.fitted(p,mirror),0.1)
        self.assertAlmostEqual(ligand_starts.fitted(p,p*[-1,-1,1]+3),0)
        self.assertEqual(ligand_starts.choose({1700:(1,p),1704:(0,p),1707:(1,p),1711:(2,mirror)}),
                         (1700,1704,1711))
        with self.assertRaises(ValueError):
            ligand_starts.choose({1701:(0,p),1702:(1,p),1703:(2,p)})


if __name__=="__main__":
    unittest.main(verbosity=2)
