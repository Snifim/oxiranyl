"""Explicit offline packaging checks. Never executes a docking search."""
import os
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import unittest


def fixture():
    """Artificial coordinates for transport and frame checks, no biological model."""
    model, rigid = [], []
    for i,(x,y,z) in enumerate([(-4,0,0),(-3,1,0),(-2,0,0),(-2,-1,0),
                                (-1,1,0),(0,0,0),(1,1,0),(1,2,0)]):
        name = ["N","CA","C","O"][i%4]
        typ = ["N","C","C","OA"][i%4]
        line = (f"ATOM  {i+1:5d} {(' '+name):4} GLY A{i//4+1:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}")
        model.append(line+f"          {name[0]:>2}")
        rigid.append(line+f"    {0:6.3f} {typ:<2}")
    return dict(protein="pdb", coordinates="\n".join(model)+"\nEND\n",
                receptor="\n".join(rigid)+"\n", center=[0,0,0], size=12,
                ligand=Path("examples/synthetic.mol").read_text(), suffix=".mol", record=0)


def worker(app, payload):
    root = Path(app).resolve()/"Contents/Resources"
    p = subprocess.run([root/"library/python/bin/python3.12","-I","-B",root/"properties/worker.py"],
                       input=json.dumps(payload).encode(), capture_output=True, timeout=360, check=True)
    return json.loads(p.stdout)


class Packaging(unittest.TestCase):
    def test_external_audit(self):
        folder = Path("examples/validation")
        job = dict(action="study_panel", plan=(folder/"plan.json").read_text(),
                   ranked=(folder/"ranked.json").read_text(), expected=(folder/"plan.sha256").read_text().strip())
        result = worker(app, job)
        self.assertEqual(result["recovered"], 0)
        self.assertTrue(result["cases"][0]["runs"][1]["anyPassed"])
        self.assertTrue(result["cases"][0]["runs"][2]["missing"])
        self.assertIn("error",worker(app,dict(job, plan=job["plan"]+" ")))

    def test_pose_trace(self):
        root = Path("examples/tutorial")
        study = json.loads((root/"04-saved-study.json").read_text())
        job = dict(action="study_pose_edit", ligand=(root/"03-ligand.mol").read_text(),
                   atom=1, element="N", suffix=".mol", pose=0, atoms=study["poses"][0]["atoms"],
                   **{k:study[k] for k in ("pdbqt","bonds","smiles","ligandSHA256","outputSHA256")})
        result = worker(app, job)
        self.assertEqual(result["formula"], "CH5N")
        self.assertEqual(result["frames"][0]["xyz"], [p for _,p in job["atoms"]])
        self.assertTrue(result["converged"])
        for bad in (dict(ligand=job["ligand"]+" "), dict(bonds=[]),dict(atoms=job["atoms"][::-1]),
                    dict(smiles="CC"),dict(outputSHA256="x")):
            self.assertIn("error",worker(app, {**job,**bad}))

    def test_conformations_are_separate(self):
        source = fixture()
        text = source["coordinates"].split("END")[0]
        second = text.replace("-4.000", "-8.000")
        models = f"MODEL        1\n{text}ENDMDL\nMODEL        2\n{second}ENDMDL\nEND\n"
        job = dict(source, action="study_structure", coordinates=models)
        a, b = [worker(app, dict(job, modelIndex=i)) for i in range(2)]
        self.assertEqual((a["modelCount"], b["modelIndex"]), (2,1))
        self.assertEqual(a["fileSHA256"], b["fileSHA256"])
        self.assertNotEqual(a["sha256"], b["sha256"])
        self.assertNotEqual(a["rows"], b["rows"])
        for index in (-1,2,False):
            self.assertIn("error", worker(app, dict(job, modelIndex=index)))
        self.assertIn("error", worker(app, dict(job, modelIndex=1, action="study_review")))

    def test_model_and_review(self):
        source = fixture()
        m = worker(app, dict(source, action="study_structure"))
        self.assertEqual(m["labels"], [["GLY","N","CA","C","O"]]*2)
        self.assertEqual(m["heavyAtoms"], 8)
        self.assertEqual(m["sha256"], hashlib.sha256(source["coordinates"].encode()).hexdigest())
        review = worker(app, dict(source, action="study_review"))
        self.assertEqual(review["formula"], "CH4O")
        self.assertEqual(review["retained"], 8)
        self.assertEqual(len(review["review"]), 64)
        for bad in [dict(size=40), dict(receptor=source["receptor"].splitlines()[0]),
                    dict(receptor=source["receptor"].replace("-4.000","-8.000")),
                    dict(ligand="CC(O)CC", suffix=".smi"), dict(record=2)]:
            response = worker(app, dict(source,action="study_review",**bad))
            self.assertIn("error",response, bad.keys())

    def test_archive_sizes(self):
        # Already saved, wholly synthetic fixtures. Exercise the parser only.
        for name in ("04-saved-study.json", "07-repeated-study.json"):
            data = json.loads(Path("examples/tutorial", name).read_bytes())
            raw = json.dumps(data, ensure_ascii=False, indent=2)
            restored = worker(app, dict(action="study_restore", saved=raw))
            self.assertEqual(restored["poses"], data["poses"])
            self.assertEqual(restored["viewSHA256"], data["viewSHA256"])
            self.assertEqual(restored.get("archiveSHA256"), data.get("archiveSHA256"))
        # Pad the legacy record outside its view digest with a multibyte field.
        data = json.loads(Path("examples/tutorial/04-saved-study.json").read_bytes())
        data["testNotes"] = "µ"
        raw = json.dumps(data, ensure_ascii=False, indent=2)
        for delta in (-1, 0, 1):
            padded = raw + " " * (64_000_000 + delta - len(raw.encode()))
            response = worker(app, dict(action="study_restore", saved=padded))
            if delta <= 0:
                self.assertEqual(response, data)
            else:
                self.assertIn("64 MB", response["error"])

    def test_bound_conformer(self):
        import base64
        source = fixture()["ligand"]
        pair = source + "$$$$\n" + source.replace("  1  2  1  0", "  1  2  2  0") + "$$$$\n"
        inputs = dict(action="preview", name="pair.sdf", bytes=base64.b64encode(pair.encode()).decode())
        first, second = [worker(app, dict(inputs, index=i)) for i in (0, 1)]
        binding = second["identity"]
        self.assertEqual(binding["sourceSHA256"], hashlib.sha256(pair.encode()).hexdigest())
        self.assertNotEqual(first["identity"]["graphSHA256"], binding["graphSHA256"])
        job = dict(action="study_conformer", request=123, identity=binding,
                   ligand=pair, suffix=".sdf", record=1)
        response = worker(app, job)
        self.assertEqual((response["identity"], response["request"]), (binding, 123))
        self.assertEqual(response["labels"], second["expectedStereo"])
        for change in (dict(record=0), dict(record=True), dict(request=0), dict(ligand=pair+"\n"),
                       dict(identity=first["identity"])):
            self.assertIn("error", worker(app, dict(job, **change)))
        for index in (True, -1, 2):
            self.assertIn("error", worker(app, dict(inputs, index=index)))

    def test_conformer_stereo(self):
        from math import dist
        def coords(s):
            return worker(app,dict(action="study_conformer",suffix=".smi",ligand=s))
        def handedness(data):
            self.assertEqual(data["checked"],1)
            pts=data["xyz"]
            a,b,c=[[x-y for x,y in zip(pts[k],pts[1])] for k in [0,2,3]]
            return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
        a=coords("F[C@](Cl)(Br)I")
        b=coords("F[C@@](Cl)(Br)I")
        self.assertEqual({a["labels"][0][2], b["labels"][0][2]}, {"R","S"})
        self.assertLess(handedness(a)*handedness(b), -0.001)
        self.assertIn("error",coords("FC(Cl)(Br)I"))
        trans,cis=[coords(sm)["xyz"] for sm in ("F/C=C/F","F/C=C\\F")]
        self.assertGreater(dist(trans[0],trans[-1]),dist(cis[0],cis[-1]))

    def test_tutorial_without_search(self):
        folder = Path("examples/tutorial")
        saved = (folder / "04-saved-study.json").read_text()
        result = worker(app, dict(action="study_restore", saved=saved))
        self.assertEqual(result, json.loads(saved))
        self.assertEqual(len(result["poses"]), 5)
        self.assertEqual(result["pdbqt"].encode(), (folder / "05-poses.pdbqt").read_bytes())
        inputs = dict(action="study_review", protein="pdb", suffix=".mol",
                      coordinates=(folder / "01-model.pdb").read_text(),
                      receptor=(folder / "02-receptor.pdbqt").read_text(),
                      ligand=(folder / "03-ligand.mol").read_text(),
                      center=[0, 0, 0], size=12)
        review = worker(app, inputs)
        for field in ("modelSHA256", "receptorSHA256", "ligandSHA256", "center",
                      "size", "formula", "charge", "retained"):
            self.assertEqual(review[field], result["review"][field])
        stereo = worker(app, dict(action="study_conformer", suffix=".mol",
                                  ligand=(folder / "06-stereo-demo.mol").read_text()))
        self.assertEqual(stereo["labels"], [[0, 0, "S"]])

    def test_selected_workspace_record(self):
        source = fixture()
        raw=Path("examples/synthetic-v3000.mol").read_text()
        pair=source["ligand"]+"$$$$\n"+raw.replace("1 1 1 2","1 2 1 2")+"$$$$\n"
        for k,formula in enumerate(["CH4O","CH2O"]):
            value=worker(app,dict(source,action="study_review",ligand=pair,suffix=".sdf",record=k))
            self.assertEqual(value["formula"], formula)
            self.assertEqual(value["record"],k)


    def test_atom_preview_and_identity(self):
        raw = fixture()["ligand"]
        change = dict(action="study_edit", ligand=raw, suffix=".mol", record=0, atom=1, element="N")
        edited = worker(app, change)
        self.assertEqual((edited["sourceFormula"], edited["formula"]), ("CH4O", "CH5N"))
        self.assertTrue(edited["converged"])
        frames = edited["frames"]
        self.assertGreater(len(frames), 1)
        self.assertLess(frames[-1]["energy"], frames[0]["energy"])
        self.assertNotEqual(frames[-1]["xyz"], frames[0]["xyz"])
        self.assertEqual(edited["block"], worker(app, change)["block"])
        for bad in (dict(atom=-1), dict(element="O"), dict(element="X"), dict(atom=1, element="F", suffix=".smi",ligand="CCC")):
            self.assertIn("error", worker(app, dict(change, **bad)))
        stereo = dict(change, suffix=".smi", ligand="F[C@](Cl)(Br)CC", atom=5, element="O")
        self.assertIn("@", worker(app, stereo)["smiles"])
        self.assertIn("error", worker(app, dict(stereo, ligand="FC(Cl)(Br)CC")))

    @unittest.skipUnless(os.environ.get("OXIRANYL_CHECK_1IEP_STRAIN") == "1",
                         "Requires separate approval for saved 1IEP ligand calculations")
    def test_saved_imatinib_scan(self):
        # Approved public example only. This opt-in check runs ligand minimizations.
        result = worker(app, dict(action="study_strain", trial=5, index=0,
                                  key="1iep/5/0", confirmed=True, scan=4))
        self.assertEqual(result["source"]["archive"],
                         hashlib.sha256(Path("native/data/docking.json").read_bytes()).hexdigest())
        self.assertEqual(result["rotors"][4]["name"], "C27–C46–N48–C53")
        self.assertAlmostEqual(result["strain"],result["energy"]-result["minimum"],places=7)
        self.assertGreaterEqual(result["strain"],0.)
        curve=result["curve"]
        self.assertEqual([row["target"] for row in curve],list(range(-180,180,15)))
        self.assertEqual(min(row["relative"] for row in curve),0.)
        for point in curve:
            self.assertLess(abs((point["actual"]-point["target"]+180)%360-180),.5)

    def test_offline_bbb(self):
        data=Path("benchmarks/mac-bbb.json")
        digest=json.loads(data.read_text())["sha256"]
        source = fixture()["ligand"]
        other = source.replace("  1  2  1  0", "  1  2  2  0")
        pair=source+"$$$$\n"+other+"$$$$\n"
        job=dict(action="study_bbb",ligand=pair,suffix=".sdf",components=["neighbors","transport","candidate"])
        for i, formula in enumerate(("CH4O","CH2O")):
            r=worker(app,dict(job,record=i))
            self.assertEqual((r["record"],r["values"]["formula"]),(i+1,formula))
            self.assertEqual(r["sha256"],hashlib.sha256(pair.encode()).hexdigest())
            self.assertEqual(r["modelSHA256"],digest)
            self.assertTrue(0<=r["score"]<=1)
            self.assertEqual(r["baselineLabel"], "BBB+" if r["score"]>=.5 else "BBB−")
            self.assertEqual(r["benchmark"]["n"],1424)
            self.assertEqual(r["schema"], "oxiranyl-bbb/5")
            self.assertFalse(r["calibrated"])
            panel=r["candidate"]
            self.assertEqual(panel["schema"],"oxiranyl-bbb-panel/1")
            self.assertEqual(panel["sha256"],hashlib.sha256(Path("chemflow/bbb-panel.json.gz").read_bytes()).hexdigest())
            self.assertEqual(set(panel["outputs"]), {"bbb"})
            self.assertEqual(set(r["transport"]["outputs"]), {"pampa","pgp","bcrp","logBB","kpuu"})
            self.assertEqual(len(r["neighbors"]["neighbors"]),3)
            self.assertNotIn("drawings", r)
            self.assertEqual(r["overlap"]["sourceParent"], r["trainingParent"])
            self.assertIsInstance(r["overlap"]["usedForFit"], bool)
            self.assertEqual(r["policy"]["uncertaintyBand"], [.45, .70])
            self.assertIn(r["label"], ("Uncertain", "Likely BBB+", "Likely BBB−"))
            self.assertGreaterEqual(r["overlap"]["nearestSimilarity"], 0)
            self.assertEqual(r["comparison"]["sha256"], hashlib.sha256(data.read_bytes()).hexdigest())
            self.assertAlmostEqual(r["comparison"]["all"]["falsePositiveRate"], 574/747)
            self.assertAlmostEqual(r["comparison"]["all"]["precision"], 653/1227)
            self.assertAlmostEqual(r["comparison"]["excludingPeptideProxy"]["falsePositiveRate"], 554/689)
        self.assertIn("error",worker(app,dict(job,record=2)))
        for s in ["C.C","C[C](C)C","FC(Cl)(Br)I"]:
            self.assertIn("error",worker(app,dict(job,ligand=s,suffix=".smi")))
        withheld=worker(app,dict(job,ligand="NCC(=O)NCC(=O)O",suffix=".smi"))
        self.assertEqual(withheld["status"],"Withheld")
        self.assertNotIn("panel",withheld)
        self.assertNotIn("score",withheld)
        self.assertNotIn("label", withheld)
        self.assertIn("backbone", withheld["reason"])
        self.assertIsNone(withheld["overlap"]["sourceParent"])


if __name__ == "__main__":
    app = sys.argv.pop(1)
    unittest.main()
