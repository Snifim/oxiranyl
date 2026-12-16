"""Explicit offline packaging checks. Never executes a docking search."""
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


if __name__ == "__main__":
    app = sys.argv.pop(1)
    unittest.main()
