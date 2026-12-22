"""Opt-in, offline Mac checks only. Use the packaged worker and an empty scratch path."""
from copy import deepcopy
import json
import math
import unittest
from pathlib import Path
import sys

from chemflow import mac_study
from chemflow.dynamics import abl, dock_amber, dock_prepare, solvent_runs as runs
from chemflow.dynamics.records import digest


def fixture(public, ligand="CC(=O)NCCO"):
    # The existing 24-residue synthetic helix. The test PDBQT is only an
    # engine and handoff control. Its charges and atom types are not a model.
    data = json.loads((Path(mac_study.__file__).parent / "dynamics/helix.json").read_text())
    atoms = [(*a[:4], point) for a, point in zip(data["atoms"], data["xyz_A"], strict=True)]
    center, hist = [0, 0, 0], {}
    if public:
        doc, _ = abl.open_abl(dict(confirmed=True, run=1, rank=1))
        n = doc["topology"]["split"]
        atoms = []
        for a, point in zip(doc["topology"]["atoms"][:n], doc["xyz"][:n], strict=True):
            _, num, name = a["id"].split(":")
            res = a["residue"]
            if res in ("HIE", "HIS"):
                res = "HIS"
                hist[num] = "HIE"
            atoms.append((int(num), res, name, a["element"], point))
        center = [sum(x[i] for x in doc["xyz"][n:n+37])/37 for i in range(3)]
    pdb, receptor = [], []
    for i, res, name, el, (x, y, z) in atoms:
        if el == "H":
            continue
        row = (f"ATOM  {len(pdb)+1:5d} {(' '+name):4s} {res} A{i:4d}    "
               f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00")
        pdb.append(row + f"          {el:>2}\n")
        receptor.append(row + "     0.000 " + ("OA" if el == "O" else el) + "\n")
    job = dict(action="study_review", protein="pdb", coordinates="".join(pdb)+"TER\nEND\n",
               receptor="".join(receptor), ligand=ligand, suffix=".smi", record=0,
               center=center, size=18 if public else 16, portable=not public,
               settings=dict(modes=2 if public else 3, cpu=1, effort=1 if public else 2))
    plan = mac_study.process(job)
    job.update(action="study_dock", confirmed=True, review=plan["review"])
    data = mac_study.process(job)
    assert data["poses"], data["attempts"][0]["error"]
    return mac_study.restore(json.dumps(data)), hist


def batch(report, temperatures):
    return dict(model="docking", **{k:report[k] for k in ("run","rank","preparation","formula")},
                temperatures=temperatures, replicates=1, seed=42, salt=150, equil=25, steps=40, intervals=4)


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, _ = fixture(False)
        (root/"fixture.json").write_text(json.dumps(cls.data))
        cls.prepared = dock_prepare.prepare(cls.data, 1, {})
        cls.report = cls.prepared["review"]
        cls.package = cls.prepared["package"]
        cls.plan = batch(cls.report, [298, 350])
        print("Synthetic", cls.data["archiveSHA256"], cls.report["preparation"], flush=True)

    def test_original_pose(self):
        doc, _, report = dock_amber.rebuild(self.package)
        self.assertEqual(report["pose"], "1.2")
        self.assertEqual(report["archive"], self.data["archiveSHA256"])
        self.assertEqual(report["residues"], 24)
        self.assertAlmostEqual(report["ligandCharge"], 0, places=5)
        self.assertNotEqual(report["graphToPose"], list(range(7)))
        split = doc["topology"]["split"]
        for i, (_, point) in enumerate(self.data["poses"][1]["atoms"]):
            self.assertLess(math.dist(point, doc["xyz"][split+i]), .001)
        self.assertEqual(sorted(sum(doc["topology"]["regions"].values(), [])), list(range(split,split+7)))

    def test_stale_or_mutated_selection(self):
        data = deepcopy(self.data)
        data["poses"][1]["atoms"][0][1][0] += .1
        with self.assertRaises(ValueError):
            dock_prepare.prepare(data, 1, {})
        for index in (-1, True, 99):
            with self.assertRaises(ValueError):
                dock_prepare.prepare(self.data, index, {})

    def test_incompatible_protein(self):
        for case in ("metal","partial","gap","omitted","chain","histidine","chirality"):
            with self.subTest(case=case):
                model, p = deepcopy(self.data["model"]), deepcopy(self.data["review"])
                if case == "metal":
                    model["excluded"] = dict(ZN=1)
                elif case == "partial":
                    model["partialOccupancy"] = [["A", 1]]
                elif case == "gap":
                    model["rows"][1][1] += 1
                elif case == "omitted":
                    p["inventory"]["omitted"] = [["A", 2, "ALA", "CB"]]
                elif case == "chain":
                    model["rows"][1][0] = "B"
                elif case == "histidine":
                    model["labels"][1][0] = "HIS"
                else:
                    row = model["rows"][0]
                    row[15:18] = row[6:9]
                with self.assertRaises(ValueError):
                    dock_prepare.receptor(model, p, {})

    def test_ligand_map_and_charge(self):
        for key, value in (("charge",1), ("formula","C4H10NO2"), ("smiles", "CCN")):
            changed = dict(self.data["review"], **{key:value})
            with self.assertRaises(ValueError):
                dock_prepare.pose_ligand(changed, self.data["poses"][1])
        bad = deepcopy(self.data["review"])
        bad["topology"]["graphToPose"].reverse()
        with self.assertRaises(ValueError):
            dock_prepare.pose_ligand(bad, self.data["poses"][1])

    def test_charged_stereo_and_reflection(self):
        data, _ = fixture(False, "C[C@H]([NH3+])c1ccccc1")
        report = dock_prepare.prepare(data, 0, {})["review"]
        self.assertEqual(report["charge"], 1)
        self.assertAlmostEqual(report["ligandCharge"], 1, places=5)
        mirror = deepcopy(data["poses"][0])
        for _, xyz in mirror["atoms"]:
            xyz[0] *= -1
        with self.assertRaisesRegex(ValueError, "stereochemistry"):
            dock_prepare.pose_ligand(data["review"], mirror)

    def test_no_duplicate_acceptor(self):
        import numpy as np
        from chemflow.dynamics.analysis import geometry
        x = np.array([[[0.,0.,0.],[1.,0.,0.],[2.9,0.,0.],[4.,0.,0.]]])
        atoms = [["N","N","P"],["H","H","P"],["O","O","L"],["C","C","L"]]
        _, hits, _, _ = geometry(x, atoms, [(0,1),(2,3)], [2,3],
                                 acceptor_indices=[2], mapped_ligand=True, include_frames=True)
        self.assertEqual(hits, [dict(atoms=[0,1,2], count=1, activeFrames=[0])])
        _, hits, _, _ = geometry(x, atoms, [(0,1),(2,3)], [2,3], mapped_ligand=True)
        self.assertEqual(hits, [])

    def test_no_implicit_consent(self):
        p = self.plan
        for plan, package, consent in [(p, self.package, None), (p, None, p["preparation"]),
                (dict(p,rank=1), self.package, p["preparation"]),
                (p, dict(self.package, chargeSum=5), p["preparation"])]:
            with self.assertRaises(ValueError):
                runs.start(root/"blocked", plan, package, consent)
        self.assertFalse((root/"blocked").exists())

    def test_resume_and_reopen(self):
        class Paused(Exception):
            pass
        def stop(state):
            if state["step"] == 50:
                raise Paused
        key = runs.start(root, self.plan, self.package, self.report["preparation"])
        self.assertRaises(Paused, runs.execute, root, key, stop)
        self.assertEqual(runs.load(root, key)["step"], 50)
        result = runs.execute(root, key, lambda _:None)
        self.assertEqual(result["chemistry"], self.report)
        self.assertEqual(len(result["runs"]), 2)
        self.assertEqual(len(result["fragments"]), 4)
        self.assertLess(abs(result["info"]["charge"]), 1e-4)
        self.assertEqual(result["views"], runs.load(root, key)["views"])
        for leg in result["runs"]:
            self.assertEqual(len(leg["rmsf"]), len(result["atoms"]))
            self.assertEqual(len(leg["traces"]["ps"]), 5)
            self.assertTrue(leg["pairMeans"])
        with runs.study(root, key, True) as db:
            original = db.execute("SELECT data FROM preparation").fetchone()[0]
            db.execute("UPDATE preparation SET data='{}'")
            db.commit()
            self.assertRaises(ValueError, runs.load, root, key)
            db.execute("UPDATE preparation SET data=?", (original,))
            db.commit()
        self.assertEqual(runs.load(root,key)["chemistry"]["preparation"], digest(self.package))

    @unittest.skipUnless("--public" in sys.argv, "Opt in to public 1IEP with --public")
    def test_public_chain_custom_ligand(self):
        data, hist = fixture(True)
        self.assertNotIn("inputs", data)
        self.assertEqual(len(hist), 6)
        self.assertRaises(ValueError, dock_prepare.prepare, data, 0, {})
        prepared = dock_prepare.prepare(data, 0, hist)
        report = prepared["review"]
        self.assertEqual(report["receptorCharge"], -9)
        self.assertEqual(report["residues"], 274)
        print("1IEP", data["archiveSHA256"], report["preparation"], flush=True)
        (root/"public.json").write_text(json.dumps(data))
        key = runs.start(root, batch(report, [298]), prepared["package"], report["preparation"])
        result = runs.execute(root, key, lambda _:None)
        self.assertEqual(result["chemistry"]["pose"], "1.1")
        self.assertEqual(result["info"]["sodium"]-result["info"]["chloride"], 9)
        self.assertTrue(any(a[1]=="A:318:CA" and a[2]=="MET" for a in result["atoms"]))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=False)
    unittest.main(argv=[sys.argv[0]], verbosity=2)
