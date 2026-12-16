import unittest
from benchmarks.pose_audit import ROOT, audit, contacts, deviation, interval, panel


class Recovery(unittest.TestCase):
    def test_saved_inputs(self):
        import json
        report = audit()
        self.assertEqual(report, json.loads((ROOT/"benchmarks/pose-audit.json").read_bytes()))
        self.assertTrue(report["abl"]["passed"])
        self.assertFalse(report["cp"]["passed"])
        self.assertFalse(report["promotion"])
        self.assertEqual(report["cp"]["site"], ["C37", "C46", "C54", "O47"])

    def test_symmetry_fixed_atoms_and_invalid_maps(self):
        points = [[0,0,0],[1,0,0],[8,0,0]]
        alt = [points[0], points[2], points[1]]
        self.assertEqual(deviation(alt, points, [[0,1,2],[0,2,1]])["rmsd"], 0)
        self.assertIsNone(deviation(alt, points, [[0,1,2]], [0])["errors"][0])
        for mapping in [[0,0,2], [0,2], [1,0,2]]:
            with self.assertRaises(ValueError):
                deviation(alt, points, [mapping], [0])
        self.assertEqual(contacts(["A","B"],["A"])["precision"], .5)

    def test_external(self):
        case = dict(id="A", family="f", scaffold="s", frame="same", atoms=["a","b"],
                    identityReviewed=True, referenceReviewed=True, topologyReviewed=True,
                    reference=[[0,0,0],[1,0,0]], maps=[[0,1]], fixed=[0], contacts=["x"])
        manifest = dict(task="redock", engine="synthetic", settings="test", chemistry="covalent",
                        seeds=[1,2,3], development=dict(id=[],family=[],scaffold=[]), cases=[case])
        good = dict(rank=1, frame="same", atoms=["a","b"], xyz=case["reference"], contacts=["x"],
                    stereo=True, identity=True, linkage=True, clashes=0, strain=True)
        bad = dict(good, xyz=[[0,0,0],[4,0,0]])
        trials = {"A":{"1":[good], "2":[bad,dict(good,rank=2)]}}
        result = panel(manifest, trials)
        self.assertEqual(result["recovered"], 0)
        self.assertIsNone(result["familyInterval95"])
        runs = result["cases"][0]["runs"]
        self.assertTrue(runs[1]["anyPassed"] and runs[2]["missing"])
        self.assertEqual(runs[1]["leader"]["rmsd"], 3)
        trials["A"]["3"] = [good]
        self.assertEqual(panel(manifest, trials)["recovered"], 1)
        for flag in ("stereo","identity","strain","linkage"):
            trials["A"]["3"] = [dict(good, **{flag: False})]
            self.assertEqual(panel(manifest, trials)["recovered"], 0)
        for key, value in (("rank",2),("frame","other"),("atoms",["b","a"])):
            trials["A"]["3"] = [dict(good, **{key:value})]
            with self.assertRaises(ValueError):
                panel(manifest,trials)
        trials["A"]["3"] = [good]
        manifest["development"]["family"].append("f")
        with self.assertRaises(ValueError):
            panel(manifest,trials)
        self.assertEqual(interval([dict(family=str(i),passed=True) for i in range(10)]), [1,1])

    def test_frozen_example_and_tampering(self):
        from benchmarks.pose_audit import evaluate
        base = ROOT/"examples/validation"
        raw = (base/"plan.json").read_bytes()
        expected = (base/"plan.sha256").read_text().strip()
        ranked = (base/"ranked.json").read_bytes()
        result = evaluate(raw, expected, ranked)
        self.assertEqual(result["recovered"], 0)
        self.assertTrue(result["cases"][0]["runs"][1]["anyPassed"])
        self.assertTrue(result["cases"][0]["runs"][2]["missing"])
        with self.assertRaises(ValueError):
            evaluate(raw+b" ", expected, ranked)
        with self.assertRaises(ValueError):
            evaluate(raw, expected, b'{"Synthetic A": {}, "Synthetic A": {}}')
