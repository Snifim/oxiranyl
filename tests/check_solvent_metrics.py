"""Opt-in analysis controls. No user data. Use only with scientific approval."""
import unittest

import numpy as np

from chemflow.dynamics import solvent_metrics as sm


class MetricTests(unittest.TestCase):
    def test_motion_distinguishes_fixed_displacement_from_fluctuation(self):
        x = np.array([[[2., 0, 0], [0, -3., 0]], [[2., 0, 0], [0, 3., 0]]])
        np.testing.assert_allclose(sm.rmsf(x), [0, 3])
        ref = np.zeros((2, 3))
        np.testing.assert_allclose(sm.displacement(x, ref, [0]), [2, 2])
        np.testing.assert_allclose(sm.displacement(x, ref, [0, 1]), np.sqrt(6.5))

    def test_hydrogen_geometry_follows_same_atoms_through_miss(self):
        x = np.array([[[0., 0, 0], [1., 0, 0], a] for a in
                      [[3,0,0], [1,2,0], [5,0,0], [3,0,0]]])
        r = sm.geometry_trace(x, [0, 1, 2])
        self.assertEqual(r["angle"], [180, 90, 180, 180])
        self.assertEqual(r["ha"], [2, 2, 4, 2])
        self.assertEqual(r["da"][2], 5)
        x[1,2] = x[1,1]
        with self.assertRaises(ValueError):
            sm.geometry_trace(x, [0, 1, 2])

    def test_diagnostics_thresholds_do_not_certify_equilibrium(self):
        run = dict(means={"kelvin":303.},temperature=298,
                   traces={"kelvin":[299,300,303,305,308]})
        tail = [dict(density=1., bar=1., kelvin=298) for _ in range(5)]
        r = sm.review(run, tail, dict(equil=50000))
        self.assertEqual(r["flags"], [])
        self.assertEqual(r["halfChangeK"], 7)
        run["means"]["kelvin"] = 292.
        tail[-1]["density"] = .96
        r = sm.review(run, tail, dict(equil=1000))
        self.assertEqual(len(r["flags"]), 3)
        self.assertAlmostEqual(r["densityChangePct"], -4)
        self.assertEqual(r["offsetK"], -6)

    def test_fragment_membership_pinned_to_public_identity(self):
        from chemflow.dynamics.solvent import solute
        doc, _ = solute(dict(model="1IEP",run=1,rank=1))
        g = doc["topology"]
        regions = sm.fragment_map(doc)
        ids = sum(regions.values(), [])
        self.assertEqual(len(set(ids)), 37)
        self.assertEqual(len(ids), 37)
        self.assertIn("Lig:1:N35", [g["atoms"][i]["id"] for i in regions["Pyridine"]])
        self.assertEqual(len(regions["N-methylpiperazine"]), 7)
        g["atoms"][g["split"]]["depositedName"] = "N3"
        with self.assertRaises(ValueError):
            sm.fragment_map(doc)

    def test_arbitrary_sample_in_long_trajectory_is_exact(self):
        import base64
        import hashlib
        import sqlite3
        from chemflow.dynamics.solvent_analysis import views
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.execute("CREATE TABLE frames(leg, sample, coords, hash, metrics)")
        for i in range(501):
            xyz = np.array([i, 0, 0], dtype="<f4").tobytes()
            text = '{"shell":[]}'
            db.execute("INSERT INTO frames VALUES(0,?,?,?,?)",
                       (i, xyz, hashlib.sha256(xyz+text.encode()).hexdigest(), text))
        for cursor in (0, 1, 34, 444, 499, 500):
            rows = views(db, 0, 501, 1, cursor)
            ids = [r["sample"] for r in rows]
            self.assertEqual(len(ids),64)
            self.assertEqual(ids,sorted(set(ids)))
            self.assertEqual((ids[0],ids[-1]), (0,500))
            frame = base64.b64decode(rows[ids.index(cursor)]["xyz"])
            self.assertEqual(np.frombuffer(frame, "<f4")[0], cursor)
        for invalid in (True, -1, 501, "34"):
            self.assertRaises(ValueError, views, db, 0, 501, 1, invalid)
        db.execute("UPDATE frames SET hash='damaged' WHERE sample=34")
        self.assertRaisesRegex(ValueError, "Damaged", views, db, 0, 501, 1, 34)

    def test_direct_pair_terms_have_expected_sign_units_and_minimum(self):
        from chemflow.dynamics.complexes import pair_terms
        atoms = [{"id":"A:1:N"}, {"id":"A:2:O"}, {"id":"Lig:1:N"}]
        doc = {"topology":{"atoms":atoms, "split":2}}
        x = np.array([[10.,0.,0.], [0.,10.,0.], [0.,0.,0.]])
        params = np.array([[1., -1., -1.], [2**(-1/6)]*3, [1.]*3])
        energies = pair_terms(None, doc, x, params)
        np.testing.assert_allclose(energies["A:1"], [-138.935456, -1.])
        np.testing.assert_allclose(energies["A:2"], [138.935456, -1.])



if __name__ == "__main__":
    unittest.main(verbosity=2)
