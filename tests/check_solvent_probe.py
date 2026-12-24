"""Opt-in tests for the read-only atom inspector. Synthetic coordinates only."""
import json
import unittest

import numpy as np

from chemflow.dynamics import solvent_probe as probe


class SolventProbe(unittest.TestCase):
    def setUp(self):
        self.key = "A:12"
        self.triple = "A:12:OG · A:12:HG · Lig:1:O4"
        atoms = [dict(id="A:12:"+name, element=name[0], residue="SER")
                 for name in ("N", "CA", "C", "CB", "OG", "HG")]
        atoms.append(dict(id="Lig:1:O4", element="O", residue="LIG"))
        self.g = dict(atoms=atoms, split=6, bonds=[[0,1], [1,2], [1,3], [3,4], [4,5]])
        self.x = np.array([[0,1,0], [0,0,0], [1,0,0], [0,0,1], [1,0,1],
                           [1,1,1], [1,2.8,1]], dtype=float)

    def select(self, path=None, triple=None, sample=0):
        return probe.selection(self.g, self.key, [] if path is None else path,
                               self.triple if triple is None else triple, sample)

    def measure(self, frames, records=None, **kwargs):
        q = self.select(**kwargs)
        x = np.asarray(frames, dtype="<f4")
        before = x.copy()
        if records is None:
            records = [dict(volume=100., contacts={}) for _ in x]
        probe.measure(q, dict(xyz=self.x, topology=self.g), x, records)
        np.testing.assert_array_equal(before, x)
        json.dumps(q, allow_nan=False)
        return q["rows"][0]

    def test_hydroxyl_turn_without_chi1_change(self):
        q = self.select()
        self.assertEqual(q["ids"], [1,3,4,5])
        self.assertEqual(q["chi"], [0,1,3,4])
        y = self.x.copy()
        y[5] = [1,0,2]
        r = self.measure([self.x, y])
        self.assertAlmostEqual(r["torsionDelta"][1], 90.)
        self.assertEqual(r["chi1Delta"], [0., 0.])
        self.assertEqual(r["sideLocal"], [0., 0.])
        self.assertEqual(r["shifts"]["4"], [0., 0.])
        self.assertAlmostEqual(r["polarLocal"][1], np.sqrt(2), places=6)
        reverse = self.measure([self.x, y], sample=1)
        self.assertAlmostEqual(reverse["torsionDelta"][0], -90.)
        self.assertEqual(reverse["shifts"]["5"][1], 0.)

    def test_rigid_motion_disappears_in_residue_frame(self):
        y = self.x @ np.array([[0,1,0], [-1,0,0], [0,0,1]]) + [4.,2.,1.]
        r = self.measure([y], sample=None)
        self.assertGreater(r["side"][0], 1.)
        self.assertGreater(r["backbone"][0], 1.)
        self.assertEqual(r["sideLocal"], [0.])
        self.assertEqual(r["polarLocal"], [0.])
        self.assertEqual(r["torsionDelta"], [0.])

    def test_angle_wrap_and_undefined_values(self):
        self.assertEqual(probe.signed_change(179, -179), 2.)
        self.assertEqual(probe.signed_change(-179, 179), -2.)
        self.assertEqual(probe.signed_change(90, -90), -180.)
        self.assertIsNone(probe.signed_change(None, 0))
        y = self.x.copy()
        y[0] = [2,0,0]
        y[5] = [2,0,1]
        r = self.measure([self.x, y])
        for field in ("sideLocal", "polarLocal", "torsion", "torsionDelta"):
            self.assertIsNone(r[field][1])

    def test_exact_pair_can_change_while_residue_stays_in_contact(self):
        def record(hb):
            hit = dict(pair=[4,6], distance=2.8, polar=True, packing=False, hb=hb)
            return dict(volume=100., contacts={self.key:hit})
        rows = [record([self.triple]), record(["other"]), record([]), dict(volume=100., contacts={})]
        r = self.measure([self.x]*4, records=rows)
        self.assertEqual(r["hits"], [0])
        self.assertEqual(r["events"], {"pair":[1], "8":[2], "1":[3], "2":[3], "4":[]})
        self.assertEqual(r["image"], [])
        self.assertEqual(probe.events([False,True,False,True]), [1,2,3])
        self.assertEqual(probe.events([True,True]), [])

    def test_periodic_image_guard_does_not_move_atoms(self):
        y = self.x.copy()
        y[6,0] += 50.
        hit = dict(pair=[4,6], distance=2.8, polar=True, packing=False, hb=[])
        r = self.measure([self.x, y], records=[dict(volume=125., contacts={self.key:hit})]*2)
        self.assertEqual(r["image"], [1])
        self.assertEqual(r["jumps"], [1])
        self.assertEqual(r["shifts"]["6"], [0., 50.])

    def test_reject_unbonded_repeated_and_ambiguous_selections(self):
        for path in ([0,1,2,3], [0,1,3,1], [True,3,4,5], [1,3,4,-1], [1,3,4,7], [0,1,3]):
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.select(path=path)
        for wrong in ("A:12:N · A:12:HG · Lig:1:O4", "A:12:OG · A:12:HG · A:12:N", "missing"):
            with self.assertRaises(ValueError):
                self.select(triple=wrong)
        for sample in (-1, True, 1):
            with self.assertRaises(ValueError):
                self.measure([self.x], sample=sample)
        self.g["bonds"].append([0,5])
        with self.assertRaises(ValueError):
            self.select()

    def test_no_implicit_hydrogen_or_invented_torsion(self):
        self.g["atoms"].pop(5)
        self.g["bonds"].pop()
        self.g["split"] = 5
        q = self.select(triple="")
        self.assertEqual(q["polar"], [])
        self.assertEqual(q["ids"], q["chi"])
        self.assertEqual([p["label"] for p in q["presets"]], ["χ1"])
        with self.assertRaises(ValueError):
            self.select()
        self.g["atoms"][0]["residue"] = "UNK"
        self.assertEqual(self.select(triple="")["ids"], [])


if __name__ == "__main__":
    unittest.main()
