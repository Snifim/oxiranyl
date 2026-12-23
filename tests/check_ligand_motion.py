"""Opt-in offline tests of synthetic coordinates only. No integration or input files."""
import json
import unittest

import numpy as np

from chemflow.dynamics import ligand_motion as lm


class LigandMotion(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        self.x -= self.x.mean(axis=0)
        self.r = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
        self.d = np.array([3., 4., 0.])

    def test_pure_moves_and_combined_motion(self):
        x, r, d = self.x, self.r, self.d
        frames = np.array([x, x+d, x@r, 1.2*x, 1.2*x@r+d, x@r@r])
        before = frames.copy()
        result = lm.decompose(x, frames)
        self.assertEqual(result["rotation"], [0, 0, 90, 0, 90, 180])
        self.assertEqual(result["translation"], [0, 5, 0, 0, 5, 0])
        self.assertEqual(result["delta"][4], d.tolist())
        radius = np.sqrt(np.mean(np.sum(x*x, axis=1)))
        np.testing.assert_allclose(result["deformation"], [0,0,0,.2*radius,.2*radius,0], atol=1e-8)
        np.testing.assert_allclose(result["matrix"][4], r, atol=1e-8)
        np.testing.assert_array_equal(frames, before)
        np.testing.assert_allclose(np.square(result["total"]),
                                   np.square(result["translation"])+np.square(result["deformation"])
                                   +result["fitGain"], atol=1e-6)
        json.dumps(result, allow_nan=False)

    def test_planar_points_are_sufficient_but_a_line_is_not(self):
        p = self.x[:3]
        self.assertEqual(lm.decompose(p,[p@self.r])["rotation"], [90])
        for z in (self.x[:1], self.x[:2], np.array([[0.,0,0],[1.,0,0],[2.,1e-6,0]])):
            row = lm.decompose(z, [z@self.r+self.d])
            self.assertEqual(row["matrix"], [None])
            self.assertEqual(row["rotation"], [None])
            self.assertAlmostEqual(row["deformation"][0], 0.)
            self.assertIsInstance(row["translation"][0], float)

    def test_reflections_are_never_accepted_as_a_perfect_fit(self):
        mirror = self.x * [-1,1,1]
        row = lm.decompose(self.x, [mirror])
        self.assertGreater(row["deformation"][0], 0.1)
        self.assertAlmostEqual(np.linalg.det(row["matrix"][0]), 1., places=6)
        # An isotropic reflected tetrahedron has many equally good proper fits.
        p = np.array([[1,1,1],[-1,-1,1],[1,-1,-1],[-1,1,-1]], float)
        self.assertIsNone(lm.decompose(p,[-p])["rotation"][0])

    def test_a_shared_change_of_frame_preserves_observables(self):
        y = self.x@self.r + self.d
        y[2] += [0.,.4,1.]
        one = lm.decompose(self.x, [y])
        two = lm.decompose(self.x@self.r + 41, [y@self.r + 41])
        for name in ["total","translation","rotation","centered","fitGain","deformation"]:
            np.testing.assert_allclose(one[name],two[name], atol=1e-7)

    def test_fixed_identities_and_hydrogen_exclusion(self):
        xyz = np.vstack([[0.,0.,0.], self.x, [0.,0.,1.]])
        doc = dict(xyz=xyz, topology=dict(split=1, atoms=[
            dict(id=str(i), element=e) for i,e in enumerate("NCCCCH")]))
        samples = np.stack([xyz.copy(), xyz.copy()])
        samples[1,1:5] += self.d
        samples[1,-1] += 50.
        report = lm.describe(doc, 1)
        lm.append(report, doc, samples)
        self.assertEqual(report["heavyAtomIndices"], [1,2,3,4])
        self.assertEqual(report["rows"][0]["total"], [5.,0.])
        self.assertEqual(report["rows"][0]["deformation"], [0.,0.])
        for sample in [-1, True, 2, 1.]:
            self.assertRaises(ValueError, lm.append, lm.describe(doc,sample), doc, samples)
        doc["topology"]["atoms"][2]["id"] = "1"
        self.assertRaises(ValueError, lm.describe, doc)

    def test_bad_coordinates_and_mapping(self):
        for broken in ([], [self.x[:2]], [self.x*np.nan], np.zeros((1,4,2))):
            self.assertRaises(ValueError, lm.decompose, self.x, broken)
        # No silent atom permutations to improve the fit.
        self.assertGreater(lm.decompose(self.x,[self.x[::-1]])["deformation"][0],0.1)


if __name__ == "__main__":
    unittest.main()
