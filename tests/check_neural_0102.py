"""Opt-in invented data only. No downloads or persisted estimators."""
import unittest
import warnings
from unittest.mock import patch

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import roc_auc_score

from benchmarks import bbb_neural as d


class Neural(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(102)
        self.x = rng.normal(size=(240,10))
        self.y = ((self.x[:,0]*self.x[:,1]) > 0).astype(int)
        self.g = np.arange(240)//2
        self.split = dict(fit=list(range(160)), calibration=list(range(160,200)),
                          assessment=list(range(200,240)))

    def fit(self):
        return d.train(self.x, self.y, self.g, self.split)

    def test_deterministic_signal_and_permutation(self):
        linear, p = self.fit()
        b, q = self.fit()
        np.testing.assert_allclose(p, q, rtol=0, atol=1e-10)
        np.testing.assert_allclose(linear, b, rtol=0, atol=1e-10)
        score = roc_auc_score(self.y[200:], p.mean(axis=0)[200:])
        self.y[:160] = np.random.default_rng(204).permutation(self.y[:160])
        _, shuffled = self.fit()
        control = roc_auc_score(self.y[200:], shuffled.mean(axis=0)[200:])
        print("Invented interaction, shuffled fit labels", score, control)
        self.assertGreater(score,control)
        self.assertGreater(score,.7)

    def test_disjoint_scaling(self):
        linear, scores = self.fit()
        self.x[160:] += 1000
        self.y[160:] = 1-self.y[160:]
        other, changed = self.fit()
        np.testing.assert_allclose(scores[:,:160],changed[:,:160])
        np.testing.assert_allclose(linear[:160],other[:160])

    def test_invalid_partitions_and_descriptors(self):
        self.g[-1]=self.g[0]
        with self.assertRaisesRegex(ValueError,"Overlapping"):
            self.fit()
        self.g[-1]=200
        self.y[160:200]=1
        with self.assertRaisesRegex(ValueError,"one class"):
            self.fit()
        self.x[0,0] = np.nan
        with self.assertRaisesRegex(ValueError,"Invalid descriptors"):
            self.fit()

    def test_thresholds_and_membership(self):
        for slope, limits, expected in [(1,[.35,.7],(False,False,False)),
                                        (-1,[.9,.2],(True,False,False)),
                                        (0,[.5,.5],(True,True,True))]:
            f = d.calibration_flags(dict(slope=slope,limits=limits))
            self.assertEqual((f["reversed"],f["unreachableNegative"],f["unreachablePositive"]),expected)
        self.split["fit"].pop()
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            self.fit()
        self.split["fit"].append(0)
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            self.fit()

    def test_failure_and_deferrals(self):
        with patch.object(d.MLPClassifier,"fit",side_effect=lambda *a, **kw: warnings.warn("test", ConvergenceWarning)):
            with self.assertRaises(ConvergenceWarning):
                self.fit()
        roster=[("a",1,1),("b",0,2)]
        for p in ([.99,.99],[.5,.5]):
            calls=d.calls(roster,p,[1,1],[.1,.1])
            m=d.reporting.paired(roster,calls,calls)["candidate"]
            self.assertTrue(d.failures(m,.5,.25))
        with self.assertRaises(ValueError):
            d.calls(roster,[.1,np.nan],[1,1],[0,0])
        with self.assertRaises(ValueError):
            d.reporting.paired(roster, calls*2, calls)


if __name__=="__main__":
    unittest.main(verbosity=2)
