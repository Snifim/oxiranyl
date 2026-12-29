"""Standalone synthetic controls. Never fetch data or invoke any scientific engine."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path[:0] = [str(Path(sys.executable).resolve().parents[3]/"properties"), str(Path("benchmarks").resolve())]
import unbound_0150 as pilot
import unbound_score_0150 as score
import numpy as np


class Controls(unittest.TestCase):
    def test_bounds(self):
        plan = json.loads(pilot.PLAN.read_text())
        pilot.validate(plan)
        longer = deepcopy(plan)
        longer["pairs"].append(dict(plan["pairs"][0],apo="0ZZZ"))
        with self.assertRaises(ValueError):
            pilot.validate(longer)
        with self.assertRaises(ValueError):
            pilot.verify(plan,dict(plan=pilot.LOCK, methods=pilot.methods(),rows=[]))
        plan["pairs"][0]["holo"] = plan["pairs"][1]["apo"]
        with self.assertRaises(ValueError):
            pilot.validate(plan)

    def test_early_reference(self):
        with patch.object(pilot,"acquire") as network, patch.object(pilot,"git",return_value=b""):
            with self.assertRaises(ValueError):
                pilot.run("fetch-holo")
            network.assert_not_called()

    def test_history(self):
        history = []
        def git(*args):
            if args[0]=="rev-parse":
                return b"false"
            if args[0]=="log":
                return b"".join(history)
            if args[0]=="ls-tree":
                return b""
            return Path(args[1].split(":",1)[1]).read_bytes()
        with patch.object(pilot,"git",side_effect=git):
            pilot.verify_history(False)
            with self.assertRaises(ValueError):
                pilot.verify_history(True)
            history.append(b"created\n")
            pilot.verify_history(True)
            history.append(b"deleted\n")
            with self.assertRaises(ValueError):
                pilot.verify_history(False)
            history.append(b"replaced\n")
            with self.assertRaises(ValueError):
                pilot.verify_history(True)

    def test_common_missing_ca(self):
        x = dict(enumerate(np.random.default_rng(5).normal(size=(54,3))))
        score.fit(x,x,{},[60,60])
        for k in range(3):
            x.pop(k)
        stats = {}
        with self.assertRaises(ValueError):
            score.fit(x,x,stats,[60,60])
        self.assertEqual((stats["correspondences"],stats["observed"]),(51,[60,60]))

    def test_rigid_fit(self):
        rng = np.random.default_rng(53)
        x = rng.normal(size=(60,3))
        r = np.array([[0,1,0],[-1,0,0],[0,0,1]])
        y = x@r + [3,4,5]
        src,dst = [dict(enumerate(z)) for z in (x,y)]
        a,t = score.fit(src,dst,{})
        np.testing.assert_allclose([3,1,7]@a+t, [2,7,12])
        y[:,0] *= -1
        a,t = score.fit(src,dst,{})
        self.assertAlmostEqual(np.linalg.det(a),1)
        with self.assertRaises(ValueError):
            score.fit(dict(list(src.items())[9:]),dst,{})
        with self.assertRaises(ValueError):
            score.fit(src,dict(enumerate([[i,0,0] for i in range(60)])),{})

    def test_obstruction(self):
        pts = [[-6,0,0],[6,0,0]]
        atom = dict(label_comp_id="GOL",cartn_x="8",cartn_y="0",cartn_z="0",occupancy=".4")
        self.assertEqual(score.neighbors([atom],pts),[1,0])
        self.assertEqual(score.neighbors([dict(atom,label_comp_id="HOH")],pts),[0,1])
        self.assertEqual(score.neighbors([dict(atom,cartn_x=10)],pts),[1,0])

    def test_box_and_denominators(self):
        first = dict(rank=0,center=[6,0,0],side=16,sourceBlocked=True,boxEligible=True,issues=["water"])
        later = dict(first,rank=1,issues=[],sourceBlocked=False,center=[1,0,0])
        pred = dict(automatic=True,baseline=[6.001,0,0],candidates=[first,later])
        m = score.metrics(np.array([[-6,0,0],[6,0,0]]),pred)
        self.assertTrue(m["firstHit"] and m["applicableHit"])
        self.assertFalse(m["centroidHit"] or m["boxHit"] or m["complete"])
        later["center"] = [0,0,0]
        self.assertTrue(score.metrics(np.array([[-6,0,0],[6,0,0]]),pred)["complete"])
        pred["candidates"] = []
        m2 = score.metrics(np.array([[0,0,0]]),pred)
        with patch.object(score,"score",side_effect=[dict(m,assessable=True),dict(m2,assessable=True),
                                                   dict(assessable=False)]):
            result = score.report({"pairs":[1,2,3]}, {"rows":[pred]*3}, "control")
        self.assertEqual(result["counts"]["firstHit"]["success"],1)
        self.assertEqual(result["counts"]["firstHit"]["assessable"],2)
        self.assertEqual(result["paired"]["firstOnly"],1)
        self.assertEqual(result["paired"]["missing"],1)
        self.assertEqual(result["paired"]["unassessable"],1)


if __name__ == "__main__":
    unittest.main()
