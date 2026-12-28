"""Optional tests for the invented comparison. Require authorization before running."""
from copy import deepcopy
from pathlib import Path
import json
import math
import unittest
from unittest.mock import Mock

from tests import bbb_rehearsal as demo


class InventedComparison(unittest.TestCase):
    def assert_display(self, report, index):
        display=json.loads(Path("benchmarks/readiness-096.json").read_text())["fictionalControls"]
        self.assertIs(display["confirmatoryEligible"],False)
        row=display["cases"][index]
        self.assertEqual(row["called"],report["values"]["candidate"]["coverage"]*report["eligible"])
        self.assertEqual(row["fp"],report["values"]["candidate"]["eligibleFPR"]*4)
        self.assertEqual(row["newErrors"],report["newFPFromNegative"]+report["newFPFromDeferred"])
        self.assertEqual(row["corrected"],report["fpToNegative"])
        self.assertEqual(row["avoidedByDeferral"],report["fpToDeferred"])
        self.assertEqual(row["missed"],report["missed"])

    def test_commitments_reject_truth_and_post_lock_changes(self):
        rows, forecasts, receipts = demo.fiction()
        plan, _, _ = demo.screen(rows)
        for arm, values in forecasts.items():
            self.assertEqual(demo.freeze(plan,arm,list(reversed(values))),receipts[arm])
        for field, value in (("label",0),("component","new"),("score",math.inf),
                             ("score",True),("similarity",False),("id","  "),("score",1.1),
                             ("similarity",math.nan),("similarity",None),("score",.75)):
            changed = deepcopy(forecasts)
            target = next(r for r in changed["primary"] if r["id"]=="mock-805")
            self.assertNotEqual(target.get(field),value)
            target[field] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                demo.assess(rows,changed,receipts)
        for case in (forecasts["candidate"][:-1], forecasts["candidate"]+[forecasts["candidate"][0]]):
            with self.assertRaises(ValueError):
                demo.assess(rows,dict(forecasts,candidate=case),receipts)
        for field, value in (("label",1),("units","different"),("history","unknown"),
                             ("rights",False),("study","paper-0")):
            changed = deepcopy(rows)
            target = next(r for r in changed if r["id"]=="mock-104")
            self.assertNotEqual(target[field],value)
            target[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                demo.assess(changed,forecasts,receipts)

    def test_decision_transitions_and_controls(self):
        rows, forecasts, receipts = demo.fiction()
        report = demo.assess(rows,forecasts,receipts)
        shuffled = demo.assess(list(reversed(rows)),{k:list(reversed(v)) for k,v in forecasts.items()},receipts)
        self.assertEqual(report,shuffled)
        self.assert_display(report,0)
        self.assertFalse(report["confirmatoryEligible"])
        self.assertEqual([s["minimumParentShortfall"] for s in report["classSupport"]], [381,381])
        self.assertTrue(all(s["necessarilyBelowMinimum"] for s in report["classSupport"]))
        self.assertFalse(report["promotionAllowed"])
        self.assertFalse(report["independentValidation"])
        self.assertIsNone(report["effectiveN"])
        self.assertEqual(report["disposition"]["counts"],dict(provisional=8,held=1,duplicate=1))
        self.assertEqual((report["eligible"],report["commonFinite"]), (8,7))
        self.assertEqual(report["commonByClass"], [4,3])
        self.assertEqual(report["values"]["delta"]["eligibleFPR"],-.25)
        self.assertEqual(report["values"]["candidate"]["eligibleTNR"],.25)
        self.assertEqual(report["values"]["candidate"]["calledSpecificity"],.5)
        self.assertEqual(report["values"]["candidate"]["eligibleRecall"],.5)
        self.assertEqual(report["values"]["candidate"]["calledSensitivity"],1.)
        self.assertEqual(report["transitions"]["candidate"]["reasons"],
                         dict(lowSimilarity=1, intermediateScore=2, featureFailure=1))
        self.assertEqual((report["fpToNegative"],report["fpToDeferred"],
                          report["newFPFromNegative"],report["newFPFromDeferred"]), (1,1,1,0))
        self.assertEqual(report["controls"]["alwaysNegative"]["auc"],.5)
        self.assertEqual(report["controls"]["alwaysNegative"]["allEligible"]["eligibleRecall"],0)
        self.assertAlmostEqual(report["controls"]["inventedDevelopmentPrevalence"]["brier"],
                               (4*.6**2+3*.4**2)/7)
        ci = report["conditionalIntervals"]["delta"]["eligibleFPR"]
        self.assertEqual(ci["defined"],10000)
        self.assertGreaterEqual(ci["bounds"][1],0)
        self.assertIn("upperDeltaFPRBelowZero",report["missed"])

    def test_zero_false_positives_by_silence_fails(self):
        report = demo.assess(*demo.fiction(True))
        self.assert_display(report,1)
        c = report["values"]["candidate"]
        self.assertEqual((c["coverage"],c["eligibleFPR"],c["eligibleTNR"]), (0,0,0))
        self.assertIsNone(c["precision"])
        self.assertIn("coverage",report["missed"])
        self.assertIn("eligibleRecall",report["missed"])
        self.assertIn("precision",report["missed"])
        self.assertEqual(report["commonFinite"],7)
        self.assertEqual(report["conditionalIntervals"]["candidate"]["precision"],
                         dict(defined=0,undefined=10000,bounds=None))
        self.assertFalse(report["promotionAllowed"])

    def test_whole_component_draws_and_strict_limit(self):
        # Scored rows in separate single-class components. Missing one class
        # occurs in roughly a quarter of draws, regardless of component size.
        neg = ("one",0,0,0,.1,.1)
        pos = ("two",1,1,1,.8,.8)
        ci = demo.bootstrap([neg,neg,neg,pos])["delta"]
        self.assertTrue(2300 < ci["eligibleFPR"]["undefined"] < 2700)
        for metric in ("eligibleFPR","eligibleRecall","auc"):
            self.assertIsNone(ci[metric]["bounds"])
        self.assertEqual(ci["coverage"]["bounds"],[0.,0.])
        values = demo.metrics([neg,pos])
        self.assertFalse(demo.checks(values,dict(delta=dict(eligibleFPR=dict(bounds=[0,0]))))
                         ["upperDeltaFPRBelowZero"])
        self.assertEqual(demo.interval([None]*500+[1]*9500)["bounds"],[1,1])
        self.assertIsNone(demo.interval([None]*501+[1]*9499)["bounds"])
        with self.assertRaises(ValueError):
            demo.interval([0]*9999)

    def test_members_and_multiplicity(self):
        a = ("one",0,1,0,.8,.1)
        b = ("one",0,0,0,.1,.2)
        c = ("two",0,0,0,.3,.3)
        d = ("three",1,1,1,.8,.8)
        groups = {"one":[a,b], "two":[c], "three":[d]}
        sampler = Mock()
        sampler.choice.side_effect = ["one","one","two"]
        draw = demo.paired_draw(groups,sorted(groups),sampler)
        self.assertEqual(draw,[a,b,a,b,c])
        self.assertAlmostEqual(demo.metrics(draw)["delta"]["eligibleFPR"],-.4)

    def test_score_ties_sparse_and_boundary_bins(self):
        self.assertEqual(demo.scored([(1,.5),(0,.5)]),dict(auc=.5,brier=.25))
        self.assertIsNone(demo.scored([(1,.5)])["auc"])
        self.assertEqual(demo.scored([]),dict(auc=None,brier=None))
        self.assertEqual(demo.scored([(0,1),(1,0)])["auc"],0)
        bins = demo.scored([(0,0)]*29+[(0,.1)]*30+[(1,.9),(1,1)],True)["tenths"]
        self.assertEqual([b["n"] for b in bins],[29,30,0,0,0,0,0,0,0,2])
        self.assertTrue(bins[0]["sparse"])
        self.assertFalse(bins[1]["sparse"])
        self.assertIsNone(bins[2]["observed"])


if __name__ == "__main__":
    unittest.main()
