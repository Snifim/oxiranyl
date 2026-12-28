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
        display=json.loads(Path("benchmarks/readiness-0991.json").read_text())["fictionalControls"]
        self.assertIs(display["confirmatoryEligible"],False)
        row=display["cases"][index]
        self.assertEqual(row["called"],report["values"]["candidate"]["coverage"]*report["eligible"])
        self.assertEqual(row["fp"],report["values"]["candidate"]["eligibleFPR"]*4)
        self.assertEqual(row["newErrors"],report["newFPFromNegative"]+report["newFPFromDeferred"])
        self.assertEqual(row["corrected"],report["fpToNegative"])
        self.assertEqual(row["avoidedByDeferral"],report["fpToDeferred"])
        self.assertEqual(row["missed"],report["missed"])

    def test_commitments_reject_truth_and_post_lock_changes(self):
        rows, forecasts, receipts, prior = demo.fiction()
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
                demo.assess(rows,changed,receipts,prior)
        for case in (forecasts["candidate"][:-1], forecasts["candidate"]+[forecasts["candidate"][0]]):
            with self.assertRaises(ValueError):
                demo.assess(rows,dict(forecasts,candidate=case),receipts,prior)
        for field, value in (("label",1),("units","different"),("history","unknown"),
                             ("rights",False),("study","paper-0")):
            changed = deepcopy(rows)
            target = next(r for r in changed if r["id"]=="mock-104")
            self.assertNotEqual(target[field],value)
            target[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                demo.assess(changed,forecasts,receipts,prior)

    def test_decision_transitions_and_controls(self):
        rows, forecasts, receipts, prior = demo.fiction()
        report = demo.assess(rows,forecasts,receipts,prior)
        shuffled = demo.assess(list(reversed(rows)),{k:list(reversed(v)) for k,v in forecasts.items()},receipts,prior)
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


class PairedControls(unittest.TestCase):
    def test_separate_roles_swap_and_replay(self):
        rows, forecasts, receipts, prior = demo.fiction()
        plan = demo.screen(rows)[0]
        self.assertEqual(set(plan), {"scope","ids","batch","objects","protocolDigest"})
        changed = deepcopy(rows)
        changed[1]["label"] = 1
        self.assertEqual(demo.screen(changed)[0],plan)
        with self.assertRaisesRegex(ValueError, "prior lock"):
            demo.reveal(changed,forecasts,receipts,prior)
        switched = deepcopy(rows)
        switched[1]["object"],switched[2]["object"] = switched[2]["object"],switched[1]["object"]
        with self.assertRaises(ValueError):
            demo.reveal(switched,forecasts,receipts,prior)
        with self.assertRaises(ValueError):
            demo.screen([dict(r, units="MOCK") for r in rows])
        changed_forecasts = deepcopy(forecasts)
        for arm in demo.ARMS:
            changed_forecasts[arm][0]["score"] = .51
        for batch in ("mock-001","mock-002"):
            replacement = demo.screen(rows, batch)[0]
            pair = {a:demo.freeze(replacement,a,values) for a,values in changed_forecasts.items()}
            with self.assertRaisesRegex(ValueError,"prior lock"):
                demo.reveal(rows,changed_forecasts,pair,prior)
        with self.assertRaises(ValueError):
            demo.freeze(dict(plan,truthDigest="forbidden"),"primary",forecasts["primary"])

    def test_held_object_and_batch_substitution(self):
        rows, forecasts, receipts, prior = demo.fiction()
        rows[-1]["object"] = rows[1]["object"]
        with self.assertRaisesRegex(ValueError,"Conflicting parent"):
            demo.screen(rows)
        rows, forecasts, pair, lock = demo.fiction(True)
        self.assertNotEqual(pair["primary"], receipts["primary"])
        with self.assertRaisesRegex(ValueError,"prior lock"):
            demo.reveal(rows,forecasts,dict(pair,primary=receipts["primary"]),lock)

    def test_called_denominator_support(self):
        for y, measure in ((0,"calledSpecificity"), (1,"calledSensitivity")):
            rows = [("a",y,0,1,.2,.8),("b",y,2,2,.6,.6)]
            for arm in (*demo.ARMS,"delta"):
                self.assertEqual(demo.independent_support(rows,arm,measure),1)

    def test_cross_stratum_screen_and_late_contamination(self):
        rows, forecasts, _, _ = demo.fiction()
        rows.append(dict(rows[0], id="mock-900", assay="Other"))
        plan, ledger, groups = demo.screen(rows)
        self.assertEqual([len(g) for g in groups.values()],[8,1])
        self.assertEqual(next(r for r in ledger["rows"] if r["id"]=="mock-998")["representative"],
                         "mock-805")
        for a in demo.ARMS:
            forecasts[a].append(dict(next(v for v in forecasts[a] if v["id"]=="mock-805"),
                                     id="mock-900"))
            with self.assertRaisesRegex(ValueError,"Different predictions"):
                demo.freeze(plan,a,forecasts[a][:-1]+[dict(forecasts[a][-1],score=.42)])
        pair = {a:demo.freeze(plan,a,values) for a,values in forecasts.items()}
        prior = demo.witness(rows,plan,pair)
        strata = demo.reveal(rows,forecasts,pair,prior)["strata"]
        self.assertEqual([s["eligible"] for s in strata],[8,1])
        self.assertIsNone(strata[1]["report"]["values"]["primary"]["calledSensitivity"])
        self.assertIsNone(strata[1]["report"]["values"]["candidate"]["auc"])
        with self.assertRaises(ValueError):
            demo.assess(rows,forecasts,pair,prior)
        rows.append(dict(rows[-1],id="mock-901",study="old",rights=False))
        with self.assertRaisesRegex(ValueError, "prior lock"):
            demo.reveal(rows,forecasts,pair,prior)
        plan, ledger, groups = demo.screen(rows)
        self.assertEqual([len(g) for g in groups.values()], [6,0])
        self.assertNotIn("mock-805",plan["ids"])
        for row in ledger["rows"]:
            if row["id"] in {"mock-805","mock-900","mock-602"}:
                self.assertIn("seen or unknown history",row["reasons"])

    def test_no_replication_no_precision(self):
        neg = ("shared",0,1,0,.9,.1)
        pos = ("shared",1,1,1,.95,.95)
        ci = demo.bootstrap([neg,pos])
        self.assertEqual(ci["delta"]["eligibleFPR"]["defined"],10000)
        self.assertIsNone(ci["delta"]["eligibleFPR"]["bounds"])
        self.assertFalse(demo.checks(demo.metrics([neg,pos]),ci)["upperDeltaFPRBelowZero"])
        self.assertEqual(demo.independent_support([neg]*385+[pos]*385,"delta","eligibleFPR"),1)
        part = demo.calibration_bins([neg]*31,0)["tenths"][9]
        self.assertFalse(part["sparse"])
        self.assertTrue(part["majorityFromOneComponent"])

    def test_asymmetric_missing_scores(self):
        p = ("a",0,1,2,.9,None)
        c = ("b",0,2,0,None,.1)
        neither = ("x",0,2,2,None,None)
        only_pos = ("d",1,2,1,.55,.9)
        cases = [p,c,neither]
        self.assertEqual(demo.availability(cases,0),dict(label=0,eligible=3,common=0,
            primaryOnly=1,candidateOnly=1,bothFailed=1))
        self.assertIsNone(demo.metrics(cases)["candidate"]["brier"])
        self.assertIsNone(demo.metrics(cases+[only_pos])["primary"]["auc"])
        self.assertAlmostEqual(demo.metrics(cases+[only_pos])["candidate"]["brier"],.01)
        self.assertAlmostEqual(demo.metrics(cases+[only_pos])["primary"]["eligibleFPR"],1/3)

    def test_exact_boundaries_both_arms(self):
        for r in demo.RULES.values():
            lo,hi,sim = r["negative"],r["positive"],r["similarity"]
            for score, expected in [(lo,0),(math.nextafter(lo,1),2),(math.nextafter(lo,0),0),
                                    (hi,1),(math.nextafter(hi,0),2),(math.nextafter(hi,1),1)]:
                self.assertEqual(demo.decision(score,sim,r)[0],expected)
                self.assertEqual(demo.decision(score,math.nextafter(sim,1),r)[0],expected)
                self.assertEqual(demo.decision(score,math.nextafter(sim,0),r),(2,"lowSimilarity"))
            self.assertEqual(demo.decision(None,0.,r),(2,"featureFailure"))
        limits = dict(precision=.85,coverage=.75,eligibleFPR=.2,eligibleRecall=.8,calledSensitivity=.8)
        ci = {"delta":{"eligibleFPR":{"bounds":[-.5,-.1]}}}
        self.assertTrue(all(demo.checks({"candidate":limits},ci).values()))

    def test_display_matches_entire_generated_projection(self):
        data = json.loads(Path("benchmarks/paired-0991.json").read_bytes())
        examples = demo.examples()
        self.assertEqual(json.loads(json.dumps(demo.display(examples),allow_nan=False)),data)
        self.assertEqual(data["cases"]["mixed"]["cellReasons"]["0-1-2"]["candidate"],
                         {"intermediateScore":1})
        for name, example in examples.items():
            self.assertEqual(example["transitions"]["truePositiveClass"][0],[0,1,0] if name=="mixed" else [0,0,1])
            self.assertFalse(example["promotionAllowed"])


if __name__ == "__main__":
    unittest.main()
