"""Fictitious metadata and bit patterns. No results, cheminformatics or model calls."""
from copy import deepcopy
import unittest

from benchmarks.sar_roster import screen


def bitword(n):
    return format(n,"0512x")


def example():
    return [dict(id=f"s{i}",split="development" if i<60 else "holdout",
                 context="fixed-assay",publication=f"paper{i//5}",family=f"family{i//5}",
                 parent=f"parent{i}",series=f"series{i//10 if i<60 else 6+(i-60)%3}",
                 scaffold="",acyclic=True,fingerprint=bitword((3<<200)|(1<<(i+30))),kind="point",
                 neutral=True,singleComponent=True,assignedStereo=True,fingerprintProfile="morgan-r2-2048-v1",
                 identity=True,material=True,rights=True,comparable=True,independent=True,
                 replicates=3,uncertainty=True,sdMicroLog=300000) for i in range(80)]


class Roster(unittest.TestCase):
    def test_minimum_and_order(self):
        rows=example()
        result=screen(rows)
        self.assertEqual(result,screen(rows[::-1]))
        self.assertTrue(result["metadataChecksMet"])
        self.assertEqual(result["groups"],9)
        self.assertEqual(result["auditedPairs"],3160)
        self.assertEqual(result["summary"]["holdout"]["eligibleSeries"],3)
        self.assertFalse(result["trainingAuthorized"] or result["independentValidation"]
                         or result["scientificPromotion"])
        rows[0]["sdMicroLog"]=300001
        self.assertNotEqual(result["rosterSHA256"],screen(rows)["rosterSHA256"])
        for row in rows[:30]:
            row["sdMicroLog"]=300001
        self.assertEqual(screen(rows)["developmentMedianMicroLog"],300000.5)
        self.assertFalse(screen(rows)["metadataChecksMet"])

    def test_censored_bridge(self):
        rows=example()
        rows[60].update(scaffold="shared",acyclic=False)
        extra=dict(rows[0],id="bridge",parent="other",kind="bound",scaffold="shared",
                   acyclic=False,fingerprint=bitword(1),replicates=None,sdMicroLog=None)
        rows.append(extra)
        result=screen(rows)
        self.assertIn("Linked structures cross split",result["holds"])
        self.assertEqual(result["summary"]["development"]["raw"],61)
        self.assertEqual(result["observations"],{"bound":1,"point":80})
        groups={r["id"]:r["group"] for r in result["rows"]}
        self.assertEqual(groups["s2"],groups["s63"])
        extra.update(scaffold="",acyclic=True)
        self.assertTrue(screen(rows)["metadataChecksMet"])
        extra["fingerprint"]=None
        held=screen(rows)
        self.assertEqual(held["missingFingerprints"],1)
        self.assertFalse(held["metadataChecksMet"])

    def test_aliases_and_duplicate_parents(self):
        rows=example()
        rows[0]["family"]=" Family12 "
        self.assertIn("Publication family crosses split",screen(rows)["holds"])
        rows=example()
        rows[1]["parent"]=rows[0]["parent"]
        decision=screen(rows)
        self.assertEqual(decision["summary"]["development"]["eligibleParents"],58)
        self.assertIn("Repeated nonstereo parent",decision["holds"])
        self.assertFalse(decision["metadataChecksMet"])
        rows=example()
        rows[0].update(scaffold="ring",acyclic=False)
        rows[15].update(scaffold="Ring",acyclic=False)
        self.assertIn("Linked series need regrouping",screen(rows)["holds"])

    def test_similarity_boundary(self):
        rows=example()
        rows[0]["fingerprint"]=bitword(2**20-1)
        rows[60]["fingerprint"]=bitword(2**19-1)
        result=screen(rows)
        self.assertEqual(result["nearPairs"],1)
        self.assertIn("Linked structures cross split",result["holds"])
        rows[60]["fingerprint"]=bitword(2**18-1)
        self.assertTrue(screen(rows)["metadataChecksMet"])

    def test_cross_series_support_and_collisions(self):
        rows=example()
        rows[0]["fingerprint"]=rows[1]["fingerprint"]
        result=screen(rows)
        self.assertFalse(result["metadataChecksMet"])
        self.assertEqual(result["fingerprintCollisions"],1)
        # Each possible supported pair shares two of five on-bits across groups.
        rows=example()
        for i,r in enumerate(rows[:60]):
            r["fingerprint"]=bitword((3<<200) | (1<<(i+30)) | (3<<(700+2*i) if i>=48 else
                                        (1<<(400+2*i)) if i<10 else 0))
        # Only the first group has four bits. All other supported groups have three.
        self.assertTrue(screen(rows)["metadataChecksMet"])
        self.assertEqual(screen(rows)["groupedDevelopmentSupport"],dict(numerator=48,denominator=60))
        rows[47]["fingerprint"]=bitword(1<<900)
        self.assertFalse(screen(rows)["metadataChecksMet"])
        rows=example()
        for i,r in enumerate(rows[:60]):
            r["fingerprint"]=bitword(1<<(500+i))
        self.assertEqual(screen(rows)["groupedDevelopmentSupport"]["numerator"],0)

    def test_missing_quality_and_label_fields(self):
        for k,v in (("rights",False),("fingerprint","0"*512),("scaffold",None),("context","different"),
                    ("replicates",1),("independent",False),("sdMicroLog",None),("identity",None),
                    ("parent","unknown"),("material",False),("kind","absent"),("neutral",False),
                    ("singleComponent",False),("assignedStereo",None),("fingerprintProfile","other")):
            rows=example()
            rows[0][k]=v
            self.assertFalse(screen(rows)["metadataChecksMet"],k)
        rows=example()
        for k,v in (("id"," S1 "),("observed",1),("replicates",True),("identity","yes"),
                    ("split","training"),("sdMicroLog",.1),("score",0)):
            modified=deepcopy(rows)
            modified[0][k]=v
            with self.assertRaises(ValueError):
                screen(modified)
