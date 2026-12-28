"""Reconcile published aggregates without reading molecular data or running models."""
import hashlib
import json
from pathlib import Path
import unittest


def read(name):
    return json.loads(Path("benchmarks", name+".json").read_text())


class DevelopmentEvidence(unittest.TestCase):
    def test_locked_protocol_and_coverage(self):
        r=read("mac-bbb-092")
        self.assertEqual(r["plan"],hashlib.sha256(Path("docs/bbb-092-plan.md").read_bytes()).hexdigest())
        self.assertEqual(r["input"],read("mac-bbb-091")["ledger"])
        c=r["curation"]
        self.assertEqual(c["original"],sum(c["dispositions"].values()))
        self.assertEqual(c["discordant"],c["withinSource"]+c["betweenUnanimousSources"])
        self.assertEqual((c["retainedBefore"],c["retainedAfter"]),(49,0))
        n=c["dispositions"]["retained"]
        self.assertEqual((n,c["groups"],sum(c["sources"].values())),(132,108,132))
        self.assertEqual(len(r["folds"]),5)
        self.assertEqual(sum(f["assessment"]["n"] for f in r["folds"]),n)
        self.assertEqual(sum(f["assessment"]["groups"] for f in r["folds"]),c["groups"])
        self.assertEqual(sum(f["assessment"]["positives"] for f in r["folds"]),114)
        for f in r["folds"]:
            outer=[f[k] for k in ("fit","calibration","assessment")]
            self.assertEqual(sum(x["n"] for x in outer),n)
            self.assertEqual(sum(x["groups"] for x in outer),c["groups"])
            self.assertEqual(len(f["inner"]),4)
            self.assertEqual(sum(x["validation"]["n"] for x in f["inner"]),f["fit"]["n"])
            for x in outer+[v for pair in f["inner"] for v in pair.values()]:
                self.assertTrue(0<x["positives"]<x["n"])
                self.assertTrue(min(x["classGroups"])>0)
                self.assertEqual(sum(x["sources"].values()),x["n"])
        for s in r["scores"].values():
            self.assertEqual(sum(b["n"] for b in s["bins"]),n)
            self.assertAlmostEqual(sum(b["n"]*b["observed"] for b in s["bins"]),114)
            self.assertTrue(all(b["sparse"]==(b["n"]<30) for b in s["bins"]))

    def test_all_methods_against_same_labels(self):
        r=read("mac-bbb-092")
        self.assertEqual(set(r["policies"]),{k+"-"+h for k in ("raw","sigmoid","logit") for h in ("0.70","0.85")})
        for name,x in r["policies"].items():
            p=x["paired"]
            self.assertEqual(p["baseline"],r["policies"]["raw-"+name.split("-")[1]]["paired"]["candidate"])
            for key,transpose in (("baseline",False),("candidate",True)):
                m=p[key]
                def counts(matrix):
                    return list(map(sum,zip(*matrix) if transpose else matrix))
                tn,fp,dn=counts(p["trueNegativeClass"])
                fn,tp,dp=counts(p["truePositiveClass"])
                self.assertEqual([tn,fp,fn,tp,dp,dn+dp],[m[k] for k in
                    ("tn","fp","fn","tp","uncertainPositive","uncertain")])
                self.assertEqual((tn+fp+dn,fn+tp+dp),(18,114))
                self.assertEqual(sum(m["reasons"].values()),dn+dp)
                self.assertEqual(m["eligibleFPR"]["rate"],fp/18)
                self.assertEqual(m["eligibleRecall"]["rate"],tp/114)
                self.assertEqual(m["coverage"]["rate"],(tn+tp+fn+fp)/132)
                self.assertEqual(m["calledSpecificity"]["rate"],tn/(tn+fp))
            self.assertGreater(p["candidate"]["eligibleFPR"]["rate"],.20)
            self.assertIn("eligibleFPR",x["failed"])
            self.assertTrue(x["missingDirectionFolds"])
            self.assertIn("callDirections",x["failed"])
            self.assertEqual("scoreRange" in x["failed"],bool(x["unreachableFolds"]))
            for m in x["deltaVsRaw"].values():
                self.assertEqual(m["ci"] is None,m["undefined"]>500)
        self.assertEqual(r["alwaysNegative"]["eligibleRecall"]["rate"],0.)
        self.assertIsNone(r["alwaysNegative"]["precision"]["rate"])

    def test_distribution_support_is_matched(self):
        d,old=read("logd-092"),read("logd-091")
        self.assertEqual(d["model"],old["digest"])
        for key,n,loss in (("all","test","mae"),("supported","supported","supportedMAE")):
            row=d[key]
            self.assertEqual(row["n"],old[n])
            self.assertAlmostEqual(row["mae"],old[loss])
            self.assertAlmostEqual(row["mae"]-row["medianMAE"],row["change"])
            self.assertLess(row["conditional95"][0],row["change"])
            self.assertGreater(row["conditional95"][1],row["change"])
        self.assertNotEqual(d["all"]["medianMAE"],d["supported"]["medianMAE"])
