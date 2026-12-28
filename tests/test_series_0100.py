"""Synthetic intake and public aggregate arithmetic. No model dependencies."""
import hashlib
import json
from pathlib import Path
import unittest

from benchmarks import endpoint_intake as intake

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((ROOT / "benchmarks" / name).read_bytes())


class Endpoints(unittest.TestCase):
    def test_aggregate(self):
        result = read("bbb-balance-0100.json")
        self.assertEqual(result["primary"], "0.24")
        self.assertFalse(result["promoted"])
        self.assertEqual(result["plan"], hashlib.sha256((ROOT/"docs/bbb-0100-plan.md").read_bytes()).hexdigest())
        self.assertEqual([row["method"] for row in result["rows"]],
                         ["raw","balanced","trees","blend","calibrated"])
        for row in result["rows"]:
            (tn,fp,dn),(fn,tp,dp)=row["counts"]
            self.assertEqual((tn+fp+dn,fn+tp+dp),(18,114))
            metrics=row["paired"]["candidate"]
            for key,n,d in [("eligibleFPR",fp,18),("eligibleRecall",tp,114),
                            ("negativeCoverage",tn+fp,18),("positiveCoverage",tp+fn,114),
                            ("precision",tp,tp+fp),("coverage",132-dn-dp,132)]:
                self.assertEqual((n,d),(metrics[key]["numerator"],metrics[key]["denominator"]))
                self.assertAlmostEqual(metrics[key]["rate"],n/d)
            self.assertTrue(row["failed"])
            self.assertEqual("false positives" in row["failed"],fp/18>.20)
            self.assertEqual("missing call direction in assessment fold" in row["failed"],
                             bool(row["missingDirectionFolds"]))
            self.assertEqual("Brier vs prevalence" in row["failed"],row["brier"]>=result["prevalenceBrier"])
        self.assertEqual(result["rows"][1]["counts"],[[11,4,3],[13,40,61]])

    def test_catalog(self):
        audit=read("endpoint-0100.json")
        c=audit["catalog"]
        self.assertEqual(sum(c["categories"].values()),c["assays"])
        self.assertEqual((c["assays"],c["publications"],c["recordsAdmitted"]),(2759,1331,0))
        self.assertLessEqual(c["both"],min(c["ratioPapers"],c["unboundWording"]))
        for row in audit["invented"]:
            self.assertEqual(row,intake.regression(intake.invented(row["endpoint"])))

    def test_bridges(self):
        rows=intake.invented("binary")
        rows[0]["study"]="doi:10.1000/MOCK"
        bridge=dict(rows[8],id="bridge",split="excluded",study="https://doi.org/10.1000/mock")
        self.assertRaisesRegex(ValueError,"cross partitions",intake.partition,rows+[bridge])
        rows[4]["tautomerFamily"]=rows[2]["tautomerFamily"]
        self.assertRaisesRegex(ValueError,"cross partitions",intake.partition,rows)

    def test_device_limits(self):
        from benchmarks.cuda_qualification import accept
        self.assertTrue(accept(.01,.01,.00001))
        for i in range(3):
            for x in (float("nan"),float("inf"),.02,-1):
                values=[0.,0.,0.]
                values[i]=x
                self.assertFalse(accept(*values))

    def test_incompatible(self):
        for key,value in [("value",True),("value",float("nan")),("feature",float("inf")),
                          ("units","nM"),("species","other"),("id","0"),("parent","parent0"),
                          ("time","unknown"),("state","0"),("pH","7.2"),("matrix","other")]:
            with self.subTest(key=key):
                rows=intake.invented("PAMPA")
                rows[1][key]=value
                self.assertRaises(ValueError,intake.partition,rows)
        for key in ("P-gp","BCRP","binary"):
            rows=intake.invented(key)
            intake.partition(rows)
            rows[-1]["value"]=2
            self.assertRaises(ValueError,intake.partition,rows)

    def test_latest(self):
        from chemflow.campaign import saved_bbb
        row=dict(kind="bbb",state="a",id="one",created="now",blob="one",summary={})
        items=[row,dict(row,id="two",blob="two",imported=True)]
        project=dict(results=items)
        self.assertIsNone(saved_bbb(project,dict(id="b"),None))
        self.assertEqual(saved_bbb(project,dict(id="a"),None)["status"],"Historical import")
        items[-1]["imported"]=False
        read=[]
        def get(key):
            read.append(key)
            return "{"
        result=saved_bbb(project,dict(id="a"),get)
        self.assertEqual(result["status"],"Evidence withheld")
        self.assertNotIn("score",result)
        self.assertEqual(read,["two"])

    def test_perturbation(self):
        rows=intake.invented("unbound")
        original=intake.regression(rows)
        for row in rows[8:]:
            row["value"]+=1
        result=intake.regression(rows)
        self.assertAlmostEqual(original["bias"]-result["bias"],1)
        self.assertAlmostEqual(result["mae"]-original["mae"],1)
        rows[0]["qualifier"]=">"
        self.assertEqual(intake.regression(rows)["excluded"],{"bound":1})
