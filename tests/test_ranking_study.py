"""Fabricated numerical examples. No search, minimization or simulation."""
from pathlib import Path
import json
import unittest
from benchmarks import ranking_study as rs

HERE = Path(__file__).resolve().parents[1]/"examples/validation"


class RankingStudy(unittest.TestCase):
    def setUp(self):
        self.plan=json.loads((HERE/"trio-plan.json").read_bytes())
        self.payload=json.loads((HERE/"trio-results.json").read_bytes())
        self.d=self.payload["design"]
        self.p=self.payload["pool"]["case-0001"]
        self.s=self.payload["scores"]

    def test_staged_locks_and_failed_seed(self):
        frozen=rs.receipt(self.payload)
        self.assertEqual(frozen,self.plan["receipt"])
        self.assertEqual(frozen["designSHA256"],rs.receipt(dict(design=self.d))["designSHA256"])
        out=rs.audit.evaluate((HERE/"trio-plan.json").read_bytes(),(HERE/"trio.sha256").read_text().strip(),
                              (HERE/"trio-results.json").read_bytes())
        self.assertEqual((out["n"],out["recovered"],out["sampledRecovered"],out["missingRuns"]),(1,0,1,1))
        m=out["study"]
        self.assertFalse(m["custodyVerified"] or m["independentValidation"] or out["promotion"])
        self.assertEqual([x["gained"] for x in m["contrasts"]],[1,1,0])
        self.assertTrue(all(x["familyDelta95"] is None for x in m["contrasts"]))
        self.assertEqual(m["summary"]["minimization"]["ties"],1)
        self.assertEqual(out["cases"][0]["runs"][1]["rankings"]["minimization"]["rank"],1)
        slot=self.s["trajectory/case-0001/2/1"]
        slot["failure"]="timeout"
        with self.assertRaises(ValueError):
            rs.receipt(self.payload)
        del slot["score"]
        with self.assertRaises(ValueError):
            rs.compare(self.plan,self.payload)
        self.plan["receipt"]=rs.receipt(self.payload)
        d=rs.compare(self.plan,self.payload)
        self.assertEqual(d["study"]["summary"]["trajectory"]["failedSeeds"],1)
        self.assertEqual(d["study"]["summary"]["minimization"],m["summary"]["minimization"])
        ranks=d["cases"][0]["runs"][1]["rankings"]
        self.assertIsNone(ranks["trajectory"]["rank"])
        self.assertEqual(ranks["trajectory"]["failures"],[dict(rank=1,reason="timeout")])

    def test_reject_stale_or_ambiguous(self):
        for raw in [b'{"x":1,"x":2}',b'{"v":NaN}']:
            with self.assertRaises(ValueError):
                rs.audit.parse_document(raw)
        obj=self.s["trajectory/case-0001/2/1"]
        other=self.s["trajectory/case-0001/2/2"]
        for group,k,v in [
            (self.d,"reference",{}),(self.d,"maxRanks",1),(self.d,"seeds",[1,1,3]),
            (self.p,"4",[]),(self.p["1"][0],"reference",[]),(self.p["1"][0],"rank",True),
            (self.p["1"][0]["xyz"][1],0,3),(self.p["2"][1],"contacts",["X"]),
            (self.d["methods"]["trajectory"],"order","higher"),(obj,"score",2),
            (obj,"score",float("inf")),(obj,"binding",other["binding"]),
            (self.plan["reference"]["cases"][0],"family","different")]:
            exists=isinstance(group,list) or k in group
            before=group[k] if exists else None
            group[k]=v
            with self.subTest(k=k),self.assertRaises(ValueError):
                rs.compare(self.plan,self.payload)
            if exists:
                group[k]=before
            else:
                del group[k]
        self.s.pop("minimization/case-0001/1/1")
        with self.assertRaises(ValueError):
            rs.receipt(self.payload)

    def rebuild(self):
        lock=rs.freeze_pool(self.d,self.payload["pool"])
        self.payload.update(designReceipt=lock["designSHA256"],poolReceipt=lock["poolSHA256"])
        for k,v in lock["bindings"].items():
            self.payload["scores"][k]["binding"]=v
        self.plan["receipt"]=rs.receipt(self.payload)

    def test_prior_receipts_and_coordinate_identity(self):
        old=self.payload["poolReceipt"]
        self.p["1"][0]["xyz"][1][0]=10
        self.rebuild()
        self.payload["poolReceipt"]=old
        with self.assertRaisesRegex(ValueError,"Earlier"):
            rs.compare(self.plan,self.payload)
        for field,value in [("atoms",["b","a"]),("frame","new"),("units","nm"),("residueMapSHA256",rs.sha("new"))]:
            self.setUp()
            self.plan["reference"]["cases"][0][field]=value
            self.d["referenceSHA256"]=rs.sha(self.plan["reference"])
            self.rebuild()
            with self.assertRaisesRegex(ValueError,"Prepared system"):
                rs.compare(self.plan,self.payload)

    def test_ten_families_same_draws_and_cross_case_swap(self):
        ref=self.plan["reference"]
        for i in range(2,11):
            key=f"case-{i:04}"
            self.d["cases"][key]=dict(self.d["cases"]["case-0001"],inputSHA256=rs.sha(i))
            ref["cases"].append(dict(ref["cases"][0],id=key,inputSHA256=rs.sha(i),family=key))
            self.payload["pool"][key]=self.p
        self.d["referenceSHA256"]=rs.sha(ref)
        frozen=rs.freeze_pool(self.d,self.payload["pool"])
        self.payload.update(designReceipt=frozen["designSHA256"],poolReceipt=frozen["poolSHA256"])
        bindings=frozen["bindings"]
        scores=self.payload["scores"]={k:dict(binding=b,score=-int(k[-1]) if
            k.startswith("minimization") or int(k.split("/")[1][-2:])<=6 else 0)
            for k,b in bindings.items()}
        self.plan["receipt"]=rs.receipt(self.payload)
        result=rs.compare(self.plan,self.payload)["study"]
        self.assertEqual([c["delta"] for c in result["contrasts"]],[0.6,-0.4,1.])
        self.assertTrue(all(c["familyDelta95"] is not None for c in result["contrasts"]))
        ref["cases"].reverse()
        self.d["referenceSHA256"]=rs.sha(ref)
        self.rebuild()
        self.assertEqual(rs.compare(self.plan,self.payload)["study"]["contrasts"],result["contrasts"])
        ref["cases"][0]["family"]=ref["cases"][1]["family"]
        self.d["referenceSHA256"]=rs.sha(ref)
        self.rebuild()
        self.assertTrue(all(c["familyDelta95"] is None for c in rs.compare(self.plan,self.payload)["study"]["contrasts"]))
        a,b="trajectory/case-0001/2/1","trajectory/case-0002/2/1"
        scores[a],scores[b]=scores[b],scores[a]
        with self.assertRaises(ValueError):
            rs.receipt(self.payload)
