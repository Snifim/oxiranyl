"""Opt-in development checks. Use the same authorized local environment as fitting."""
import argparse
import json
from pathlib import Path
import unittest

import numpy as np
from benchmarks import bbb_nested_092 as nested
from benchmarks.bbb_audit_092 import dispositions, components
from benchmarks.expand_bbb import pinned


class Synthetic(unittest.TestCase):
    def test_exclusion_precedes_deduplication(self):
        rows=[["Z",1,"p"],["A",1,"p"],["Other",0,"q"],["Tautomer",0,"t"],["Last",1,"u"]]
        keys=[["p"],["q","bridge"],["bridge","archived"],["t"],["u"]]
        g=components(keys)
        self.assertEqual(g[1],g[2])
        groups={k[0]:v for k,v in zip(keys,g)}
        reasons=dispositions(rows,dict(p="p",q="q",t="conflict",u="u"),groups,
                              {"conflict"},{"u"},{g[2]})
        self.assertEqual(reasons,["duplicateParent","retained","archivedLink","discordantFamily","unresolvedFamily"])

    def test_impossible_schedule_stops_before_fitting(self):
        for rows in ([], [(["",i%2,str(i)],"one" if i%2 else str(i)) for i in range(20)],
                     [(["",1,"same"],"x")]*30):
            self.assertRaises(ValueError,nested.preflight,rows)

    def test_calibration_ignores_assessment_truth(self):
        scores=np.array([0.,.1,.8,1.,.7])
        for arm in ("sigmoid","logit"):
            a,p=nested.calibrate(scores,np.array([0,0,1,1,1]),np.arange(4),arm)
            b,q=nested.calibrate(scores,np.array([0,0,1,1,0]),np.arange(4),arm)
            self.assertEqual(p,q)
            np.testing.assert_array_equal(a,b)
            self.assertTrue(np.isfinite(a).all())

    def test_undefined_draws_and_pairing(self):
        y=np.array([1,1])
        labels=[(str(i),1,"g",1,None) for i in range(2)]
        ci=nested.intervals(y,["g","g"],labels,labels,y,y)
        self.assertEqual(ci["eligibleFPR"],dict(undefined=10000,ci=None))
        self.assertEqual(ci["eligibleRecall"]["ci"],[0.,0.])


def verify(audit, predictions):
    r=json.loads(Path("benchmarks/mac-bbb-092.json").read_text())
    a=json.loads(pinned(audit,r["audit"]))
    p=json.loads(pinned(predictions,r["predictions"]))
    rows=a["records"]
    assert p["audit"]==r["audit"] and r["curation"]==a["summary"]
    assert not set(group for _,group in rows) & {a["groups"][o["parent"]] for o in a["observations"] if o["protected"]}
    held=set()
    for part,fold in zip(p["partitions"],r["folds"],strict=True):
        assert set(part)=={"fit","calibration","assessment"}
        assert sorted(i for s in part.values() for i in s)==list(range(len(rows)))
        groups=set()
        for k,index in part.items():
            current={rows[i][1] for i in index}
            assert current.isdisjoint(groups)
            groups.update(current)
            assert nested.digest(sorted(rows[i][0][2] for i in index))==fold[k]["membership"]
        assert held.isdisjoint(part["assessment"])
        held.update(part["assessment"])
        assert all(p["floors"][i]==fold["floor"] for i in part["assessment"])
    assert held==set(range(len(rows)))
    for name,result in r["policies"].items():
        method,high=name.split("-")
        matrix=[[[0]*3 for _ in range(3)] for _ in range(2)]
        for i, (record,_) in enumerate(rows):
            def call(key):
                if p["similarity"][i]<p["floors"][i]:
                    return 2
                v=p["scores"][key][i]
                return 1 if v>=float(high) else 0 if v<=.35 else 2
            matrix[record[1]][call("raw")][call(method)]+=1
        assert matrix==[result["paired"][k] for k in ("trueNegativeClass","truePositiveClass")]
    print("Local ledgers, partition membership and all six decision tables reconciled.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions enabled")
    cli=argparse.ArgumentParser()
    cli.add_argument("audit",type=Path)
    cli.add_argument("predictions",type=Path)
    args=cli.parse_args()
    verify(args.audit,args.predictions)
    unittest.main(argv=["controls"])
