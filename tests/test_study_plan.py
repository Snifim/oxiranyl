"""Offline file and geometry checks. No external programs or chemistry dependencies."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from chemflow import mac_study, study_plan as plan
from chemflow.pose_families import families, rmsd

SOURCE = Path("examples/tutorial")
LEGACY = (SOURCE/"04-saved-study.json").read_text()
FIRST = (SOURCE/"05-poses.pdbqt").read_text().split("ENDMDL")[0]


def mock_result():
    old = json.loads(LEGACY)
    model = old["model"]
    model.setdefault("modelIndex",0)
    opts = plan.settings(dict(runs=4,modes=7))
    review = {**old["review"],"settings":opts,"protocol":"oxiranyl-plan/1",
              "engine":plan.ENGINE,"analysis":"frame-heavy-complete-link/1",
              "modelIndex":0,"modelDigest":plan.digest(model),"bonds":old["bonds"],
              "timeoutSeconds":300,"permutations":[[0,1]],"topology":plan.topology(FIRST,2)}
    for k in ("ligandPDBQTSHA256","originalSHA256"):
        review[k] = old[k]
    review["runs"] = plan.schedule(opts,review["center"],review["size"])
    review.pop("review")
    review["review"] = plan.digest(review)
    raw = "".join(FIRST.replace("MODEL 1",f"MODEL {i}")+"ENDMDL\n" for i in range(1,8))
    batch = "a"*32
    history = []
    for i,status in enumerate(["complete","failed","cancelled","skipped"],1):
        history.append(dict(id=f"{batch}.{i}",run=i,status=status,seed=1700+i,
            plan=review["review"],count=7 if i==1 else 0,bytes=len(raw) if i==1 else 0,
            exit=0 if i==1 else None, error="" if i==1 else "Fixture",
            outputSHA256=plan.custom.digest(raw) if i==1 else None))
    return plan.archive(review,model,batch,history,raw)


class PlanChecks(unittest.TestCase):
    def test_defaults_and_bounds(self):
        old = json.loads(LEGACY)
        self.assertEqual(plan.schedule(plan.settings({}),old["center"],old["size"])[0]["args"],
                         old["command"])
        for bad in ({"runs":True},{"modes":21},{"seed":0},{"cutoff":float("nan")},
                    {"effort":3.5},{"extra":True},{"cpu":5}):
            with self.assertRaises(ValueError):
                plan.settings(bad)

    def test_legacy_and_seventh_rank(self):
        self.assertEqual(mac_study.restore(LEGACY),json.loads(LEGACY))
        data = mock_result()
        restored = mac_study.restore(json.dumps(data))
        self.assertEqual(restored,data)
        self.assertEqual(restored["poses"][6]["id"],"1.7")
        a = restored["analysis"]
        self.assertEqual(a["families"][0]["support"],1)
        self.assertEqual([a[k] for k in ("planned","completed","failed","cancelled","missing")],
                         [4,1,1,1,1])
        self.assertIn("unknown",a["reason"])

    def test_readback_independent_of_render_hash(self):
        for mutate in (lambda r:r["poses"][0].update(score=55),
                       lambda r:r["poses"][0]["atoms"].reverse(),
                       lambda r:r["analysis"].update(completed=4),
                       lambda r:r["review"]["settings"].update(seed=23),
                       lambda r:r["attempts"].pop(),
                       lambda r:r["model"]["rows"].pop(),
                       lambda r:r["attempts"][2].update(id="wrong")):
            data = mock_result()
            mutate(data)
            data["viewSHA256"] = mac_study.view_digest(data)
            data.pop("archiveSHA256")
            data["archiveSHA256"] = plan.digest(data)
            with self.assertRaises(ValueError):
                mac_study.restore(json.dumps(data))

    def test_ligand_identity(self):
        p = mock_result()["review"]
        for block in (FIRST.replace("ATOM      1","ATOM      2"),
                      FIRST.replace("INDEX MAP 1 1","INDEX MAP 1 2"),
                      FIRST.replace("-0.474","nan"),FIRST.replace("MODEL 1","MODEL 0")):
            with self.assertRaises(ValueError):
                plan.parse_output(block+"ENDMDL",p,1)

    def test_refuses_stale_confirmation_before_launch(self):
        with self.assertRaisesRegex(ValueError,"Review"):
            plan.execute({"confirmed":True,"review":"old"},{"review":"new"},None,None,None)

    def test_symmetry_no_fitting(self):
        points = [[0,0,0],[1,0,0]]
        self.assertEqual(rmsd(points,points[::-1],[[0,1],[1,0]]),0)
        self.assertEqual(rmsd(points,[[3,0,0],[4,0,0]],[[0,1]]),3)

    def test_complete_link_no_chaining_and_rank_seven(self):
        data = mock_result()
        points = data["poses"]
        p = data["review"]
        p["reference"] = {"xyz":[v[:] for _,v in points[-1]["atoms"]]}
        for row,shift in zip(points,[6,4.5,3,6,6,6,0]):
            for _,v in row["atoms"]:
                v[0]+=shift
        a = families(points,data["attempts"],p)
        self.assertEqual(a["rankOneHits"],0)
        self.assertEqual(a["anyHits"],1)
        self.assertEqual(a["runs"][0]["firstHit"],7)
        self.assertEqual(a["runs"][0]["bestRank"],7)
        self.assertTrue(all(g["diameter"]<=2 for g in a["families"]))
        self.assertNotEqual(a["rows"][0]["family"],a["rows"][2]["family"])
        self.assertEqual(a,families(deepcopy(points),data["attempts"],p))

    def test_multiple_searches_one_vote_per_family(self):
        data = mock_result()
        points = data["poses"]
        history = data["attempts"]
        history[1].update(status="complete",count=1)
        history[0].update(count=6)
        points[6].update(id="2.1",run=2,rank=1)
        a = families(points,history,data["review"])
        self.assertEqual(a["families"][0]["support"],2)
        self.assertEqual(a["families"][0]["leaders"],2)
        self.assertEqual(a["planned"],4)
        data["review"]["permutations"] = []
        self.assertIn("budget",families(points,history,data["review"])["reason"])
