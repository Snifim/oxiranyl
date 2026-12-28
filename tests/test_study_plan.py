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

    def test_no_truncated_coordinate_or_permutation_comparisons(self):
        points = [[0,0,0],[1,0,0],[2,0,0]]
        for other, maps in ((points[:-1], [[0,1,2]]), (points, []),
                            (points, [[0,1,2],[0,1,2]]), (points, [[0,1,2],[1,2,0]]),
                            (points, [[1,0,2]]), (points, [[0,0,1]]),
                            ([[0,0,float("nan")]]*3, [[0,1,2]])):
            with self.assertRaises(ValueError):
                rmsd(points,other,maps)
        from chemflow.pose_families import validate_maps
        for names, edges in ((["C","N","C"], []),(["C"]*3,[(0,2)])):
            with self.assertRaises(ValueError):
                validate_maps([[0,1,2],[1,0,2]],3,names,edges)

    def test_search_order_and_status_before_recovery(self):
        for mutate in (lambda p,a:p.reverse(),lambda p,a:p.pop(),lambda p,a:p[0].update(rank=True),
                       lambda p,a:p[1].update(id="1.1"), lambda p,a:a[1].update(count=1),
                       lambda p,a:a[1].update(seed=a[0]["seed"]),lambda p,a:p[1]["atoms"].pop(),
                       lambda p,a:p[0]["atoms"][0].__setitem__(0,"Xe")):
            d = mock_result()
            mutate(d["poses"],d["attempts"])
            with self.assertRaises(ValueError):
                families(d["poses"],d["attempts"],d["review"])

    def test_rehashed_legacy_view_still_must_match_output(self):
        for change in (lambda d:d["poses"][0].update(score=123),
                       lambda d:d["poses"][0]["atoms"][0][1].__setitem__(1,345),
                       lambda d:d.update(analysis={"rankOneHits":1}),
                       lambda d:d["model"]["rows"][1].__setitem__(slice(0,2),d["model"]["rows"][0][:2])):
            data = json.loads(LEGACY)
            change(data)
            data["viewSHA256"] = mac_study.view_digest(data)
            with self.assertRaises(ValueError):
                mac_study.restore(json.dumps(data))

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

    def test_worker_ledger_and_cancellation_without_engine(self):
        import signal
        from unittest.mock import patch
        data = mock_result()
        review = data["review"]
        prior = signal.getsignal(signal.SIGTERM)
        calls = []

        class SimulatedProcess:
            def __init__(self,args,cwd,**_):
                calls.append(args[1:])
                self.root = cwd
                self.returncode = 1 if len(calls)==2 else 0

            def __enter__(self):
                return self

            def __exit__(self,*_):
                pass

            def communicate(self,timeout=None):
                if len(calls)==1:
                    (self.root/"poses.pdbqt").write_bytes(data["pdbqt"].encode())
                elif len(calls)==3:
                    signal.raise_signal(signal.SIGTERM)
                return b"synthetic output", b"synthetic error"

        job = dict(confirmed=True,review=review["review"],receptor="synthetic")
        with patch.object(plan.custom.studies,"digest",return_value=review["vinaSHA256"]), \
             patch.object(plan.subprocess,"Popen",SimulatedProcess):
            result=plan.execute(job,review,"synthetic","unused",data["model"])
        self.assertIs(signal.getsignal(signal.SIGTERM),prior)
        self.assertEqual([a["status"] for a in result["attempts"]],
                         ["complete","failed","cancelled","skipped"])
        self.assertEqual(calls,[s["args"] for s in review["runs"][:3]])
        self.assertEqual(result["poses"][-1]["rank"],7)
        self.assertEqual(result,mac_study.restore(json.dumps(result)))

    def test_receptor_frame_and_prepared_inventory(self):
        text=(SOURCE/"02-receptor.pdbqt").read_text()
        lines=text.splitlines()
        lookup={("A",1+i//4,"GLY",s[12:16].strip()):plan.custom.xyz(s) for i,s in enumerate(lines)}
        elements={k:k[-1][0] for k in lookup}
        def validate(source):
            inventory=dict(elements=elements,hydrogens=0)
            plan.custom.validate_receptor(source,lookup,[0,0,0],12,inventory=inventory)
            return inventory
        self.assertEqual(validate(text),dict(hydrogens=0,matched=8,omitted=[]))
        for change in (text.replace("-4.000","-5.000"),"\n".join(lines[1:]),
                       text.replace("GLY A","GLY B"),text.replace(" OA"," NA")):
            with self.assertRaises(ValueError):
                validate(change)
