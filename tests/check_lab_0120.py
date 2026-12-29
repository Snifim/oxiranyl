"""Opt-in isolated Mac checks. No new searches on public files. No dynamics or model runs."""
import sys
import tempfile
import unittest
from pathlib import Path
from copy import deepcopy
from unittest.mock import patch

if not sys.flags.isolated:
    raise RuntimeError("Use the packaged isolated interpreter")
ROOT = Path(__file__).resolve().parents[1]
sys.path.extend([str(Path(sys.executable).resolve().parents[3]/"properties"),str(ROOT/"tests")])
PUBLIC = "--public" in sys.argv
DOCK = "--dock" in sys.argv
for flag in ("--public","--dock"):
    if flag in sys.argv:
        sys.argv.remove(flag)
from chemflow import projects as pr, series_evidence as ev, campaign, mac_study


class Controls(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.p = pr.dispatch(dict(op="create",name="Test <script>alert(9)</script>"),self.root)["current"]

    def go(self, op, **values):
        res = pr.dispatch(dict(op=op,project=self.p["id"],rev=self.p["rev"],**values),self.root)
        self.p = res.get("current",self.p)
        return res

    def states(self):
        return [s["id"] for s in self.p["states"]]

    def test_measurements(self):
        self.p = pr.dispatch(dict(op="practice",name="A & B <script>test</script>"),self.root)["current"]
        ref = self.p["assays"][0]["id"]
        a,b = self.states()[:2]
        def report(ids):
            return self.go("series_report",states=ids,reference=ref)["series"]
        ab,ba = report([a,b]),report([b,a])
        self.assertNotIn("<script>",ab["html"])
        self.assertIn("A &amp; B &lt;script&gt;",ab["html"])
        self.assertIn("default-src 'none'",ab["html"])
        self.assertEqual(ab["contrast"]["activity"]["delta"],-ba["contrast"]["activity"]["delta"])
        self.assertEqual(ab["states"][0]["evidence"]["primary"],1)
        self.assertIsNone(report([a,self.states()[4]])["contrast"]["activity"])
        self.assertRaises(ValueError,report,[b])
        self.assertRaises(ValueError,report,[a,a])
        s = ab["states"][0]
        s["bbb"]=dict(status="Exploratory",sourceParent=True,usedForFit=False,
                      similarity=0.2,domainThreshold=0.4)
        work=ev.summarize(s,[],ab["sar"])["actions"]
        self.assertTrue(any("similarity" in w for w in work))
        self.assertTrue(any("outside fitting" in w for w in work))

    def test_paired(self):
        frame = [[0,0,0],[1,0,0]]
        translated = [[0,3,0],[1,3,0]]
        a={1:[("a",frame)],2:[]}
        b={1:[("b",translated),("c",frame[::-1])],2:[("d",frame)]}
        maps = [[0,1],[1,0]]
        r=ev.paired(a,b,maps)
        self.assertEqual([r[k] for k in ("planned","paired","top","any")],[2,1,0,1])
        self.assertEqual(r["rows"][0]["leader"],3)
        self.assertEqual(r["rows"][0]["minimum"],0)
        self.assertEqual(r["rows"][0]["poseB"],"c")
        self.assertNotIn("minimum",r["rows"][1])
        matched=ev.paired(b,b,maps,dict(sha="r",xyz=frame))
        self.assertEqual(matched["sharedMiss"],1)
        self.assertEqual(matched["rows"][0]["bestPoseA"],"c")
        def shifted(t):
            return [[x,t,z] for x,_,z in frame]
        # Both leaders recover but the closest two poses are a different, shared miss.
        joint=ev.paired({1:[("x",shifted(1.8)),("y",shifted(5))]},
                        {1:[("z",shifted(-1.8)),("w",shifted(5))]},maps,dict(sha="r",xyz=frame))
        self.assertEqual([joint[k] for k in ("top","any","sharedMiss","closestMiss","jointRecovery")],[0,1,0,1,0])
        self.assertEqual(joint["rows"][0]["closestA"],5)
        self.assertAlmostEqual(joint["rows"][0]["bestA"],1.8)
        x=dict(id="first",search="input1",embeddingSeed=1700,preparation="x")
        y=dict(id="second",search="input2",embeddingSeed=1701,preparation="y")
        g=dict(group="protocol",poses=a,n=2,maps=maps)
        h=dict(g,poses=b)
        self.assertEqual(len(ev.compare([x,y],[g,h])["pairs"]),1)
        result=ev.compare([x,y,dict(x,id="third")],[g,h,g])
        self.assertEqual(result["repeated"],[["first","third"]])
        self.assertFalse(result["pairs"])
        self.assertFalse(ev.compare([x,y],[g,dict(h,group="other-site")])["pairs"])
        self.assertFalse(ev.compare([x,y],[g,dict(h,poses={1:[],3:[]})])["pairs"])
        with patch.object(ev,"LIMIT",1):
            self.assertEqual(len(ev.compare([x,y],[g,h])["withheld"]),1)

    def test_revisions(self):
        row=dict(status="Recorded",temperature=298,seed=42,flags=[])
        views=[dict(historical=False,runs=[row])]
        archive=dict(id="a",poses=[dict(id="1.2",batches=[dict(key="b",snapshots=views)])])
        self.assertEqual(ev.trajectory([archive])["review"],0)
        alert=dict(historical=False,runs=[dict(row,status="Review flags",flags=["temperature"])])
        views.extend([alert,alert,dict(historical=True,runs=[])])
        md=ev.trajectory([archive])
        self.assertEqual((md["review"],len(md["batches"])),(1,1))
        self.assertEqual(md["batches"][0]["issues"]["temperature"],1)
        self.assertEqual(len(md["batches"][0]["issues"]),4)

    @unittest.skipUnless(PUBLIC,"Requires approved stored panel")
    def test_saved(self):
        files=sorted((ROOT/"build/lab0113/JQ1-comparison").glob("*.json"))
        self.assertEqual(len(files),6)
        for path in files:
            self.go("attach",text=path.read_text())
        self.assertEqual(len(self.states()),2)
        r=self.go("series_report",states=self.states())["series"]
        self.assertIn("Start agreement",r["html"])
        for s in r["states"]:
            g=s["evidence"]["agreement"]
            self.assertEqual((g["groups"],g["inputs"],len(g["pairs"])),(1,3,3))
            self.assertTrue(all(p["paired"]==p["planned"]==3 for p in g["pairs"]))
            poses={a["id"]:{p["id"] for p in a["poses"]} for a in s["archives"]}
            for p in g["pairs"]:
                for row in p["rows"]:
                    for side in "AB":
                        self.assertIn(row["pose"+side], poses[p[side.lower()]])
                        self.assertIn(row["leader"+side], poses[p[side.lower()]])
            self.assertTrue(all(p.get("reference") for p in g["pairs"]))
            charged=s["properties"]["formal_charge"]==1
            self.assertEqual(sum(p["sharedMiss"] for p in g["pairs"]),0 if charged else 3)
            self.assertEqual(sum(p["any"]-p["top"] for p in g["pairs"]),3 if charged else 0)
            print("Saved state",s["properties"]["formal_charge"],
                  [(p["startA"],p["startB"],p["top"],p["any"],p["sharedMiss"],p["closestMiss"],p["jointRecovery"]) for p in g["pairs"]])
        raw=pr.read_archive(files[0].read_text())[2]
        for key in ("center","permutations","topology","sourceMap"):
            bad=deepcopy(raw)
            bad["review"][key]=[] if key!="center" else [1,2,3]
            self.assertIsNone(ev.collect({},bad))

    @unittest.skipUnless(DOCK,"Requires approved synthetic docking")
    def test_campaign(self):
        import check_receptor_0112 as sample
        case=sample.resolved(sample.request(sample.alternate()))
        job=sample.selected(case)
        prep=mac_study.process(job)
        job.update(action="study_review",originalSHA256=sample.custom.digest(sample.alternate()),
                   receptor=prep["receptor"],ligand="OC1CCCCC1",suffix=".smi",record=0,
                   center=[v/1000 for v in case["model"]["rows"][2][6:9]],
                   site="residue",size=14,anchor=2,portable=True,settings=dict(cpu=1,effort=1,modes=2))
        with self.assertRaisesRegex(ValueError,"Ring-opening pseudoatoms"):
            mac_study.process(dict(job,ligand="C1CCCCCC1"))
        reviewed=mac_study.process(job)
        template=mac_study.process(dict(job,action="study_dock",review=reviewed["review"],confirmed=True))
        self.go("attach",text=pr.encode(template))
        ring=self.states()[0]
        self.go("import",filename="alcohol.smi",text="CCO")
        matrix=dict(states=self.states(),templates=[self.p["results"][0]["id"]],
                    settings=dict(effort=1,seed=3910,runs=1,modes=2,cpu=1),starts=3,
                    startPolicy="ring",reference="")
        self.go("import",filename="different-source.smi",text="C1CCC(O)CC1")
        twin=self.states()[-1]
        self.assertEqual(len(self.states()),3)
        def repeats(done):
            for order in ([ring,twin],[twin,ring]):
                tasks=self.go("campaign_plan",**dict(matrix,states=order,startPolicy="sequential",starts=1))["campaign"]
                self.assertEqual(tasks["searches"],0 if done else 1)
                self.assertCountEqual([c["status"] for c in tasks["cells"]],["Saved" if done else "Ready","Duplicate"])
                for c in tasks["cells"]:
                    self.assertEqual(bool(c.get("results")),done and c["state"]==ring)
        repeats(False)
        plan=self.go("campaign_plan",**matrix)["campaign"]
        self.assertEqual(len(plan["cells"]),6)
        self.assertEqual([c["status"] for c in plan["cells"][3:]],["Blocked"]*3)
        self.assertEqual(len(plan["surveys"]),1)
        self.assertEqual(len(plan["surveys"][0]["selected"]),3)
        self.assertGreater(plan["searches"],0,plan["cells"][0].get("reason"))
        self.assertRaises(ValueError,self.go,"campaign_run",**matrix,review=plan["review"])
        self.assertRaises(ValueError,self.go,"campaign_run",**dict(matrix,startPolicy="sequential"),
                          confirmed=True,review=plan["review"])
        old=self.p["rev"]
        original=mac_study.process
        def swapped(j):
            if j["action"]=="study_dock":
                return template
            return original(j)
        with patch.object(mac_study,"process",swapped):
            with self.assertRaisesRegex(ValueError,"reviewed slot"):
                self.go("campaign_run",**matrix,confirmed=True,review=plan["review"])
        self.assertEqual(self.go("catalog")["current"]["rev"],old)
        live=self.go("campaign_run",**matrix,confirmed=True,review=plan["review"])["campaign"]
        self.assertEqual(live["throughRevision"],old+plan["searches"])
        repeats(True)
        again=self.go("campaign_plan",**matrix)["campaign"]
        self.assertEqual(again["searches"],0)
        self.assertTrue(all(c.get("results") for c in again["cells"][:3]))
        r=self.go("series_report",states=[ring])["series"]
        self.assertEqual(r["states"][0]["counts"]["archives"],1+plan["searches"])
        for a in r["states"][0]["archives"]:
            pose=a["poses"][0]
            reply=self.go("pose",state=ring,id=a["id"],pose=pose["id"])
            self.assertEqual(reply["poseSource"],dict(state=ring,study=a["id"],start=a["embeddingSeed"],
                             archive=a["archive"],run=pose["run"],rank=pose["rank"]))
            self.assertRaises(ValueError,self.go,"pose",state=twin,id=a["id"],pose=pose["id"])
        print("Synthetic campaign",[(c["embeddingSeed"],c["status"]) for c in live["ledger"]])


if __name__=="__main__":
    unittest.main(verbosity=2)
