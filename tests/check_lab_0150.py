"""Opt-in local regression controls. Public mode never invokes a docking engine."""
from unittest.mock import patch
from copy import deepcopy
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import math
import sys
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the isolated packaged interpreter")
ROOT=Path(__file__).resolve().parents[1]
sys.path.extend([str(Path(sys.executable).resolve().parents[3]/"properties"),str(ROOT/"tests")])
PUBLIC,DOCK="--public" in sys.argv,"--dock" in sys.argv
for option in ("--public","--dock"):
    if option in sys.argv:
        sys.argv.remove(option)
import check_lab_0120 as previous
import check_receptor_0112 as sample
from chemflow import series_evidence as ev, study_plan, projects as pr, pocket_search as ps
from chemflow.mac_study import process, restore


def shell(block=None):
    # Invented geometry, no physical interpretation. Four sites per residue.
    points=[p for p in product(range(-6,7,2),repeat=3) if max(map(abs,p))==6]
    atoms=[]
    def atom(i,chain,p):
        x,y,z=p
        name=["N","CA","C","O"][i%4]
        return f"ATOM  {len(atoms)+1:5d} {(' '+name):4s} GLY {chain}{1+i//4:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2}"
    for i,p in enumerate(points[:len(points)//4*4]):
        atoms.append(atom(i,"A",p))
    roles={"A":"retain"}
    if block is not None:
        roles["B"]="exclude"
        for i in range(4):
            atoms.append(atom(i,"B",(block+i,0,0)))
    raw="\n".join(atoms+["END",""])
    return dict(sample.request(raw), action="study_cavities",receptorSelection=dict(
        modelSHA256=sample.custom.digest(raw),roles=roles))


class Sites(unittest.TestCase):
    def test_void(self):
        j=shell(18)
        reply=process(j)
        self.assertEqual(reply,process(j))
        v=reply["candidates"][0]
        self.assertEqual((v["issues"],v["center"]),([],[0,0,0]))
        m=process(dict(j,action="study_structure"))
        args=dict(portable=True,anchor=0,cavityID=v["identity"])
        evd=ps.verify(m,j,args,v["center"])
        for k,x in [("cavityID","0"*64),("anchor",True),("anchor",-1),("portable",False),("cavity",{})]:
            with self.assertRaises(ValueError):
                ps.verify(m,j,dict(args,**{k:x}),v["center"])
        self.assertRaises(ValueError,ps.verify,m,j,args,[1,0,0])
        q=shell(0)
        v2=process(q)["candidates"][0]
        self.assertIn("B:1",str(v2["issues"]))
        self.assertNotEqual(evd["candidate"]["identity"],v2["identity"])
        self.assertRaises(ValueError,ps.verify,process(dict(q,action="study_structure")),q,
                          dict(args,cavityID=v2["identity"]),v2["center"])
        oversized=dict(v,side=34)
        with patch.object(ps,"centers",side_effect=lambda _ : ([oversized.copy()],1)):
            for job,blocked in [(j,False),(q,True)]:
                item=process(job)["candidates"][0]
                self.assertEqual((item["rank"],item["sourceBlocked"],item["boxEligible"]),(0,blocked,False))
        q["receptorSelection"]["roles"].pop("B")
        self.assertRaises(ValueError,process,q)
        self.assertRaises(ValueError,ps.centers,dict(rows=[["A",1,["C","O"],0,0,0,2000000,2000000,2000000]]))
        self.assertEqual(ps.centers(dict(rows=[["A",1,["C","O"],0,0,0,5000,0,0]])),([],0))

    def test_void_portable_roundtrip(self):
        # A fixed proposal isolates the actual worker, input binding and archive reader
        # from the separate grid test. No claim about this peptide containing a pocket.
        from chemflow import study_record
        case=sample.resolved(sample.request(sample.alternate()))
        job=sample.selected(case)
        prep=process(job)
        def example(_):
            return [dict(center=[0,0,10],side=24,sites=3,pairs=9,extent=[2,2,2],
                         chains=["A"],lining=["A:3 HIS"],radiusMilli=5000)],1
        with patch.object(ps,"centers",side_effect=example):
            v=process(dict(job,action="study_cavities"))["candidates"][0]
            job.update(action="study_review",originalSHA256=sample.custom.digest(sample.alternate()),
                       receptor=prep["receptor"],ligand="CCO",suffix=".smi",record=0,
                       center=v["center"],site="cavity",cavityID=v["identity"],size=v["side"],anchor=0,
                       portable=True,settings=dict(cpu=1,effort=1,modes=2,runs=1))
            m,lookup=sample.mac_study.model_for(job)
            source=sample.mac_study.graph(job)
            plan,prepared,_=study_plan.resolve(job,m,lookup,sample.custom.checked_ligand(source),source)
            key="e"*32
            attempt=dict(run=1,seed=plan["runs"][0]["seed"],status="skipped",count=0,
                        id=key+".1",plan=plan["review"],error="Skipped test",bytes=0,outputSHA256=None)
            archive=study_plan.archive(plan,m,key,[attempt],"",study_record.package(job,prepared))
            restored=restore(pr.encode(archive))
            self.assertEqual(study_record.review_again(restored)["review"]["cavity"],plan["cavity"])
            self.assertRaises(ValueError,process,dict(job,portable=False))
            self.assertRaises(ValueError,process,dict(job,center=[.001,0,10]))
        self.assertRaises(ValueError,restore,pr.encode(archive))

    def test_component_context(self):
        base=[s for s in sample.alternate().splitlines() if s.startswith("ATOM")]
        def component(k,off):
            return [f"HETATM{k*10+i:5d}  C{i}  TST L{k:4d}    {i*.3+off:8.3f}{1.:8.3f}{2.:8.3f}  1.00  0.00           C" for i in range(6)]
        water="HETATM  250  O   HOH W  66       2.500   1.000   2.000  1.00  0.00           O"
        sites=process(sample.request("\n".join(base+component(11,0)+component(12,1)+[water,"END",""])))["sites"]
        self.assertEqual(len(sites),2)
        for s in sites:
            self.assertIn("Water",str(s["environment"]))
            self.assertIn("A:2 ALA",str(s["localIssues"]))
            self.assertNotIn(s["component"],str(s["environment"]))

    @unittest.skipUnless(PUBLIC,"Use approved panel only")
    def test_public(self):
        panel=json.loads((ROOT/"benchmarks/receptor-panel-0111.json").read_bytes())["panel"]
        self.assertEqual(len(panel),12)
        cases={}
        for code,meta in panel.items():
            data=(ROOT/f"build/lab0111/public/{code}.cif").read_bytes()
            self.assertEqual(sha256(data).hexdigest(),meta["sha256"])
            cases[code]=case=dict(top=False,any=False,withheld=None,sourceBlocked=0,oversize=0)
            j=sample.request(data.decode(),"cif")
            report=process(j)
            states={g["residue"]:min((o for o in g["options"] if o["usable"]),
                        key=lambda x:(-x["occupancy"],x["state"]))["state"]
                    for g in report["groups"] if any(o["usable"] for o in g["options"])}
            if len(states)!=len(report["groups"]):
                case["withheld"]="unresolved alternatives"
                continue
            try:
                resolved=process(dict(j,action="study_resolve",states=states,tail=""))
                m=resolved["model"]
                args=dict(j,action="study_cavities",coordinates=resolved["coordinates"],
                          receptorSelection=dict(modelSHA256=m["sha256"],roles={r[0]:"retain" for r in m["rows"]}))
                proposals=process(args)["candidates"]
            except ValueError as exc:
                case["withheld"]=str(exc)[:95]
                continue
            refs=[c["center"] for c in m["components"] if c["name"]==meta["target"] and c.get("center")]
            if not refs:
                self.assertTrue(any(c["name"]==meta["target"] and c["alt"] for c in m["components"]),code)
                case["withheld"]="no unambiguous component centroid"
                continue
            atoms=[row[j:j+3] for row in m["rows"] for j in range(3,len(row),3)]
            center=[sum(axis)/(1000*len(atoms)) for axis in zip(*atoms,strict=True)]
            case["centroid"]=min(math.dist(t,center) for t in refs)<=6
            hits=[(i+1,c["sourceBlocked"],not c["boxEligible"]) for i,c in enumerate(proposals)
                  if min(math.dist(t,c["center"]) for t in refs)<=6]
            case.update(top=any(k==1 for k,_,_ in hits),any=bool(hits),regions=len(proposals),
                        sourceBlocked=sum(b for _,b,_ in hits),oversize=sum(x for _,_,x in hits),matches=hits)
        self.assertEqual(set(cases),set(panel))
        for k,case in cases.items():
            print(k,case["withheld"] or case["matches"])
        totals={key:sum(int(c[key]) for c in cases.values()) for key in ("top","any","sourceBlocked","oversize")}
        totals.update(denominator=len(cases),withheld=sum(c["withheld"] is not None for c in cases.values()))
        self.assertEqual(totals["denominator"],12)
        self.assertEqual(totals,dict(top=3,any=6,sourceBlocked=10,oversize=0,denominator=12,withheld=6))
        self.assertEqual({k for k,v in cases.items() if v["top"]},{"1FKJ","1YET","1DRF"})
        self.assertEqual({k for k,v in cases.items() if v["any"]},{"1IEP","1FKJ","2PRG","1YET","1DRF","3MXF"})
        self.assertFalse(any(v.get("centroid") for v in cases.values()))
        print("Retrospective totals",totals)
        print("Top grid vs protein centroid",[(code,int(c["top"]),int(c["centroid"]))
              for code,c in cases.items() if not c["withheld"]])


class Histories(unittest.TestCase):
    setUp=previous.Controls.setUp
    states=previous.Controls.states
    go=previous.Controls.go

    def test_discordance(self):
        def entry(id,search,partial=False):
            return dict(id=id,search=search,reviewDigest="same",embeddingSeed=search,preparation=search,
                    attempts=[dict(run=i,seed=i,status="complete" if not partial or i==1 else "cancelled",
                        outputSHA256=str(i) if not partial or i==1 else None) for i in (1,2,3)])
        p,a,b=entry("partial",1,True),entry("a",1),entry("b",2)
        g=dict(group="protocol",poses={i:[("x",[[1,0,0]])] for i in (1,2,3)},n=1,maps=[[0]])
        def report(*items):
            return ev.compare(items,[g]*len(items))
        p["attempts"][0]["outputSHA256"]="different lower rank"
        r=report(a,p,b)
        self.assertEqual((r["raw"],r["planned"],r["held"],r["pairs"]),(9,6,3,[]))
        self.assertIn("conflict",r["histories"][0]["reason"])
        p["attempts"][0]["outputSHA256"]="1"
        self.assertEqual(len(report(p,a,b)["pairs"]),1)
        self.assertEqual(report(a,p,b)["finished"],6)
        self.assertEqual(report(a,p,b,entry("other",1))["held"],3)
        self.assertEqual(report(a,b,dict(p,reviewDigest="changed"))["held"],3)

    def test_saved_decisions(self):
        state=dict(warnings=[],bbb=dict(status="Exploratory",usedForFit=True,sourceParent=True,
                   similarity=.8,domainThreshold=.8))
        ledger=[dict(role=r) for r in ("primary","paired","excluded")]
        d=ev.decision_support(state,ledger,dict(withheld=None))
        self.assertEqual((d["paired"],d["excluded"],d["fit"],d["domain"]),
                         (1,1,"Training parent match","Meets similarity minimum"))
        state["bbb"].update(usedForFit=False,similarity=.79)
        d=ev.decision_support(state,ledger,dict(withheld="duplicate"))
        self.assertIn("withheld",d["activity"])
        self.assertEqual((d["fit"],d["domain"]),("Source parent outside fitting","Below similarity minimum"))
        state["bbb"]["status"]="Historical import"
        self.assertEqual(ev.decision_support(state,ledger,None)["fit"],"Unavailable")

    def test_non_fitted_proximity(self):
        raw=dict(model=dict(rows=[["A",1,["N","C"],0,0,0,0,1000,0],["B",3,["O"],8000,0,0]],
                            labels=[["SER","N","CA"],["ASP","O"]]),
                 poses=[dict(id="1.1",atoms=[["C",[4,0,0]],["OA",[8,0,2]]])])
        q=ev.proximity(raw)["1.1"]
        self.assertEqual((q["residues"],q["nearest"],q["protein"],q["ligand"]),(2,2,"B ASP 3 O","Vina OA #2"))
        raw["poses"][0]["atoms"][0][1][0]=4.0001
        self.assertEqual(ev.proximity(raw)["1.1"]["residues"],1)

    def test_recovery_denominators(self):
        a=dict(id="a",historyUse="Counted",referenceSHA256="ref",embeddingSeed=1700,
               attempts=[dict(seed=i,run=i,status="complete" if i<4 else "failed") for i in (1,2,3,4)],
               poses=[dict(id=str(i)+"."+str(j),run=i,rmsd=v)
                      for i,values in enumerate([[2.0,1.0],[2.001,2.0],[3,2.001]],1)
                      for j,v in enumerate(values,1)])
        rows=ev.recovery([a,dict(a,historyUse="Withheld"),dict(a,comparisonHold="map"),dict(a,referenceSHA256=None)])
        self.assertEqual(len(rows),1)
        self.assertEqual([rows[0][k] for k in ("planned","top","lower","misses","missing")],[4,1,1,1,1])
        self.assertEqual(rows[0]["rows"][1]["best"],"2.2")

    @unittest.skipUnless(PUBLIC,"Requires approval for saved JQ1 archives")
    def test_jq1_denominators(self):
        files=sorted((ROOT/"build/lab0113/JQ1-comparison").glob("*.json"))
        self.assertEqual(len(files),6)
        for file in files:
            self.go("attach",text=file.read_text())
        data=self.go("series_report",states=self.states())["series"]
        self.assertEqual(len(data["states"]),2)
        for state in data["states"]:
            evidence=state["evidence"]
            self.assertEqual(evidence["agreement"]["planned"],9)
            rows=evidence["recovery"]
            self.assertEqual(sum(r["planned"] for r in rows),9)
            self.assertTrue(all(r["top"]+r["lower"]+r["misses"]==3 for r in rows))
            expected={1:{1700:(0,0,3),1705:(0,3,0),1709:(3,0,0)},
                      0:{1700:(0,0,3),1701:(3,0,0),1714:(0,0,3)}}
            self.assertEqual({r["start"]:(r["top"],r["lower"],r["misses"]) for r in rows},
                             expected[state["properties"]["formal_charge"]])
            print("JQ1 charge",state["properties"]["formal_charge"],
                  [(r["start"],r["top"],r["lower"],r["misses"]) for r in rows])

    def test_diagnostics(self):
        runs=[dict(status="Recorded",temperature=t,seed=s,flags=[]) for t in [298,350] for s in [42,43]]
        def covered():
            batch=dict(key="1",snapshots=[dict(runs=runs,historical=False)])
            return ev.trajectory([dict(id="s",poses=[dict(id="p",batches=[batch])])])["batches"][0]["repeatCoverage"]
        self.assertTrue(covered())
        runs[-1]["seed"]=42
        self.assertFalse(covered())
        runs[-1].update(seed=43,flags=["drift"])
        self.assertFalse(covered())

    @unittest.skipUnless(DOCK,"Requires approval for synthetic docking")
    def test_continuation(self):
        case=sample.resolved(sample.request(sample.alternate()))
        j=sample.selected(case)
        prep=process(j)
        j.update(action="study_review",originalSHA256=sample.custom.digest(sample.alternate()),
                 receptor=prep["receptor"],ligand="OC1CCCCC1",suffix=".smi",record=0,
                 center=[v/1000 for v in case["model"]["rows"][2][6:9]],site="residue",size=14,
                 anchor=2,portable=True,settings=dict(cpu=1,effort=1,modes=2,runs=2))
        reviewed=process(j)
        result=process(dict(j,action="study_dock",review=reviewed["review"],confirmed=True))
        self.assertTrue(all(a["status"]=="complete" for a in result["attempts"]))
        attempts=deepcopy(result["attempts"])
        key="f"*32
        for a in attempts:
            a["id"]=key+"."+str(a["run"])
        attempts[-1].update(status="cancelled",error="Cancelled.",bytes=0,count=0,exit=None,outputSHA256=None)
        partial=study_plan.archive(result["review"],result["model"],key,attempts,
                      result["pdbqt"][:attempts[0]["bytes"]],result["inputs"])
        self.go("attach",text=pr.encode(partial))
        revision=self.p["rev"]
        self.go("attach",text=pr.encode(result))
        report=self.go("series_report",states=self.states())["series"]
        g=report["states"][0]["evidence"]["agreement"]
        self.assertEqual((g["raw"],g["planned"],g["finished"],g["held"]),(4,2,2,0))
        self.assertIn("match byte for byte",report["html"])
        self.assertIn("Nearest receptor",report["html"])
        matrix=dict(states=self.states(),templates=[self.p["results"][0]["id"]],
                    settings=j["settings"],starts=1,startPolicy="sequential",reference="")
        slot=self.go("campaign_plan",**matrix)["campaign"]["cells"][0]
        self.assertEqual((slot["status"],slot["result"]),("Saved",self.p["results"][1]["id"]))
        imported,_=pr.unpack(self.go("export")["download"])
        self.assertEqual(len(imported["results"]),2)
        def incompatible(draft):
            r=process(draft)
            return dict(r,review="0"*64) if draft["action"]=="study_review" else r
        def check_blocked():
            with patch.object(sample.mac_study,"process",incompatible):
                plan=self.go("campaign_plan",**matrix)["campaign"]
                self.assertEqual((plan["searches"],plan["cells"][0]["status"]),(0,"Blocked"))
                self.assertIsNone(plan["cells"][0]["history"]["representative"])
        check_blocked()
        self.go("recover",version=revision)
        check_blocked()
        self.assertEqual(len(self.p["results"]),1)
        plan=self.go("campaign_plan",**matrix)["campaign"]
        self.assertEqual(plan["searches"],2)
        # Reuse verified synthetic output. A changed log line preserves coordinates
        # but changes the raw seed digest, which must block historical agreement.
        bad=deepcopy(result["attempts"])
        altered="REMARK synthetic provenance change"+chr(10)
        at=result["pdbqt"].index(chr(10))+1
        raw=result["pdbqt"][:at]+altered+result["pdbqt"][at:]
        bad[0]["bytes"]+=len(altered)
        bad[0]["outputSHA256"]=sample.custom.digest(raw[:bad[0]["bytes"]])
        conflict=study_plan.archive(reviewed,result["model"],result["batch"],bad,raw,result["inputs"])
        with patch.object(sample.mac_study,"process",lambda d:conflict if d["action"]=="study_dock" else process(d)):
            record=self.go("campaign_run",**matrix,confirmed=True,review=plan["review"])["campaign"]["ledger"][0]
        self.assertIn("conflict",record["reason"])
        self.assertEqual(self.go("campaign_plan",**matrix)["campaign"]["cells"][0]["reason"],record["reason"])
        self.assertIn(record["reason"],self.go("series_report",states=self.states())["series"]["html"])


if __name__=="__main__":
    unittest.main(verbosity=2)
