"""Synthetic numerical and data-contract controls. No model or chemistry imports."""
import math
import unittest
from chemflow import research as r, project_assays as assay


class Research(unittest.TestCase):
    def test_reference_is_not_file_order(self):
        from chemflow.research import assay_reference
        rows = [{"id": "first", "row": {"state": "a"}}, {"id": "second", "row": {"state": "b"}}]
        self.assertEqual(assay_reference(rows, {"state": "b"}), "second")
        self.assertFalse(assay_reference(rows, {"state": "b", "reference": ""}))
        self.assertFalse(assay_reference(rows, {"state": "c"}))
        rows.append({"id": "third", "row": {"state": "b"}})
        self.assertFalse(assay_reference(rows, {"state": "b"}))
        self.assertEqual(assay_reference(rows, {"state": "b", "reference": "first"}), "first")
        with self.assertRaises(ValueError):
            assay_reference(rows + [rows[0]], {"state": "a", "reference": "first"})

    def test_export_context_follows_rendered_selection(self):
        base = dict(id="p", revision=7, selected="b")
        self.assertEqual(r.export_context(dict(base, observations=[])), base)
        anchor = dict(reference="x", descriptor="hbd", counter="Mock", counterConstruct="a")
        scenario = dict(source="Mock", point=dict(ph=4))
        report = dict(base, sar=dict(anchor, rows=[1, 2]), scenario=scenario)
        self.assertEqual(r.export_context(report), dict(base, sar=anchor, scenario=scenario))
        del report["sar"]["reference"]
        with self.assertRaises(KeyError):
            r.export_context(report)

    def test_ph(self):
        for mode in ("acid","base"):
            args = dict(mode=mode,ph=5,pka=5,logp=2,span=1,source="Mock")
            d=r.scenario(args)
            self.assertAlmostEqual(d["point"]["neutral"],.5)
            self.assertAlmostEqual(d["point"]["logd"],2-math.log10(2))
            self.assertAlmostEqual(d["point"]["low"],2-math.log10(11))
            self.assertEqual(d["curve"][0]["neutral"] > d["curve"][-1]["neutral"],mode=="acid")
            for kw in [dict(ph="NaN"),dict(span=-1),dict(logp="inf"),dict(source="")]:
                with self.assertRaises(ValueError):
                    r.scenario(dict(args,**kw))

    def test_ties(self):
        self.assertIsNone(r.spearman([(1,2),(2,3)]))
        self.assertIsNone(r.spearman([(1,2),(1,3),(1,5)]))
        self.assertAlmostEqual(r.spearman([(1,2),(1,2),(2,1)]),-1)
        self.assertAlmostEqual(r.spearman([(1,2),(1,3),(2,5)]),math.sqrt(.75))

    def test_comparability(self):
        p=dict(states=[],assays=[])
        for i in range(8):
            s=dict(id=str(i),compound=str(i),name=str(i),properties=dict(clogp=i),warnings=[])
            p["states"].append(s)
            row=dict.fromkeys(assay.FIELDS,"")
            row.update(dict.fromkeys(r.CONTEXT,"synthetic"))
            row.update(scope="compound",state=str(i),endpoint="IC50",target="A",value="10",qualifier="=",unit="nM")
            p["assays"].append(dict(id=str(i),row=row))
        def row(i):
            return p["assays"][i]["row"]
        row(1).update(unit="µM",value="0.01")
        row(2).update(qualifier="<")
        row(3).update(time="different")
        row(4).update(value="0")
        row(5).update(scope="state")
        p["states"][7]["compound"]="6"
        p["assays"].append(dict(id="counter",row=dict(row(0),target="B",construct="B",value="100")))
        out=r.series(p,"0","clogp","B")
        self.assertEqual([x["y"] for x in out["rows"]],[8,8])
        self.assertEqual(out["rows"][0]["ratio"],10)
        self.assertEqual(len(out["exclusions"]),6)
        states={s["id"]:s for s in p["states"]}
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            assay.parse(assay.write([row(6),row(7)]),states,[])
        with self.assertRaisesRegex(ValueError,"material"):
            assay.validate(dict(row(0),material=""),states)

    def test_replicate_ranges_are_scoped_and_excluded(self):
        state=dict(id="s",compound="s",name="Sample",properties=dict(clogp=1),warnings=[])
        a=dict.fromkeys(assay.FIELDS,"")
        a.update(dict.fromkeys(r.CONTEXT,"synthetic"))
        a.update(scope="state",state="s",endpoint="IC50",target="A",value="10",qualifier="=",unit="nM",replicate="1")
        b=dict(a,replicate="2",value="0.1",unit="µM")
        p=dict(states=[state],assays=[dict(id="one",row=a),dict(id="two",row=b)])
        def compare():
            return r.series(p,"one","clogp","")
        result=compare()
        self.assertFalse(result["rows"])
        row,=result["replicates"]
        self.assertEqual((row["low"],row["high"],row["n"],row["spread"]),(7,8,2,1))
        report=r.html(dict(project="test",forms=[],warning="Mock",name="A",rdkit="Mock",revision=1,
                           comparison=dict(limit="Test"),sar=result))
        self.assertIn("one, two",report)
        for change in [dict(replicate="1"),dict(construct="B"),dict(qualifier="<")]:
            p["assays"][1]["row"]=dict(b,**change)
            self.assertFalse(compare()["replicates"])

    def test_identifiers_are_lossless_but_unambiguous(self):
        row = dict.fromkeys(assay.FIELDS,"")
        row.update(dict.fromkeys(r.CONTEXT,"mock"))
        row.update(state="s",endpoint="IC50",target="A",unit="nM",value="10",qualifier="=")
        s = dict(id="s", name="Mock", compound="s", properties=dict(clogp=1), warnings=[])
        for key, value in (("target","A "),("replicate"," 1"),("source","mock ")):
            bad = dict(row, **{key:value})
            with self.assertRaisesRegex(ValueError, "trailing"):
                assay.parse(assay.write([bad]),{"s":s},[])
            assay.validate(bad,{"s":s},historical=True)
            self.assertEqual(bad[key],value)
        p = dict(states=[s],assays=[dict(id="a",row=row),dict(id="b",row=dict(row,target="A ",value="100"))])
        for counter in ("A ","a"):
            with self.assertRaises(ValueError):
                r.series(p,"a","clogp",counter)
        self.assertIn("spaces",r.series(p,"b","clogp","")["withheld"])
        self.assertEqual(len(r.series(p,"a","clogp","")["exclusions"]),2)
        p["assays"][1]["row"]=dict(row,replicate="1 ",value="100")
        p["assays"][0]["row"]=dict(row,replicate="2")
        self.assertFalse(r.series(p,"a","clogp","")["rows"])
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            assay.parse(assay.write([dict(row,replicate="1")]),{"s":s},p["assays"])
        p["states"].append(dict(s,id="t",compound="t"))
        p["assays"]=[dict(id="a",row=row),dict(id="b",row=dict(row,target="B",value="100")),
                     dict(id="c",row=dict(row,target="B",state="t",value="1"))]
        d = r.series(p,"a","clogp","B",{"s":"same","t":"same"})
        self.assertEqual(len(d["exclusions"]),2)
        self.assertIsNone(d["rows"][0]["ratio"])

    def test_censored_and_replicated_duplicate_graphs_cannot_escape(self):
        states = [dict(id=i,name=i,compound=i,properties=dict(clogp=2),warnings=[]) for i in "abc"]
        row = dict.fromkeys(assay.FIELDS,"")
        row.update(dict.fromkeys(r.CONTEXT,"mock"))
        row.update(endpoint="IC50",target="A",unit="nM",value="10",qualifier="=")
        primary = [dict(id=i,row=dict(row,state=i)) for i in "ac"]
        for duplicate in ([dict(id="b",row=dict(row,state="b",qualifier="<"))],
                          [dict(id=j,row=dict(row,state="b",replicate=j,value=j)) for j in ("1","2")]):
            p = dict(states=states,assays=primary+duplicate)
            def compare():
                return r.series(p,"a","clogp","",{"a":"same","b":"same","c":"different"})
            d = compare()
            self.assertEqual([a["id"] for a in d["rows"]],["c"])
            self.assertEqual(len(d["exclusions"]),1+len(duplicate))
            for a in duplicate:
                a["row"]["time"]="other"
            self.assertEqual(len(compare()["rows"]),2)

    def test_html(self):
        h=r.html(dict(project="<script>",forms=[],warning="Mock",value="</pre>",name="A",rdkit="Mock",revision=1,comparison=dict(limit="Test")))
        self.assertNotIn("<script>",h)
        self.assertIn("&lt;/pre&gt;",h)
        forms = [dict(name="Duplicate",state=id_,bbb=dict(score=score),sourceOverlap=False,
                      imported=False,logD74=dict(status="Mock"),png="AA==") for id_,score in [("a",.2),("b",.6)]]
        h=r.html(dict(project="Mock",forms=forms,warning="Mock",name="A",rdkit="Mock",
                      revision=1,comparison=dict(limit="Test")))
        for state in ("a","b"):
            self.assertEqual(h.count("Duplicate · "+state),3)

    def test_identical_graphs_and_unusable_pair(self):
        p=dict(states=[],assays=[])
        for i in range(3):
            sid=str(i)
            p["states"].append(dict(id=sid,name=sid,compound=sid,warnings=["warn"] if i==2 else [],properties=dict(clogp=i)))
            for target in ("A","B"):
                row=dict.fromkeys(assay.FIELDS,"")
                row.update(dict.fromkeys(r.CONTEXT,"mock"))
                row.update(endpoint="IC50",value=str(10**i),unit="nM",state=sid,scope="state",target=target,qualifier="=")
                p["assays"].append(dict(id=target+sid,row=row))
        out=r.series(p,"A0","clogp","B",dict.fromkeys("01","CCO"))
        self.assertEqual(out["rows"],[])
        self.assertEqual(len(out["exclusions"]),6)

class BoundControls(unittest.TestCase):
    def setUp(self):
        s = dict(id="s",compound="s",name="Example",properties=dict(clogp=2),warnings=[])
        self.a = dict.fromkeys(assay.FIELDS,"")
        self.a.update(dict.fromkeys(r.CONTEXT,"fixture"))
        self.a.update(state="s",endpoint="IC50",target="A",unit="nM",value="10",qualifier="=")
        self.b = dict(self.a,target="B",value="0.1",unit="µM",construct="beta")
        self.p = dict(states=[s],assays=[dict(id="p",row=self.a),dict(id="q",row=self.b)])

    def test_censored_direction_and_point_exclusion(self):
        for left,right,expected in [("=" ,">",">10"),("≤","=","≥10"),(">=","<","<10"),("=","<=","≤10")]:
            self.a["qualifier"],self.b["qualifier"]=left,right
            d=r.series(self.p,"p","clogp","B")
            self.assertEqual(d["ratios"][0]["display"],expected)
            self.assertIsNone(d["ratios"][0]["point"])
            self.assertEqual({x["id"] for x in d["ledger"]},{"p","q"})
            self.assertTrue(all(x["ratio"] is None for x in d["rows"]))
        for left,right in [(">",">"),("<=","<"),("=","~")]:
            self.a["qualifier"],self.b["qualifier"]=left,right
            self.assertIsNone(r.ratio_bound(self.a,self.b)[1])
        self.a["value"]="3"
        self.assertEqual(r.ratio_bound(dict(self.a,qualifier="="),dict(self.b,qualifier="<",unit="nM",value="1"))[0],"<0.33333334")

    def test_construct_mismatch_is_explicit(self):
        self.p["assays"].append(dict(id="third",row=dict(self.b,construct="gamma",value="2")))
        self.assertTrue(r.series(self.p,"p","clogp","B")["ambiguousConstruct"])
        for _ in range(2):
            self.p["assays"].reverse()
            d=r.series(self.p,"p","clogp","B",counter_construct="beta")
            self.assertEqual(d["rows"][0]["ratio"],10)
            self.assertEqual(d["ratios"][0]["counterID"],"q")
            self.assertIn("construct",d["exclusions"][0]["reason"])
        self.b["material"]="other"
        d=r.series(self.p,"p","clogp","B",counter_construct="beta")
        self.assertFalse(d["ratios"])
        self.assertIn("material",next(x["reason"] for x in d["exclusions"] if x["id"]=="q"))

    def test_different_states_explain_missing_bound(self):
        self.p["states"].append(dict(self.p["states"][0],id="other"))
        self.a.update(scope="compound",qualifier="≤")
        self.b.update(scope="compound",state="other")
        d=r.series(self.p,"p","clogp","B")
        self.assertFalse(d["ratios"])
        self.assertEqual({a["state"] for a in d["ledger"]},{"s","other"})
        self.assertEqual(d["accounting"]["ratioUnresolved"],1)
        self.assertEqual({a["ratioUse"] for a in d["ledger"]},{"unresolved"})
        self.assertTrue(all("Different chemical states" in a["ratioNote"] for a in d["ledger"]))

    def test_unresolved_assay_and_overlapping_summaries(self):
        self.a.update(time="unknown",n="1",uncertainty_type="SD",uncertainty="2")
        self.b.update(self.a,n="",uncertainty_type="SEM")
        self.p["assays"].append(dict(id="z",row=dict(self.b,replicate="3",uncertainty="",uncertainty_type="")))
        d=r.series(self.p,"p","clogp","",parents={"s":"x"})
        self.assertFalse(d["rows"])
        ready=d["readiness"]
        self.assertEqual((ready["observations"],ready["flagged"]),(3,3))
        for item in ready["records"]:
            self.assertIn("Unresolved time",item["issues"])
            self.assertTrue(any("overlap" in x for x in item["issues"]))
        for item in ready["records"][:2]:
            self.assertTrue(any("reported n" in x for x in item["issues"]))
        self.p["assays"].reverse()
        self.assertEqual(r.series(self.p,"p","clogp","",parents={"s":"x"})["readiness"],ready)

    def test_representative_overlap_and_placeholder_replicates(self):
        self.p["states"].append(dict(self.p["states"][0],id="other"))
        self.a.update(scope="compound",n="3",replicate="R1")
        self.b.update(self.a,state="other",n="",replicate="unknown")
        def sar():
            return r.series(self.p,"p","clogp","")
        def warnings():
            return [a["issues"] for a in sar()["readiness"]["records"]]
        self.assertTrue(all(any("overlap" in x for x in reasons) for reasons in warnings()))
        self.a["scope"]=self.b["scope"]="state"
        self.assertFalse(any("overlap" in x for reasons in warnings() for x in reasons))
        self.b["state"]="s"
        self.assertFalse(sar()["replicates"])
        self.assertIn("No replicate identifier",warnings()[1])

    def test_full_inventory_beyond_pair_limit(self):
        assays=[dict(id=f"row{i}",row=dict(self.a,state=f"s{i}",replicate=str(i))) for i in range(61)]
        parents={f"s{i}":str(i) for i in range(60)}
        ids={a["id"] for a in assays}
        d=r.assay_readiness(assays,ids,parents)
        self.assertEqual((d["states"],d["identifiedParents"],d["sourceLabels"],d["unresolvedStates"]),(61,60,1,1))
        self.assertFalse(d["qualified"])
        self.assertIsNone(d["independentSeries"])
        parents["s60"]="1"
        d=r.assay_readiness(assays,ids,parents)
        self.assertEqual((d["identifiedParents"],d["repeatedParents"]),(60,1))

    def test_summary_rows_report_their_own_n(self):
        self.a.update(replicate="1",n="3",uncertainty="2",uncertainty_type="SD")
        self.b.update(self.a,replicate="2",n="8",uncertainty_type="SEM")
        d=r.series(self.p,"p","clogp","")
        self.assertFalse(d["rows"])
        group,=d["replicates"]
        self.assertEqual(group["n"],2)
        self.assertIn("SD 2 nM · reported n=3",group["observations"][0]["reading"])
        self.assertIn("SEM 2 nM · reported n=8",group["observations"][1]["reading"])
        self.assertEqual(group["kind"], "Summary records")
        self.b.update(n="",uncertainty="",uncertainty_type="")
        mixed, = r.series(self.p,"p","clogp","")["replicates"]
        self.assertEqual(mixed["kind"], "Mixed summary and single readings")
        self.assertEqual([m["kind"] for m in mixed["observations"]], ["Summary","Single reading"])

    def test_decimal_order_and_cliff(self):
        self.a["value"] = "1.231"
        equal = dict(self.a,unit="pM",value="1231")
        self.assertEqual(r.potency(self.a),r.potency(equal))
        for value, expected in [("12.3099999999999999999999999999999",False),
                                ("12.31",True),("12.310000000000000000000000001",True)]:
            other = dict(self.a,value=value)
            self.assertEqual(r.tenfold(equal,other),expected)
            self.assertEqual(r.tenfold(other,equal),expected)
        self.p["assays"] = []
        for id_, x, row in [("c",1,self.a),("b",1,equal),("a",2,dict(self.a,value="1.23100000000000000001"))]:
            self.p["states"].append(dict(self.p["states"][0], id=id_, compound=id_, properties=dict(clogp=x)))
            self.p["assays"].append(dict(id=id_,row=dict(row,state=id_)))
        for _ in range(2):
            d = r.series(self.p,"c","clogp","")
            self.assertEqual([row["id"] for row in d["rows"]],["b","c","a"])
            self.assertAlmostEqual(d["rho"],-1.)
            html = r.html(dict(project="test",forms=[],warning="Mock",name="A",rdkit="Mock",
                               revision=1,comparison=dict(limit="Test"),sar=d))
            self.assertIn("Example · b · b", html)
            self.p["assays"].reverse()

    def test_ledger_conservation(self):
        for rel,roles,ratio in [("=",["primary","paired"],"point"), (">",["primary","excluded"],"bound")]:
            self.b["qualifier"] = rel
            d = r.series(self.p,"p","clogp","B",parents={"s":"mock"})
            c = d["accounting"]
            self.assertEqual(c["observations"],c["primary"]+c["paired"]+c["excluded"])
            self.assertEqual(c["plottedGraphs"],1)
            self.assertEqual(c["flagged"],2)
            self.assertEqual(c["ratioPoints"]+c["ratioBounds"],1)
            self.assertEqual([a["role"] for a in d["ledger"]],roles)
            self.assertEqual({a["ratioUse"] for a in d["ledger"]},{ratio})
        self.a["qualifier"]=">"
        d = r.series(self.p,"p","clogp","B")
        self.assertEqual(d["accounting"]["ratioUnresolved"],1)
        self.assertEqual(d["accounting"]["excluded"],2)
