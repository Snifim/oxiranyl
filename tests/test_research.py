"""Synthetic numerical and data-contract controls. No model or chemistry imports."""
import math
import unittest
from chemflow import research as r, project_assays as assay


class Research(unittest.TestCase):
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

    def test_html(self):
        h=r.html(dict(project="<script>",forms=[],warning="Mock",value="</pre>",name="A",rdkit="Mock",revision=1,comparison=dict(limit="Test")))
        self.assertNotIn("<script>",h)
        self.assertIn("&lt;/pre&gt;",h)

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
