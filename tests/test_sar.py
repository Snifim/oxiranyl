"""Assay extraction, synthetic model controls and custom workflow input checks."""
import csv
from decimal import Decimal, localcontext
import math
from importlib.util import find_spec
from io import StringIO
import json
from pathlib import Path
import unittest

from chemflow import custom, sar


class ReferenceTests(unittest.TestCase):
    def test_units_limits_and_ratio_direction(self):
        self.assertAlmostEqual(sar.pair(100,"nM",1,"µM"),10)
        self.assertAlmostEqual(sar.negative_log(10,"nM")[1],8)
        self.assertEqual(sar.negative_log(1,"uM",">"),("<",6))
        for v,u in [(0,"M"),(-1,"µM"),(1,"mg"),(float("nan"),"nM")]:
            with self.assertRaises(ValueError):
                sar.molar(v,u)

    def test_audit_and_browser_agree(self):
        data=sar.reference()
        js=Path("chemflow/web/sar-data.js").read_text(encoding="utf-8")
        saved = json.loads(js.strip().removeprefix("export const evidence=").removesuffix(";"))
        # libm log10 can return adjacent floats on Linux and macOS. Check each
        # computation against an independent high-precision reference and keep
        # exact equality for the saved artifact and every non-logarithmic field.
        canonical = []
        with localcontext() as context:
            context.prec = 64
            for row in data["panel"]:
                expected = row.copy()
                for field, arg, sign in (("logRatio", row["ratio"], 1),
                                         ("pIC50", row["tv"][0] * 1e-9 if row["tv"] else None, -1)):
                    if arg is None:
                        self.assertIsNone(row[field])
                        continue
                    value = sign * float(Decimal.from_float(arg).log10())
                    self.assertIn(row[field], (math.nextafter(value, -math.inf), value,
                                               math.nextafter(value, math.inf)), (row["id"], field))
                    expected[field] = value
                canonical.append(expected)
        self.assertEqual(data | {"panel": canonical}, saved)
        self.assertEqual([r["numeric"] for r in data["endpoints"]],[19,18,4])
        self.assertEqual(data["matched"],18)
        self.assertTrue(all(not e["predictions"] for e in data["endpoints"]))
        by_id={r["id"]:r for r in data["panel"]}
        self.assertIsNone(by_id["75"]["ratio"])
        self.assertIsNone(by_id["104"]["pIC50"])
        self.assertEqual(by_id["75"]["published"],">72")
        self.assertAlmostEqual(by_id["8"]["ratio"],4102/43.7)
        self.assertEqual(data["host"][1]["relation"],">")
        self.assertIsNone(data["host"][1]["sd"])

    def test_custom_job_needs_explicit_confirmation(self):
        for job in ({"action":"dock"},{"action":"other","confirmed":True}):
            with self.assertRaises(ValueError):
                custom.execute(json.dumps(job).encode())

    def test_frame_and_omitted_atom_rejections(self):
        line="ATOM      1  C   SER A 438      11.317  66.182  33.926  1.00  0.00     0.244 C "
        lookup={("A",i,"SER","C"):[11.317,66.182,33.926] for i in range(438,444)}
        block="\n".join(line.replace("438",str(i)) for i in range(438,444))
        def verify(text):
            custom.validate_receptor(text,lookup,[11,66,34],20)
        verify(block)
        for bad in [block.replace("11.317","11.417"),block.rsplit("\n",1)[0],block+"\n"+line]:
            with self.assertRaises(ValueError):
                verify(bad)


@unittest.skipUnless(find_spec("rdkit"),"requires isolated chemistry tools")
class IdentityTests(unittest.TestCase):
    def test_import_bounds(self):
        for text in ("CCO.O","CC(F)Cl","[CH3]","CCO label","*"):
            with self.assertRaises(ValueError):
                custom.molecule(text)
        self.assertEqual(custom.molecule("CCO").GetNumAtoms(),3)


class InventoryTests(unittest.TestCase):
    def test_bound_bridges(self):
        first = dict(source="a",group="x",scaffold="f",bits=(1<<20)-1,split="development",relation="=")
        limit = dict(source="b",group="y",scaffold="",bits=1,split="holdout",relation=">")
        self.assertEqual(sar.audit_groups([first,limit]), {"development":1,"holdout":0})
        for change in (dict(group="x"), dict(source="a"), dict(scaffold="f"), dict(bits=(1<<19)-1),
                       dict(bits=first["bits"],group="x",split="development")):
            for records in ([first,dict(limit,**change)],[dict(limit,**change),first]):
                with self.assertRaises(ValueError):
                    sar.audit_groups(records)

    def test_threshold_and_range(self):
        groups = {k: dict(n=5, called=4, mae=.45) for k in "ABC"}
        gate = dict(n=15, called=12, mae=.45, medianMAE=.5, spearman=.5, bySeries=groups)
        self.assertTrue(sar.passes(gate))
        for change in (dict(called=3),dict(mae=.45001),dict(mae=0,medianMAE=0)):
            self.assertFalse(sar.passes(dict(gate,**change)))
        r = dict(value="1e-200",unit="M",sd="1e-201",counter_value="1e200",counter_unit="M",
                 counter_sd="1e199",target="a",countertarget="b",relation="=")
        self.assertEqual(sar.panel_value(r,"SI")[0],400)
        with self.assertRaises(ValueError):
            sar.panel_value(dict(r,sd="1e200"),"SI")
        with self.assertRaises(ValueError):
            sar.panel_value(dict(r,counter_sd="1e-200"),"SI")


@unittest.skipUnless(find_spec("scipy") and find_spec("rdkit"),"requires isolated model tools")
class PanelTests(unittest.TestCase):
    def panel(self,**changes):
        row=dict(id="r1",smiles="CCO",series="one",source="10.0000/synthetic",license="CC0",
                 protocol="synthetic",target="T",endpoint="IC50",time_h=1,unit="nM",value=1,sd=.1,
                 relation="=",split="development",replicates=3)
        text=StringIO()
        writer=csv.DictWriter(text,fieldnames=sar.COLUMNS)
        writer.writeheader()
        writer.writerow(row)
        writer.writerow({**row,"id":"r2","smiles":"CCC",**changes})
        return sar.fit_panel(text.getvalue(),custom.molecule("CCCC"))

    def test_inadequate_data_and_mismatched_labels(self):
        r=self.panel(relation=">")
        self.assertEqual(r["excluded"],["r2"])
        self.assertFalse(r["prospectiveEligible"])
        self.assertEqual(len(r["inventory"]),2)
        self.assertIn("Query parent",self.panel(smiles="CCCC",relation="<")["reason"])
        for change in (dict(series="two",split="holdout"),dict(smiles="OCC"),dict(series="unknown"),
                       dict(source="10.0000/syn thetic",series="two",split="holdout"),
                       dict(source="10.0000/other",split="holdout",series="One")):
            with self.assertRaises(ValueError):
                self.panel(relation=">",**change)
        self.assertEqual(r["status"],"Withheld")
        self.assertIsNone(r["prediction"])
        for changes in (dict(id="r1"),dict(smiles="OCC"),dict(endpoint="CC50"),
                        dict(replicates=1),dict(target="other"),dict(time_h=2),
                        dict(series="two",split="holdout"),dict(split="holdout",source="10.0/two")):
            with self.subTest(changes=changes),self.assertRaises(ValueError):
                self.panel(**changes)

    def test_development_targets_and_countertarget_checks(self):
        query=custom.molecule("CCO")
        for endpoint,fields in [("IC50",{}),("SI",dict(countertarget="B",counter_unit="µM",
                counter_value=1,counter_sd=.05)),("CC50",{})]:
            row=dict(id="id",smiles="CCN",series="reference",source="10.0000/example",
                     license="CC0",protocol="synthetic",target="A",endpoint=endpoint,time_h=1,
                     unit="nM",value=100,sd=10,relation="=",split="development",replicates=3,**fields)
            text=StringIO()
            writer=csv.DictWriter(text,fieldnames=sar.COLUMNS)
            writer.writeheader()
            writer.writerow(row)
            report=sar.fit_panel(text.getvalue(),query)
            self.assertEqual(report["counts"],[1,0])
            self.assertEqual(report["status"],"Withheld")
            if fields:
                with self.assertRaises(ValueError):
                    sar.fit_panel(text.getvalue().replace(",B,",",A,"),query)

    def test_grouped_control_and_abstention(self):
        import numpy as np
        rng=np.random.default_rng(100)
        x=np.zeros((90,200))
        for i,a in enumerate(x):
            a[(i%10)*10:(i%10+1)*10]=1
            a[100+i]=1
        y=np.arange(90)%10+rng.uniform(-.01,.01,90)
        def run(response,query):
            return sar.evaluate(x,response,np.arange(90)//10,np.arange(90)>=60,query)
        good=run(y,x[0])
        self.assertEqual(good["status"],"Exploratory")
        self.assertEqual(good,run(y,x[0]))
        self.assertLessEqual(good["development"]["permutationP"],.05)
        self.assertEqual(good["holdout"]["groups"],3)
        self.assertEqual(run(rng.permutation(y),x[0])["status"],"Withheld")
        self.assertEqual(run(y,np.zeros(200))["status"],"Withheld")
        bad=y.copy()
        bad[60:]+=4
        result=run(bad,x[0])
        self.assertEqual(good["development"],result["development"])
        self.assertIsNone(result["prediction"])
        with self.assertRaisesRegex(ValueError,"series crosses"):
            sar.evaluate(x,y,np.arange(90)//10,np.arange(90)>=59,x[0])
        sparse = np.eye(90)
        missed = sar.evaluate(sparse,y,np.arange(90)//10,np.arange(90)>=60,sparse[0])["development"]
        self.assertEqual((missed["abstained"],len(missed["rows"])),(60,60))
        self.assertEqual(missed["coverage95"],[0.,0.])
        self.assertTrue(all(series["mae"] is None for series in missed["bySeries"].values()))
        x[60]=x[0]
        self.assertIn("fingerprints",run(y,x[0])["reason"])
