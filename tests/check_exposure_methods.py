"""Standard library synthetic protocol controls for the pinned ChEMBL follow-up."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from benchmarks import exposure_methods as methods


def prop(name, raw, unit, value, normalized, **kw):
    return dict(dict(type=name,standard_type=name.upper(),units=unit,standard_units=normalized,
                     relation="=",standard_relation="=",text_value=None,standard_text_value=None,
                     comments=None,value=raw,standard_value=value),**kw)


class Methods(unittest.TestCase):
    def test_time_precision(self):
        five=prop("Time","5.0","min","0.08333","hr")
        self.assertEqual(methods.property_value(five),("time",5))
        for broken in [dict(standard_value="0.08334"),dict(units="hr"),dict(value=True),
                       dict(value="1e100"),dict(value="0"),dict(standard_units="min"),
                       dict(relation="<"),dict(comments="other context"),dict(result_flag=1)]:
            with self.subTest(broken=broken),self.assertRaises(ValueError):
                methods.property_value({**five,**broken})

    def test_description_and_structured_values(self):
        dose=prop("DOSE","1.00","mg/kg","1","mg.kg-1")
        time=prop("Time","30","min","0.5","hr")
        route=prop("Route",None,None,None,None,text_value="IV",standard_text_value="Intravenous",
                   relation=None,standard_relation=None)
        name="At 1 mg/kg, iv measured after 30 mins"
        field,keys=methods.reconcile(name,[dose,time,route])
        self.assertEqual(keys,methods.TRIAD)
        self.assertEqual(methods.classify(field,methods.written("At 1 mg/kg, IV after 0.5 hrs")),
                         "samePointConditions")
        for bad in [[dose,dose],[dict(dose,standard_value="10")],[dict(time,units="hrs")],
                    [dict(route,standard_text_value="Oral")],[dict(dose,active=0)],
                    [dict(dose,value="2",standard_value="2")],
                    [dict(route,text_value="ip",standard_text_value="ip")]]:
            with self.assertRaises(ValueError):
                methods.reconcile(name,bad)

    def test_equal_text_qualifier_is_still_a_bound(self):
        up=prop("TIME",None,"hrs",None,"hr",text_value="<=24",standard_text_value="<=24")
        f,_=methods.reconcile("At 5 mg/kg, po measured up to 24 hrs",[up])
        self.assertEqual(methods.classify(f,f),"timeWindow")
        with self.assertRaises(ValueError):
            methods.reconcile("At 5 mg/kg, po measured at 24 hrs",[up])

    def test_do_not_match_different_methods(self):
        f=methods.written("at 10 mg/kg, po measured at 2 hrs")
        for s,reason in [
            ("at 1 mg/kg, iv after 2 hrs","differentConditions"),
            ("at 10 mg/kg, po after 119 min","differentConditions"),
            ("at 10 mg/kg, po qd","missingTime"),
            ("at 10 mg/kg, po after 1 to 6 hrs","timeWindow"),
            ("at 1 to 10 mg/kg, po after 2 hrs","alternativeConditions"),
            ("at 10 mg/kg, po or 0.5 mg/kg, iv","alternativeConditions"),
            ("at 10 mg/kg, po single dose after 2 hrs","regimenConflict"),
            ("unbound fraction at 10 mg/kg, po after 2 hrs","ambiguousEndpoint"),
            ("measured at 2 hrs","missingDoseOrRoute")]:
            with self.subTest(s=s):
                self.assertEqual(methods.classify(f,methods.written(s)),reason)
        for s in ("at 4 hr infusion","at 2 hr after 3 hr","at 1 mg/kg after 3 hrs and 5 hrs"):
            with self.assertRaises(ValueError):
                methods.written(s)

    def test_no_hidden_point_assumptions(self):
        for text in ["at 1 or 2 mg/kg", "at 1-2 mg/kg", "at ≤2 mg/kg", "at ~2 mg/kg",
                     "single dose qd", "before 4 hrs", "at 1 mg/kg, oral after 1 or 2 hrs"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                methods.written(text)
        a=methods.written("at 1 mg/kg, oral or IV after 1 hr")
        self.assertEqual(methods.classify(a,a),"alternativeConditions")
        self.assertEqual(methods.written("male and female mouse")["sex"],"mixed")
        self.assertEqual(methods.written("female mouse")["sex"],"female")
        self.assertEqual(methods.written("mouse")["sex"],"unspecified")
        f=methods.written("at 1 mg/kg, po after 2 hr")
        for conflict in ["at 2 mg/kg, po after 2 hr","at 1 mg/kg, iv after 2 hr",
                         "at 1 mg/kg, po after 1 hr"]:
            reason=methods.classify(f,methods.written(conflict))
            self.assertEqual(methods.agreement(reason,methods.TRIAD,methods.TRIAD),
                             "complete fields, protocol held")
        self.assertEqual(methods.agreement("samePointConditions",methods.TRIAD,{"time"}),
                         "partial or absent")

    def test_preserve_filtered_bridges(self):
        pool=[dict(document=x,parent=y,species="synthetic") for x,y in [("A","q"),("A","r"),("B","r"),("B","s"),("C","t")]]
        links=methods.connected(pool)
        for i,r in enumerate(pool):
            r["component"]=links[i]
        subset=methods.describe([pool[0],pool[3],pool[4]],{links[0]})
        self.assertEqual(subset,dict(groups=3,documents=3,parents=3,components=2,
                                      largest=2,linkedToFeatured=2,species=dict(synthetic=3)))
        other=list(reversed(pool))
        for i,label in methods.connected(other).items():
            other[i]["component"]=label
        self.assertEqual(methods.describe([other[4],other[1],other[0]],{other[4]["component"]}),subset)


if __name__=="__main__":
    unittest.main(verbosity=2)
