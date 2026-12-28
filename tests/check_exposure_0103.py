"""Opt-in invented assay and molecular encoder controls. Offline only."""
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import warnings

import numpy as np

from benchmarks import exposure_103 as e, representation_103 as m, exposure_review as review


class Exposure(unittest.TestCase):
    def test_state_and_group_are_distinct(self):
        for a,b in [("C[C@H](F)Cl","C[C@@H](F)Cl"),("C/C=C/C",r"C/C=C\C"),
                    ("CC(=O)O","CC(=O)[O-]"),("CC(C)=O","C=C(O)C")]:
            r,s=e.molecule(a),e.molecule(b)
            self.assertFalse(r["reason"] or s["reason"])
            self.assertNotEqual(r["state"],s["state"])
            self.assertTrue(set(r["keys"]) & set(s["keys"]))
        self.assertEqual(e.molecule("OCC"),e.molecule("CCO"))
        for bad in ["CC(Cl)F","CC=CC","C~C","CC.O","[13CH4]","[CH3:1]C","[H:2]C",
                    "CC |$x$|","OCC ethanol",None,"[CH3]"]:
            with self.subTest(smiles=bad):
                self.assertTrue(e.molecule(bad)["reason"])
        self.assertFalse(set(e.molecule("CCC")["keys"]) & set(e.molecule("CCO")["keys"]))

    def test_excluded_link_still_blocks_pretraining(self):
        def x(p,*keys,bad=None):
            return dict(parent=p,state=p,keys=[p,*keys],reason=bad)
        z=dict(u=x("1","2",bad="stereo"),v=x("2","3"),w=x("4"),q=x("5","6"),r=x("4"))
        expected=e.split_zinc(z,dict(dev=x("1")),dict(c=x("6")))
        self.assertEqual(expected[1]["excluded"],dict(stereo=1,developmentLink=1,duplicateParent=1,exposureLink=1))
        self.assertEqual(expected,e.split_zinc(dict(reversed(list(z.items()))),dict(dev=x("1")),dict(c=x("6"))))

    def test_screen(self):
        r=dict(standard_type="BPR",type="BPR",value="1",standard_value="1",relation="=",
               standard_relation="=",upper_value=None,standard_upper_value=None,src_id=1,
               standard_units=None,units=None,activity_comment=None,assay_type="A",
               data_validity_comment=None,potential_duplicate=0)
        a=dict(assay_organism=e.RAT,assay_tax_id=10116,description="Total rat brain to plasma ratio")
        self.assertEqual(e.screen(r,a),"screened")
        for reason,changes in [("qualified",dict(relation=">")),("unitOrType",dict(units="%")),
            ("invalidNumeric",dict(standard_value="NaN")),("invalidNumeric",dict(value=True)),
            ("invalidNumeric",dict(value="1_0")),("underflow",dict(value="1e-999")),
            ("nonfinite",dict(standard_value="1e999")),("negative",dict(value="-1",standard_value="-1")),
            ("discordantValue",dict(value=".4")),("inconsistentMissing",dict(value=None)),
            ("zero",dict(value="0",standard_value="0")),("sourceOrFlag",dict(potential_duplicate=1)),
            ("missing",dict(value=None,standard_value=None,relation=None,standard_relation=None))]:
            self.assertEqual(e.screen({**r,**changes},a),reason)
        for desc in ("CSF to plasma","predicted brain to plasma","brain plasma AUC","free drug brain to plasma"):
            self.assertNotEqual(e.screen(r,dict(a,description=desc)),"screened")

    def test_atomic_publication_and_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"evidence"
            with patch.object(e,"packed",side_effect=[b"[]",b"[]",OSError("full")]):
                with self.assertRaises(OSError):
                    e.publish(dest,[],[],{})
            self.assertFalse(list(Path(tmp).iterdir()))
            e.publish(dest,[],[],dict(plan=m.PLAN,manifest=m.MANIFEST,zinc=dict(rows=[])))
            with self.assertRaisesRegex(ValueError,"digest"):
                m.comparison_inputs(dest)
            with self.assertRaises(ValueError):
                e.publish(dest,["replacement"],[],{})
            self.assertEqual((dest/"zinc-local.json").read_bytes(),b"[]\n")

    def test_identity_and_page_breaks(self):
        with self.assertRaises(ValueError):
            e.distinct([dict(id=1),dict(id=1)],"id")
        with self.assertRaises(ValueError):
            e.activities([dict(page_meta=dict(offset=1,total_count=1,next=None),
                               activities=[dict(standard_type="BPR")])],"BPR",1)
        self.assertEqual(e.roots([["a","b"],["b","c"]]),[e.digest("a")]*2)
        with self.assertRaises(ValueError):
            e.paired_example([],"B")


class ProtocolReview(unittest.TestCase):
    def setUp(self):
        self.a=dict(activity=1,document="CHEMBL1",assay="CHEMBL2",record=4,molecule="CHEMBL3",
                    source=1,species="rat",strain="Example",training=False,doi="10.1000/demo",
                    endpoint="total",groupingParent="same",status="screened",identityReview="screened")
        self.b=dict(self.a,activity=2,assay="CHEMBL4",endpoint="unbound")

    def test_repeats_and_null_strain(self):
        a,b=self.a,self.b
        for status in ["missing","qualified","screened"]:
            extra=dict(a,activity=3,assay="CHEMBL5",status=status)
            x=review.inventory([a,b,extra])
            self.assertEqual(x[0]["disposition"],{"ambiguous":1})
            self.assertEqual(x,review.inventory([b,extra,a]))
        for strain in ("",None,"Unknown","not reported"):
            result,_=review.inventory([dict(r,strain=strain) for r in (a,b)])
            self.assertEqual((result["unknownContextRows"],result["bothEndpoints"]),(2,0))

    def test_context_and_controls(self):
        a,b=self.a,self.b
        for change in [dict(record=8),dict(strain="Other"),dict(species="mouse")]:
            result,_=review.inventory([a,dict(b,**change)])
            self.assertEqual(result["disposition"],dict(totalOnly=1,unboundOnly=1))
        for change,reason in [({},"protocolReview"),(dict(status="missing"),"missingMeasurement"),
                              (dict(withinAssay="repeat"),"assayReview"),
                              (dict(identityReview="unresolvedStereo"),"identityReview")]:
            result,_=review.inventory([a,dict(b,**change)])
            self.assertEqual(result["disposition"],{reason:1})
            self.assertEqual(result["admittedForTraining"],0)
        for change in [dict(record=True),dict(activity=1),dict(molecule="CHEMBL6"),dict(training=True)]:
            with self.assertRaises(ValueError):
                review.inventory([a,dict(b,**change)])


class Encoder(unittest.TestCase):
    def test_gradients_and_numeric_refusal(self):
        rng=np.random.default_rng(17)
        x=rng.integers(0,2,(12,11)).astype(float)
        mask=rng.random(x.shape)<.5
        f=(x.sum(0)+.5)/13
        p=m.initialize(11,f,rng)
        _,grad=m.objective(x,mask,f,p)
        for w,g in zip(p,grad,strict=True):
            v=rng.normal(size=w.shape)
            original=w.copy()
            def fn(scale):
                w[:]=original+scale*v
                return m.objective(x,mask,f,p,gradient=False)
            approx=(fn(1e-5)-fn(-1e-5))/2e-5
            w[:]=original
            self.assertAlmostEqual(approx,float((g*v).sum()),places=7)
        with self.assertRaises(ValueError):
            m.objective(x,np.zeros_like(mask),f,p)
        with self.assertRaises(ValueError):
            m.pretrain(np.full((2,512),np.nan),103)

        mask[:,0]=False
        p[3][0]=np.nan
        with self.assertRaises(ValueError):
            m.objective(x,mask,f,p)

    def test_all_seeds_must_improve(self):
        checks=[dict(seed=k,maskedLoss=.1,frequencyLoss=.2) for k in m.SEEDS]
        rows=[dict(method=n,failed=[]) for n in ("random","learned","calibrated")]
        self.assertTrue(m.pretraining_gate(checks,rows))
        checks[1]["maskedLoss"]=.2
        self.assertFalse(m.pretraining_gate(checks,rows))
        self.assertEqual([len(r["failed"]) for r in rows],[0,1,1])
        with self.assertRaises(ValueError):
            m.pretraining_gate(checks[:-1],rows)

    def test_signal_and_reproducibility(self):
        rng=np.random.default_rng(18)
        z=rng.integers(0,2,(1024,4))
        x=np.tile(z,(1,16)).astype(float)
        a,p,f=m.pretrain(x[:800],103,epochs=12)
        _,p2,_=m.pretrain(x[:800],103,epochs=12)
        self.assertFalse(np.array_equal(a[0],p[0]))
        np.testing.assert_array_equal(p2[0],p[0])
        scores=m.held_loss(x[800:],f,p)
        self.assertTrue(scores["improved"])
        print("Invented masked loss and reference",scores)

    def test_probes_split_leakage_and_permutation(self):
        rng=np.random.default_rng(13)
        x=rng.normal(size=(240,5))
        y=(x[:,0]>0).astype(int)
        groups=np.arange(240)//2
        split=dict(fit=list(range(160)),calibration=list(range(160,200)),assessment=list(range(200,240)))
        pred=m.probe(x,y,groups,split)
        rev=y.copy()
        rev[:160]=rng.permutation(y[:160])
        shuffled=m.probe(x,rev,groups,split)
        auc,control=[m.roc_auc_score(y[200:],v[200:]) for v in (pred,shuffled)]
        print("Invented probe AUC and shuffled labels",auc,control)
        self.assertGreater(auc,control)
        x[160:]+=100
        y[160:]=1-y[160:]
        np.testing.assert_allclose(m.probe(x,y,groups,split)[:160],pred[:160])
        with patch.object(m.LogisticRegression,"fit",side_effect=lambda *a,**k:warnings.warn("test",m.ConvergenceWarning)):
            with self.assertRaises(m.ConvergenceWarning):
                m.probe(x,y,groups,split)
        groups[-1]=groups[0]
        with self.assertRaises(ValueError):
            m.probe(x,y,groups,split)
        with self.assertRaises(ValueError):
            m.verify_bank([["a","b","a",False]],{})


if __name__=="__main__":
    unittest.main(verbosity=2)
