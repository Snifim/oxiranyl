"""Opt-in offline checks. Use the same RDKit as the Mac build."""
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from rdkit import Chem, DataStructs
from chemflow import bbb_panel as panel, bbb_features as ft


class BBBChecks(unittest.TestCase):
    def test_stereo_inputs_and_order(self):
        left = Chem.MolFromSmiles("C[C@H](O)C(=O)O")
        right = Chem.MolFromSmiles("C[C@@H](O)C(=O)O")
        self.assertEqual(ft.identity(left),ft.identity(right))
        fp, desc = ft.features(Chem.MolToSmiles(left))
        self.assertNotEqual(fp,ft.features(Chem.MolToSmiles(right))[0])
        reordered=Chem.RenumberAtoms(left, list(reversed(range(left.GetNumAtoms()))))
        self.assertEqual((fp,desc),ft.features(Chem.MolToSmiles(reordered)))
        self.assertEqual(len(desc),len(ft.COLUMNS))
        self.assertGreater(desc[-2],0)

    def test_integrity(self):
        bundle = panel.load()
        report = json.loads(Path("benchmarks/mac-bbb-025.json").read_text())
        self.assertEqual(panel.SHA,report["bundle"])
        self.assertEqual(bundle["evidence"]["comparison"],report["comparison"])
        self.assertEqual(bundle["sources"],json.loads(Path("benchmarks/bbb-sources.json").read_text()))
        self.assertEqual(report["plan"],hashlib.sha256(Path("docs/bbb-025-plan.md").read_bytes()).hexdigest())
        for k in panel.ENDPOINTS:
            m,r = bundle["models"][k], report["models"][k]
            self.assertEqual(len(m["bank"]),r["fit"])
            self.assertEqual(len(m["parents"]),r["fit"])
            self.assertEqual(set(r["development"]),{"forest","linear","extraTrees"})
            self.assertLess(r["serializationMaxError"],1e-10)
        c = report["comparison"]
        self.assertEqual((c["eligible"],c["groups"]),(867,674))
        self.assertEqual(c["candidateCommon"]["n"]+c["featureFailures"],867)
        for k in ("baseline","candidate"):
            v = c[k]
            self.assertEqual(v["tp"]+v["fn"]+v["uncertainPositive"],478)
            self.assertEqual(sum(v[i] for i in ("tn","tp","fn","fp","uncertain")),867)
            self.assertAlmostEqual(v["falsePositiveRate"],v["fp"]/389)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"mutated.gz"
            path.write_bytes(gzip.compress(b"{}"))
            with patch.object(panel,"BUNDLE",path), self.assertRaisesRegex(ValueError,"checksum"):
                panel.load()

    def test_cutoffs_and_failed_features(self):
        rule=dict(positive=.70,negative=.35,similarity=.21)
        for value,similarity,expected in ((.35,.3,"Likely BBB−"),(.35001,.3,"Uncertain"),
                (.70,.21,"Likely BBB+"),(.99,.2,"Uncertain"),(.69,.8,"Uncertain")):
            self.assertEqual(panel.classify(value,similarity,rule)[0],expected)
        with self.assertRaises(ValueError):
            panel.classify(float("nan"),1,rule)
        r=panel.panel("C"*76)
        self.assertEqual(r["status"],"Withheld")
        self.assertNotIn("outputs",r)
        self.assertNotIn("label",r)

    def test_separate_models_and_reference(self):
        p=panel.panel("CO")
        self.assertEqual(set(p["outputs"]),set(panel.ENDPOINTS))
        self.assertEqual(len(p["neighbors"]),3)
        self.assertNotIn("value",p["outputs"]["pgp"])
        self.assertLess(p["outputs"]["pgp"]["similarity"],p["outputs"]["pgp"]["floor"])
        for v in p["neighbors"]:
            sim=DataStructs.TanimotoSimilarity(ft.FP.GetFingerprint(Chem.MolFromSmiles("CO")),
                                              ft.FP.GetFingerprint(Chem.MolFromSmiles(v["smiles"])))
            self.assertEqual(v["similarity"],sim)
        self.assertEqual(p["neighbors"],sorted(p["neighbors"],key=lambda v:-v["similarity"]))
        self.assertEqual(len(panel.drawings(p["neighbors"])),3)
        # A self-match is labeled independently of training overlap.
        observed = panel.panel(p["neighbors"][0]["smiles"])
        self.assertTrue(any(n["sameGraph"] for n in observed["neighbors"]))


if __name__=="__main__":
    unittest.main()
