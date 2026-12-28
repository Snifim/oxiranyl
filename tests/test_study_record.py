"""Synthetic software checks only. No engine, packages, network or private data."""
import copy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from chemflow import custom, mac_study, study_plan, study_record
from chemflow.pose_families import families, REFERENCE_ANGSTROMS


class StudyRecordTests(unittest.TestCase):
    def setUp(self):
        self.text = Path("examples/tutorial/07-repeated-study.json").read_text()
        self.result = json.loads(self.text)
        self.plan = self.result["review"]

    def test_reader_independent_of_installed_binary(self):
        with patch.object(custom, "MAC_VINA_SHA", "future-version"), \
                patch.object(study_plan, "ENGINE", "future-version"), \
                patch.object(study_plan, "TIMEOUT", 500):
            self.assertEqual(mac_study.restore(self.text), self.result)
        with self.assertRaises(ValueError):
            study_record.review_again(self.result)

    def test_regroup_never_executes_or_replaces_original(self):
        with patch.object(custom, "engine", side_effect=AssertionError), \
                patch.object(study_plan.subprocess, "Popen", side_effect=AssertionError):
            derived = mac_study.process(dict(action="study_regroup", saved=self.text, cutoff=.5))
        self.assertEqual(derived["outputSHA256"],self.result["outputSHA256"])
        self.assertNotEqual(derived["analysis"]["families"],self.result["analysis"]["families"])
        self.assertEqual(derived["analysis"]["runs"],self.result["analysis"]["runs"])
        self.assertEqual(json.loads(self.text),self.result)
        for cutoff in (False, 0, 5.01, float("nan")):
            with self.assertRaises(ValueError):
                study_record.regroup(self.result,cutoff)

    def test_search_and_analysis_identity(self):
        p = self.plan
        key = study_record.fingerprint(p)
        p["settings"]["cutoff"] = 1.5
        p["reference"] = {"threshold":2}
        self.assertEqual(key,study_record.fingerprint(p))
        p["runs"][0]["seed"] += 1
        self.assertNotEqual(key,study_record.fingerprint(p))

    def test_portable_record_requires_every_byte(self):
        p = self.plan
        files = dict(protein="pdb",coordinates="model",ligand="source",
                     prepared="ligand",receptor="receptor",reference="")
        p.update(portable=True, fileSHA256=custom.digest("model"), ligandSHA256=custom.digest("source"),
                 receptorSHA256=custom.digest("receptor"), ligandPDBQTSHA256=custom.digest("ligand"))
        study_record.check_inputs(p,files)
        for k in files:
            with self.assertRaises(ValueError):
                study_record.check_inputs(p,{**files,k:files[k]+" "})
        with self.assertRaises(ValueError):
            study_record.check_inputs(p,dict(files, command="untrusted"))

    def test_reference_boundary_is_independent_of_clustering(self):
        p = self.plan
        pose = copy.deepcopy(self.result["poses"][0])
        attempt = dict(self.result["attempts"][0], count=1)
        p["runs"] = p["runs"][:1]
        p["settings"]["runs"] = 1
        p["settings"]["cutoff"]=0.5
        for at in pose["atoms"]:
            at[1] = [0.,0.,0.]
        for dx, expected in ((1.999,1),(2.,1),(2.001,0)):
            p["reference"] = dict(threshold=REFERENCE_ANGSTROMS,xyz=[[dx,0,0]]*p["heavyAtoms"])
            self.assertEqual(families([pose],[attempt],p)["rankOneHits"], expected)
        p["reference"]["threshold"]=3.
        with self.assertRaises(ValueError):
            families([pose],[attempt],p)

    def test_release_matches_cargo(self):
        import tomllib
        manifest=tomllib.loads(Path("native/Cargo.toml").read_text())
        self.assertEqual(study_record.release()["application"],manifest["package"]["version"])
