"""Synthetic log controls. No controller records or scientific artifacts."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import development_packet as packet


class Inventory(unittest.TestCase):
    def test_missing_feature_cannot_be_traded_for_test_counts(self):
        lines=["python -B -S -m unittest discover -s tests -v exited 0",
               "test_alpha (test_x.Demo.test_alpha) ... ok",
               "test_beta (test_x.Demo.test_beta) ... skipped 'demo'",
               "Ran 2 tests in 0.1s","","OK (skipped=1)","python next exited 0"]
        run=dict(passed=1,commands=[dict(command=s) for s in (lines[0][:-9],"python next")],skipped=["test_beta (test_x.Demo.test_beta)"])
        with patch.object(packet,"FEATURES",dict(area=["test_x.Demo.test_alpha"])):
            for sep in ("\n","\r\n"):
                packet.check_log(sep.join(lines),run,"mock")
            for broken in (lines[:-1],lines[:3]+["Ran 3 tests in 1s"]+lines[3:],lines[:-2]+lines[-1:],lines[:1]+lines[1:2]+lines[1:],
                           [s.replace("alpha","other") for s in lines],lines[1:],
                           [s.replace("beta","other") for s in lines]):
                with self.assertRaises(ValueError):
                    packet.check_log("\n".join(broken),run,"mock")

    def test_claim_sources_are_complete_and_unchanged(self):
        data=packet.readiness()
        self.assertFalse(data["scientificPromotion"])
        for field,value in [("sha256","0"*64),("owner","")]:
            with patch.object(packet.review_gate,"record",return_value=dict(data,
                    claims=[dict(data["claims"][0],**{field:value}),*data["claims"][1:]])):
                with self.assertRaises(ValueError):
                    packet.readiness()
        with patch.object(packet.review_gate,"record",return_value=dict(data,claims=data["claims"][1:])):
            with self.assertRaises(ValueError):
                packet.readiness()

    def test_local_inventory_requires_only_plain_expected_artifacts(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            for name in ("synthetic1","synthetic2","pair1","pair2"):
                (root/name).mkdir()
                for file in ("report.md","report.json","source.mol" if name.startswith("synthetic") else "source.sdf"):
                    (root/name/file).touch()
            for name in ("checks.txt","evidence.json"):
                (root/name).touch()
            packet.inventory(root)
            (root/"extra").touch()
            with self.assertRaises(ValueError):
                packet.inventory(root)
            (root/"extra").unlink()
            (root/"checks.txt").unlink()
            with self.assertRaises(ValueError):
                packet.inventory(root)
            (root/"checks.txt").mkdir()
            with self.assertRaises(ValueError):
                packet.inventory(root)
