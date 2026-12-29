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
               "Ran 2 tests in 0.1s","","OK (skipped=1)","python -B -S -m chemflow --help exited 0"]
        run=dict(schema=1,passed=1,commands=[dict(command=s) for s in (lines[0][:-9],lines[-1][:-9])],skipped=["test_beta (test_x.Demo.test_beta)"])
        roster = {"test_x.Demo.test_alpha":"required", "test_x.Demo.test_beta":"optional"}
        with patch.object(packet,"FEATURES",dict(area=["test_x.Demo.test_alpha"])), patch.object(
                packet.standard_suite, "roster", return_value=(roster,"synthetic")):
            for sep in ("\n","\r\n"):
                packet.check_log(sep.join(lines),run,"mock")
            run["log_sha256"]=packet.sha("\n".join(lines).encode())
            with patch.object(packet.review_gate,"read",return_value="\r\n".join(lines).encode()):
                with self.assertRaisesRegex(ValueError,"Log changed"):
                    packet.corroborate_log(packet.ROOT/"mock",run)
            for broken in (lines[:-1],lines[:3]+["Ran 3 tests in 1s"]+lines[3:],lines[:-2]+lines[-1:],lines[:1]+lines[1:2]+lines[1:],
                           [s.replace("alpha","other") for s in lines],lines[1:],
                           [s.replace("beta","other") for s in lines]):
                with self.assertRaises(ValueError):
                    packet.check_log("\n".join(broken),run,"mock")

    def test_report_text_and_repeated_keys(self):
        report=b'{\n  "x": 1\n}\n'
        md=b"# ChemFlow inspection\n\n## Input, checks and limitations\n\n~~~json\n"+report+b"~~~\n"
        packet.check_rendering(report,md)
        for other, text in [(report,b"extra"+md),(report,md+b"additional result"),
                            (report.replace(b'"x": 1',b'"x": 2, "x": 1'),md)]:
            with self.assertRaises(ValueError):
                packet.check_rendering(other,text)

    def test_repeat_requires_separate_matching_software_runs(self):
        a=dict(utc="2026-01-01T01:00:00Z",softwareSHA256="a",logSHA256="b",
               outputs=["fixture"],rosterSHA256="c",independentReview=False,releaseAuthorized=False)
        b=dict(a,utc="2026-01-01T02:00:00Z",softwareSHA256="d",logSHA256="e")
        matched=packet.compare(a,b)
        self.assertTrue(matched["localRepeatMatched"])
        self.assertFalse(matched["independentReview"])
        self.assertFalse(matched["releaseAuthorized"])
        for bad in (a,dict(b,logSHA256="b"),dict(b,softwareSHA256="a"),dict(b,outputs=[]),
                    dict(b,rosterSHA256="f"),dict(b,other=True),dict(b,utc="2026-01-01T00:00:00Z")):
            with self.assertRaises(ValueError):
                packet.compare(a,bad)

    def test_claim_sources_are_complete_and_unchanged(self):
        data=packet.readiness()
        self.assertFalse(data["scientificPromotion"])
        import json
        import tomllib
        cargo = tomllib.loads((packet.ROOT / "native/Cargo.toml").read_text(encoding="utf-8"))
        self.assertEqual(data["version"], cargo["package"]["version"])
        with patch.object(packet.review_gate, "record", return_value=dict(data, version="0.103.0")):
            with self.assertRaisesRegex(ValueError, "Outdated inventory"):
                packet.readiness()
        # These checks use reviewed aggregates only. No source tables or model are opened.
        panels, retests, source = [json.loads((packet.ROOT / name).read_bytes())
                                   for name in packet.ASSAY_FILES[:3]]
        groups = retests["counts"]
        for target, change in [
            (panels, dict(admitted=True)),
            (panels["ncats"], dict(independentLabsVerified=False)),
            (panels["panelCounts"]["BCRP"], dict(parsedRows=52)),
            (groups["allPrinted"], dict(retests=29)),
            (groups["documentedNonexcluded"]["linkedConcentrations"], dict(matched=2)),
            (groups["alsoRemovingSingleReplicate"], dict(below2p5=12)),
            (groups, dict(independentMatchedReplicationsConfirmed=1)),
            (source, dict(matchedProtocolConfirmed=True)),
            (source, dict(visualFinalMicromolar="10000")),
            (source, dict(tableS6WorkbookLinks=9)),
        ]:
            with patch.dict(target, change), self.assertRaises(ValueError):
                packet.check_assays(panels, retests, source)
        original = packet.review_gate.read
        for name in packet.ASSAY_FILES:
            def changed(path):
                return original(path) + (b" " if path == packet.ROOT / name else b"")
            with patch.object(packet.review_gate, "read", side_effect=changed):
                with self.assertRaisesRegex(ValueError, "evidence changed|Stale claim source"):
                    packet.readiness()
        pins = data["perfusionEvidence"]
        aggregate=packet.ROOT/"benchmarks"
        audit = json.loads((aggregate / "perfusion-0104.json").read_bytes())
        for altered in ({}, dict(pins, extra="x"), {**pins, "benchmarks/perfusion.py": "0"*64}):
            original = packet.review_gate.read
            def altered_read(path):
                if path == aggregate / "readiness-development.json":
                    return json.dumps(dict(data, perfusionEvidence=altered)).encode()
                return original(path)
            with patch.object(packet.review_gate, "read", side_effect=altered_read):
                with self.assertRaisesRegex(ValueError, "Endpoint evidence"):
                    packet.readiness()
        for field in ("admittedForTraining", "admittedForValidation", "independentReplicationsVerified"):
            with self.assertRaises(ValueError):
                packet.check_perfusion({**audit, field: 1})
        with patch.dict(audit["jointChecks"], completeCompatible=68), self.assertRaises(ValueError):
            packet.check_perfusion(audit)
        with patch.dict(audit["comparatorReview"][0], matchedReplicationVerified=True), self.assertRaises(ValueError):
            packet.check_perfusion(audit)
        m=json.loads((aggregate/"representation-0103.json").read_bytes())
        candidate=next(r for r in m["rows"] if r["method"]=="learned")
        paired=candidate["comparisons"]["bits"]["transitions"]
        for target,change in [(m,dict(promoted=True)),(m,dict(pretrainingGate=False)),
                              (candidate["metrics"],dict(uncertain=66)),
                              (paired,dict(rows="candidate")),
                              (paired,dict(trueNegativeClass=[[7,0,0],[2,1,4],[0,1,3]]))]:
            with patch.dict(target,change),self.assertRaises(ValueError):
                packet.exposure_packet.decisions(m)
        x=json.loads((aggregate/"exposure-0103.json").read_bytes())
        q=json.loads((aggregate/"exposure-review-0103.json").read_bytes())
        for target,change in [(x["chemistry"],dict(binaryLabelsAdded=1)),
                              (x["chemistry"]["examples"][1],dict(explicitMissingUnbound=0)),
                              (x["zinc"]["excluded"],dict(developmentLink=0)),
                              (q,dict(bothEndpoints=143))]:
            with patch.dict(target,change),self.assertRaises(ValueError):
                packet.exposure_packet.exposure(x,q)
        for field,value in (("files",{}),("confirmatoryEligible",True)):
            bad=dict(data,fictionalControls=dict(data["fictionalControls"],**{field:value}))
            with patch.object(packet.review_gate,"record",return_value=bad):
                with self.assertRaises(ValueError):
                    packet.readiness()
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
