"""Fictional intake events exercise routing conditions without scheduling a reviewer."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import controller_handoff as intake


class Intake(unittest.TestCase):
    def setUp(self):
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        root = Path(tmp).resolve()
        (root/"build/verify-local").mkdir(parents=True)
        (root/"tests").mkdir()
        (root/"tests/standard_suite.txt").write_text("sample")
        (root/intake.WORKFLOW).parent.mkdir(parents=True)
        (root/intake.WORKFLOW).write_text("workflow")
        self.enterContext(patch.object(intake,"ROOT",root))
        self.enterContext(patch.object(intake.Path,"cwd",return_value=root))
        self.git=self.enterContext(patch.object(intake,"git",return_value=b"1"*40))
        self.snapshot=self.enterContext(patch.object(intake,"snapshot",return_value=dict(revision="a"*40,dirty=False)))
        self.hosted=dict(evidence="2"*64,log="3"*64)
        self.worker=self.enterContext(patch.object(intake,"evidence",return_value=self.hosted))
        self.env=dict(GITHUB_REPOSITORY=intake.REPO, GITHUB_EVENT_NAME="push", GITHUB_REF=intake.REF,
                      GITHUB_WORKFLOW_REF=f"{intake.REPO}/{intake.WORKFLOW}@{intake.REF}",
                      GITHUB_SHA="a"*40,GITHUB_RUN_ID="123",GITHUB_RUN_ATTEMPT="1")
        self.event=intake.request(self.env)
        self.worker.return_value=dict(evidence="4"*64,log="5"*64)
        self.check_files = intake.corroborate
        self.records = self.enterContext(patch.object(intake,"corroborate"))
        self.args=dict(run_id=123,attempt=1,revision="a"*40,base="b"*40,job_id="fixture",outer_exit=0,
                       hosted=root/"hosted",result=root/"build/verify-local",rehearsal=True)

    def test_pending_is_never_an_assignment_or_decision(self):
        raw=json.dumps(self.event).encode()
        first=intake.prepare(raw,**self.args)
        self.assertEqual(first["mode"], "rehearsal")
        with self.assertRaisesRegex(ValueError,"complete hosted"):
            intake.prepare(raw,**(self.args | dict(rehearsal=False)))
        self.args["hosted_repeat"]=dict(evidence="6"*64,log="7"*64)
        again=intake.prepare(raw,**(self.args | dict(job_id="another",rehearsal=False)))
        self.assertEqual(again["mode"], "pending")
        self.assertNotEqual(again["deduplicationKey"],first["deduplicationKey"])
        retry=intake.prepare(raw,**(self.args | dict(job_id="retry",rehearsal=False)))
        self.assertEqual(again["deduplicationKey"],retry["deduplicationKey"])
        for item in (first,again):
            self.assertTrue(item["freshContextRequired"])
            self.assertFalse(any(item[k] for k in ("assigned","approved","scientificPromotion")))
            self.assertNotIn("reviewer",item)

    def test_foreign_event_or_changed_source(self):
        for key in ("GITHUB_REPOSITORY","GITHUB_EVENT_NAME","GITHUB_REF","GITHUB_WORKFLOW_REF","GITHUB_SHA"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                intake.request(self.env | {key:"other"})
        for key,value in (("approved",0),("scientificPromotion",True),("run",123.0),("attempt",True),
                          ("revision","b"*40),("workflowSHA256","c"*64),("tree","f"*40),("log","x"),
                          ("reviewer","fixture"),("ref","refs/heads/main"),("roster","e"*64)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                intake.prepare(json.dumps(self.event | {key:value}).encode(),**self.args)
        self.snapshot.return_value=dict(revision="a"*40,dirty=True)
        with self.assertRaises(ValueError):
            intake.request(self.env)

    def test_retained_files_are_required(self):
        folder = self.args["hosted"]
        folder.mkdir()
        for kind in ("synthetic1","synthetic2","pair1","pair2"):
            (folder/kind).mkdir()
            for leaf in ("report.json", "report.md", "source.mol" if kind.startswith("synthetic") else "source.sdf"):
                (folder/kind/leaf).write_bytes(b"mock")
        (folder/"checks.txt").write_bytes(b"result")
        (folder/"evidence.json").write_bytes(b"{}")
        original=dict(self.event,evidence=intake.sha(b"{}"),log=intake.sha(b"result"))
        for key in ("log","evidence"):
            with self.assertRaisesRegex(ValueError,"Hosted file mismatch"):
                self.check_files(folder, original | {key:"0"*64})
        (folder/"checks.txt").unlink()
        with self.assertRaisesRegex(ValueError,"Unexpected software artifacts"):
            self.check_files(folder, original)

    def test_failed_or_reused_worker(self):
        raw=json.dumps(self.event).encode()
        for changed in (dict(base="a"*40),dict(job_id=""),dict(run_id=124),dict(attempt=2),
                        dict(outer_exit=False),dict(outer_exit=1)):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                intake.prepare(raw,**(self.args|changed))
        for key in self.hosted:
            self.worker.return_value=dict(evidence="4"*64,log="5"*64) | {key:self.hosted[key]}
            with self.assertRaisesRegex(ValueError,"reused"):
                intake.prepare(raw,**self.args)
        self.worker.side_effect=ValueError("missing evidence")
        with self.assertRaisesRegex(ValueError,"missing evidence"):
            intake.prepare(raw,**self.args)
