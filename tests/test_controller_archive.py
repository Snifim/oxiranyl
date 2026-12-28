"""No hosted accounts, signing keys, live assignments or real study files."""
from io import BytesIO
import json
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch
import warnings
from zipfile import ZipFile, ZipInfo

import controller_archive as bundle
import controller_handoff as intake
from verify_phase1 import sha


def encoded(value):
    return json.dumps(value).encode()


def package(files, duplicate=False, special=False):
    data=BytesIO()
    with ZipFile(data,"w") as z:
        for name, raw in files.items():
            entry=ZipInfo(name)
            if special and name=="review-request.json":
                entry.external_attr=(stat.S_IFLNK | 0o777) << 16
            z.writestr(entry,raw)
        if duplicate:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",UserWarning)
                z.writestr("review-request.json",b"other")
    return data.getvalue()


class Archive(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.event=self.root/"event"
        self.archive=self.root/"software"
        self.bound=dict(repository=intake.REPO, ref=intake.REF, workflow=intake.WORKFLOW,
                        revision="a"*40, event="push", run=11, attempt=2, roster="b"*64,
                        tree="c"*40, workflowSHA256="d"*64)
        self.enterContext(patch.object(intake,"binding",side_effect=lambda *_:self.bound.copy()))
        self.enterContext(patch.object(intake,"clean"))
        self.enterContext(patch.object(intake,"git",return_value=b"fixture"))
        self.hosted=self.enterContext(patch.object(intake,"corroborate"))
        self.worker=self.enterContext(patch.object(intake,"evidence",return_value=dict(evidence="8"*64,log="9"*64)))
        self.args=dict(outer_exit=0,job_id="mock",revision="a"*40,run_id=11,attempt=2,
                       result=self.root/"verify-local",base="e"*40,rehearsal=True)
        self.files={n+"/"+key: (n+key).encode() for n in ("verify-zz","verify-aa") for key in bundle.FILES}
        def pair(n):
            return dict(evidence=sha(self.files[n+"/evidence.json"]),log=sha(self.files[n+"/checks.txt"]))
        self.original=pair("verify-zz")
        self.repeat=pair("verify-aa")
        request=dict(self.bound, schema="oxiranyl-review-request/1", approved=False, scientificPromotion=False,
                     **self.original)
        self.bound.update(schema=request["schema"], approved=False, scientificPromotion=False)
        self.files["review-request.json"]=encoded(request)
        self.rehearsal=dict(schema="oxiranyl-review-intake/1",mode="rehearsal",outer_exit=0,
                            assigned=False,approved=False,scientificPromotion=False,source=request,
                            requestSHA256=sha(encoded(request)),controllerRun=self.repeat)
        self.files["rehearsal.json"]=encoded(self.rehearsal)

    def submit(self, **changes):
        data=package(self.files)
        event=dict(self.bound,latestAttempt=2,artifactId=555,unique=True,expired=False,status="completed",
                   conclusion="success",artifact="software-evidence-"+"a"*40+"-2",size=len(data),
                   digest="sha256:"+sha(data))
        self.event.write_bytes(encoded(event | changes))
        self.archive.write_bytes(data)
        return bundle.reconcile(intake,self.archive,self.event,**self.args)

    def test_select_by_both_hashes_not_folder_order(self):
        for _ in range(2):
            self.hosted.reset_mock()
            r=self.submit()
            self.assertEqual(r["mode"],"rehearsal")
            self.assertFalse(r["assigned"] or r["approved"] or r["scientificPromotion"])
            self.assertEqual(r["artifactId"],555)
            self.assertEqual(r["hostedRepeat"],self.repeat)
            self.assertEqual([call.args[0].name for call in self.hosted.call_args_list],["verify-aa","verify-zz"])
            self.assertFalse(self.hosted.call_args.args[0].exists())
            self.files=dict(reversed(self.files.items()))

    def test_only_pending_for_an_invented_operator_event(self):
        rehearsal=self.submit()
        self.args["rehearsal"]=False
        delivery=self.submit()
        self.assertEqual(delivery["mode"],"pending")
        self.assertFalse(delivery["assigned"] or delivery["approved"] or delivery["scientificPromotion"])
        self.assertNotEqual(delivery["deduplicationKey"],rehearsal["deduplicationKey"])
        self.files.pop("rehearsal.json")
        with self.assertRaises(ValueError):
            self.submit()

    def test_wrong_or_stale_delivery(self):
        for change in (dict(attempt=1),dict(run=10),dict(revision="f"*40),dict(workflow="other"),
                       dict(repository="other"),dict(event="pull_request"),dict(ref="refs/heads/other"),
                       dict(workflowSHA256="8"*64),dict(tree="2"*40),
                       dict(latestAttempt=3),dict(status="queued"),dict(conclusion="cancelled"),
                       dict(expired=True),dict(unique=1),dict(artifactId=True),dict(size=1),
                       dict(roster="0"*64),dict(digest="sha256:"+"0"*64)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.submit(**change)
        self.worker.assert_not_called()

    def test_copied_hosted_or_rehearsal_cannot_proceed(self):
        for pair in (self.original,self.repeat):
            for key in pair:
                self.worker.return_value=dict(evidence="8"*64,log="9"*64) | {key:pair[key]}
                with self.assertRaisesRegex(ValueError,"reused"):
                    self.submit()

    def test_ambiguous_or_mixed_pair_and_invalid_rehearsal(self):
        files=self.files.copy()
        for key in ("checks.txt","evidence.json"):
            self.files["verify-aa/"+key]=files["verify-zz/"+key]
            with self.assertRaises(ValueError):
                self.submit()
        self.files=files.copy()
        a,b="verify-aa/checks.txt","verify-zz/checks.txt"
        self.files[a],self.files[b]=files[b],files[a]
        with self.assertRaises(ValueError):
            self.submit()
        self.files=files.copy()
        for value in (encoded(self.rehearsal | dict(assigned=True)),b'{"mode":1,"mode":2}'):
            self.files["rehearsal.json"]=value
            with self.assertRaises(ValueError):
                self.submit()
        self.worker.assert_not_called()

    def test_only_bounded_regular_files(self):
        removed=self.files.pop("verify-aa/checks.txt")
        for path in ("../checks.txt","verify-aa/./checks.txt","verify-aa\\checks.txt","other/checks.txt"):
            with self.assertRaises(ValueError):
                bundle.contents(package(self.files | {path:removed}))
        with self.assertRaises(ValueError):
            bundle.contents(package(self.files,duplicate=True))
        self.files["verify-aa/checks.txt"]=removed
        for data in (package(self.files,special=True),package(self.files)[:-24],
                     package(self.files | {"review-request.json":b"z"*4097})):
            with self.assertRaises(ValueError):
                bundle.contents(data)
        with patch.object(bundle,"MAX_CONTENTS",10), self.assertRaises(ValueError):
            self.submit()
        with patch.object(bundle,"MAX_ZIP",80), self.assertRaises(ValueError):
            self.submit()
        self.worker.assert_not_called()
