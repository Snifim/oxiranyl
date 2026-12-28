"""Synthetic policy failures. No real assignments, signers or scientific commands."""
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import review_gate as gate
import verify_phase1 as checks


class WorkflowTests(unittest.TestCase):
    rev = "a" * 40

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.decision = dict(schema=1, purpose="release", revision=self.rev, scope="test fixture",
            expires=(datetime.now(timezone.utc) + timedelta(hours=1)).isoformat(),
            assignment="codex-automatic", job_id="job-1", review_id="review-1",
            fresh_context=True, implementer="one", controller="two", reviewer="three",
            verdict="PASS", unresolved=[], outer_exit=0,
            review=dict.fromkeys(gate.REVIEWS, "PASS"))

    def profile_copy(self):
        copy = self.root / "profiles"
        (copy / "agents").mkdir(parents=True)
        for name in checks.ROLES:
            shutil.copy(f".codex/agents/{name}.toml", copy / "agents")
        shutil.copy(".codex/config.toml", copy)
        return copy

    def test_profiles_and_role_separation(self):
        copy = self.profile_copy()
        self.assertEqual(set(checks.profiles(copy)), checks.ROLES)
        specialist = copy / "agents/chemistry.toml"
        original = specialist.read_text()
        for term in ("No delegation", "Read-only", "native Codex lead", "No independent approval"):
            specialist.write_text(original.replace(term, "missing"))
            with self.assertRaises(ValueError):
                checks.profiles(copy)
        specialist.write_text(original)
        path = copy / "agents/reviewer.toml"
        path.write_text(path.read_text().replace("automatic independent", "manual"))
        with self.assertRaises(ValueError):
            checks.profiles(copy)
        path.unlink()
        with self.assertRaises(ValueError):
            checks.profiles(copy)

    def test_expanded_profile_set(self):
        roles = {"lead", "engineering", "chemistry", "structure", "evidence", "ux",
                 "ml_statistics", "qa", "visualization", "reviewer"}
        self.assertEqual(checks.profiles(Path(".codex")), sorted(roles))
        copy = self.profile_copy()
        for role in ("ml_statistics", "qa", "visualization"):
            path = copy / "agents" / f"{role}.toml"
            original = path.read_text(encoding="utf-8")
            path.unlink()
            with self.subTest(missing=role), self.assertRaises(ValueError):
                checks.profiles(copy)
            path.write_text(original, encoding="utf-8")
        shutil.copy(copy / "agents/qa.toml", copy / "agents/other.toml")
        with self.assertRaises(ValueError):
            checks.profiles(copy)

    def test_specialist_limits(self):
        copy = self.profile_copy()
        limits = ("Follow AGENTS.md and agents/README.md", "native Codex lead", "Read-only findings only",
                  "No delegation", "No independent approval", "No confidential data access",
                  "No external structure uploads", "No publication", "No unauthorized environment changes",
                  "No unapproved scientific workloads", "agents/handoff.json", "Report missing evidence",
                  "stop on ambiguity")
        specifics = {
            "ml_statistics": ("without fresh explicit approval", "retrospective comparisons",
                              "development performance", "prospective validation"),
            "qa": ("The lead implements tests", "Never run tests", "grant release approval"),
            "visualization": ("approved public mockups only", "Do not run GPU workloads",
                              "capture private screens", "access confidential structures"),
        }
        for role, terms in specifics.items():
            path = copy / "agents" / f"{role}.toml"
            original = path.read_text(encoding="utf-8")
            for term in (*limits, *terms):
                with self.subTest(role=role, removed=term):
                    self.assertIn(term, original)
                    path.write_text(original.replace(term, ""), encoding="utf-8")
                    with self.assertRaises(ValueError):
                        checks.profiles(copy)
            path.write_text(original, encoding="utf-8")

    def test_profile_configuration(self):
        copy = self.profile_copy()
        config = copy / "config.toml"
        original = config.read_text(encoding="utf-8")
        for value in ("4", "3.0"):
            config.write_text(original.replace("= 3", "= " + value), encoding="utf-8")
            with self.subTest(cap=value), self.assertRaises(ValueError):
                checks.profiles(copy)
        config.write_text(original, encoding="utf-8")
        for role in ("ml_statistics", "qa", "visualization"):
            path = copy / "agents" / f"{role}.toml"
            text = path.read_text(encoding="utf-8")
            for modified in (text.replace('"high"', '"medium"'),
                             text.replace('model_reasoning_effort = "high"', ''),
                             text + '\nmodel = "override"\n',
                             text.replace(f'name = "{role}"', 'name = "lead"')):
                path.write_text(modified, encoding="utf-8")
                with self.subTest(role=role), self.assertRaises(ValueError):
                    checks.profiles(copy)
            path.write_text(text, encoding="utf-8")
        self.assertEqual(checks.profiles(copy), sorted(checks.ROLES))

    def test_offline_environment_drops_opt_ins(self):
        with patch.dict(os.environ, OXIRANYL_PUBLIC_TESTS="1", PYTHONPATH="extra"):
            env = checks.routine_env(self.root)
        for k in ("OXIRANYL_PUBLIC_TESTS", "PYTHONPATH"):
            self.assertNotIn(k, env)

    def test_failed_controller(self):
        for change in (dict(schema=True), dict(review=self.decision["review"] | {"extra":"BLOCK"}),
                       dict(outer_exit=1), dict(outer_exit=False), dict(assignment="manual"),
                       dict(job_id="review-1"), dict(fresh_context=False),
                       dict(reviewer="one"), dict(reviewer="two"), dict(unresolved=["issue"]),
                       dict(verdict="BLOCK"), dict(review=dict.fromkeys(gate.REVIEWS, "INCOMPLETE"))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                gate.verdict(self.decision | change, "release", self.rev)

    def test_stale_revision(self):
        with self.assertRaises(ValueError):
            gate.verdict(self.decision, "release", "b" * 40)
        with self.assertRaises(ValueError):
            gate.verdict(self.decision | {"expires": "2020-01-01T00:00:00+00:00"}, "release", self.rev)
        with self.assertRaises(ValueError):
            gate.verdict(self.decision, "science", self.rev)

    def test_incomplete_and_missing_evidence(self):
        with self.assertRaises(gate.Incomplete):
            gate.verdict(self.decision | {"verdict": "INCOMPLETE"}, "release", self.rev)
        with self.assertRaises(FileNotFoundError):
            gate.software(self.root, self.rev)
        with self.assertRaises(ValueError):
            gate.record(b'{"verdict":"BLOCK","verdict":"PASS"}')
        with patch.object(gate, "TRUST", self.root / "missing"), self.assertRaises(gate.Incomplete):
            gate.authenticate(self.root, b"test", {"controller": "two"})

    def test_science_requires_distinct_researcher_and_evidence(self):
        science = self.decision | dict(purpose="science", researcher="four", approved=True,
                                       gates=dict.fromkeys(gate.GATES, "PASS"))
        self.assertEqual(len(gate.verdict(science, "science", self.rev)), 3)
        for key in ("researcher", "approved", "gates", "review", "fresh_context", "job_id"):
            with self.subTest(key=key), self.assertRaises(KeyError):
                gate.verdict({k:v for k,v in science.items() if k != key}, "science", self.rev)
        for change in ({"approved": False}, {"researcher":"three"},
                       {"gates": science["gates"] | {"additional":"BLOCK"}},
                       {"gates": science["gates"] | {"benchmark":"BLOCK"}}):
            with self.assertRaises(ValueError):
                gate.verdict(science | change, "science", self.rev)

    def test_unauthorized_actions_never_execute(self):
        for purpose in ("dock", "download", "md", "bbb", "benchmark"):
            with patch.object(gate, "snapshot", return_value={"revision":self.rev, "dirty":False}), \
                 patch.object(gate, "read", return_value=json.dumps(self.decision).encode()), \
                 patch.object(gate, "benchmark") as worker:
                with self.assertRaises(ValueError):
                    gate.check(purpose)
                worker.assert_not_called()
        data = self.decision | dict(purpose="benchmark", scope="saved-public-pose-audit",
                                    researcher="four", approved=True)
        with patch.object(gate, "snapshot", return_value={"revision":self.rev, "dirty":False}), \
             patch.object(gate, "read", return_value=json.dumps(data).encode()), \
             patch.object(gate, "authenticate", side_effect=ValueError), \
             patch.object(gate, "benchmark") as worker:
            with self.assertRaises(ValueError):
                gate.check("benchmark")
            worker.assert_not_called()

    def test_ci_only_accepts_current_controller_app_success(self):
        item = dict(name="oxiranyl/release", head_sha=self.rev, app={"id":11}, status="completed",
                    conclusion="success", external_id=f"oxiranyl-release-v1/{self.rev}/200")
        payload = dict(total_count=1, check_runs=[item])
        gate.ci(payload, self.rev, "11", 100)
        for change in (dict(head_sha="b"*40), dict(app={"id":12}), dict(conclusion="neutral"),
                       dict(conclusion="failure"), dict(status="in_progress"), dict(external_id=None)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                gate.ci(payload | {"check_runs":[item | change]}, self.rev, "11", 100)
        with self.assertRaises(ValueError):
            gate.ci(payload, self.rev, "11", 200)
        with self.assertRaises(ValueError):
            gate.ci({"total_count":0, "check_runs":[]}, self.rev, "11", 100)

    def test_independent_evidence_and_reproduction(self):
        data = self.decision | dict(base="b"*40, diff_sha256=gate.sha(b"diff"), files={}, runs=[])
        for name in ("controller.log", "review.md"):
            (self.root / name).write_bytes(b"fixture")
            data["files"][name] = gate.sha(b"fixture")
        commands = ["unittest discover -s tests -v", "chemflow --help", "oxiranyl --help",
                    "chemflow inspect examples/synthetic.mol --output <run>/synthetic1",
                    "chemflow inspect examples/synthetic.mol --output <run>/synthetic2",
                    "chemflow inspect examples/pair.sdf --output <run>/pair1",
                    "chemflow inspect examples/pair.sdf --output <run>/pair2"]
        import standard_suite
        # Isolated parser fixture only. Never use the actual test IDs as synthetic outcomes.
        total = checks.MIN_PASS + 17
        roster = {f"test_mock.Fixture.test_r{i}":"required" if i<checks.MIN_PASS else "optional" for i in range(total)}
        self.enterContext(patch.object(standard_suite,"roster",return_value=(roster,"mock")))
        skipped = [f"test_r{i} ({identity})" for i,identity in enumerate(roster) if i>=checks.MIN_PASS]
        lines = ["python -B -S -m "+commands[0]+" exited 0"]
        lines.extend(f"test_r{i} ({identity}) ... ok" for i,identity in enumerate(roster) if i<checks.MIN_PASS)
        lines.extend(label+" ... skipped 'fixture'" for label in skipped)
        lines.extend([f"Ran {total} tests in 1s","OK (skipped=17)"])
        lines.extend("python -B -S -m "+c.replace("<run>","build/verify-mock")+" exited 0" for c in commands[1:])
        for index, name in enumerate(("controller", "independent")):
            log = "\n".join(lines).replace("verify-mock", f"verify-mock{index}").encode()
            dest = self.root / name
            dest.mkdir()
            (dest / "checks.txt").write_bytes(log)
            run = dict(schema=1, status="PASS", kind="software", revision=self.rev, dirty=False,
                       python=checks.platform.python_version(), platform=[checks.platform.system(), checks.platform.release(), checks.platform.machine()],
                       dependencies=gate.dependencies(),
                       commands=[{"exit":0, "command":"python -B -S -m "+cmd} for cmd in commands],
                       passed=checks.MIN_PASS, skipped=skipped, outputs={},
                       profiles=sorted(checks.ROLES), log_sha256=gate.sha(log), utc=f"2026-01-01T00:00:0{index}+00:00")
            for fixture in checks.FIXTURES:
                source = Path("examples") / fixture
                for i in (1,2):
                    folder = dest / f"{source.stem}{i}"
                    checks.subprocess.run([checks.sys.executable, "-B", "-S", "-m", "chemflow", "inspect",
                                           source, "--output", folder], check=True, capture_output=True)
                    run["outputs"][folder.name] = checks.report_files(folder, source, source.read_bytes())[0]
            raw = json.dumps(run).encode()
            # An older seven-profile verification cannot attest this revision.
            outdated = [r for r in run["profiles"] if r not in {"ml_statistics", "qa", "visualization"}]
            (dest / "evidence.json").write_text(json.dumps(run | {"profiles": outdated}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Incomplete test suite"):
                gate.software(dest, self.rev)
            unrelated=log.replace(b"test_r0",b"test_replacement")
            (dest / "checks.txt").write_bytes(unrelated)
            (dest / "evidence.json").write_text(json.dumps(run | {"log_sha256":gate.sha(unrelated)}))
            with self.assertRaisesRegex(ValueError, "Offline test identities changed"):
                gate.software(dest, self.rev)
            for malformed in (log.split(b"python -B -S -m oxiranyl")[0],log+b"\nRan 1 tests in 0.1s"):
                (dest / "checks.txt").write_bytes(malformed)
                (dest / "evidence.json").write_text(json.dumps(run | {"log_sha256":gate.sha(malformed)}))
                with self.assertRaises(ValueError):
                    gate.software(dest, self.rev)
            extra=["rustc --version","cargo --version","cargo test --offline --locked --release --manifest-path native/Cargo.toml"]
            extended=log+b"\nrustc --version exited 0\nrustc 1.80.0 (mock)\ncargo --version exited 0\ncargo 1.80.0 (mock)\n"+(extra[2]+" exited 0\n").encode()
            (dest / "checks.txt").write_bytes(extended)
            (dest / "evidence.json").write_text(json.dumps(run | {"log_sha256":gate.sha(extended),
                "commands":run["commands"]+[dict(exit=0,command=c) for c in extra]}))
            with self.assertRaisesRegex(ValueError,"toolchain"):
                gate.software(dest,self.rev)
            extended_run = gate.record((dest / "evidence.json").read_bytes())
            (dest / "evidence.json").write_text(json.dumps(extended_run | {"rustc":"rustc 1.80.0 (mock)","cargo":"cargo 1.80.0 (mock)"}))
            with self.assertRaisesRegex(ValueError,"native results"):
                gate.software(dest,self.rev)
            extended+=b"running 1 test\ntest synthetic::ordinary ... ok\n"+(
                b"test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.01s\n")
            (dest / "checks.txt").write_bytes(extended)
            (dest / "evidence.json").write_text(json.dumps(extended_run | {"log_sha256":gate.sha(extended),
                    "rustc":"rustc 1.80.0 (mock)","cargo":"cargo 1.80.0 (mock)"}))
            gate.software(dest,self.rev)
            (dest / "checks.txt").write_bytes(log)
            for wrong in (dict(passed=float(run["passed"])), dict(schema=True), dict(utc="1"), dict(utc="2999-01-01T00:00:00Z"), dict(rustc="stray"),
                          dict(platform=["other"]), dict(dependencies={"test":"fixture"}),
                          dict(outputs=dict(run["outputs"], extra={}))):
                (dest / "evidence.json").write_text(json.dumps(run | wrong))
                with self.assertRaises(ValueError):
                    gate.software(dest,self.rev)
            (dest / "evidence.json").write_bytes(raw)
            data["runs"].append(gate.sha(raw))
        with patch.object(gate, "git", return_value=b"diff"):
            gate.review(self.root, data, "release", self.rev)
            for mixed in (dict(utc="2025-01-01T00:00:00+00:00"),dict(utc="2026-01-01T00:00:00+00:00"),
                          dict(log_sha256=gate.sha((self.root/"controller/checks.txt").read_bytes()))):
                if "log_sha256" in mixed:
                    (dest/"checks.txt").write_bytes((self.root/"controller/checks.txt").read_bytes())
                changed=json.dumps(run | mixed).encode()
                (dest/"evidence.json").write_bytes(changed)
                with self.assertRaisesRegex(ValueError, "rerun"):
                    gate.review(self.root, data | {"runs":[data["runs"][0],gate.sha(changed)]}, "release", self.rev)
            (dest/"checks.txt").write_bytes(log)
            (dest/"evidence.json").write_bytes(raw)
            (dest/"extra").touch()
            with self.assertRaisesRegex(ValueError,"Unexpected software artifacts"):
                gate.software(dest,self.rev)
            (dest/"extra").unlink()
            link=self.root/"shared"
            link.hardlink_to(dest/"pair2/report.md")
            with self.assertRaisesRegex(ValueError,"fixture entry"):
                gate.software(dest,self.rev)
            link.unlink()
            with self.assertRaises(ValueError):
                gate.review(self.root, data | {"diff_sha256":gate.sha(b"old")}, "release", self.rev)
            with self.assertRaises(FileNotFoundError):
                gate.review(self.root, data, "science", self.rev)
            (dest / "pair1/report.json").write_bytes(b"{}")
            with self.assertRaises((ValueError, KeyError)):
                gate.review(self.root, data, "release", self.rev)
            (dest / "checks.txt").write_bytes(b"changed")
            with self.assertRaises(ValueError):
                gate.review(self.root, data, "release", self.rev)
