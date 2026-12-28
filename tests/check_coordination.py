"""Synthetic coordination checks. Never touches the live board or a real chat."""
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from agents import coordinate as c


def task(n=1, role="science", **changes):
    return dict(dict(job_id=f"job-{n}", build="workflow-1", work=f"work-{n}", assignment=role,
                     profile=dict(science="evidence", graphics="ux", main="qa")[role],
                     priority="high", question=f"Check software message {n}", read_paths=["notice"],
                     acceptance_criteria=["Separate statuses"], deliverable="Finding",
                     dependencies=[], stop_conditions=["No writes"]), **changes)


class Board(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.notice = self.root / "notice"
        self.notice.write_text("mock status")
        profiles = self.root / ".codex/agents"
        profiles.mkdir(parents=True)
        for name in ("evidence", "ux", "qa"):
            (profiles / (name + ".toml")).write_text(name)
        self.head = "a" * 40
        self.enterContext(patch.object(c, "git", side_effect=lambda *args: self.head))
        self.tabs = {"science": "s", "graphics": "g"}
        self.seq = 0
        self.write("init", self.tabs)

    def write(self, op, data):
        result = c.board(self.root, "m", op, self.seq, data)
        self.seq = result["generation"]
        return result["jobs"]

    def read(self, *ids):
        result = c.board(self.root, "m", "status", data=ids)
        self.assertEqual(result["generation"], self.seq)
        return result["jobs"]

    def begin(self):
        self.write("plan", task())
        job = self.write("reserve", {"ids": ["job-1"]})["job-1"]
        return dict(job_id="job-1", attempt=job["attempt"], destination="s", turn="turn-1")

    def message(self):
        start = self.begin()
        self.write("start", start)
        report = dict(job_id="job-1", attempt=start.pop("attempt"), revision=self.head,
                      assignment="science", executor="evidence", severity="high",
                      finding="Missing independent review", evidence="notice",
                      action="Keep the hold", acceptance="Separate labels", uncertainty="Synthetic")
        return dict(start, report=report)

    def test_restart_and_lifecycle(self):
        message = self.message()
        self.write("report", message)
        with self.assertRaises(ValueError):
            self.write("report", message)
        self.write("decide", dict(job_id="job-1", decision="accept", reason="Source checked"))
        self.write("finish", dict(job_id="job-1", outcome="Recorded only"))
        self.assertFalse(self.read())
        closed = self.read("job-1")["job-1"]
        self.assertEqual([step[1] for step in closed["history"]],
                         ["Pending", "Assigned", "In progress", "Findings ready", "Integrated", "Completed"])
        self.assertEqual(closed["report"], message["report"])
        with self.assertRaises(ValueError):
            self.write("decide", dict(job_id="job-1", decision="accept", reason="Replay"))
        self.write("rebind", {"science": None, "graphics": "new"})
        with self.assertRaisesRegex(ValueError, "Unbound"):
            self.write("plan", task(2))
        self.write("plan", task(2, transport="native"))

    def test_lost_acknowledgement_and_native_fallback(self):
        start = self.begin()
        self.assertEqual(self.read("job-1")["job-1"]["state"], "Assigned")
        with self.assertRaisesRegex(ValueError, "Reconcile"):
            self.write("reserve", {"ids": ["job-1"]})
        with self.assertRaises(ValueError):
            self.write("rebind", self.tabs)
        with self.assertRaises(ValueError):
            self.write("block", dict(job_id="job-1", stopped=False, reason="Unknown"))
        self.write("block", dict(job_id="job-1", stopped=True, reason="Confirmed no delivery"))
        with self.assertRaises(ValueError):
            self.write("start", start)
        self.write("plan", task(job_id="replacement", transport="native"))
        job = self.write("reserve", {"ids": ["replacement"]})["replacement"]
        self.assertNotEqual(start["attempt"], job["attempt"])
        self.write("start", dict(job_id="replacement", attempt=job["attempt"],
                                 destination="adviser", turn="native-1"))

    def test_disjoint_waves_and_total_limit(self):
        for item in [task(), task(2, "graphics"), task(3, "main", transport="native"), task(4)]:
            self.write("plan", item)
        ids = list(self.read())
        with self.assertRaisesRegex(ValueError, "three"):
            self.write("reserve", {"ids": ids})
        with self.assertRaisesRegex(ValueError, "destination"):
            self.write("reserve", {"ids": ["job-1", "job-4"]})
        self.assertTrue(all(r[1] == "Pending" for r in self.read().values()))
        self.write("reserve", {"ids": ["job-1", "job-2", "job-3"]})
        with self.assertRaisesRegex(ValueError, "Reconcile"):
            self.write("reserve", {"ids": ["job-4"]})

    def test_deduplication_and_dependencies(self):
        self.write("plan", task())
        for spec in (task(2, job_id="job-1"), task(2, "graphics", work="work-1"),
                     task(2, question="check   SOFTWARE MESSAGE 1", transport="native")):
            with self.assertRaises(ValueError):
                self.write("plan", spec)
        self.write("plan", task(2, dependencies=["job-1"]))
        with self.assertRaisesRegex(ValueError, "Dependency"):
            self.write("reserve", {"ids": ["job-2"]})

    def test_transitive_prerequisite_changes_after_dispatch(self):
        original = self.root / ".codex/agents/evidence.toml"
        message = self.message()
        self.write("report", message)
        self.write("decide", dict(job_id="job-1", decision="accept", reason="checked"))
        self.write("finish", dict(job_id="job-1", outcome="done"))
        for n, role, dest, profile in ((2, "graphics", "g", "ux"), (3, "main", "adviser", "qa")):
            key = f"job-{n}"
            self.write("plan", task(n, role, dependencies=[f"job-{n-1}"]))
            route = dict(job_id=key, destination=dest, turn=f"turn-{n}")
            def reject_drift(op, data):
                before = self.read(key)
                original.write_text("changed only the first prerequisite")
                try:
                    with self.assertRaisesRegex(ValueError, "Changed input"):
                        self.write(op, data)
                finally:
                    original.write_text("evidence")
                self.assertEqual(self.read(key), before)
            reject_drift("reserve", {"ids": [key]})
            job = self.write("reserve", {"ids": [key]})[key]
            reject_drift("start", dict(route, attempt=job["attempt"]))
            self.write("start", dict(route, attempt=job["attempt"]))
            response = dict(message["report"], job_id=key, assignment=role,
                            executor=profile, attempt=job["attempt"])
            reject_drift("report", dict(route, report=response))
            self.write("report", dict(route, report=response))
            decision = dict(job_id=key, decision="accept", reason="checked")
            reject_drift("decide", decision)
            self.write("decide", decision)
            self.write("finish", dict(job_id=key, outcome="done"))

    def test_serialized_competing_writers(self):
        def attempt(i):
            try:
                c.board(self.root, "m", "plan", self.seq, task(i))
                return "ok"
            except ValueError as exc:
                return str(exc)
        with ThreadPoolExecutor(2) as pool:
            self.assertCountEqual(pool.map(attempt, [1, 2]), ["ok", "Stale generation"])
        self.seq += 1
        self.assertEqual(len(self.read()), 1)

    def test_wrong_destination_and_forbidden_write(self):
        data = self.message()
        for change in (dict(destination="g"), dict(turn="other")):
            with self.assertRaises(ValueError):
                self.write("report", dict(data, **change))
        for payload in (dict(attempt="old"), dict(revision="old"), dict(executor="reviewer"),
                        dict(assignment="graphics"), dict(write_paths=["notice"]), dict(verdict="PASS")):
            with self.assertRaises(ValueError):
                self.write("report", dict(data, report=dict(data["report"], **payload)))
        self.assertEqual(self.notice.read_text(), "mock status")
        self.assertEqual(self.read()["job-1"][1], "In progress")

    def test_main_only_and_no_privilege_changes(self):
        for actor in ("s", "g", "other"):
            with self.assertRaisesRegex(ValueError, "Main only"):
                c.board(self.root, actor, "plan", self.seq, task())
        for item in (task(profile="reviewer"), task(profile="lead"), task(allowed_actions=["write"]),
                     task(classification="private"), task(read_paths=["../notice"])):
            with self.assertRaises(ValueError):
                self.write("plan", item)
        with self.assertRaisesRegex(ValueError, "Duplicate JSON"):
            c.decode('{"job_id":"a","job_id":"b"}')
        with self.assertRaisesRegex(ValueError, "Duplicate binding"):
            self.write("rebind", {"science": "s", "graphics": "s"})
        self.assertFalse(self.read())

    def test_revision_change_and_input_drift(self):
        message = self.message()
        self.head = "b" * 40
        with self.assertRaisesRegex(ValueError, "Stale revision"):
            self.write("report", message)
        self.head = message["report"]["revision"]
        self.write("report", message)
        self.notice.write_text("changed after response")
        with self.assertRaisesRegex(ValueError, "Changed input"):
            self.write("decide", dict(job_id="job-1", decision="accept", reason="stale"))

    def test_cli_uses_host_thread_identity(self):
        self.enterContext(patch.object(c, "ROOT", self.root))
        self.enterContext(patch("sys.stdin", StringIO(c.encode(task()))))
        with patch.dict(c.os.environ, {"CODEX_THREAD_ID": "s"}):
            with self.assertRaisesRegex(ValueError, "Main only"):
                c.main(["plan", str(self.seq)])
        with patch.dict(c.os.environ, {"CODEX_THREAD_ID": ""}):
            with self.assertRaisesRegex(ValueError, "No Codex thread"):
                c.main(["status"])
        self.assertFalse(self.read())

    def test_missing_board_never_recreated(self):
        path = self.root / "build/coordination/board.sqlite3"
        path.rename(path.with_suffix(".saved"))
        with self.assertRaisesRegex(ValueError, "Board missing"):
            self.read()
        with self.assertRaises(FileExistsError):
            c.board(self.root, "m", "init", 0, self.tabs)
        self.assertFalse(path.exists())

    def test_linked_paths_fail_closed(self):
        (self.root / "linked").symlink_to(self.notice)
        with self.assertRaisesRegex(ValueError, "Linked"):
            self.write("plan", task(read_paths=["linked"]))
        (self.root / "build/coordination/board.sqlite3-journal").symlink_to(self.notice)
        with self.assertRaisesRegex(ValueError, "Linked"):
            self.read()
        self.assertEqual(self.notice.read_text(), "mock status")


if __name__ == "__main__":
    unittest.main()
