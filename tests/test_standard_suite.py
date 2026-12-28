"""Synthetic evidence controls. Discovery must match the expected suite before a review."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import standard_suite as suite


class StandardSuite(unittest.TestCase):
    def test_complete_offline_discovery(self):
        # Loading an already discovered module does not execute its tests again.
        # Optional run modes can legitimately unskip a dependency-backed test.
        def walk(tests):
            for test in tests:
                if isinstance(test, unittest.TestSuite):
                    yield from walk(test)
                else:
                    yield test

        loader = unittest.TestLoader()
        root = Path(__file__).resolve().parent
        discovered = list(walk(loader.discover(str(root))))
        self.assertEqual(loader.errors, [])
        expected, digest = suite.roster()
        self.assertEqual(len(digest), 64)
        passed, skipped = [], []
        for test in discovered:
            optional = (getattr(test, "__unittest_skip__", False) or
                        getattr(getattr(test, test._testMethodName), "__unittest_skip__", False))
            if not sys.flags.no_site:
                optional = expected.get(test.id()) == "optional"
            (skipped if optional else passed).append(test.id())
        suite.match_tests(expected, passed, skipped)

    def test_suite_detects_silent_drops_replacements_and_changed_skips(self):
        expected = dict(first="required", second="required", extra="optional")
        suite.match_tests(expected, ["second", "first"], ["extra"])
        for passed, skipped in [
            (["first"], ["extra"]), (["first", "other"], ["extra"]),
            (["first", "extra"], ["second"]), (["first", "second"], ["extra", "extra"]),
            (["first", "second"], ["first", "extra"]), (["first", "second", "extra"], []),
        ]:
            with self.subTest(passed=passed, skipped=skipped), self.assertRaises(ValueError):
                suite.match_tests(expected, iter(passed), iter(skipped))

    def test_verbose_outcomes_are_identical_in_worker_and_handoff(self):
        rows=["test_alpha (test_x.M.test_alpha) ... ok","test_beta (test_x.M.test_beta) ... skipped 'mock'",
              "Ran 2 tests in 0.001s","OK (skipped=1)"]
        expected={"test_x.M.test_alpha":"required","test_x.M.test_beta":"optional"}
        run=dict(schema=1,commands=[dict(command="python -B -S -m "+c) for c in ("unittest discover -s tests -v","chemflow --help","chemflow inspect examples/pair.sdf --output <run>/pair1")],passed=1,skipped=["test_beta (test_x.M.test_beta)"])
        log="\n".join(rows)
        def report(s, root="build/verify-unit"):
            return suite.recorded("python -B -S -m unittest discover -s tests -v exited 0\n"+s+
                "\npython -B -S -m chemflow --help exited 0\n"+
                f"python -B -S -m chemflow inspect examples/pair.sdf --output {root}/pair1 exited 0",run)
        with patch.object(suite,"roster",return_value=(expected,"mock")):
            self.assertEqual(suite.results(log)[0],report(log)[0])
            with self.assertRaisesRegex(ValueError,"original output"):
                report(log, "")
            for wrong in [log.replace("alpha","other"),log.replace("test_beta","test_alpha"),
                          log.replace("0.001s","?s"),log.replace("beta","alpha").replace("alpha","beta"),
                          log.replace("2 tests","3 tests"),log+"\nFAILED"]:
                for read in (suite.results,report):
                    with self.assertRaises(ValueError):
                        read(wrong)

    def test_incomplete_or_ambiguous_manifest(self):
        with patch.object(suite, "MANIFEST") as f:
            f.is_symlink.return_value = False
            first = b"required test_m.C.test_a\r\n"
            valid = first + b"required test_m.C.test_b\r\n" + b"".join(
                f"optional test_m.C.test_skip{i}\r\n".encode() for i in range(17))
            f.read_bytes.return_value = valid
            self.assertEqual(len(suite.roster()[0]), 19)
            for contents in (b"", valid + first, valid.replace(b"required", b"ignored", 1),
                             valid.replace(b"test_a", b".test_a"), valid.split(b"optional")[0]):
                f.read_bytes.return_value = contents
                with self.assertRaises(ValueError):
                    suite.roster()
