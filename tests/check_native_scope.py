"""Exercise the hosted Mac trigger in a disposable Git repository."""
import os
from pathlib import Path
import tempfile
import unittest

from native_scope import git, needs_mac


class Scope(unittest.TestCase):
    def setUp(self):
        repo = tempfile.TemporaryDirectory()
        self.addCleanup(repo.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(repo.name)
        git("init", "-q", "-b", "main")
        Path("native/src").mkdir(parents=True)
        Path("native/src/main.rs").write_text('include_bytes!(\n    "../../examples/input.bin");')
        self.base = self.commit()
        git("update-ref", "refs/remotes/origin/main", self.base)
        self.push = dict(before=self.base, ref="refs/heads/work", deleted=False,
                         repository={"default_branch": "main"})

    def commit(self):
        git("add", "-A")
        git("-c", "user.name=Test", "-c", "user.email=test@example.invalid",
            "-c", "commit.gpgSign=false", "-c", "core.hooksPath=/dev/null",
            "commit", "-qm", "fixture")
        return git("rev-parse", "HEAD").decode().strip()

    def test_metadata_and_build_requests(self):
        for name in ("docs/ROADMAP.md", "benchmarks/site-p32/apo-inventory.csv", "notes\nnative/x"):
            Path(name).parent.mkdir(parents=True, exist_ok=True)
            Path(name).touch()
        self.commit()
        self.assertFalse(needs_mac("push", self.push))
        self.assertFalse(needs_mac("push", dict(self.push, before="0"*40)))
        self.assertFalse(needs_mac("pull_request", {"pull_request": {"base": {"sha": self.base}}}))
        build = dict(self.push, head_commit={"message": "Bundle [mac-build]"})
        self.assertTrue(needs_mac("push", build))
        self.assertFalse(needs_mac("push", dict(build, deleted=True)))
        self.assertFalse(needs_mac("push", dict(self.push, ref="refs/tags/notes")))

    def test_whole_push_and_pr_base(self):
        Path("native/src/another.rs").touch()
        middle = self.commit()
        for i in range(305):
            Path(f"file-{i}").touch()
        self.commit()
        self.assertTrue(needs_mac("push", self.push))
        self.assertTrue(needs_mac("push", dict(self.push, before="0"*40)))
        self.assertTrue(needs_mac("pull_request", {"pull_request": {"base": {"sha": self.base}}}))
        self.assertFalse(needs_mac("pull_request", {"pull_request": {"base": {"sha": middle}}}))

    def test_removal_and_external_inputs(self):
        Path("native/src/main.rs").rename("moved")
        self.commit()
        self.assertTrue(needs_mac("push", self.push))
        Path("moved").rename("native/src/main.rs")
        for name in ("examples/input.bin", "chemflow/web/research.js"):
            path = Path(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
            after = self.commit()
            self.assertTrue(needs_mac("push", self.push))
            path.unlink()
            self.commit()
            self.assertTrue(needs_mac("push", dict(self.push, before=after)))

    def test_invalid_base_blocks_instead_of_skipping(self):
        with self.assertRaises(ValueError):
            needs_mac("push", dict(self.push, before=""))


if __name__ == "__main__":
    unittest.main()
