"""Check the shared planning context offline without pinning the work queue."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "docs" / "ROADMAP.md"
LINK = re.compile(r"\]\(([^)\s]+)\)")


class RoadmapTests(unittest.TestCase):
    def test_planning_entry_points(self):
        for name in ("AGENTS.md", "README.md", "agents/README.md", "agents/MAP.md",
                     "agents/HANDOFF.md", "agents/COORDINATION.md", "docs/build-cycle.md"):
            with self.subTest(name=name):
                source = ROOT / name
                targets = LINK.findall(source.read_text(encoding="utf-8"))
                self.assertIn(PLAN, [(source.parent / link.split("#")[0]).resolve()
                                     for link in targets if link.endswith(("ROADMAP.md", "ROADMAP.md#resume-here"))])

    def test_resume_and_checklist(self):
        text = PLAN.read_text(encoding="utf-8")
        resume = text.split("\n## Resume here\n", 1)[1].split("\n## ", 1)[0]
        items = re.findall(r"^- \[[ xX]\] (P\d+)\b", text, re.MULTILINE)
        self.assertTrue(items)
        self.assertEqual(len(items), len(set(items)), "ambiguous checklist IDs")
        self.assertFalse(set(re.findall(r"\bP\d+\b", text)) - set(items),
                         "reference to a missing checklist item")
        for field in ("Current work", "Next action"):
            self.assertRegex(resume, rf"(?m)^\| {field} \| [^|\s][^|\n]*\|$")

    def test_local_references(self):
        text = PLAN.read_text(encoding="utf-8")
        headings = re.findall(r"^#+ (.+)$", text, re.MULTILINE)
        anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
        for link in LINK.findall(text):
            if link.startswith("https://"):
                continue
            with self.subTest(link=link):
                path, _, anchor = link.partition("#")
                if path:
                    target = (PLAN.parent / path).resolve()
                    self.assertTrue(target.is_relative_to(ROOT) and target.is_file())
                else:
                    self.assertIn(anchor, anchors)
