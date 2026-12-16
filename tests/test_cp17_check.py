"""Offline consistency checks. No docking or PyMOL session is started."""
import hashlib
import json
from pathlib import Path
import unittest

from benchmarks.cp17_check import arithmetic, inventory, ordered, TOL, WEB


class SavedCP17(unittest.TestCase):
    def test_invalid_correspondences(self):
        ref = {i: [i, 0, 1] for i in range(44)}
        names = list(ref)
        for invalid in (names[:-1], names + [44], [0] * 44, names[:-1] + [45]):
            with self.assertRaises(ValueError):
                ordered(ref, invalid)
        with self.assertRaises(ValueError):
            arithmetic(list(ref.values()), list(ref.values())[:-1])
        self.assertEqual(arithmetic(list(ref.values()), [[i+3, 0, 1] for i in ref]), 3.)

    def test_report_belongs_to_current_parent_and_reference(self):
        report = json.loads((Path(__file__).resolve().parents[1] / "benchmarks/cp17-pymol.json").read_bytes())
        for name in ("tv-results.json", "tv20s.json"):
            data = (WEB/name).read_bytes().replace(b"\r\n", b"\n")
            self.assertEqual(hashlib.sha256(data).hexdigest(), report["inputs"][name])
        tv = json.loads((WEB/"tv20s.json").read_bytes())
        saved = json.loads((WEB/"tv-results.json").read_bytes())
        parent = saved["variants"]["parent"]
        site, = [s for s in tv["sites"] if s["component"] == report["component"]]
        self.assertEqual(site["chain"], report["author"])
        self.assertEqual(tv["sha256"], report["inputs"]["8p0t.cif.gz"])
        self.assertEqual(tv["sha256"], saved["sha256"])
        ref = dict(zip(tv["names"], site["xyz"], strict=True))
        names = saved["scaffold"]
        direct = ordered(ref, names)
        flipped = ordered(ref, names[:-5] + names[-5:][::-1])
        self.assertEqual(len(report["controls"]), 3)
        self.assertEqual(report["atoms"], 44)
        self.assertFalse(report["independentSearch"])
        self.assertFalse(report["fitted"])
        self.assertAlmostEqual(report["shiftControl"], 3., delta=TOL)
        for row, run in zip(report["controls"], parent["runs"], strict=True):
            self.assertEqual((row["seed"], row["saved"]), (run["seed"], run["rmsd"]))
            self.assertEqual(row["savedClashes"], run["clashes"])
            value = min(arithmetic(run["xyz"][:44], other) for other in (direct, flipped))
            self.assertAlmostEqual(row["pymol"], value, delta=TOL)
            self.assertAlmostEqual(row["saved"], value, delta=TOL)
            self.assertEqual(row["passes"], value <= 2 and run["clashes"] == 0)
            self.assertFalse(row["passes"])
        counts = inventory(parent["atoms"], tv["atoms"])
        self.assertEqual(report["covalent"], counts)
        self.assertEqual(counts["difference"], {"C": 1, "O": -1, "N": 0})
        self.assertEqual(counts["status"], "identity conflict")
        self.assertFalse(counts["searchExecuted"])

    def test_equal_counts_never_authorize_a_search(self):
        check = inventory(["C"], ["C"]*5 + ["N", "O", "O"])
        self.assertEqual(check["status"], "requires independent review")
        self.assertFalse(check["searchExecuted"])
