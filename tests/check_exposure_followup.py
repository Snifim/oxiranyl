"""Synthetic and frozen aggregate checks. No article files or chemistry runtime required."""
from collections import Counter
from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks import exposure_followup as audit


def row(i, *, doc="doc", species="rat"):
    r = dict(document=doc, source="1", compound=f"id{i}", record=str(i), species=species,
             strain="control", total_activity=str(i * 2), unbound_activity=str(i * 2 + 1),
             structured_agreement="unknown", method_screen=audit.POINT)
    for role in ("total", "unbound"):
        for field, value in zip(("dose_mg_kg", "route", "minutes", "time_type"), ("10", "po", "120", "point")):
            r[role + "_" + field] = value
    return r


def group(r, label="sample", structure="a", k="o"):
    total = dict(value="0.7", structure=structure, groupingParent="parent", activity=r["total_activity"])
    unbound = dict(value="0.5", activity=r["unbound_activity"])
    return k, label, "note", r, (total, unbound)


class Followup(unittest.TestCase):
    def test_partition_and_reuse(self):
        earlier = {"papers": {"previous": {"document": "old", "groups": 19}}}
        rows = [row(i) for i in range(47)]
        for r in rows[:19]:
            r.update(document="old", structured_agreement="matching point fields")
        for r in rows[31:]:
            r["method_screen"] = "missingTime"
        self.assertEqual(audit.partition(rows[::-1], earlier), rows[19:31][::-1] + rows[31:][::-1])
        for change in (dict(document="old"), dict(method_screen=audit.POINT),
                       dict(total_activity=rows[0]["unbound_activity"]), rows[-2]):
            with self.assertRaises(ValueError):
                audit.partition(rows[:-1] + [dict(rows[-1], **change)], earlier)

    def test_alias_collisions(self):
        for k, (full, label) in audit.ALIASES.items():
            self.assertEqual(audit.source_label(k, full), label)
            with self.assertRaises(ValueError):
                audit.source_label(k, full + ", another")
        for label in ("7,A", "7;B", " 7", ""):
            with self.assertRaises(ValueError):
                audit.source_label("o", label)
        with self.assertRaises(ValueError):
            audit.check_links([group(row(1)), group(row(2))])

    def test_identity_and_context(self):
        a = group(row(1), k="k")
        b = group(row(1, species="mouse"), k="k")
        c = group(dict(row(2, doc="paper2"), compound="id1"), k="r")
        d = group(row(3, doc="paper2"), label="isomer", k="r")
        audit.check_links([a, b, c, d])
        with self.assertRaises(ValueError):
            audit.check_links([a, group(c[3], k="r", structure="changed")])
        self.assertNotEqual(audit.key(a[3]), audit.key(b[3]))
        self.assertEqual(audit.source_label("r", "(S)-mock"), "(S)-mock")

    def test_split_arms_and_wrong_time(self):
        split = dict(row(2), unbound_route="iv", unbound_dose_mg_kg="1")
        audit.check_links([group(split, k="p")])
        for bad, k in ((split, "o"), (row(2), "p"), (dict(row(1), unbound_minutes="60"), "h"),
                       (dict(row(1), total_time_type="window", unbound_time_type="window"), "h")):
            with self.assertRaises(ValueError):
                audit.check_links([group(bad, k=k)])

    def test_ranges_never_become_points(self):
        cells = ["0.1", "1", "0.20", "0.8"]
        self.assertEqual(audit.check_numbers("t", cells, ["0.1", "0.2"]),
                         ("rangeOnly", {}, ["lower", "lower"]))
        self.assertEqual(audit.range_status(cells, ["1", "0.5"]), ["upper", "inside"])
        self.assertEqual(audit.range_status(cells, ["1.1", "0.9"]), ["outside", "outside"])
        for bad in (cells[::-1], ["2", "2"] + cells[2:], cells[:-1]):
            with self.assertRaises(ValueError):
                audit.range_status(bad, ["0.1", "0.2"])

    def test_missing_and_different_arm(self):
        self.assertEqual(audit.check_numbers("f", None, ["0.1", "0.2"]), ("unverified", {}, []))
        with self.assertRaises(ValueError):
            audit.check_numbers("f", ["0.1", "0.2"], ["0.1", "0.2"])
        self.assertEqual(audit.check_numbers("p", ["0.100", "0.2"], ["0.1", "0.2"]),
                         ("exact", {}, []))
        vals = ["0.70", "0.50", "0.12", "0.11", "100", "50"]
        tests = audit.check_numbers("h", vals, vals[:2])[1]
        self.assertTrue(tests["matrixUnresolvedConcentrations"])
        self.assertFalse(tests["matrixUnresolvedJoint"])
        self.assertNotIn("ratBinding", tests)

    def test_occupancy_correction_uses_its_own_inputs(self):
        cells = ["0.80", "0.25", "100", "80", "200", "100", "50.0", "75.0"]
        tests = audit.check_numbers("m", cells, cells[:2])[1]
        self.assertEqual(tests, {"exposureTotal": True, "occupancyDerived": True})
        cells[3] = "25"
        self.assertEqual(audit.check_numbers("m", cells, cells[:2])[1],
                         {"exposureTotal": False, "occupancyDerived": True})
        cells[6] = "100"
        with self.assertRaises(ValueError):
            audit.check_numbers("m", cells, cells[:2])

    def test_graph_mismatch_visible_even_with_equal_numbers(self):
        mock = ["sample", "different"] + [""] * 6 + ["0.7", "0.5"]
        result = audit.evaluate(group(row(1)), {}, {"o": {"sample": mock}}, str)
        self.assertEqual((result["numeric"], result["structure"], result["disposition"]),
                         ("exact", "different", "withhold"))
        aggregate = audit.summary([result])
        self.assertNotIn("context", aggregate)
        self.assertNotIn("label", aggregate)
        self.assertNotIn("parent", aggregate)

    def test_no_partial_output(self):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / "result"
            write = Path.write_text

            def fail_second(path, *args, **kwargs):
                if path.name == "review-local.json":
                    raise OSError("interrupted")
                return write(path, *args, **kwargs)

            for mock in (patch.object(Path, "write_text", fail_second),
                         patch.object(Path, "rename", side_effect=OSError("rename failed"))):
                with mock, self.assertRaises(OSError):
                    audit.publish(target, {}, [])
                self.assertEqual(list(Path(directory).iterdir()), [])
            target.mkdir()
            with self.assertRaises(ValueError):
                audit.publish(target, {}, [])

    def test_public_accounting(self):
        root = audit.ROOT
        audit.pinned(root / "docs/roadmap-exposure-followup.md", audit.PLAN)
        m = json.loads(audit.pinned(root / "benchmarks/exposure-followup-sources.json", audit.MANIFEST))
        earlier = json.loads(audit.pinned(root / "benchmarks/exposure-papers-0103.json", audit.FIRST))
        report = json.loads((root / "benchmarks/exposure-followup-0103.json").read_bytes())
        self.assertEqual(len(m["files"]), 42)
        self.assertEqual(set(m["indexedArticleText"]), {"m", "t"})
        for name in ("plan", "manifest", "review"):
            self.assertEqual(report[name], getattr(audit, name.upper()))
        for name in ("ledger", "queue"):
            self.assertEqual(report[name], earlier[name])
        self.assertEqual(report["initial"], audit.FIRST)
        self.assertEqual(report["trainingAdmissions"], 0)
        self.assertFalse(report["independentValidation"])
        self.assertEqual(set(report["publications"]), set(audit.PAPERS))
        overall = report["aggregate"]
        self.assertEqual(overall["numeric"], {"exact": 12, "rangeOnly": 1, "unverified": 15})
        self.assertEqual(overall["disposition"], {"withhold": 28})
        self.assertEqual(overall["structure"], {"match": 18, "unchecked": 10})
        self.assertEqual(overall["rangePositions"], {"lower": 2})
        self.assertEqual(report["paperRStereo"], {"sameWithoutStereo": True, "distinctIsomeric": True})
        for name, n in (("recordCount", 27), ("moleculeCount", 26), ("groupingParentCount", 25),
                        ("multiSpeciesRecords", 1), ("multiPaperMolecules", 1), ("multiMoleculeParents", 1)):
            self.assertEqual(overall[name], n)
        combined = Counter(overall["numeric"]) + Counter(earlier["aggregate"]["pair"])
        self.assertEqual(report["entireQueueNumeric"], combined)
        self.assertEqual(sum(combined.values()), 47)
        for k, pub in report["publications"].items():
            self.assertEqual(pub["groups"], audit.PAPERS[k][0])
            for key in ("doi", "pubmed", "document"):
                self.assertEqual(pub[key], m["papers"][k][key])
        strata = [report["matchingDescriptions"], report["otherDescriptions"]]
        self.assertEqual([(s["groups"], s["numeric"]["exact"]) for s in strata], [(12, 4), (16, 8)])
        for parts in (strata, report["publications"].values()):
            for name in ("numeric", "disposition", "structure", "issue", "method", "rangePositions"):
                self.assertEqual(sum((Counter(s[name]) for s in parts), Counter()), overall[name])
            for test, counts in overall["arithmetic"].items():
                self.assertEqual(sum((Counter(s["arithmetic"].get(test, {})) for s in parts),
                                     Counter()), counts)


if __name__ == "__main__":
    unittest.main()
