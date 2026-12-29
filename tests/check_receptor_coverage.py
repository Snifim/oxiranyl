"""Check published denominators only. This command does not access coordinates or invoke chemistry."""
from collections import Counter
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import unittest

BASE = Path(__file__).resolve().parents[1] / "benchmarks"
PANEL = json.loads((BASE/"receptor-panel-0111.json").read_bytes())
RAW = (BASE/"receptor-coverage-0111.json").read_bytes()
ROWS = json.loads(RAW)


class Coverage(unittest.TestCase):
    def check_rows(self, rows):
        self.assertEqual(len(rows), 12)
        self.assertEqual(set(rows), set(PANEL["panel"]))
        self.assertEqual(Counter(v["stage"] for v in rows.values()),
                         Counter({"import":7,"preparation":4,"proposal":1}))
        self.assertEqual(sum(v["copies"] for v in rows.values()),16)
        positions = successes = 0
        for entry, row in rows.items():
            self.assertFalse(row["connections"]["targetPartner"])
            if row["stage"]=="import":
                self.assertIsNone(row["geometry"])
                self.assertIsNone(row["sites"])
                self.assertIsNone(row["prepared"])
                self.assertIs(row["combined"],False)
                continue
            self.assertIs(row["geometry"],True)
            self.assertEqual(len(row["sites"]), row["copies"])
            for site in row["sites"]:
                self.assertIs(site["passGeometry"],True)
                self.assertLessEqual(site["centroidError"],.001)
                self.assertGreaterEqual(site["minPadding"],5.999)
                self.assertLessEqual(site["size"],32.)
                self.assertGreaterEqual(site["nearby"],1)
                positions+=1
            self.assertEqual(row["prepared"] is not None,row["stage"]=="proposal")
            self.assertIs(row["combined"],entry=="1FKJ")
            successes+=int(row["combined"])
        self.assertEqual((positions,successes),(7,1))
        for entry, after in (("1IEP",[17,17]), ("1YET",[13])):
            row=rows[entry]
            self.assertEqual(row["stage"],"preparation")
            self.assertIn("OXT absent on last observed ATOM residue",row["flags"])
            self.assertEqual([s["after"] for s in row["exploratory"]["sequenceOutsideATOM"]],after)

    def test_digest_and_counts(self):
        self.assertEqual(hashlib.sha256(RAW).hexdigest(),
                         "44d14819361df8a5925f5bd61a06c77aabc367f5da764e38032e0ff4e5353314")
        self.check_rows(ROWS)

    def test_missing_cases_are_not_successes_or_site_failures(self):
        for mutate in (lambda rows: rows.pop("1X70"),
                       lambda rows: rows["1RBP"].update(geometry=False),
                       lambda rows: rows["1YET"].update(combined=True),
                       lambda rows: rows["1IEP"]["sites"][0].update(minPadding=4.9),
                       lambda rows: rows["1IEP"]["exploratory"]["sequenceOutsideATOM"][0].update(after=0)):
            changed=deepcopy(ROWS)
            mutate(changed)
            with self.assertRaises(AssertionError):
                self.check_rows(changed)


if __name__=="__main__":
    unittest.main()
