"""Offline invented controls and frozen summary. No PDF reader required."""
from decimal import Decimal as D
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks import perfusion_transfer as t


def pair(name="A", wt="107.500", ko="215.000"):
    return [name, wt, "1.000", ko, "1.000", "2.0", "60", "1.2"]


def recent(name="a", method="S 10–60 s"):
    return [name] + [""] * 9 + [method]


class Math(unittest.TestCase):
    def test_half_flow_and_units(self):
        result = t.log_ps("215.000")
        center = (D(430)*D(2).ln()/D(6000)).log10()
        self.assertLess(result[0], center)
        self.assertLess(center, result[1])
        self.assertTrue(t.overlaps(result, t.printed("−1.304", signed=True)))
        self.assertFalse(t.overlaps(result, t.printed("-1.204", signed=True)))
        self.assertLess(t.log_ps("1.000E-99")[1], D("-102"))
        self.assertLess(t.log_ps("0.000000000001E-99")[1], D("-114"))

    def test_flow_boundary(self):
        for k in ("430", "431", "4E2"):
            self.assertIsNone(t.log_ps(k))
        for bad in ("NaN", "Inf", "-5", "0", "1E-9999"):
            with self.assertRaises(ValueError):
                t.log_ps(bad)
        self.assertIsNone(t.log_ps("255", t.HISTORICAL))
        self.assertIsNotNone(t.log_ps("429.9999"))
        # Equal input resolution is amplified much more near the singularity.
        width = lambda p: p[1] - p[0]
        self.assertGreater(width(t.log_ps("429.990")), 50 * width(t.log_ps("215.000")))

    def test_conditional_counts(self):
        out = t.compare([pair(ko="429.000")], [["A","0.00"]], [recent()])
        arm = out["flowChecks"]["deficient"]
        self.assertEqual(arm["atOrAboveHistorical"], 1)
        self.assertEqual(arm["meanPlusSDAtOrAboveAssumption"], 1)
        self.assertEqual(arm["inversionUnavailable"], 0)
        self.assertEqual(out["clearanceRatio"]["review"], 1)
        self.assertEqual(out["postHocHistorical"]["studyLogPs"]["unassessed"], 1)
        self.assertEqual(out["flowChecks"]["wildType"]["atOrAboveHistorical"], 0)

    def test_same_input_is_not_replication(self):
        a = [pair()]
        b = [["A","-1.304"]]
        out = t.compare(a, b, [recent()])
        for k in ("durationInRange", "studyLogPs", "clearanceRatio"):
            self.assertEqual(out[k]["compatible"], 1)
        self.assertEqual(out["matchedIndependentReplicationsVerified"], 0)
        self.assertEqual(out["trainingAdmissions"] + out["validationAdmissions"], 0)
        t.confirm_forward(a, b, out)
        out["postHocHistorical"]["transitions430to255"] = {}
        with self.assertRaisesRegex(ValueError, "Forward"):
            t.confirm_forward(a, b, out)

    def test_unmatched_and_reordered(self):
        a = [pair(), pair("B")]
        b = [["C", "-1.304"], ["A", "-1.304"]]
        c = [recent(), recent("B","AB 10–60 s")]
        out = t.compare(a, b, c)
        self.assertEqual(t.compare(a[::-1], b[::-1], c[::-1]), out)
        self.assertEqual((out["noDerivedRow"], out["noUptakePair"]), (1, 1))
        self.assertEqual(out["studyLogPs"]["unassessed"], 1)
        self.assertEqual(out["durationInRange"]["unassessed"], 1)
        self.assertFalse(t.duration("S 30 s", 60))
        self.assertIsNone(t.duration("S 1–3 min", 60))
        with self.assertRaises(ValueError):
            t.duration("S 60–10 s", 30)
        with self.assertRaises(ValueError):
            t.compare(a + [pair("a")], b, c)

    def test_enantiomers_are_not_aliases(self):
        a = [pair("p-F-l-phenylalanine")]
        b = [["p-F-Phe(D)", "-1.304"]]
        out = t.compare(a, b, [recent()])
        self.assertEqual(out["studyLogPs"]["unassessed"], 1)
        a.append(pair("p-F-d-phenylalanine"))
        self.assertEqual(t.compare(a, b, [recent()])["studyLogPs"]["compatible"], 1)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            t.compare(a, b + [["p-F-d-phenylalanine", "-1.304"]], [recent()])


class Document(unittest.TestCase):
    def test_preserve_observed_column_and_own_sign(self):
        page = SimpleNamespace()
        cells = [(50, "Mock"), (152, "Mouse"), (192, "mdr1a("), (219, "/"), (227, ")"),
                 (251, "2.10"), (308, "1.03"), (358, "b")]
        words = [dict(text=v, x0=x, top=100) for x, v in cells]
        words += [dict(text="−−", x0=214, top=104.48),
                  dict(text="−", x0=303, top=95.91),  # previous row, nearer the number
                  dict(text="−", x0=303, top=104.48)]
        page.extract_words = lambda: words
        self.assertEqual(t.published_values(page), [["Mock", "-1.03"]])
        words.pop()
        with self.assertRaisesRegex(ValueError, "sign"):
            t.published_values(page)
        words[6]["x0"] = 256
        with self.assertRaisesRegex(ValueError, "column"):
            t.published_values(page)

    def test_rotated_continuation(self):
        cells = [(50, "Mock"), (149, "Mouse"), (186, "mdr1a("), (214, "/"), (221, ")"),
                 (264, "2.10"), (319, "1.03"), (366, "b")]
        words = [dict(text=v[::-1], x0=100, bottom=794-x) for x, v in cells]
        words += [dict(text="−−", x0=104.48, bottom=585),
                  dict(text="−", x0=104.48, bottom=480)]
        page = SimpleNamespace(height=794, extract_words=lambda: words)
        self.assertEqual(t.published_values(page, True), [["Mock", "-1.03"]])
        words[1]["text"] = "taR"
        with self.assertRaisesRegex(ValueError, "genotype"):
            t.published_values(page, True)

    def test_pin_and_denominators(self):
        agg = json.loads((ROOT / "benchmarks/perfusion-transfer.json").read_bytes())
        self.assertEqual(agg["source"]["sha256"], t.DIGEST)
        self.assertEqual(agg["comparator"]["sha256"], t.SOURCES["11650849.xml"][0])
        self.assertEqual((agg["genotypePairs"], agg["noDerivedRow"], agg["noUptakePair"]), (19, 1, 0))
        self.assertEqual(agg["clearanceRatio"], t.counts([True]*19))
        self.assertEqual(agg["studyLogPs"], t.counts([True]*10 + [False]*8))
        alt = agg["postHocHistorical"]
        self.assertEqual(alt["studyLogPs"], t.counts([True]*15 + [None]*3))
        self.assertEqual(alt["transitions430to255"], {
            "compatible/compatible": 9, "compatible/unassessed": 1,
            "review/compatible": 6, "review/unassessed": 2})
        self.assertEqual(agg["durationInRange"], t.counts([True]*3 + [False]))
        self.assertEqual((agg["smithTable2"], agg["sharedCasefoldedNames"]), (78, 4))
        self.assertEqual(agg["matchedIndependentReplicationsVerified"], 0)
        self.assertEqual(agg["trainingAdmissions"] + agg["validationAdmissions"], 0)
        self.assertEqual(agg["primary"], "0.24")
        with self.assertRaisesRegex(ValueError, "changed source"):
            t.checked(ROOT/"benchmarks/perfusion-transfer.json", t.DIGEST)


if __name__ == "__main__":
    unittest.main()
