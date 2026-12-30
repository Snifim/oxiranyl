"""Invented records only. No models, molecular preparation or simulation engines."""
import json
from pathlib import Path
import unittest

from chemflow.contracts import BBB_PARTS, bbb_extras, require_diagnostics, validate_bbb_components


class Workspace(unittest.TestCase):
    def test_shared_section_compatibility(self):
        for row in json.loads(Path(__file__).with_name("components_0200.json").read_text()):
            with self.subTest(row=row):
                if row.pop("ok"):
                    validate_bbb_components(row)
                else:
                    with self.assertRaises(ValueError):
                        validate_bbb_components(row)

    def test_selection_never_calls_unrequested_models(self):
        def forbidden():
            self.fail("Unexpected optional calculation")

        providers = dict.fromkeys(BBB_PARTS, forbidden)
        original = dict(status="Exploratory", schema="oxiranyl-bbb/5", score=0.54, label="Uncertain")
        plain = bbb_extras(original.copy(), [], providers)
        validate_bbb_components(plain)
        self.assertEqual(plain["components"], dict.fromkeys(BBB_PARTS, "Not requested"))
        denied = bbb_extras(dict(status="Withheld", schema=original["schema"]), list(BBB_PARTS), providers)
        validate_bbb_components(denied)
        denied["score"] = 0
        with self.assertRaises(ValueError):
            validate_bbb_components(denied)
        for invalid in (None, "candidate", ["invalid"], ["research", "research"]):
            with self.assertRaises(ValueError):
                bbb_extras(original.copy(), invalid, providers)

        def missing():
            raise OSError("Missing optional resource")

        providers["neighbors"] = missing
        unavailable = bbb_extras(original.copy(), ["neighbors"], providers)
        validate_bbb_components(unavailable)
        self.assertEqual(unavailable.pop("components")["neighbors"], "Unavailable")
        self.assertEqual(unavailable, original)
        providers["research"] = lambda: dict(score=0.99)
        with self.assertRaises(ValueError):
            bbb_extras(original.copy(), ["research"], providers)

    def test_transport_support_is_endpoint_specific(self):
        outputs = {k: dict(similarity=0.01, floor=0.1, supported=False)
                   for k in ("pgp", "bcrp", "kpuu", "logBB", "pampa")}
        panel = dict(schema="oxiranyl-bbb-panel/1", status="Exploratory", outputs=outputs)
        result = bbb_extras(dict(status="Exploratory", schema="oxiranyl-bbb/5"),
                            ["transport"], {"transport": lambda: dict(transport=panel)})
        validate_bbb_components(result)
        outputs["pampa"]["value"] = 0
        with self.assertRaises(ValueError):
            validate_bbb_components(result)
        outputs["pampa"].update(similarity=0.1, supported=True)
        validate_bbb_components(result)
        del outputs["pgp"]
        with self.assertRaises(ValueError):
            validate_bbb_components(result)

    def test_diagnostics_before_production_and_resume(self):
        rows = [dict(leg=i, phase=phase, step=start+point, kelvin=290, density=1.0,
                     volume=7, potential=-10, bar=-1)
                for i in (0, 1) for phase, start in (("NVT", 0), ("NPT", 27))
                for point in (3, 6, 9, 11, 14, 17, 19, 22, 25, 27)]
        for step in range(58):
            require_diagnostics(rows[:20]+[r for r in rows[20:] if r["step"] <= step], 1, 27, step)
        for bad in (rows[:-1], rows[:35]+rows[39:], rows[:-1]+[rows[-2]],
                    rows[1:], rows[:20]+rows[:20], rows[::-1]):
            with self.assertRaises(ValueError):
                require_diagnostics(bad, 1, 27, 54)
        for key, value in (("volume", 0), ("density", float("nan")), ("step", 53), ("leg", True)):
            with self.assertRaises(ValueError):
                require_diagnostics(rows[:-1]+[dict(rows[-1], **{key: value})], 1, 27, 55)

    def test_report_permissions(self):
        from chemflow.project_report import usage
        for case in json.loads(Path(__file__).with_name("usage_0200.json").read_text()):
            with self.subTest(case=case):
                runs = [dict(seed=seed, temperature=350 if i and case.get("secondTemperature") else 298,
                             status="Recorded", flagsAvailable=True, flags=case.get("flags", []),
                             late=case.get("late", 5)) for i, seed in enumerate(case["seeds"])]
                saved = dict(runs=runs, complete=case.get("complete", len(runs)),
                             historical=case.get("historical", False), imported=case.get("imported", False))
                self.assertEqual(usage(saved, case.get("parentImported", False)),
                                 dict(view=True, resume=False, compare=case["reason"] is None,
                                      reason=case["reason"]))
