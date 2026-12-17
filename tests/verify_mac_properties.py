"""Run explicitly on an approved Apple Silicon bundle, with synthetic files only."""
import base64
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import unittest
from zipfile import ZipFile


class MacWorker(unittest.TestCase):
    def run_job(self, action, data, name="Untitled.MOL", index=None):
        result = subprocess.run(
            [resources/"library/python/bin/python3.12", "-I", "-B", "-X", "utf8",
             resources/"properties/worker.py"],
            input=json.dumps(dict(action=action, name=name, index=index,
                                  bytes=base64.b64encode(data).decode())).encode(),
            capture_output=True, timeout=40, check=True)
        return json.loads(result.stdout)

    def test_worksheet_import(self):
        source = Path("examples/synthetic.mol").read_bytes()
        result = self.run_job("scheme", source)
        self.assertEqual(result["sha256"], hashlib.sha256(source).hexdigest())
        self.assertEqual(result["steps"][0]["rows"][0]["formula"], "CH4O")
        self.assertIn("error", self.run_job("scheme", b"invalid input"))

    def worksheet(self, raw, name="example.rsmi"):
        """Exercise only the installed scheme reader with synthetic fixtures."""
        result = self.run_job("scheme", raw, name)
        self.assertNotIn("error", result)
        self.assertEqual(result["sha256"], hashlib.sha256(raw).hexdigest())
        self.assertTrue(result["rdkit"])
        for step in result["steps"]:
            for row in step["rows"]:
                self.assertTrue(row["name"] and row["formula"] and row["smiles"])
                self.assertGreater(row["mw"], 0)
                self.assertIn(b"<svg", base64.b64decode(row["svg"], validate=True))
        return result

    def test_worksheet_complete_with_agent_and_two_products(self):
        # Same structure-only fixture as test_scheme.py, through the Mac process.
        data = self.worksheet(b"CC(=O)O.CCO>CC>CC(=O)OCC.O", "reaction.smi")
        step, = data["steps"]
        self.assertTrue(step["balanced"])
        rows = step["rows"]
        self.assertEqual([r["role"] for r in rows],
                         ["reactant", "reactant", "agent", "product", "product"])
        self.assertEqual([r["equiv"] for r in rows], [1, 1, None, 1, 1])
        self.assertEqual([r["formula"] for r in rows],
                         ["C2H4O2", "C2H6O", "C2H6", "C4H8O2", "H2O"])
        self.assertAlmostEqual(rows[3]["mw"], 88.106, places=3)
        for row in rows:
            for field in ("density", "purity", "stock", "yield", "isolated", "scale"):
                self.assertNotIn(field, row)

    def test_worksheet_matching_sample_formats(self):
        samples = Path("examples/worksheet")
        expected = [("reactant", "C2H4O2"), ("reactant", "C2H6O"),
                    ("product", "C4H8O2"), ("product", "H2O")]
        results = []
        for name in ("complete.rsmi", "complete.cdxml"):
            step, = self.worksheet((samples / name).read_bytes(), name)["steps"]
            self.assertTrue(step["balanced"])
            rows = step["rows"]
            self.assertEqual([(r["role"], r["formula"]) for r in rows], expected)
            self.assertEqual([r["equiv"] for r in rows], [1, 1, 1, 1])
            results.append([(r["smiles"], r["mw"]) for r in rows])
        self.assertEqual(*results)

    def test_worksheet_fractional_balance(self):
        # Elemental accounting only, without assumptions about feasibility.
        step, = self.worksheet(b"CO>>COC.O")["steps"]
        self.assertTrue(step["balanced"])
        self.assertEqual([r["equiv"] for r in step["rows"]], [1, 0.5, 0.5])

    def test_worksheet_ambiguous_or_incomplete_keeps_ratios_unknown(self):
        for raw in (b"CCO.CCO>>CCOCC.O", b"CCO>>CC=O"):
            with self.subTest(raw=raw):
                step, = self.worksheet(raw)["steps"]
                self.assertFalse(step["balanced"])
                self.assertTrue(all(r["equiv"] is None for r in step["rows"]))

    def test_worksheet_rxn_participants_and_counts(self):
        # Identity control. An elemental balance alone cannot establish a transformation.
        mol = Path("examples/synthetic.mol").read_bytes().rstrip() + b"\n"
        raw = b"$RXN\nSynthetic\nOxiranyl\n\n  1  1  1\n" + (b"$MOL\n" + mol) * 3
        step, = self.worksheet(raw, "one.rxn")["steps"]
        self.assertEqual([(r["role"], r["equiv"]) for r in step["rows"]],
                         [("reactant", 1), ("product", 1), ("agent", None)])
        self.assertIn("error", self.run_job("scheme", raw + raw, "two.rxn"))

    def test_worksheet_cdxml_steps_do_not_infer_amounts_from_text(self):
        raw = b"""<CDXML BondLength="14.4"><page id="1">
          <fragment id="2"><n id="3" p="0 0"/><n id="4" p="12 0" Element="8"/>
            <b id="5" B="3" E="4"/></fragment>
          <fragment id="6"><n id="7" p="30 0" Element="8"/><n id="8" p="42 0"/>
            <b id="9" B="7" E="8"/></fragment>
          <t id="13"><s>4 eq</s></t>
          <scheme id="10"><step id="11" ReactionStepReactants="2" ReactionStepProducts="6"
            ReactionStepObjectsAboveArrow="13"/>
            <step id="12" ReactionStepReactants="6" ReactionStepProducts="2"/></scheme>
          </page></CDXML>"""
        data = self.worksheet(raw, "steps.cdxml")
        self.assertEqual(len(data["steps"]), 2)
        self.assertTrue(any("text" in w.lower() for w in data["warnings"]))
        for step in data["steps"]:
            self.assertEqual([(r["role"], r["equiv"]) for r in step["rows"]],
                             [("reactant", 1), ("product", 1)])
        first, second = data["steps"]
        self.assertEqual(first["sourceId"], "11")
        self.assertEqual([r["record"] for r in first["rows"]], ["2", "6"])
        self.assertEqual(first["notes"], [dict(ref="13", side="Above", text="4 eq",
                                              candidates=[dict(value="4", unit="eq")])])
        self.assertEqual(second["notes"], [])
        changed = raw.replace(b"4 eq", b"1.5 mmol; 20 mg; 5-10 mg; 0.4 M; -2 eq")
        note = self.worksheet(changed, "units.cdxml")["steps"][0]["notes"][0]
        self.assertEqual([x["unit"] for x in note["candidates"]], ["mmol", "mg", "M"])
        bad = raw.replace(b'Reactants="2"', b'Reactants="77"')
        self.assertIn("error", self.run_job("scheme", bad, "bad.cdxml"))
        drawing = raw.split(b"<scheme")[0] + b"</page></CDXML>"
        step, = self.worksheet(drawing, "drawing.cdxml")["steps"]
        self.assertEqual([r["role"] for r in step["rows"]], ["unassigned"] * 2)

    def test_worksheet_unassigned_and_invalid_inputs(self):
        pair = Path("examples/pair.sdf").read_bytes()
        step, = self.worksheet(pair, "pair.sdf")["steps"]
        self.assertEqual([(r["role"], r["equiv"]) for r in step["rows"]],
                         [("unassigned", None)] * 2)
        for raw in (b"C>>", b"CC..C", b"[Na+].[Cl-]", b"CC.*"):
            with self.subTest(raw=raw):
                self.assertIn("error", self.run_job("scheme", raw, "bad.rsmi"))

    def test_untitled(self):
        source = Path("examples/synthetic.mol").read_text().replace(
            "Synthetic\n  ChemFlow", "\n  ChemDraw          2D")
        for ending in ("\n", "\r\n", "\r"):
            data = source.replace("\n", ending).encode()
            report = self.run_job("properties", data)
            self.assertNotIn("error", report)
            self.assertEqual(report["sha256"], hashlib.sha256(data).hexdigest())
            self.assertEqual(report["records"][0]["values"]["formula"], "CH4O")
            self.assertAlmostEqual(report["records"][0]["values"]["molar_mass_g_mol"], 32.042)
            self.assertEqual(report["endpoints"]["BBB"], "unassessed")
        bundle = self.run_job("bundle", data)
        with ZipFile(io.BytesIO(base64.b64decode(bundle["zip"]))) as archive:
            self.assertEqual(archive.read("source.mol"), data)

    def test_v3000_mixed_and_source(self):
        v3 = Path("examples/synthetic-v3000.mol").read_bytes()
        source = b"\xef\xbb\xbf"+v3.replace(b"\n", b"\r\n")
        record = self.run_job("preview", source)["records"][0]
        self.assertEqual(record["format"], "V3000")
        self.assertEqual(record["atoms"], ["C", "O"])
        self.assertEqual(record["xyz"][1], [1.4, 0, 0])
        self.assertEqual(record["bonds"][0][:3], [0, 1, 1])
        self.assertEqual(self.run_job("properties", source)["records"][0]["values"]["formula"], "CH4O")
        bundle = self.run_job("bundle", source)
        with ZipFile(io.BytesIO(base64.b64decode(bundle["zip"]))) as archive:
            self.assertEqual(archive.read("source.mol"), source)
            self.assertEqual(json.loads(archive.read("report.json"))["configuration"], "offline-structure/2")
        raw = Path("examples/pair.sdf").read_bytes()+v3+b"$$$$\n"
        report = self.run_job("report", raw, "mixed.sdf")
        self.assertEqual([r["format"] for r in report["records"]], ["V2000", "V2000", "V3000"])
        self.assertEqual(report["records"][0]["fields"][0]["value"], "Demo 1")
        self.assertEqual(len(self.run_job("properties", raw, "mixed.sdf")["records"]), 3)
        self.assertIn("error", self.run_job("preview", raw[:-5], "mixed.sdf"))

    def test_annotations_and_failures(self):
        raw = Path("examples/synthetic-v3000.mol").read_bytes()
        tagged = raw.replace(b"C 0 0 0 0", b"C 0 0 0 0 MASS=13").replace(
            b"O 1.4 0 0 0", b"O 1.4 0 0 0 CHG=-1")
        labels = self.run_job("preview", tagged)["records"][0]["labels"]
        self.assertEqual(labels[0]["isotope"], 13)
        self.assertEqual(labels[1]["charge"], -1)
        double = self.run_job("preview", raw.replace(b"1 1 1 2", b"1 2 1 2"))
        self.assertEqual(double["records"][0]["bonds"][0][2], 2)
        for bad in [raw.replace(b"2 O", b"2 *"), raw.replace(b"COUNTS 2", b"COUNTS 3"),
                    raw.replace(b"M  END", b""), raw.replace(b"1 1 1 2", b"1 1 1 3")]:
            self.assertIn("error", self.run_job("preview", bad))

    def test_mirror_drawings_keep_distinct_stereo(self):
        base = Path("examples/synthetic-v3000.mol").read_text().replace("COUNTS 2 1", "COUNTS 5 4")
        base = base.replace("2 O 1.4 0 0 0", """2 F 1 0 0 0
M  V30 3 Cl 0 1 0 0
M  V30 4 Br -1 0 0 0
M  V30 5 I 0 -1 0 0""")
        base = base.replace("1 1 1 2", """1 1 1 2 CFG={cfg}
M  V30 2 1 1 3
M  V30 3 1 1 4
M  V30 4 1 1 5""")
        raw = "".join(base.format(cfg=k)+"$$$$\n" for k in (1, 3)).encode()
        left, right = [self.run_job("preview", raw, "mirror.sdf", i) for i in range(2)]
        a, b = left["records"]
        self.assertEqual(a["xyz"], b["xyz"])
        self.assertEqual({r["labels"][0]["stereo"] for r in (a, b)},
                         {"CHI_TETRAHEDRAL_CW", "CHI_TETRAHEDRAL_CCW"})
        self.assertNotEqual(left["drawing"], right["drawing"])
        bundle = self.run_job("bundle", raw, "mirror.sdf")
        with ZipFile(io.BytesIO(base64.b64decode(bundle["zip"]))) as archive:
            self.assertEqual(archive.read("source.sdf"), raw)

    def test_expanded_cdxml(self):
        raw = b'''<CDXML BondLength="14.4"><page id="1"><fragment id="2">
            <n id="3" p="0 0"/><n id="4" p="12 0" Element="8"/>
            <b id="5" B="3" E="4"/></fragment></page></CDXML>'''
        self.assertEqual(self.run_job("preview", raw, "draw.cdxml")["records"][0]["atoms"], ["C", "O"])
        self.assertEqual(self.run_job("properties", raw, "draw.cdxml")["records"][0]["values"]["formula"], "CH4O")
        for bad in [raw.replace(b"Element", b'NodeType="Nickname" Element'),
                    b'<!DOCTYPE CDXML [<!ENTITY test "entity">]>'+raw]:
            self.assertIn("error", self.run_job("preview", bad, "draw.cdxml"))

    def test_pair_and_errors(self):
        raw = Path("examples/pair.sdf").read_bytes()
        for action in ("report", "properties"):
            result = self.run_job(action, raw, "pair.sdf")
            self.assertEqual(len(result["records"]), 2)
        self.assertIn("error", self.run_job("properties", b"invalid"))
        self.assertIn("error", self.run_job("unknown", raw))


if __name__ == "__main__":
    resources = Path(sys.argv.pop(1)).resolve()/"Contents/Resources"
    unittest.main()
