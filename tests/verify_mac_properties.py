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
