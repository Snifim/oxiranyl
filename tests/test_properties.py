"""Synthetic checks only. Run the optional tests in the approved RDKit environment."""
import hashlib
from http.client import HTTPConnection
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from threading import Thread
import unittest
from unittest.mock import patch

from chemflow.gui import create_server
from chemflow.intake import inspect, records_from_bytes
from chemflow.properties import properties_json


class OptionalDependency(unittest.TestCase):
    def test_no_rdkit(self):
        path = Path("examples/synthetic.mol")
        with patch.dict(sys.modules, {"rdkit": None}):
            with self.assertRaisesRegex(ValueError, "RDKit unavailable"):
                properties_json(path, *inspect(path))


@unittest.skipUnless(find_spec("rdkit"), "requires separate RDKit environment")
class Properties(unittest.TestCase):
    def test_synthetic_values_and_provenance(self):
        for name in ("synthetic.mol", "pair.sdf"):
            path = Path("examples") / name
            data = json.loads(properties_json(path, *inspect(path)))
            self.assertEqual(data["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(data["endpoints"]["BBB"], "unassessed")
            self.assertEqual(len(data["records"]), 1 if name.endswith(".mol") else 2)
            for index, row in enumerate(data["records"]):
                self.assertEqual((row["id"], row["first_line"]), (index+1, 1+12*index))
                self.assertEqual(row["values"], {
                    "formula": "CH4O", "molar_mass_g_mol": 32.042, "clogp": -0.3915,
                    "tpsa_A2": 20.23, "hbd": 1, "hba": 1, "rotatable_bonds": 0,
                    "formal_charge": 0,
                })

    def test_explicit_h_and_sulfur(self):
        path = Path("chemflow/web/Aster-01.mol")
        report = json.loads(properties_json(path, *inspect(path)))
        values = report["records"][0]["values"]
        self.assertEqual(values["formula"], "C16H18N2O5S")
        self.assertEqual(values["rotatable_bonds"], 6)
        self.assertAlmostEqual(values["tpsa_A2"], 104.73)
        self.assertEqual(report["conventions"]["tpsa_A2"], "N/O only")

    def test_bad_record_does_not_shift_results(self):
        from rdkit import rdBase

        mol = Path("examples/synthetic.mol").read_text()
        disconnected = mol.replace("  2  1", "  2  0", 1).splitlines()
        del disconnected[6]
        invalid = mol.replace(" O  ", " F  ").replace("  1  2  1", "  1  2  3")
        raw = ("\ufeff" + "$$$$\n".join(["\n".join(disconnected)+"\n", invalid, mol, ""])).encode()
        # Expected valence diagnostics otherwise split unittest's verbose result line.
        with rdBase.BlockLogs():
            report = json.loads(properties_json(Path("test.sdf"), raw, records_from_bytes(raw, ".sdf")))
        first, second, third = report["records"]
        self.assertIn("Multiple components", first["reason"])
        self.assertEqual(second["status"], "rejected")
        self.assertNotIn("values", second)
        self.assertEqual((third["id"], third["values"]["formula"]), (3, "CH4O"))

    def test_cli_and_gui_agree_and_protect_output(self):
        source = Path("examples/pair.sdf")
        with create_server() as server, tempfile.TemporaryDirectory() as tmp:
            thread = Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                conn = HTTPConnection(server.authority, timeout=10)
                conn.request("POST", "/properties.json", source.read_bytes(),
                             {"Origin": "http://" + server.authority, "X-Filename": source.name})
                response = conn.getresponse()
                self.assertEqual(response.status, 200)
                gui = response.read()
                conn.close()
            finally:
                server.shutdown()
                thread.join()
            target = Path(tmp) / "out"
            # This can be a signed app interpreter. Never write bytecode to its resources.
            cmd = [sys.executable, "-B", "-m", "oxiranyl", "properties", source, "--output", target]
            self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 1)
            self.assertEqual(gui, (target / "properties.json").read_bytes())
