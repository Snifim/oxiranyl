"""Purely synthetic display checks for the packaged reader. No force fields or searches."""
import hashlib
import json
from pathlib import Path
import unittest

from rdkit import Chem
from chemflow.molecules import preview, read
from chemflow.study_record import ligand_display

FIXTURE = Path("examples/tutorial/Bond-orders.mol")


def signature(mol):
    return ([(a.GetSymbol(), a.GetFormalCharge(), a.GetIsotope(), str(a.GetChiralTag()))
             for a in mol.GetAtoms()],
            [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble(),
              str(b.GetStereo()), str(b.GetBondDir())) for b in mol.GetBonds()],
            mol.GetConformer().GetPositions().tolist())


class Display(unittest.TestCase):
    def test_original_copy_and_decorated_copy(self):
        raw = FIXTURE.read_bytes()
        records, graphs = read(raw, ".mol")
        original = signature(graphs[0])
        info = json.loads(preview(records, graphs, 0))["records"][0]
        self.assertEqual(original, signature(graphs[0]))
        self.assertEqual([list(b) for b in original[1]], info["bonds"])
        self.assertEqual(original[2], info["xyz"])
        self.assertEqual([row[2] for row in info["bonds"]], [1.5]*6+[1, 2, 1, 3])
        self.assertTrue(all(label["aromatic"] for label in info["labels"][:6]))
        self.assertEqual([info["labels"][i]["hybridization"] for i in (0, 6, 9)],
                         ["SP2", "SP2", "SP"])
        self.assertEqual(FIXTURE.read_bytes(), raw)
        print("Display fixture SHA-256", hashlib.sha256(raw).hexdigest())

    def test_mapped_display_and_fail_closed(self):
        # No coordinates, property calculation, conformer or optimization.
        mol = Chem.MolFromSmiles("[13CH3][C@H]([NH3+])/C=C/F")
        source = mol.ToBinary()
        mapping = list(reversed(range(mol.GetNumAtoms())))
        edges = [[mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()]] for b in mol.GetBonds()]
        display = ligand_display(mol, mapping, edges)
        self.assertEqual(display["labels"][mapping[0]]["isotope"], 13)
        self.assertEqual(display["labels"][mapping[2]]["charge"], 1)
        self.assertEqual(display["labels"][mapping[1]]["hybridization"], "SP3")
        self.assertEqual(display["labels"][mapping[1]]["stereo"], str(mol.GetAtomWithIdx(1).GetChiralTag()))
        self.assertTrue(any(edge[3] != "STEREONONE" for edge in display["bonds"]))
        self.assertEqual(edges, [edge[:2] for edge in display["bonds"]])
        with self.assertRaises(ValueError):
            ligand_display(mol, [0]*len(mapping), edges)
        with self.assertRaises(ValueError):
            ligand_display(mol, mapping, edges[::-1])
        self.assertEqual(mol.ToBinary(), source)

    def test_unassigned_when_sanitization_fails(self):
        # An impossible valence must never generate a hybridization label.
        records, graphs = read(FIXTURE.read_bytes().replace(b"  1  7  1", b"  1  7  3"), ".mol")
        before = signature(graphs[0])
        info = json.loads(preview(records, graphs, 0))
        self.assertIn("warning", info)
        self.assertTrue(all("hybridization" not in a for a in info["records"][0]["labels"]))
        self.assertEqual(signature(graphs[0]), before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
