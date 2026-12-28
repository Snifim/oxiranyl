"""Opt-in Workspace exercises using the isolated Mac interpreter and invented inputs."""
import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

if not sys.flags.isolated:
    raise RuntimeError("Use the app interpreter with -I -B.")
props = Path(sys.executable).resolve().parents[3] / "properties"
sys.path.insert(0, str(props))
source = "--source" in sys.argv
if source:
    sys.argv.remove("--source")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from chemflow import lab, mac_study as study, molecules, projects, scheme
from rdkit import Chem
from rdkit.Chem import AllChem

if not source and Path(study.__file__).resolve().parent != props / "chemflow":
    raise RuntimeError("Expected packaged code.")


def generate(smiles):
    return study.conformer(Chem.MolFromSmiles(smiles), recover=True)


class Workspace(unittest.TestCase):
    def test_flexible(self):
        s = "CCCCOC(=O)N[C@@H](CCCO)C(=O)N[C@H](C)COCC"
        mol = Chem.MolFromSmiles(s)
        AllChem.Compute2DCoords(mol)
        original = Chem.MolToMolBlock(mol)
        result = study.conformer(mol, recover=True)
        self.assertEqual(result["checked"], 2)
        self.assertEqual(len(result["xyz"]), mol.GetNumAtoms())
        self.assertGreater(max(abs(p[2]) for p in result["xyz"]), 0.1)
        self.assertEqual(Chem.MolToMolBlock(mol), original)

    def test_long_chain_real_embedding(self):
        # Two failed starts followed by a successful random start on build 69.
        # A different RDKit version may legitimately succeed earlier.
        block = projects.smiles_mol("C" * 42 + "O")
        result = study.process(dict(action="study_conformer", ligand=block, suffix=".mol"))
        self.assertEqual(len(result["xyz"]), 43)
        self.assertGreater(max(abs(p[2]) for p in result["xyz"]), 0.1)
        self.assertEqual(result["checked"], 0)
        print("Long-chain preview seeds", [a["seed"] for a in result["embedding"]])

    def test_tetra_and_double_bond(self):
        for s, code in [("F[C@](Cl)(Br)I","S"), ("F[C@@](Cl)(Br)I","R"),
                        ("F/C=C/F","E"), ("F/C=C\\F","Z")]:
            mol = Chem.MolFromSmiles(s)
            for graph in (mol, Chem.AddHs(mol)):
                with self.subTest(s=s, n=graph.GetNumAtoms()):
                    self.assertEqual(study.conformer(graph, recover=True)["labels"][0][2], code)
        self.assertEqual(len(generate("C")["xyz"]), 1)
        self.assertEqual(len(generate("c1ccccc1")["xyz"]), 6)

    def test_refuse_unknown_and_enhanced(self):
        with patch.object(AllChem, "EmbedMolecule") as attempt:
            for s, text in [("CC(F)O","atom 2"), ("FC=CF","bond 2–3"), ("CO.C","connected")]:
                with self.assertRaisesRegex(ValueError, text):
                    generate(s)
            enhanced = Chem.MolFromSmiles("C[C@H](F)O |&1:1|")
            self.assertTrue(enhanced.GetStereoGroups())
            self.assertIsNone(lab.key_for(enhanced))
            with self.assertRaisesRegex(ValueError, "enhanced"):
                study.conformer(enhanced, recover=True)
            with self.assertRaisesRegex(ValueError, "enhanced"):
                scheme._describe(enhanced, Chem)
            attempt.assert_not_called()

    def test_attempts_and_persistence(self):
        embed = AllChem.EmbedMolecule
        for failures in (1,2):
            calls = []
            def fail_then_embed(m, p):
                self.assertEqual(m.GetNumConformers(), 0)
                calls.append((p.randomSeed, p.useRandomCoords, p.maxIterations))
                return -1 if len(calls) <= failures else embed(m,p)
            with patch.object(AllChem,"EmbedMolecule",fail_then_embed):
                data = dict(generate("CC[C@@H](Cl)F"), identity={"record":0})
            self.assertEqual(calls, [(1700,False,80),(1701,False,160),(1702,True,240)][:failures+1])
            self.assertEqual(len(data["embedding"]), failures+1)
            state = dict(binding=data["identity"])
            def summary(d):
                return projects.result_summary("conformer", d, state)
            baseline = summary(data)
            old = dict(data)
            del old["embedding"]
            self.assertEqual(summary(old), baseline)
            for bad in ([], [[True,0,1]], [[float("nan"),1,2]], [[1,2,3,4]]):
                with self.assertRaises(ValueError):
                    summary(dict(data, xyz=bad))
            dup = data["labels"] * 2
            with self.assertRaises(ValueError):
                summary(dict(data, labels=dup, checked=len(dup)))
            wrong = copy.deepcopy(data)
            wrong["embedding"][0]["seed"] = 23
            with self.assertRaises(ValueError):
                summary(wrong)

    def test_fail_closed(self):
        with patch.object(AllChem,"EmbedMolecule",return_value=-1) as attempt:
            with self.assertRaisesRegex(ValueError,"after 3 attempts"):
                generate("CCC")
            self.assertEqual(attempt.call_count,3)
            attempt.reset_mock()
            with self.assertRaisesRegex(ValueError,"3D embedding failed"):
                study.conformer(Chem.MolFromSmiles("CCC"))
            self.assertEqual(attempt.call_count,1)
        with patch.object(AllChem,"EmbedMolecule",return_value=-1) as attempt, \
                patch.object(study.time,"monotonic",side_effect=[0,0,25,25]):
            with self.assertRaisesRegex(ValueError,"Time limit reached after 1 attempt"):
                generate("CCC")
            self.assertEqual(attempt.call_count,1)

    def test_inverted_coordinates(self):
        embed = AllChem.EmbedMolecule
        def invert(m, p):
            rc = embed(m, p)
            conf = m.GetConformer()
            for i in range(m.GetNumAtoms()):
                x,y,z = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i,(-x,y,z))
            return rc
        with patch.object(AllChem,"EmbedMolecule",side_effect=invert) as attempt:
            with self.assertRaisesRegex(ValueError,"stereochemistry"):
                generate("F[C@](Cl)(Br)I")
            self.assertEqual(attempt.call_count,1)

    def test_supplied_geometry_preserved_on_failure(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](O)F"))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=103), 0)
        before = Chem.MolToMolBlock(mol)
        with patch.object(AllChem,"EmbedMolecule",return_value=-1):
            with self.assertRaisesRegex(ValueError,"after 3 attempts"):
                study.conformer(mol, recover=True)
        self.assertEqual(Chem.MolToMolBlock(mol), before)

    def test_multirecord_and_project(self):
        blocks = [projects.smiles_mol(s) for s in ("CCO","C[C@H](O)F")]
        text = "".join(b.rstrip()+"\n$$$$\n" for b in blocks)
        records, graphs = molecules.read(text.encode(), ".sdf")
        doc = json.loads(molecules.preview(records, graphs, 1, text.encode(), ".sdf"))
        job = dict(action="study_conformer", ligand=text, suffix=".sdf", record=1,
                   identity=doc["identity"], request=7)
        data = study.process(job)
        self.assertEqual(data["identity"]["sourceSHA256"], hashlib.sha256(text.encode()).hexdigest())
        self.assertEqual(data["labels"], doc["expectedStereo"])
        self.assertEqual(data["request"], 7)
        with self.assertRaisesRegex(ValueError,"Structure changed"):
            study.process(dict(job,record=0))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/"synthetic"
            p = {}
            def send(op, **fields):
                result = projects.dispatch(dict(op=op, project=p.get("id"), rev=p.get("rev"), **fields), root)
                p.update(result.get("current",{}))
                return result
            send("create", name="Synthetic")
            key = send("import", filename="pair.sdf", text=text, record=1)["selected"]
            send("conformer", state=key)
            opened = send("open", state=key, id=p["results"][0]["id"])
            self.assertEqual(opened["record"],1)
            self.assertEqual(opened["text"],text)
            self.assertEqual(opened["payload"]["embedding"],data["embedding"])
            self.assertEqual(opened["payload"]["labels"],data["labels"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
