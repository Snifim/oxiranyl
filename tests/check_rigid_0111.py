"""Opt-in Mac checks. Use the bundled interpreter with -I -B from the repository root.
--source tests the local changes with the existing bundled Vina locator.
--dock explicitly enables one short synthetic Vina search. No downloaded inputs.
"""
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TUTORIAL = ROOT / "examples/tutorial"
PDB = (TUTORIAL / "08-complete-peptide.pdb").read_text()
if not sys.flags.isolated:
    raise RuntimeError("Use the isolated Mac interpreter.")
sys.path.insert(0, str(Path(sys.executable).resolve().parents[3] / "properties"))
import chemflow
from chemflow import custom
if "--source" in sys.argv:
    sys.argv.remove("--source")
    chemflow.__path__.insert(0, str(ROOT / "chemflow"))
from chemflow import mac_study as study
DOCK = "--dock" in sys.argv
if DOCK:
    sys.argv.remove("--dock")


def request(pdb=PDB, fmt="pdb", roles=None):
    job = dict(action="study_structure", protein=fmt, coordinates=pdb, modelIndex=0)
    model = study.process(job)
    job.update(action="study_prepare_receptor", request=7, histidines={"A:3": "HID"},
               receptorSelection=dict(modelSHA256=model["sha256"], roles=roles or {"A":"retain"}))
    return job


def atoms(text):
    return {(s[21], int(s[22:26]), s[12:16].strip()):s for s in text.splitlines() if s.startswith("ATOM  ")}


class Preparation(unittest.TestCase):
    def test_histidine_and_frame(self):
        original = atoms(PDB)
        fingerprints = set()
        for state, types, charge in (("HIE", ["NA","N"], 0), ("HID", ["N","NA"], 0), ("HIP", ["N","N"], 1)):
            draft = study.process(dict(request(), histidines={"A:3": state}))
            self.assertEqual((draft["heavy"], draft["polar"]), (30, 9+charge))
            self.assertAlmostEqual(draft["partialChargeSum"], charge, delta=.02)
            text = draft["receptor"]
            self.assertEqual(custom.digest(text), draft["receptorSHA256"])
            self.assertIn("REMARK histidine A:3 "+state, text)
            self.assertEqual(draft["binding"]["file"], custom.digest(PDB))
            if state=="HID":
                self.assertEqual(text,(ROOT / "tests/fixtures/rigid-0111.pdbqt").read_text())
            rows = atoms(text)
            self.assertEqual([rows["A",3,k][77:].strip() for k in ("ND1","NE2")], types)
            for key, line in original.items():
                self.assertEqual(custom.xyz(rows[key]), custom.xyz(line))
            fingerprints.add(draft["receptorSHA256"])
        self.assertEqual(len(fingerprints), 3)
        self.assertIn(study.process(request())["receptorSHA256"], fingerprints)

    def test_standard_templates_and_beta_epimers(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        import numpy as np
        for code in "ARNDCQEGHILKMFPSTWYV":
            with self.subTest(residue=code):
                mol = Chem.AddHs(Chem.MolFromSequence("G"+code+"G"))
                self.assertEqual(AllChem.EmbedMolecule(mol,randomSeed=7),0)
                mol = Chem.RemoveHs(mol)
                if code == "I":
                    # Correct only the invented fixture when the sequence generator
                    # labels the extended branch CG2. Never rename an imported ILE.
                    cd = next(a for a in mol.GetAtoms() if a.GetPDBResidueInfo().GetName().strip()=="CD1")
                    if cd.GetNeighbors()[0].GetPDBResidueInfo().GetName().strip()=="CG2":
                        for atom in mol.GetAtoms():
                            info = atom.GetPDBResidueInfo()
                            if info.GetName().strip() in {"CG1","CG2"}:
                                info.SetName(" CG2" if info.GetName().strip()=="CG1" else " CG1")
                def make():
                    text = "".join(s+"\n" for s in Chem.MolToPDBBlock(mol).splitlines() if s.startswith("ATOM  "))
                    return dict(request(text), histidines={"A:2":"HID"} if code=="H" else {})
                result = study.process(make())
                charge = int(code in "RK") - int(code in "DE")
                self.assertAlmostEqual(result["partialChargeSum"],charge,delta=.02)
                if code not in "IT":
                    continue
                def beta_cip():
                    Chem.AssignStereochemistryFrom3D(mol)
                    return dict(Chem.FindMolChiralCenters(mol, useLegacyImplementation=False))[indices["CB"]]
                indices = {a.GetPDBResidueInfo().GetName().strip():a.GetIdx() for a in mol.GetAtoms()
                           if a.GetPDBResidueInfo().GetResidueNumber()==2}
                self.assertEqual(beta_cip(),"S" if code=="I" else "R")
                # Reflect only the branches across the CA–CB–gamma plane.
                conf = mol.GetConformer()
                pos = conf.GetPositions()
                cb = pos[indices["CB"]]
                normal = np.cross(pos[indices["CA"]]-cb,pos[indices["CG2"]]-cb)
                normal /= np.linalg.norm(normal)
                for name in (("CG1","CD1") if code=="I" else ("OG1",)):
                    point = pos[indices[name]]
                    conf.SetAtomPosition(indices[name], point - 2*normal*np.dot(point-cb,normal))
                self.assertEqual(beta_cip(),"R" if code=="I" else "S")
                with self.assertRaisesRegex(ValueError, "Cβ.*A:2"):
                    study.process(make())

    def test_cif_and_model(self):
        import gemmi
        cif = gemmi.read_pdb_string(PDB).make_mmcif_document().as_string()
        self.assertEqual(study.process(request(cif, "cif"))["heavy"], 30)
        multi = "".join(f"MODEL     {i:4d}\n"+PDB.split("END")[0]+"ENDMDL\n" for i in (1,2))+"END\n"
        job = request(multi)
        with self.assertRaises(ValueError):
            study.process(dict(job, modelIndex=1))

    def test_chain_subset(self):
        lines = [s for s in PDB.splitlines() if s.startswith("ATOM  ")]
        other = [s[:21]+"B"+s[22:30]+f"{float(s[30:38])+30:8.3f}"+s[38:] for s in lines]
        pair = "\n".join(lines+["TER"]+other+["TER","END",""])
        both = request(pair, roles={"A":"retain","B":"retain"})
        self.assertEqual(study.process(dict(both, histidines={"A:3":"HID","B:3":"HIE"}))["heavy"],60)
        only = request(pair, roles={"A":"retain","B":"exclude"})
        self.assertEqual(study.process(only)["chains"], ["A"])
        with self.assertRaises(ValueError):
            study.process(both)

    def test_explicit_decisions(self):
        job = request()
        for patch_data in ({"request":True}, {"histidines":{}}, {"histidines":{"A:3":"HIS"}},
                           {"histidines":{"A:3":"HID","A:2":"HIP"}}, {"receptorSelection":None},
                           {"receptorSelection":dict(job["receptorSelection"],modelSHA256="0"*64)}):
            with self.subTest(fields=list(patch_data)), self.assertRaises(ValueError):
                study.process(dict(job, **patch_data))

    def test_unsupported_inputs(self):
        lines = PDB.splitlines()
        h = lines[0][:12]+" H  "+lines[0][16:76]+" H"
        for name, text in [
            ("missing OXT", PDB.replace(lines[29]+"\n","")),
            ("incomplete side chain", PDB.replace(next(s for s in lines if " CB  ALA " in s)+"\n","")),
            ("hydrogen", PDB.replace("TER",h+"\nTER")),
            ("alt", PDB.replace(" CA  ALA"," CA AALA")),
            ("charge", PDB.replace(lines[0],lines[0]+"1+")),
            ("partial", PDB.replace("1.00","0.50",1)),
            ("gap", PDB.replace("GLY A   5","GLY A   6")),
            ("linked", "CONECT    1    2\n"+PDB),
            ("unknown", PDB.replace("ALA","ZZZ")),
            ("mirror", "\n".join(s[:30]+f"{-float(s[30:38]):8.3f}"+s[38:] if s.startswith("ATOM") else s for s in lines)),
        ]:
            with self.subTest(case=name), self.assertRaises(ValueError):
                study.process(request(text))

    def test_excluded_components(self):
        def with_hetero(name, element, x):
            row = f"HETATM   31 {element:>4} {name:>3} B   1    {x:8.3f}   2.631   0.561  1.00  0.00          {element:>2}"
            return request(PDB.replace("END",row+"\nEND"))
        for name, el, x, reason in [("LIG","C",6.5,"link"), ("ZN","ZN",40.,"Metal"), ("X5C","C",40.,"X5C")]:
            with self.subTest(component=name), self.assertRaisesRegex(ValueError,reason):
                study.process(with_hetero(name,el,x))
        water = study.process(with_hetero("HOH","O",20.))
        self.assertEqual(water["heavy"],30)
        self.assertNotIn("HOH",water["receptor"])

    def test_corrupt_writer(self):
        from meeko import PDBQTWriterLegacy
        write = PDBQTWriterLegacy.write_from_polymer
        def altered(polymer):
            text, flex = write(polymer)
            return text[:70]+"   nan"+text[76:], flex
        def changed_parent(polymer):
            text, flex = write(polymer)
            return text.replace(" HD1 HIS"," HE2 HIS"), flex
        for damage in (altered,changed_parent):
            with self.subTest(corrupt=damage.__name__), patch.object(
                    PDBQTWriterLegacy,"write_from_polymer",side_effect=damage), self.assertRaises(ValueError):
                study.process(request())


@unittest.skipUnless(DOCK, "requires separate permission and --dock")
class Docking(unittest.TestCase):
    def test_roundtrip(self):
        job = request()
        model = study.process(dict(job,action="study_structure"))
        d = study.process(job)
        job.update(action="study_review", receptor=d["receptor"], record=0,
                   ligand=(TUTORIAL/"03-ligand.mol").read_text(), suffix=".mol",
                   center=[v/1000 for v in model["rows"][2][6:9]], size=14, site="residue", anchor=2,
                   portable=True, settings=dict(effort=1,cpu=1,modes=2))
        plan = study.process(job)
        self.assertEqual(plan["receptorSHA256"], d["receptorSHA256"])
        self.assertNotEqual(plan["ligandPDBQTSHA256"], d["receptorSHA256"])
        with self.assertRaises(ValueError):
            study.process(dict(job,action="study_dock",review=plan["review"],confirmed=False))
        data = study.process(dict(job,action="study_dock",review=plan["review"],confirmed=True))
        raw = json.dumps(data)
        restored = study.restore(raw)
        self.assertTrue(restored["poses"])
        self.assertEqual(restored["inputs"]["receptor"], d["receptor"])
        replay = study.process(dict(action="study_replay",saved=raw))["review"]
        self.assertEqual(replay["searchSHA256"], plan["searchSHA256"])
        with self.assertRaises(ValueError):
            study.restore(raw.replace("histidine A:3 HID","histidine A:3 HIP"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
