"""Opt-in synthetic pose controls. No docking, external data or simulation."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the app interpreter with -I -B.")
sys.path.insert(0, str(Path(sys.executable).resolve().parents[3] / "properties"))
if "--source" in sys.argv:
    sys.argv.remove("--source")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rdkit import Chem
from chemflow import atom_preview, custom, mac_study, study_record


def synthetic(text="OCC", carbon=False):
    atoms = [["C" if carbon else "OA",[2.08,1.24,0.]],["C",[0.,0.,0.]],["C",[1.5,0.,0.]]]
    raw = "MODEL 1\nREMARK INDEX MAP 1 2 2 3 3 1\n"
    for i,(symbol,p) in enumerate(atoms,1):
        raw += (f"ATOM  {i:5d}  {symbol[0]}{i} ".ljust(30)
                + "".join(f"{x:8.3f}" for x in p) + f"  1.00  0.00  0.000 {symbol}\n")
    raw += "ENDMDL\n"
    return dict(ligand=text, suffix=".smi", smiles="CCC" if carbon else "CCO",
                record=0, action="study_pose_edit", atom=0, element="F", pose=0,
                atoms=atoms, bonds=[[1,2],[2,0]], pdbqt=raw, archiveSHA256="a"*64,
                ligandSHA256=custom.digest(text), outputSHA256=custom.digest(raw),
                topology=dict(graphToPose=[1,2,0], indexMap=[[1,2],[2,3],[3,1]],
                              atoms=[[i,f"{a[0][0]}{i}",a[0]] for i,a in enumerate(atoms,1)]))


class PoseEdits(unittest.TestCase):
    def test_noncanonical_source_and_scrambled_pose(self):
        for text, index in [("OCC",0),("CCO",2),("C(O)C",1)]:
            job = synthetic(text)
            job["sourceMap"] = study_record.source_mapping(mac_study.graph(job),
                                                           Chem.MolFromSmiles("CCO"), [1,2,0])
            result = atom_preview.pose_preview(job)
            self.assertEqual((result["before"],result["smiles"]),("O","CCF"))
            self.assertEqual((result["sourceAtom"],result["preparedAtom"],result["atom"]),(index,2,0))
            self.assertEqual(result["frames"][0]["xyz"],[a[1] for a in job["atoms"]])
            self.assertEqual(result["binding"], {k:job[k] for k in
                ("atom","element","pose","archiveSHA256","ligandSHA256","outputSHA256","suffix","record")})
            self.assertEqual(custom.digest(result["block"]),result["blockSHA256"])
            self.assertEqual(Chem.MolToSmiles(Chem.MolFromMolBlock(result["block"])),"CCF")

    def test_symmetric_source_site_is_not_assigned(self):
        result = atom_preview.pose_preview(synthetic("CCC", True))
        self.assertIsNone(result["sourceAtom"])
        self.assertEqual(result["smiles"],"CCF")

    def test_matching_second_record_and_second_model(self):
        job = synthetic()
        sdf = "".join(Chem.MolToMolBlock(Chem.MolFromSmiles(s))+"$$$$\n" for s in ["CO","OCC"])
        raw = job["pdbqt"] + job["pdbqt"].replace("MODEL 1","MODEL 2").replace("2.080","2.081")
        job.update(ligand=sdf,ligandSHA256=custom.digest(sdf),suffix=".sdf",record=1,
                   pose=1,pdbqt=raw,outputSHA256=custom.digest(raw))
        job["atoms"][0][1][0]=2.081
        result = atom_preview.pose_preview(job)
        self.assertEqual(result["binding"]["record"],1)
        self.assertEqual(result["frames"][0]["xyz"][0][0],2.081)
        for key in ("record","pose"):
            with self.assertRaises(ValueError):
                atom_preview.pose_preview({**job,key:0})

    def test_wrong_or_incomplete_maps_and_unresolved_stereo(self):
        job = synthetic()
        for changes in [dict(record=1),dict(pose=-1),dict(pose=1),dict(atom=True),
                        dict(ligand="CCO"), dict(outputSHA256="a"*64),dict(smiles="CCC"),
                        dict(sourceMap={"unique":False}),dict(bonds=[[0,1],[1,2]]),
                        dict(atom=2,element="F"),dict(element="O")]:
            with self.subTest(fields=list(changes)), self.assertRaises(ValueError):
                atom_preview.pose_preview({**job,**changes})
        bad=deepcopy(job)
        bad["topology"]["graphToPose"]=[0,1,2]
        with self.assertRaises(ValueError):
            atom_preview.pose_preview(bad)
        for raw in (job["pdbqt"].replace("2 3 3 1","2 2 3 1"),job["pdbqt"].split("ENDMDL")[0]):
            with self.assertRaises(ValueError):
                atom_preview.pose_preview(dict(job,pdbqt=raw,outputSHA256=custom.digest(raw)))
        with self.assertRaisesRegex(ValueError,"stereo"):
            atom_preview.pose_preview(synthetic("CC(O)F"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
