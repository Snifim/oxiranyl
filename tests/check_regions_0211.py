"""Offline annotation controls using the synthetic tutorial. No docking or data retrieval."""
import sys
from pathlib import Path
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the isolated Mac runtime")
ROOT = Path(__file__).resolve().parents[1]
PROPS = Path(sys.executable).resolve().parents[3] / "properties"
PACKAGED = "--packaged" in sys.argv
if PACKAGED:
    sys.argv.remove("--packaged")
sys.path[:0] = [str(PROPS if PACKAGED else ROOT), str(PROPS)]
from chemflow import mac_study, site_annotations

for module in (mac_study, site_annotations):
    if Path(module.__file__).parent != (PROPS if PACKAGED else ROOT)/"chemflow":
        raise RuntimeError("Unexpected module location")

PDB = (ROOT / "examples/tutorial/01-model.pdb").read_text()
REMARK = """REMARK 800 SITE_IDENTIFIER: AC1
REMARK 800 EVIDENCE_CODE: AUTHOR
REMARK 800 SITE_DESCRIPTION: ATP binding
REMARK 800                   pocket
"""
SITE = "SITE     1 AC1  2 GLY A   1  GLY A   2\n"
CIF = """data_demo
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.label_alt_id
_atom_site.pdbx_PDB_ins_code
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
"""
for i, atom in enumerate(("N", "CA", "C", "O")*2):
    CIF += f"ATOM {i+1} {atom[0]} {atom} GLY L 1 {i//4+1} {i} 0 0 {i//4+41} A . ? 1.0 10.0 1\n"

SITE_CIF = """_struct_site.id P1
_struct_site.details 'active site'
_struct_site.pdbx_evidence_code SOFTWARE
loop_
_struct_site_gen.id
_struct_site_gen.site_id
_struct_site_gen.label_asym_id
_struct_site_gen.label_seq_id
_struct_site_gen.label_comp_id
_struct_site_gen.auth_asym_id
_struct_site_gen.auth_seq_id
_struct_site_gen.auth_comp_id
_struct_site_gen.symmetry
1 P1 L 1 GLY A 41 GLY 1_555
2 P1 L 2 GLY . . . .
"""
SIFTS = """loop_
_pdbx_sifts_xref_db.asym_id
_pdbx_sifts_xref_db.seq_id
_pdbx_sifts_xref_db.entity_id
_pdbx_sifts_xref_db.mon_id
_pdbx_sifts_xref_db.unp_acc
_pdbx_sifts_xref_db.unp_num
_pdbx_sifts_xref_db.unp_res
_pdbx_sifts_xref_db.observed
L 1 1 GLY P12345 11 G 1
L 2 1 GLY P12345 12 G 1
"""


def load(text, fmt="pdb", **kw):
    return mac_study.process(dict(action="study_structure", protein=fmt, coordinates=text, **kw))


class Regions(unittest.TestCase):
    def test_practice_file(self):
        record = load((ROOT/"examples/tutorial/09-named-region.pdb").read_text())
        original = load((ROOT/"examples/tutorial/08-complete-peptide.pdb").read_text())
        self.assertEqual(record["rows"], original["rows"])
        site, = record["fileSites"]
        self.assertIn("Synthetic ATP binding site", site["description"])
        self.assertEqual([(m["chain"],m["name"],m["number"]) for m in site["members"]],
                         [("A","HIS",3),("A","SER",4)])

    def test_originals(self):
        for model in [load(PDB), load(CIF, "cif")]:
            self.assertNotIn("fileSites", model)
            self.assertNotIn("uniProtMap", model)
            self.assertNotIn("siteNotice", model)
        record = load(REMARK + SITE + PDB)
        site, = record["fileSites"]
        self.assertEqual(site["evidence"], "AUTHOR")
        self.assertEqual(site["description"], "ATP binding pocket")
        self.assertEqual([m["number"] for m in site["members"]], [1, 2])
        self.assertEqual(record["rows"], load(PDB)["rows"])

    def test_continuation_and_unsupported(self):
        first = "SITE     1 AC1  5 GLY A   1  HOH A   5  GLY A   1A ASN B   9\n"
        second = "SITE     2 AC1  5 GLY A   2\n"
        record = load(REMARK + first + second + PDB)
        members = record["fileSites"][0]["members"]
        self.assertEqual([m.get("number") for m in members], [1, None, None, None, 2])
        for bad in (first, second+first, SITE+SITE, SITE.replace("  2 GLY", "  3 GLY"),
                    SITE.replace("   2", "   1"), REMARK+SITE, SITE.replace("AC1", "P22")):
            with self.subTest(bad=bad):
                model = load(REMARK + bad + PDB)
                self.assertNotIn("fileSites", model)
                self.assertIn("siteNotice", model)

    def test_scope_keeps_source_identity(self):
        raw = REMARK+SITE+PDB.split("END")[0]+PDB.replace("GLY A", "GLY B")
        scope = dict(modelSHA256=load(raw)["sha256"], roles={"A":"exclude","B":"retain"})
        model = load(raw, receptorSelection=scope)
        self.assertEqual({r[0] for r in model["rows"]}, {"B"})
        self.assertEqual({r["chain"] for r in model["fileSites"][0]["members"]}, {"A"})

    def test_cif_author_and_label(self):
        site, = load(CIF + SITE_CIF, "cif")["fileSites"]
        self.assertEqual(site["evidence"], "SOFTWARE")
        self.assertEqual([m["number"] for m in site["members"]], [41, 42])
        self.assertEqual(site["members"][0]["label"], "L:1")
        for bad in ("L 2 GLY A 41 GLY 1_555", "L 1 GLY B 41 GLY 1_555",
                    "L 1 GLY A 41 GLY 2_555", "L 1 GLY A 41 GLY ?", "L 1 GLY A 41 ALA 1_555",
                    "L . GLY A . GLY 1_555", "A 41 GLY . . . ."):
            site, = load(CIF + SITE_CIF.replace("L 1 GLY A 41 GLY 1_555", bad), "cif")["fileSites"]
            self.assertIn("issue", site["members"][0])
            self.assertEqual(site["members"][1]["number"], 42)

    def test_only_direct_sifts(self):
        def refs(s):
            return load(CIF + s, "cif").get("uniProtMap", [])
        self.assertEqual(refs(SIFTS), [["A",41,"GLY","P12345",11,"G"],["A",42,"GLY","P12345",12,"G"]])
        self.assertEqual(refs(SIFTS.replace("12 G", "11 G")), [])
        self.assertEqual(refs(SIFTS.replace("12 G", "11 K")), [])
        self.assertEqual(refs(SIFTS.replace("G 1\n", "K 1\n")), [])
        self.assertEqual(refs(SIFTS.replace("G 1\n", "G 0\n")), [])
        self.assertEqual(refs(SIFTS+"L 1 1 GLY P12345 15 G 1\n"), refs(SIFTS)[1:])

    def test_incomplete_cif_metadata(self):
        for change in (SITE_CIF.replace("2 P1 L", "2 P2 L").replace("_struct_site.id P1", "_struct_site.id P0"),
                       SITE_CIF.replace("_struct_site.id P1", "_struct_site.id P1\n_struct_site.pdbx_num_residues 3")):
            model = load(CIF + change, "cif")
            self.assertIn("siteNotice", model)
            self.assertNotIn("fileSites", model)


if __name__ == "__main__":
    unittest.main()
