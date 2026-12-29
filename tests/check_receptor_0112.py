"""Opt-in Mac tests. Existing bundled runtime, synthetic protein and ligand only."""
from pathlib import Path
import json
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(Path(sys.executable).resolve().parents[3]/"properties"))
if not sys.flags.isolated:
    raise RuntimeError("Use isolated interpreter")
from chemflow import custom, mac_study, structure_review as review
from chemflow.mac_study import process
import gemmi

TUTORIAL = ROOT/"examples/tutorial"
RAW = (TUTORIAL/"08-complete-peptide.pdb").read_text()
DOCK = "--dock" in sys.argv
if DOCK:
    sys.argv.remove("--dock")


def request(raw, fmt="pdb", index=0):
    return dict(action="study_inspect", request=77, coordinates=raw, source=custom.digest(raw),
                modelIndex=index, protein=fmt)


def alternate():
    line = next(x for x in RAW.splitlines() if " CB  ALA" in x)
    def copy(g, x, occ):
        return line[:16]+g+line[17:30]+f"{x:8.3f}"+line[38:54]+f"{occ:6.2f}"+line[60:]
    return RAW.replace(line,copy("A",2.609,.6)+"\n"+copy("B",2.709,.4))


def resolved(req, state="A"):
    return process(dict(req, action="study_resolve", states={"A:2 ALA":state},tail=""))


def selected(candidate):
    return dict(action="study_prepare_receptor", request=88, protein="pdb", modelIndex=0,
                coordinates=candidate["coordinates"], histidines={"A:3":"HID"},
                receptorSelection=dict(modelSHA256=candidate["model"]["sha256"],roles={"A":"retain"}))


class Receptor(unittest.TestCase):
    def test_raw_noop_and_bad_source(self):
        j = request(RAW)
        self.assertFalse(process(j)["issues"])
        copy = process(dict(j,action="study_resolve",states={},tail=""))
        self.assertEqual(copy["coordinates"],RAW)
        self.assertEqual(copy["model"],process(dict(j,action="study_structure")))
        with self.assertRaises(ValueError):
            process(dict(j,source="wrong"))

    def test_alt_choices_and_explicit_approval(self):
        raw = alternate()
        j = request(raw)
        with self.assertRaises(ValueError):
            process(dict(j,action="study_structure"))
        report = process(j)
        self.assertEqual([o["occupancy"] for o in report["groups"][0]["options"]],[.6,.4])
        a, b = [resolved(j,k) for k in "AB"]
        self.assertNotEqual(a["model"]["sha256"],b["model"]["sha256"])
        self.assertIn("   2.609",process(selected(a))["receptor"])
        self.assertIn("   2.709",process(selected(b))["receptor"])
        self.assertEqual(review.unpack(a["coordinates"],"pdb",0)[0],raw)
        for states in [{},{"A:2 ALA":"AB"},{"A:2 ALA":"B","A:3 HIS":"A"}]:
            with self.assertRaises(ValueError):
                process(dict(j,action="study_resolve",states=states,tail=""))

    def test_lone_or_partial_alternates_stay_unresolved(self):
        for data in ("\n".join(s for s in alternate().splitlines() if " CB BALA" not in s),
                     alternate().replace("  0.40  0.00","  0.35  0.00")):
            j=request(data)
            self.assertFalse(any(x["usable"] for x in process(j)["groups"][0]["options"]))
            with self.assertRaises(ValueError):
                resolved(j)

    def test_multiple_models_and_tamper(self):
        st = gemmi.read_pdb_string(alternate())
        st.add_model(st[0].clone())
        st[1].num = 2
        raw = st.make_mmcif_document().as_string()
        j = request(raw,"cif",1)
        c = resolved(j)
        self.assertEqual(c["model"]["modelCount"],2)
        text = c["coordinates"]
        for marked,index in [(text,0),(text.replace('ALA":"A"','ALA":"B"'),1),
                             (" "+text,1),(text+"\n",1)]:
            with self.assertRaises(ValueError):
                review.read(marked,"cif",index)

    def test_missing_backbone_and_zero_occupancy_are_distinct(self):
        raw = "\n".join(x for x in alternate().splitlines() if " CA  GLY A   1" not in x)
        raw = raw.replace("  0.40  0.00","  0.00  0.00")
        d = process(request(raw))
        self.assertIn("missing backbone CA",d["issues"][0]["detail"])
        self.assertFalse(d["groups"][0]["options"][1]["usable"])
        self.assertNotIn("missing backbone",d["issues"][1]["detail"])
        with self.assertRaises(ValueError):
            resolved(request(raw),"B")

    def test_alternate_collision(self):
        raw = alternate()
        lines = raw.splitlines()
        a = next(x for x in lines if " CB BALA" in x)
        other = next(x for x in lines if " CA  HIS" in x)
        j = request(raw.replace(a,a[:30]+other[30:54]+a[54:]))
        with self.assertRaisesRegex(ValueError,"conflict"):
            resolved(j,"B")

    def test_site_across_chains_and_incomplete_component(self):
        lines = [x for x in RAW.splitlines() if x.startswith("ATOM")]
        protein = [s if int(s[22:26])<=2 else s[:21]+"B"+s[22:] for s in lines]
        def ligand(i):
            return f"HETATM{60+i:5d}  C{i}  TST L  11    {i*.6:8.3f}{1.0:8.3f}{2.0:8.3f}  1.00  0.00           C"
        raw = "\n".join(protein+[ligand(i) for i in range(6)]+["END",""])
        report = process(request(raw))
        self.assertEqual(report["sites"][0]["chains"],["A","B"])
        bad = raw.replace(ligand(1),ligand(1).replace("  1.00 ","  0.30 "))
        self.assertFalse(process(request(bad))["sites"])

    def test_no_blind_repair(self):
        with self.assertRaises(ValueError):
            process(dict(request(RAW),action="study_resolve",tail="A:2 ALA",states={}))

    @unittest.skipUnless(DOCK,"No new synthetic docking requested")
    def test_replay(self):
        case = resolved(request(alternate()))
        j = selected(case)
        prep = process(j)
        j.update(action="study_review",originalSHA256=custom.digest(alternate()),
                 receptor=prep["receptor"],ligand=(TUTORIAL/"03-ligand.mol").read_text(),
                 suffix=".mol",record=0,center=[v/1000 for v in case["model"]["rows"][2][6:9]],
                 site="residue",size=14,anchor=2,portable=True,settings=dict(cpu=1,effort=1,modes=2))
        plan = process(j)
        self.assertEqual(plan["coordinateReview"]["states"],{"A:2 ALA":"A"})
        self.assertEqual(plan["coordinateReview"]["source"],j["originalSHA256"])
        result = process(dict(j,action="study_dock",review=plan["review"],confirmed=True))
        saved = json.dumps(result)
        restored = mac_study.restore(saved)
        self.assertTrue(restored["poses"])
        self.assertEqual(restored["inputs"]["coordinates"],case["coordinates"])
        replay = process(dict(action="study_replay",saved=saved))
        self.assertEqual(replay["review"]["modelDigest"],plan["modelDigest"])
        result["inputs"]["coordinates"] = resolved(request(alternate()),"B")["coordinates"]
        with self.assertRaises(ValueError):
            mac_study.restore(json.dumps(result))


if __name__ == "__main__":
    unittest.main(verbosity=2)
