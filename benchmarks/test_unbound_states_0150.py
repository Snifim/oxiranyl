"""Synthetic protocol controls. Isolated installed interpreter only."""
from unittest.mock import patch
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path("benchmarks").resolve()))
import unbound_states_0150 as audit
from unbound_states_score_0150 import local_support, evaluate, unique_ca, fixed_contacts
import gemmi
import numpy as np


def test_atom(i, **overrides):
    return dict(dict(id=str(i),group_pdb="HETATM",label_comp_id="HOH",label_atom_id="O",
                     label_alt_id="",label_seq_id="",label_asym_id="B",auth_asym_id="A",
                     auth_seq_id=str(i),occupancy="1",type_symbol="O",cartn_x="1",
                     cartn_y="0",cartn_z="0"),**overrides)


def proposal(**overrides):
    return dict(dict(center=[0,0,0],rank=0,side=16,issues=["obstructed"],boxEligible=True,
                     sourceBlocked=True),**overrides)


def alternate(text, atom, labels, amounts):
    line = next(s for s in text.splitlines() if atom in s)
    return text.replace(line,"\n".join(line[:16]+g+line[17:54]+f"{x:6.2f}"+line[60:]
                                      for g,x in zip(labels,amounts,strict=True)))


PEPTIDE = Path("examples/tutorial/08-complete-peptide.pdb").read_text()


class Sensitivity(unittest.TestCase):
    def test_ninth_blocker_and_boundary(self):
        atoms = [test_atom(i) for i in range(8)]
        alt = test_atom(8,group_pdb="ATOM",label_asym_id="A",label_seq_id="2",
                        label_comp_id="ALA",label_atom_id="CB",type_symbol="C",label_alt_id="B",
                        cartn_x="3.249",occupancy="0.4")
        mixed = audit.blockers(atoms+[alt],proposal())
        self.assertEqual((mixed["kind"],len(mixed["blockers"])),("mixed",9))
        self.assertFalse(mixed["waterReview"] or mixed["applicable"])
        alt["cartn_x"] = "3.25"
        water = audit.blockers(atoms+[alt],proposal())
        self.assertTrue(water["waterReview"])
        self.assertFalse(water["applicable"])
        self.assertEqual(len(water["blockers"]),8)

    def test_water_flags(self):
        for a in (test_atom(1,occupancy=".4"),test_atom(1,label_alt_id="B"),
                  test_atom(1,label_comp_id="NA",type_symbol="Na")):
            row = audit.blockers([a],proposal())
            self.assertFalse(row["waterReview"] or row["applicable"])
        with self.assertRaises(ValueError):
            audit.blockers([test_atom(1,occupancy=0)],proposal())
        with self.assertRaises(ValueError):
            audit.blockers([],proposal())
        row = audit.blockers([test_atom(1)],proposal(boxEligible=False,side=34,issues=["water","box"]))
        self.assertFalse(row["waterReview"] or row["applicable"])

    def test_review_queues_are_separate(self):
        clear = audit.blockers([],proposal(issues=[],sourceBlocked=False))
        wet = audit.blockers([test_atom(1)],proposal(rank=1))
        result = evaluate([clear,wet],np.array([[-6,0,0],[6,0,0]]))
        self.assertEqual(result["firstWaterReview"]["rank"],2)
        self.assertEqual(result["firstApplicable"]["rank"],1)
        self.assertTrue(result["firstWaterReview"]["contains"])
        self.assertIsNone(evaluate([wet],np.ones((1,3)))["firstApplicable"])

    def test_missing_local_coverage(self):
        rng = np.random.default_rng(73)
        full = dict(enumerate(rng.normal(size=(100,3))))
        observed = {k:v for k,v in full.items() if k>=8}
        stats = {}
        r,t = audit.ref.fit(full,observed,stats,[100,100])
        self.assertEqual(stats["correspondences"],92)
        with self.assertRaisesRegex(ValueError,"matched contacts"):
            local_support(full,observed,set(range(8)),r,t,stats)
        local_support(full,observed,set(range(15)),r,t,stats)
        with self.assertRaisesRegex(ValueError,"local fit"):
            local_support(full,observed,set(range(15)),r,t+3,stats)
        line = dict(enumerate([[0,0,0],[1,1,1],[2,2,2]]))
        with self.assertRaisesRegex(ValueError,"collinear"):
            local_support(line,line,set(line),r,t,stats)

    def test_exclusive_contacts(self):
        p = [test_atom(i,label_seq_id=str(i)) for i in range(1,5)]
        for a,label in zip(p[2:],"AB"):
            a.update(label_alt_id=label,occupancy=".5")
        ca = dict(enumerate([[1,0,0],[0,1,0],[0,0,1],[1,1,1]],1))
        stats = {}
        contacts = fixed_contacts(p,[[0,0,0]],stats)
        self.assertEqual(stats["uncertainContactOnly"],2)
        with self.assertRaisesRegex(ValueError,"matched contacts"):
            local_support(ca,ca,contacts,np.eye(3),np.zeros(3),stats)
        p[2].update(label_alt_id="",occupancy="1")
        contacts = fixed_contacts(p,[[0,0,0]],stats)
        local_support(ca,ca,contacts,np.eye(3),np.zeros(3),stats)

    def test_fixed_fit_mask(self):
        st = gemmi.read_pdb_string(alternate(PEPTIDE," CA  ALA","AB",[.6,.4]))
        st.setup_entities()
        st.assign_label_seq_id(force=True)
        b = st.make_mmcif_document().sole_block()
        original = b.as_string()
        with patch.object(audit.ref,"mapping",side_effect=lambda view,p,i:view):
            masked = unique_ca(b,{},0)
        self.assertEqual(b.as_string(),original)
        self.assertEqual(sum(a["label_atom_id"]=="MASKED" for a in audit.ref.atoms(masked)),2)
        self.assertEqual(len(audit.ref.atoms(b)),len(audit.ref.atoms(masked)))

    def test_peptide_coupling(self):
        raw = alternate(PEPTIDE," CA  ALA","AB",[.65,.35])
        raw = alternate(raw," CA  HIS","AB",[.35,.65])
        st = gemmi.read_pdb_string(raw)
        groups = audit.linked_groups(audit.sr.proteins(st[0]))
        self.assertEqual(len(groups),1)
        self.assertTrue(groups[0]["tied"])
        states = audit.choices(groups)
        self.assertEqual([set(s.values()) for _,s in states],[{"A"},{"B"}])
        for labels,occ in [("CD",[.6,.4]),("AB",[.6,.3])]:
            bad = alternate(alternate(PEPTIDE," CA  ALA","AB",[.65,.35])," CA  HIS",labels,occ)
            model = gemmi.read_pdb_string(bad)
            self.assertFalse(audit.choices(audit.linked_groups(audit.sr.proteins(model[0]))))

    def test_replay(self):
        raw = alternate(PEPTIDE," CB  ALA","AB",[.6,.4])
        st = gemmi.read_pdb_string(raw)
        st.setup_entities()
        ambiguous = audit.analyze_input(st.make_mmcif_document().as_string(),"A")
        self.assertTrue(all("uncertain peptide" in v["hold"] for v in ambiguous["variants"]))
        st.assign_label_seq_id(force=True)
        text = st.make_mmcif_document().as_string()
        before = audit.sha(text.encode())
        result = audit.analyze_input(text,"A")
        self.assertEqual(len(result["variants"]),2)
        self.assertTrue(all(v["imported"] and "hold" not in v for v in result["variants"]),result)
        self.assertEqual(before,audit.sha(text.encode()))
        self.assertNotEqual(*[v["copySHA256"] for v in result["variants"]])
        states = result["variants"][0]["states"]
        copy = audit.process(dict(protein="cif",coordinates=text,action="study_resolve",
                                  request=1,source=before,states=states,modelIndex=0,tail=""))
        raw,rec = audit.sr.unpack(copy["coordinates"],"cif",0)
        self.assertEqual(raw,text)
        bad = audit.sr.encode(raw,dict(rec,view="wrong"))
        with patch.object(audit,"process",return_value=dict(copy,coordinates=bad)) as worker:
            with self.assertRaisesRegex(ValueError,"Reconstructed geometry"):
                audit.analyze_input(text,"A")
            worker.assert_called_once()
        with self.assertRaises(ValueError):
            audit.sr.read(" "+copy["coordinates"],"cif",0)
        with self.assertRaises(ValueError):
            audit.sr.read(audit.sr.encode(raw,dict(rec,view="wrong")),"cif",0)


if __name__=="__main__":
    unittest.main()
