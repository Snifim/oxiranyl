"""Opt-in bundled parser and portable archive control. No search or ligand preparation."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

if __name__ == "__main__":
    package = Path(sys.executable).resolve().parents[3]/"properties"
    if not sys.flags.isolated:
        raise RuntimeError("Use the bundled Python -I -B")
    sys.path.insert(0, str(package))
    if "--source" in sys.argv:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    sys.argv = sys.argv[:1]
    from chemflow import custom, mac_study, study_plan as plans, study_record
    sys.path.append(str(Path(__file__).resolve().parent))
    from test_receptor_scope import TUTORIAL, source


class Portable(unittest.TestCase):
    def test_source_chain_rebuild(self):
        original = json.loads((TUTORIAL/"07-repeated-study.json").read_text())
        job = dict(action="study_structure",protein="pdb",coordinates=source())
        preview = mac_study.process(job)
        self.assertEqual([r["chain"] for r in preview["chainPreview"]],["A","P"])
        with self.assertRaisesRegex(ValueError,"multi-chain"):
            mac_study.model_for(dict(job,action="study_review"))
        job.update(action="study_review",receptorSelection=dict(modelSHA256=preview["sha256"],
                   roles={"A":"retain","P":"exclude"}))
        m,lookup = mac_study.model_for(job)
        self.assertEqual(len(lookup),8)
        self.assertEqual(m["rows"],original["model"]["rows"])
        self.assertEqual([r[0] for r in m["rows"]],["A","A"])
        with self.assertRaises(ValueError):
            mac_study.model_for(dict(job,coordinates=source()+"REMARK changed\n"))
        # Transplant the saved tutorial output into a synthetic portable test
        # envelope. Placeholder ligand bytes never reach an engine or preparation.
        p = original["review"]
        files = dict(protein="pdb",coordinates=source(),ligand="synthetic input",prepared="synthetic output",
                     receptor=(TUTORIAL/"02-receptor.pdbqt").read_text(),reference="")
        p.update(protocol=study_record.PROTOCOL,portable=True,modelSHA256=m["sha256"],
                 originalSHA256=m["fileSHA256"],fileSHA256=m["fileSHA256"],
                 receptorSHA256=custom.digest(files["receptor"]),ligandSHA256=custom.digest(files["ligand"]),
                 ligandPDBQTSHA256=custom.digest(files["prepared"]),
                 ligandRoles=dict(charges=[0]*p["heavyAtoms"],rings=[],donorSlots={"3":1}))

        def sealed(model, **edits):
            spec = dict(p,**edits)
            del spec["review"]
            spec.update(modelDigest=plans.digest(model),receptorScopeSHA256=plans.digest(model["receptorScope"]))
            spec["searchSHA256"]=study_record.fingerprint(spec)
            spec["review"]=plans.digest(spec)
            attempts=[dict(a,plan=spec["review"]) for a in original["attempts"]]
            return json.dumps(plans.archive(spec,model,original["batch"],attempts,original["pdbqt"],files))

        with patch.object(custom,"engine",side_effect=AssertionError):
            restored=mac_study.restore(sealed(m))
            self.assertEqual(restored["model"],m)
            with self.assertRaisesRegex(ValueError,"site and box"):
                mac_study.restore(sealed(m,anchor=0))
            modified=deepcopy(m)
            modified["receptorScope"]["chains"][1]["atomsSHA256"]="0"*64
            with self.assertRaisesRegex(ValueError,"selection changed"):
                mac_study.restore(sealed(modified))
            with patch.object(mac_study,"process",return_value=restored["review"]) as submit:
                study_record.review_again(restored)
                self.assertEqual(submit.call_args.args[0]["receptorSelection"],job["receptorSelection"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
