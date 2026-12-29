"""Opt-in strict importer checks. Run with the isolated Mac Python, no scientific jobs."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = Path(sys.executable).resolve().parents[3]/"properties"
if not sys.flags.isolated:
    raise RuntimeError("Use isolated interpreter")
sys.path[:0] = [str(ROOT),str(BUNDLE)]
from chemflow import custom
import gemmi

if Path(custom.__file__).resolve() != ROOT/"chemflow/custom.py":
    raise RuntimeError("Wrong importer")
RAW = (ROOT/"examples/tutorial/08-complete-peptide.pdb").read_text()
CA = next(line for line in RAW.splitlines() if " CA  ALA A   2" in line)
O = next(line for line in RAW.splitlines() if " O   ALA A   2" in line)


def copy(alt, occupancy):
    return CA[:16]+alt+CA[17:54]+f"{occupancy:6.2f}"+CA[60:]


def load(text, fmt="pdb"):
    return custom.coordinates(dict(action="study_structure", protein=fmt, modelIndex=0, coordinates=text))


class Diagnostics(unittest.TestCase):
    def test_two_alternate_positions(self):
        raw = RAW.replace(CA,copy("A",.6)+"\n"+copy("B",.4))
        for text,fmt in [(raw,"pdb"),(gemmi.read_pdb_string(raw).make_mmcif_document().as_string(),"cif")]:
            with self.subTest(fmt=fmt), self.assertRaisesRegex(ValueError,"A:2 ALA · alternate positions A/B") as cm:
                load(text,fmt)
            self.assertNotIn("missing",str(cm.exception))

    def test_missing_and_mixed(self):
        raw = RAW.replace(O+"\n","")
        with self.assertRaisesRegex(ValueError,"A:2 ALA · missing backbone O"):
            load(raw)
        raw = raw.replace(CA,"\n".join([copy("A",.6),copy("B",.4),copy("B",0)]))
        with self.assertRaises(ValueError) as cm:
            load(raw)
        for issue in ("A:2 ALA","missing backbone O","alternate positions A/B",
                      "duplicate CA B","invalid occupancy CA B (0)"):
            self.assertIn(issue,str(cm.exception))

    def test_unlabeled_duplicate(self):
        with self.assertRaisesRegex(ValueError,"duplicate CA"):
            load(RAW.replace(CA,CA+"\n"+CA))

    def test_occupancy(self):
        with self.assertRaisesRegex(ValueError,"invalid occupancy CA"):
            load(RAW.replace(CA,copy(" ",0)))
        valid, lookup = load(RAW)
        partial_raw = RAW.replace(CA,copy(" ",.5))
        partial, partial_lookup = load(partial_raw)
        self.assertEqual(partial["partialOccupancy"],[["A",2,"ALA","CA",.5]])
        self.assertEqual(valid["rows"],partial["rows"])
        self.assertEqual(lookup,partial_lookup)
        for raw, model in [(RAW,valid),(partial_raw,partial)]:
            self.assertEqual(model["sha256"],sha256(raw.encode()).hexdigest())
            self.assertEqual(model["fileSHA256"],model["sha256"])
        self.assertEqual(valid["partialOccupancy"],[])


def panel():
    """Verify diagnostic-only changes against locally retained, hashed public inputs."""
    frozen = json.loads((ROOT/"benchmarks/unbound-predictions-0150.json").read_bytes())
    rows = []
    for r in frozen["rows"]:
        buf = (ROOT/"build/apopairs/raw"/("apo-"+r["apo"]+".cif")).read_bytes()
        if sha256(buf).hexdigest()!=r["file"]:
            raise ValueError("input drift")
        try:
            model, lookup = load(buf.decode(),"cif")
        except ValueError as exc:
            msg = str(exc)
            expected = "alternate positions" if r.get("failure","").startswith("Expected") else "invalid occupancy"
            if "failure" not in r or expected not in msg or "missing backbone" in msg:
                raise AssertionError((r["apo"],msg)) from exc
            rows.append([r["apo"],msg])
        else:
            data = json.dumps([model,sorted(lookup.items())],sort_keys=True,allow_nan=False)
            if model["sha256"]!=r["model"]:
                raise AssertionError(r["apo"])
            rows.append([r["apo"],sha256(data.encode()).hexdigest()])
    print(json.dumps(rows,indent=2,ensure_ascii=False))


if __name__=="__main__":
    if sys.argv[1:]==["--panel"]:
        panel()
    else:
        unittest.main()
