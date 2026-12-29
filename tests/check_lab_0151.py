"""Opt-in Mac controls. Read only the frozen panel when --panel is specified."""
from hashlib import sha256
from pathlib import Path
import json
import math
import sys
import unittest

if not sys.flags.isolated:
    raise RuntimeError("Use the isolated Mac runtime")
ROOT = Path(__file__).resolve().parents[1]
PROPS = Path(sys.executable).resolve().parents[3]/"properties"
PACKAGED = "--packaged" in sys.argv
PANEL = "--panel" in sys.argv
for arg in ("--packaged", "--panel"):
    if arg in sys.argv:
        sys.argv.remove(arg)
sys.path[:0] = [str(PROPS if PACKAGED else ROOT), str(PROPS), str(ROOT/"tests")]
from chemflow import pocket_search as ps, structure_review as sr, site_inspection as si, mac_study
from check_lab_0150 import shell
from chemflow.mac_study import process
for module in (ps, sr, si, mac_study):
    if Path(module.__file__).parent != (PROPS if PACKAGED else ROOT)/"chemflow":
        raise RuntimeError("Unexpected module location")


def choices(groups, index):
    if any(not g["options"] for g in groups):
        return None
    return {k: g["options"][min(index, len(g["options"])-1)] for g in groups for k in g["members"]}


def job_for(raw, fmt="pdb"):
    return dict(protein=fmt, coordinates=raw, modelIndex=0, source=sr.digest(raw), request=17)


def check_seal(test, result):
    body = {k: v for k, v in result.items() if k not in ("request", "inspectionSHA256")}
    test.assertEqual(result["inspectionSHA256"], si.seal(body))
    for p, d in zip(result["candidates"], result["inspection"], strict=True):
        test.assertEqual((d["rank"], d["identity"]), (p["rank"], p["identity"]))
        test.assertEqual(d["count"] > 0, p["sourceBlocked"])
        for a in d["atoms"]:
            test.assertAlmostEqual(math.dist(p["center"], list(map(float, a["position"]))),
                                   float(a["distance"]), places=9)


@unittest.skipUnless(PANEL, "requires locally approved public panel")
class Panel(unittest.TestCase):
    def test_locked_public_copies(self):
        def rows(name):
            return json.loads((ROOT/f"benchmarks/unbound-{name}-0150.json").read_bytes())["rows"]
        frozen = rows("states")
        self.assertEqual(len({r["apo"] for r in frozen}), 12)
        for fixed, prior, original in zip(frozen, rows("predictions"), rows("results"), strict=True):
            code = fixed["apo"]
            with self.subTest(apo=code):
                self.assertEqual([prior["apo"], original["apo"]], [code]*2)
                for key in ("apo", "holo", "ccd"):
                    blob = (ROOT/"build/apopairs/raw"/f"{key}-{original[key]}.cif").read_bytes()
                    self.assertEqual(sha256(blob).hexdigest(), original[key+"SHA256"])
                    if key == "apo":
                        raw = blob.decode()
                job = job_for(raw, "cif")
                report = process(dict(job, action="study_inspect"))
                self.assertEqual(report["linked"], fixed["groups"])
                variants = fixed["variants"]
                if not variants:
                    self.assertIsNone(choices(report["linked"], 0))
                if code in ("5H1J", "3HNY"):
                    self.assertEqual(len(report["partialSites"]), 5 if code == "5H1J" else 7)
                for i, v in enumerate(variants):
                    self.check_variant(job, choices(report["linked"], i), v, prior)
                print(code, "variants", len(variants), "regions", sum(len(v["proposals"]) for v in variants),
                      "water review", sum(x["waterReview"] for v in variants for x in v["proposals"]))

    def check_variant(self, job, states, v, prior):
        self.assertEqual(states, v["states"])
        if not v["imported"]:
            with self.assertRaises(ValueError) as held:
                process(dict(job, action="study_structure"))
            self.assertIn("occupancy", str(held.exception))
            return
        if states:
            copy = process(dict(job, action="study_resolve", states=states, tail=""))
            text = copy["coordinates"]
            self.assertEqual(sr.digest(text), v["copySHA256"])
            self.assertEqual(sr.unpack(text, "cif", 0)[0], job["coordinates"])
            job = dict(job, coordinates=text)
        m = process(dict(job, action="study_structure"))
        self.assertEqual(m["sha256"], v["model"])
        if states:
            self.assertEqual(copy["model"], m)
        request = dict(job, action="study_cavities", receptorSelection=dict(
            modelSHA256=m["sha256"], roles={r[0]: "retain" for r in m["rows"]}))
        if "hold" in v:
            self.assertTrue(m["partialOccupancy"])
            with self.assertRaisesRegex(ValueError, "partial protein occupancy"):
                process(request)
            return
        result = process(request)
        check_seal(self, result)
        self.assertEqual(result["clusters"], v["clusters"])
        if not states:
            self.assertEqual([c["identity"] for c in result["candidates"]],
                             [c["identity"] for c in prior["candidates"]])
        for fixed, p, d in zip(v["proposals"], result["candidates"], result["inspection"], strict=True):
            self.assertEqual(p["rank"]+1, fixed["rank"])
            for k in ("center", "side", "issues"):
                self.assertEqual(p[k], fixed[k])
            self.assertEqual(not p["issues"], fixed["applicable"])
            self.assertEqual(d["kind"], fixed["kind"])
            self.assertEqual(d["waterReview"], fixed["waterReview"])
            self.assertTrue(d["complete"])
            old = sorted(fixed["blockers"], key=lambda a: a["distance"])
            for a, b in zip(d["atoms"], old, strict=True):
                for key in ("chain", "component", "atom", "insertion", "alt", "water"):
                    self.assertEqual(a[key], b[key])
                self.assertEqual(a["segment"], b["label"])
                self.assertEqual(str(a["number"]), b["number"])
                self.assertAlmostEqual(float(a["occupancy"]), b["occupancy"], places=6)
                self.assertAlmostEqual(float(a["distance"]), b["distance"], places=8)


def sphere(atoms):
    request = shell()
    lines = []
    for i, (x, code, alt, occ, num) in enumerate(atoms):
        lines.append(f"HETATM{4000+i:5d}  O  {alt}{code} Z{num:4d}    {x:8.3f}   0.000   0.000{occ:6.2f}  0.00           O")
    raw = request["coordinates"].replace("END\n", "\n".join(lines)+"\nEND\n")
    request.update(coordinates=raw, source=sr.digest(raw))
    request["receptorSelection"]["modelSHA256"] = request["source"]
    return request


class Controls(unittest.TestCase):
    def test_no_archive_drift(self):
        for request in (shell(), shell(0), sphere([(2., "HOH", " ", 1., 1)])):
            model = process(dict(request, action="study_structure"))
            new = process(request)
            check_seal(self, new)
            original = ps.search(model, request)
            self.assertEqual(original, {k: new[k] for k in original})
            p = new["candidates"][0]
            evidence = dict(binding=new["binding"], candidate=p)
            old = dict(anchor=0, portable=True, cavityID=p["identity"], cavity=evidence)
            if p["issues"]:
                self.assertRaises(ValueError, ps.verify, model, request, old, p["center"])
            else:
                self.assertEqual(ps.verify(model, request, old, p["center"]), evidence)
        self.assertEqual(process(shell(0))["inspection"][0]["kind"], "other")

    def test_water_boundaries(self):
        a = (3.249, "HOH", " ", 1., 4)
        for additional, kind, review in [
            ([(3.25, "HOH", " ", 1., 9)], "clear", False),
            ([a], "water", True),
            ([a, (2., "LIG", " ", 1., 5)], "mixed", False),
            ([(1., "HOH", " ", .6, 4)], "water", False),
            ([(1., "HOH", "A", 1., 4)], "water", False),
            ([a, (4., "HOH", " ", 1., 4)], "water", False),
        ]:
            with self.subTest(atoms=additional):
                result = process(sphere(additional))
                check_seal(self, result)
                d = result["inspection"][0]
                self.assertEqual((d["kind"], d["waterReview"]), (kind, review))
        many = process(sphere([(2., "HOH", " ", 1., i) for i in range(65)]))["inspection"][0]
        self.assertEqual((many["count"], len(many["atoms"]), many["complete"], many["waterReview"]),
                         (65, 64, False, False))

    def test_unrelated_partial_site_survives_both_choices(self):
        import check_receptor_0112 as sample
        original = sample.alternate()
        raw = original.replace("  1.00  0.00", "  0.60  0.00", 1)
        for text in (raw, original):
            job = job_for(text)
            report = process(dict(job, action="study_inspect"))
            self.assertEqual(len(report["partialSites"]), int(text == raw))
            for i in (0, 1):
                states = choices(report["linked"], i)
                self.assertEqual(states, {"A:2 ALA": "AB"[i]})
                copy = process(dict(job, action="study_resolve", tail="", states=states))
                self.assertEqual(sr.unpack(copy["coordinates"], "pdb", 0)[0], text)
                if text == raw:
                    self.assertEqual(copy["model"]["partialOccupancy"], [["A", 1, "GLY", "N", .6]])
                    with self.assertRaisesRegex(ValueError, "partial protein occupancy"):
                        process(dict(sample.selected(copy), action="study_cavities"))
                else:
                    self.assertFalse(copy["model"]["partialOccupancy"])
                    check_seal(self, process(dict(sample.selected(copy), action="study_cavities")))

    def test_duplicate_alternate_outside_choice(self):
        import check_receptor_0112 as sample
        original = sample.alternate()
        line = next(x for x in original.splitlines() if " CB BALA" in x)
        half = line.replace("  0.40", "  0.20")
        job = sample.request(original.replace(line, half+"\n"+half))
        report = process(job)
        self.assertIn("duplicate atom positions", str(report["issues"]))
        self.assertIsNone(choices(report["linked"], 0))
        self.assertFalse(any(o["usable"] for o in report["groups"][0]["options"]))
        for state in ("A", "B"):
            with self.assertRaisesRegex(ValueError, "Duplicate atom positions"):
                sample.resolved(job, state)

    def test_continuity_and_link_limits(self):
        import check_receptor_0112 as sample
        raw = sample.alternate().replace("   3.952", "  13.952", 1)
        with self.assertRaisesRegex(ValueError, "peptide continuity"):
            sample.resolved(sample.request(raw))
        st, _ = sr.read(sample.RAW, "pdb", 0)
        rows = sr.proteins(st[0])
        def option(x):
            return {"state": x, "occupancy": .5, "usable": True}
        a, b, c = map(option, "ABC")
        groups = [dict(residue=sr.label(*r), options=[b, a]) for r in rows[:2]]
        links, reason = si.linked(rows, groups)
        self.assertEqual((len(links), reason, links[0]["options"], links[0]["tied"]), (1, "", ["A", "B"], True))
        groups[1]["options"] = [c]
        self.assertIsNone(choices(si.linked(rows, groups)[0], 0))
        self.assertTrue(si.linked(rows + rows, groups)[1])


if __name__ == "__main__":
    if "--wire" in sys.argv:
        request = sphere([(1.625, "HOH", " ", 1., 7)])
        print(json.dumps(dict(input=request["coordinates"], response=process(request))))
    else:
        unittest.main()
