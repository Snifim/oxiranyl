"""No study records or model calls. Opaque synthetic linkages only."""
from unittest import TestCase
from benchmarks.bbb_intake import audit, preflight, LINKS, STRATUM


def mock(key, **overrides):
    row = dict.fromkeys(LINKS, key)
    row.update(dict.fromkeys(STRATUM,"mock"))
    row.update(id=key, rights=True, identity=True, eligibleForm=True, history="unseen",
               label=0, endpoint="binary-penetration")
    row.update(overrides)
    return row


class Intake(TestCase):
    def test_published_counts_and_no_release(self):
        data = audit()
        self.assertEqual([s["n"] for s in data["sources"]],[154,35,1058,7807])
        self.assertEqual(data["sources"][1]["counts"]["Unquantifiable"],13)
        self.assertEqual(data["sources"][0]["counts"]["Efflux substrate or inhibitor"],44)
        self.assertEqual(data["admitted"],0)

    def test_block_transitive_prior_even_via_excluded_rows(self):
        for field in LINKS:
            bridge=mock("bridge",rights=False,**{field:"first"})
            other="study" if field!="study" else "parent"
            rows=[mock("first",history="calibration"),bridge,mock("last",**{other:"bridge"})]
            d=preflight(rows)
            self.assertEqual(d["counts"],{"held":3})
            self.assertEqual(d,preflight(rows[::-1]))
            self.assertEqual(d,preflight(iter(rows)))
            self.assertIn("seen or unknown history",d["rows"][-1]["reasons"])
        d=preflight([mock("a",study="doi:10.000/mock"),mock("b",study="https://doi.org/10.000/MOCK",history=None)])
        self.assertEqual(d["counts"],{"held":2})

    def test_unresolved_crosswalk_or_incompatible_records(self):
        for k in LINKS:
            d=preflight([mock("a"),mock("b",**{k:"unknown"})])
            self.assertEqual(d["counts"],{"held":2})
        for k in (*STRATUM,"identity","eligibleForm","history","label","rights"):
            self.assertEqual(preflight([mock("x",**{k:None})])["counts"],{"held":1})
        for bad in (dict(endpoint="PAMPA"),dict(label=True),dict(label="negative"),dict(label=2),dict(rights=1)):
            self.assertEqual(preflight([mock("x",**bad)])["counts"],{"held":1})
        with self.assertRaises(ValueError):
            preflight([mock("x"),mock(" X ")])

    def test_aliased_sources_and_dependency(self):
        with self.assertRaises(ValueError):
            preflight(iter(()))
        d=preflight([mock("a",history="audit",study="doi:10.000/mock"),
                     mock("b",study="https://dx.doi.org/10.000/MOCK",rights=False),
                     mock("c",scaffold="b")])
        self.assertEqual(d["counts"],{"held":3})
        for bad in ("NA", "not reported", "null","doi:missing"):
            self.assertEqual(preflight([mock("a",study=bad)])["counts"],{"held":1})
        d=preflight([mock("a",units="mM"),mock("b",units="MM")])
        self.assertEqual(len(d["support"]),4)
        d=preflight(mock(str(i),study="one") for i in range(385))
        first=d["support"][0]
        self.assertEqual(first["minimumParentShortfall"],0)
        self.assertEqual(first["parentsPerComponent"],{"0":385})
        self.assertEqual(d["studies"],[dict(study="one",counts={"provisional":385},rows=385,components=["0"])])
        self.assertIsNone(d["effectiveN"])

    def test_duplicate_conflict_clustering_and_denominators(self):
        for k in ("parent","tautomerFamily"):
            d=preflight([mock("a"),mock("b",label=1,**{k:"a"})])
            self.assertEqual(d["counts"],{"held":2})
        rows=[mock("a"),mock("b",parent="a"),mock("c",scaffold="a"),mock("d",parent="a",label=1,species="other")]
        d=preflight(rows)
        self.assertEqual(d["counts"],{"provisional":3,"duplicate":1})
        self.assertEqual(len(d["support"]),4)
        first=d["support"][0]
        self.assertEqual((first["parents"],first["components"],first["minimumParentShortfall"]),(2,1,383))
        self.assertEqual(d["support"][1]["minimumParentShortfall"],385)
        self.assertIsNone(d["effectiveN"])
        self.assertFalse(d["independentValidation"])
