"""Synthetic arithmetic, graph membership and lineage checks. Standard library only."""
from decimal import Decimal as D
from pathlib import Path
import sys
import unittest
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks import membrane_panels as m
from benchmarks import efflux_retests as e
from benchmarks import efflux_reference as ref


def example(ref=1, graph="g", value="2", dose="1", endpoint=m.MDR):
    kind, concentration = m.dose(dose)
    return dict(endpoint=endpoint, graph=graph, name="example", source=f"record-{ref}",
                ref=ref, er=m.ratio(value), doseKind=kind, concentration=concentration)


def fake_controls(unit="10−6 cm/s", a="4.0 (±1.1) [>8]", b="0.1 ± 0.05"):
    doc = ET.Element("table")
    for name, value in (("Name", unit), ("Verapamil †", a), ("Theophylline", b)):
        r = ET.SubElement(doc, "tr")
        ET.SubElement(r, "td").text = name
        ET.SubElement(r, "td").text = value
    return doc


class SourceChecks(unittest.TestCase):
    def test_screen_bounds(self):
        self.assertEqual([m.atlas.threshold_call(*m.atlas.permeability(v), 10)
                          for v in ("10", "<10", ">10", "<11", ">9", "N/F")],
                         [None, False, True, None, None, None])
        with self.assertRaises(ValueError):
            m.atlas.permeability("<=10")

    def test_index_matches_the_cited_paper(self):
        from unittest.mock import patch
        title = "Long example publication for testing"
        row = {"source":"MED", "id":"1", "doi":"10.1/example", "pubYear":"1980",
               "title":title, "authorString":"Author J"}
        cites = {"entries":{"2":{"pmid":"1","doi":"10.1/example","year":"1980"}}}
        def check(records):
            m.verify_index(None, cites, {"resultList":{"result":records}, "hitCount":len(records)})
        with patch.object(m, "worksheet", return_value={2:{"A":"Author, J. (1980). "+title}}):
            check([row])
            for bad in ([row,row], [], [dict(row, title="Different")], [dict(row, doi="10.0/other")]):
                with self.assertRaises(ValueError):
                    check(bad)

    def test_aliases_and_missing_graphs(self):
        rows = [example(), example(value="3"), dict(example(value="2.5"), source="alternate"),
                example(graph=None), example(graph=None, ref=2)]
        result = m.repeats(rows, m.MDR)
        self.assertEqual(result, m.repeats(rows[::-1], m.MDR))
        self.assertEqual([result[k] for k in ("rows", "parsedRows", "failedGraphs", "ties",
                                              "distinctReferences")], [5, 3, 2, 1, 0])
        self.assertEqual(m.intersections({"b": rows, "a": [example(graph=None)]}), {"a | b": 0})

    def test_concentration_and_shared_authors(self):
        for v in ("n/Ad", "0.5 or 2c", "0.01 to 3c", "10 or 20c", "2", "1.0"):
            r = m.repeats([example(39), example(27, value="2.5", dose=v)], m.MDR)
            self.assertEqual(r["distinctReferencesSplitAt2p5"], 1)
            self.assertEqual(r["sameNominalConcentrationSplitAt2p5"], int(v == "1.0"))
            self.assertEqual(r["sameAfterGroupingPolliDoan"], 0)
        with self.assertRaises(ValueError):
            m.dose("1-3")

    def test_different_endpoints(self):
        for x in (m.BCR, m.BIO, "net ratio"):
            with self.assertRaises(ValueError):
                m.repeats([example(), example(endpoint=x)], m.MDR)
        self.assertEqual(m.repeats([example(endpoint=m.BCR)], m.BCR)["rows"], 1)

    def test_zero_log_is_valid_and_missing_log_stays_missing(self):
        # No RDKit invocation. Synthetic graph labels stand in for canonical keys.
        from unittest.mock import patch
        data = b"Internal ID,SMILES,LOG MDR1-MDCK ER (B-A/A-B)\n1,g,0\n2,q,\n"
        with patch.object(m.atlas, "graph", lambda s:s):
            rows, evidence = m.atlas.biogen({"biogen-pin.csv": data})
        self.assertEqual(rows, [{"graph":"g"}])
        self.assertEqual(evidence["missing"], 1)

    def test_availability(self):
        header = b"Internal ID,SMILES,CollectionName,LOG MDR1-MDCK ER (B-A/A-B)\n"
        data = header + b"1,a,one,0\n2,b,one,\n3,c,two,-0.1\n"
        report = m.collection_coverage(data)
        self.assertEqual(report["one"], {"total": 2, "measured": 1, "missing": 1})
        self.assertEqual(report["two"]["measured"], 1)
        for bad in (b"1,a,two,0", b"4,a,,1", b"4,a,one,NaN"):
            with self.assertRaises(ValueError):
                m.collection_coverage(data + bad)

    def test_invalid_ratios(self):
        for v in ("0", "-1", "Infinity", "NaN", "-Infinity"):
            with self.assertRaises(ValueError):
                m.ratio(v)
        for expression, cached in (("1/0","2"), ("2*5","10"), ("1/2","1"),
                                   ("5/2","2.4999999999999"), ("5/2","2.5000000000001")):
            with self.assertRaises(ValueError):
                m.verify_literal(expression, cached)
        m.verify_literal("1/3","0.33333333333333")
        m.verify_literal("5/2", "2.50")

    def test_references(self):
        refs = {27: {"A":"Mahar Doan, X. (2002)"}}
        self.assertEqual(m.publication("Doan et al. 2002", refs),27)
        for label in ("Other et al. 2002", "Doan et al. 1900"):
            with self.assertRaises(ValueError):
                m.publication(label, refs)
        with self.assertRaises(ValueError):
            m.indexed([example(),example()])

    def test_control_units_and_reference_values(self):
        out = m.control_ratio(fake_controls(), fake_controls(a="6.0 ± 2.4"))
        self.assertEqual(out["secondOverFirst"]["Verapamil"],"1.500")
        for wrong in (fake_controls(unit="cm/s"), fake_controls(b=">4")):
            with self.assertRaises(ValueError):
                m.control_ratio(fake_controls(), wrong)


class Retests(unittest.TestCase):
    def setUp(self):
        self.old = [example(1,value="3"),example(2,value="4",dose="n/Ad")]
        self.flags = [dict(r, status="Borderline compound", measured=D("1.5")) for r in self.old]
        self.new = {"example":dict(er=D("1.5"), concentration=D("1"), one=True, compatible=True,
                                   recovery=[D("70"),D("90")])}

    def summary(self):
        return e.reconcile(m.indexed(self.old),m.indexed(self.flags),self.new)

    def test_control_arm_recovery(self):
        pair = lambda i: [f"Drug{i} NoCSA A-B:2T0.1 B-A:6T0.2 3", "WithCSA A-B:1T2 B-A:1T2 1"]
        lines = [s for i in range(10) for s in pair(i)]
        self.assertEqual(ref.original(lines)["drug2"], ("2", "6", "3"))
        for wrong in (lines[:-1], lines[1:], lines[:18]+pair(1), lines[::-1]):
            with self.assertRaises(ValueError):
                ref.original(wrong)

    def test_article_concentration(self):
        rows = [dict(example(33, value="3"), name=f"example{i}") for i in range(9)]
        controls = {r["name"]:("2", "6", "3.0") for r in rows}
        flags = m.indexed([dict(rows[0], measured=D("1"))])
        self.assertEqual(ref.summary(controls, m.indexed(rows), flags, D(1))["directionalQuotientsReproduced"],9)
        with self.assertRaises(ValueError):
            ref.summary(controls, m.indexed(rows), flags, D(1000))

    def test_protocol_flags(self):
        rows = [example(30,endpoint=m.BCR), example(51,endpoint=m.BCR), example(30,endpoint=m.BCR)]
        risk = m.protocol_review(rows)
        self.assertEqual(risk["flags"], {"mouseVersusHuman":1})
        self.assertEqual(m.protocol_review([example(9),example(16)])["flags"], {"normalizationReview":1})
        self.assertEqual(m.protocol_review([example(9),example(49,endpoint=m.BCR)])["flags"], {})

    def test_direction_and_precision(self):
        self.assertTrue(e.compatible("10","30","3.0"))
        self.assertFalse(e.compatible("30","10","3.0"))
        self.assertFalse(e.compatible("100","125","1.0"))
        with self.assertRaises(ValueError):
            e.compatible("0","1","3")

    def test_once_per_measurement(self):
        r = self.summary()
        self.assertEqual(r["allPrinted"]["retests"],1)
        self.assertEqual(r["allPrinted"]["literatureLinks"],2)
        self.assertEqual(r["allPrinted"]["linkedConcentrations"],dict(matched=1,assumed=1))
        self.assertEqual(r["alsoRemovingSingleReplicate"]["retests"],0)
        self.flags.reverse()
        self.assertEqual(r,self.summary())

    def test_bcrp_decision_does_not_erase_mdr_retest(self):
        bcr = example(3, value="5", endpoint=m.BCR)
        self.old.append(bcr)
        self.flags.append(dict(bcr, status="", measured=None))
        for v in ("", "Excluded"):
            self.flags[-1]["status"] = v
            result = self.summary()
            self.assertEqual(result["selectedRows"], {m.MDR: 2, m.BCR: 1})
            self.assertEqual(result["documentedNonexcluded"]["retests"], 1)

    def test_missing_and_excluded_remain_counted(self):
        for flag in ("Excluded",""):
            self.flags[0]["status"] = flag
            r = self.summary()
            self.assertEqual(r["allPrinted"]["below2p5"],1)
            self.assertEqual(r["documentedNonexcluded"]["retests"],0)

    def test_unmatched_and_inconsistent_measurements(self):
        self.flags[0]["measured"] = D("1.0")
        with self.assertRaises(ValueError):
            self.summary()
        self.flags = []
        with self.assertRaises(ValueError):
            self.summary()

    def test_concentration_series(self):
        row = ("trial","10","10","40","4")
        other = ("trial","20","10","10","1")
        r = e.series([row,other,row])
        self.assertEqual(r["differentConcentrationsSpan2p5"],1)
        self.assertEqual(r["extraRowsAtSameConcentration"],1)
        with self.assertRaises(ValueError):
            e.series([row,row])


if __name__ == "__main__":
    unittest.main()
