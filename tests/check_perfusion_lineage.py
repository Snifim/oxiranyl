"""Invented row and citation controls. No source files or predictive workloads."""
import json
from pathlib import Path
import sys
import unittest
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks import perfusion_lineage as p


def row(name="a", ref="R11", arm="", log="-2.00"):
    return (name, ref, arm, "100", log)


def document():
    table = ET.Element("table")
    header = ET.SubElement(ET.SubElement(table, "thead"), "tr")
    for s in p.HEADER:
        ET.SubElement(header, "th").text = s
    body = ET.SubElement(table, "tbody")
    for group in p.GROUPS:
        for fields in [[group]+[""]*7, ["A", "100", "−2.00", "", "", "", "", ""]]:
            r = ET.SubElement(body, "tr")
            for value in fields:
                ET.SubElement(r, "td").text = value
        r[4].text = "("
        link = ET.SubElement(r[4], "xref", {"ref-type":"bibr", "rid":"R11"})
        link.text = "11"
        link.tail = ")"
    return table


class Overlap(unittest.TestCase):
    def test_duplicates_do_not_multiply_across_sets(self):
        m = row(arm=p.MUTANT)
        d = p.compare([m, m], [row()])
        self.assertEqual(d["sharedLinks"], 1)
        self.assertEqual(d["trainingDeficientExternalBlankLinks"], 1)
        self.assertEqual(d["externalRowDisposition"]["sameLink"], 1)
        self.assertEqual(d["external"]["blankIntervention"], 1)
        self.assertEqual(d["confirmedInterventionPairs"], 0)
        self.assertEqual(d["independentReplicationsVerified"], 0)
        self.assertEqual(d["pooled"]["psLogCheck"], p.counts([True]*3))

    def test_name_and_source_are_separate_axes(self):
        train = [row(), row("b", "R2")]
        test = [row(), row(), row("a", "R2"), row("b", "R8"), row("c", "R2"), row("d", "R9")]
        expected = dict(sameLink=2, bothSeparately=1, citationOnly=1, nameOnly=1, neither=1)
        d = p.compare(train, test)
        self.assertEqual(d, p.compare(train[::-1], test[::-1]))
        self.assertEqual(d["externalRowDisposition"], expected)
        self.assertEqual(d["sharedLinks"], 1)
        self.assertEqual(d["neitherNames"], 1)

    def test_trace_never_imputes_an_arm_or_stereoisomer(self):
        original = [["p-F-Phe(D)", "−2.00"]]
        d = row("p-f-phenylalanine(d)", arm=p.MUTANT)
        l = row("p-f-phenylalanine(l)", arm=p.MUTANT)
        unknown = row("p-f-phenylalanine(d)")
        different = row("p-f-phenylalanine(d)", ref="R1", arm=p.MUTANT)
        data = p.trace([d, l, unknown, different], original)
        self.assertEqual(data["blankIntervention"], 1)
        self.assertEqual(data["deficientLogPsExact"], p.counts([True, None]))
        self.assertEqual(p.trace([d, d], original)["deficientLogPsExact"], p.counts([None, None]))
        self.assertEqual(p.trace([l], original)["originalWithoutUniqueLink"], 1)

    def test_document_boundaries_units_and_links(self):
        docs = document()
        self.assertEqual(p.group_rows(docs, {"R11"}), [[row(log="−2.00")]]*2)
        with self.assertRaises(ValueError):
            p.group_rows(docs, {"R1"})
        for element, attr, value in [
                (".//xref", "rid", "R1"), (".//xref", "text", "12"),
                (".//thead/tr/th[2]", "text", "PS (mL/g/min)"),
                (".//tbody/tr[1]/td[1]", "text", "External set")]:
            table = document()
            e = table.find(element)
            if attr == "text":
                e.text = value
            else:
                e.set(attr, value)
            with self.assertRaises(ValueError):
                p.group_rows(table, {"R1","R11"})
        self.assertEqual(p.describe([row(log="-3.00")])["psLogCheck"]["review"], 1)

    def test_frozen_tables_and_intersections(self):
        report = json.loads((ROOT / "benchmarks/perfusion-lineage.json").read_bytes())
        self.assertEqual(report["source"]["sha256"], p.PIN)
        self.assertEqual(report["primary"], "0.24")
        self.assertEqual(report["propertyRoster"], 108)
        first, second, total = [report[k] for k in ("training", "external", "pooled")]
        for k, n in [("rows", (197, 85, 282)), ("distinctNames", (81, 45, 109)),
                     ("references", (39, 28, 47)), ("nameReferenceLinks", (141, 75, 194))]:
            self.assertEqual((first[k], second[k], total[k]), n)
        for field, measure in [("sharedLinks", "nameReferenceLinks"), ("sharedNames","distinctNames"),
                               ("sharedCitations", "references")]:
            self.assertEqual(report[field], first[measure]+second[measure]-total[measure])
        bins = report["externalRowDisposition"]
        self.assertEqual(bins, dict(sameLink=23, bothSeparately=4, nameOnly=0, citationOnly=47, neither=11))
        self.assertEqual(sum(bins.values()), second["rows"])
        self.assertEqual(report["trainingDeficientExternalBlankLinks"], 16)
        self.assertEqual(report["neitherNames"], 6)
        self.assertEqual(report["neitherAlsoInSmith"], dict(rows=7, distinctNames=2))
        notes = report["neitherSourceTriage"]
        self.assertEqual(notes.keys(), p.NOTES.keys())
        self.assertEqual(sum(record["rows"] for record in notes.values()), bins["neither"])
        self.assertEqual(total["psLogCheck"], p.counts([True]*282))
        self.assertEqual(report["crosswalk"]["deficientLogPsExact"], p.counts([True]*17+[None]))
        self.assertEqual(report["trainingR11"]+report["externalR11"], 36)
        self.assertEqual(report["trainingAdmissions"]+report["validationAdmissions"], 0)
        self.assertEqual(report["independentReplicationsVerified"], 0)


if __name__ == "__main__":
    unittest.main()
