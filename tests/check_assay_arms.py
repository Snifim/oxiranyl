"""Offline invented links plus checks on the public, aggregate-only packet."""
from dataclasses import replace
from decimal import Decimal as D
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks import assay_arms as audit

M, B = audit.TARGETS


def obs(uid, ref, graph="A", dose="1", endpoint=M):
    return audit.Observation((2 if endpoint == M else 3, uid+1, uid, uid+1),
                             endpoint, graph, ref, D(dose))


def raw(row, arm="untreated"):
    return [(row.locator, row.reference, arm, "raw", d) for d in ("AB", "BA")]


class ArmChecks(unittest.TestCase):
    def test_asymmetric_triangle(self):
        a, b, c = [obs(i, i) for i in (1, 2, 3)]
        entries = raw(a)+raw(c)+raw(b)[:1]+[(b.locator, 2, "untreated", "corrected", "BA")]
        for group in ([a,b,c], [c,b,a]):
            links = audit.links(group)
            result = audit.coverage(links, entries)
            self.assertEqual((result["observations"], result["links"], result["rowPairings"]), (3,3,3))
            self.assertEqual((result["bothSidesDocumented"], result["onlyPartial"]), (1,2))
            self.assertEqual(audit.coverage(links, entries + raw(b)[1:])["bothSidesDocumented"], 3)

    def test_arms_and_doses_cannot_be_spliced(self):
        a,b,c,d = [obs(i, ref, dose=dose) for i,ref,dose in
                   [(1,1,"1"),(2,2,"1"),(3,1,"5"),(4,2,"5")]]
        p = audit.links([a,b,c,d])
        entries = raw(a)+raw(d)+raw(b)[:1]+raw(b, "treated")[1:]
        r = audit.coverage(p, entries)
        self.assertEqual((r["links"],r["rowPairings"],r["bothSidesDocumented"]), (1,2,0))
        self.assertEqual(audit.coverage(p, entries+raw(b)[1:])["bothSidesDocumented"], 1)

    def test_one_paper_pair_many_graphs(self):
        rows = [obs(i,ref,g,endpoint=B) for i,(ref,g) in
                enumerate(((r,g) for g in "XYZ" for r in [37,49]),1)]
        rows += [obs(7,37,"X",endpoint=B), obs(8,37,"X","2",B), obs(9,49,"X","2",B)]
        p = audit.links(rows)
        self.assertEqual(p, audit.links(reversed(rows)))
        result = audit.coverage(p, raw(rows[0])+raw(rows[1]))
        self.assertEqual((result["links"], result["rowPairings"], result["unresolvedLinks"]), (3,5,2))
        self.assertEqual(len(audit.links(rows+[obs(10,37,"X"),obs(11,49,"X")])),4)

    def test_bad_keys_and_doses(self):
        a, b = obs(1,1), obs(2,2)
        for r in [a, replace(b, locator=(2,3,2,2)), replace(b, graph=""),
                  replace(b, endpoint="GI"), replace(b, dose=D("0")), replace(b, dose=D("NaN"))]:
            with self.assertRaises(ValueError):
                audit.links([a,r])
        self.assertFalse(audit.links([a,replace(b,reference=1)]))
        self.assertFalse(audit.links([a,replace(b,endpoint=B)]))

    def test_bad_attachment_never_updates_pair(self):
        a,b = obs(1,1),obs(2,2)
        p = audit.links([a,b])
        for bad in [raw(a)[0],raw(obs(9,1))[0],(a.locator,2,"u","raw","BA"),
                    (b.locator,2,"","raw","BA"),(b.locator,2,"u","raw","unknown")]:
            with self.assertRaises(ValueError):
                audit.coverage(p,raw(a)+[bad])
            self.assertEqual(audit.coverage(p,[])["neitherSideDocumented"],1)

    def test_malformed_numeric_aliases_cannot_complete_a_link(self):
        a,b = obs(1,1),obs(2,2)
        group = audit.links([a,b])
        valid = raw(a)[:1]+raw(b)
        for invalid in [True,1.0,D("1"),0,"1"]:
            loc = (2,2,invalid,2)
            with self.assertRaisesRegex(ValueError,"Malformed locator"):
                audit.links([replace(a, locator=loc),b])
            with self.assertRaisesRegex(ValueError,"Malformed locator"):
                audit.coverage(group,valid+[(loc,1,"untreated","raw","BA")])
        self.assertEqual(audit.coverage(group,valid)["onlyPartial"],1)
        self.assertEqual(audit.coverage(group,valid+raw(a)[1:])["bothSidesDocumented"],1)

    def test_reordering_and_swapped_index_flags(self):
        meta = {str(i):dict(pmid=str(i),doi="test/"+str(i)) for i in (1,2)}
        expected = {k:dict(row,hasSuppl="N",openLocation=k=="2") for k,row in meta.items()}
        records = [dict(id=k,doi=row["doi"],hasSuppl="N") for k,row in meta.items()]
        index = [dict(doi="https://doi.org/"+row["doi"],
                      locations=[dict(is_oa=False),dict(is_oa=k=="2")]) for k,row in meta.items()]
        check = lambda: audit.availability(records,index,meta,expected)
        base = check()
        index.reverse()
        records.reverse()
        index[0]["locations"].reverse()
        self.assertEqual(check(),base)
        records[0]["hasSuppl"] = "Y"
        with self.assertRaisesRegex(ValueError,"reference 2"):
            check()
        records[0]["hasSuppl"] = "N"
        index[0]["locations"][0]["is_oa"] = False
        with self.assertRaisesRegex(ValueError,"reference 2"):
            check()
        index[1]["locations"][0]["is_oa"] = True
        with self.assertRaisesRegex(ValueError,"reference 1"):
            check()

    def test_s4_row_provenance_and_swapped_dose(self):
        records = {i:dict(A="test",B=str(i-1),C="X",D="2.5",E="source") for i in [2,3]}
        doses = {i:dict(A="test",B=M,D="source",E=str(i)) for i in [5,6]}
        rows = audit.crosswalk(2,records,doses,M,5,2)
        self.assertEqual(rows,[((2,2,1,5),D("5")),((2,3,2,6),D("6"))])
        roster = {k:dict(endpoint=M,ref=1,concentration=d) for k,d in rows}
        pin = sha256(b'[[[2,2,1,5],"MDR1/Pgp",1,"5"],[[2,3,2,6],"MDR1/Pgp",1,"6"]]').hexdigest()
        audit.lock_roster(roster,pin)
        with self.assertRaises(ValueError):
            audit.lock_roster(dict(zip(roster,reversed(list(roster.values())))),pin)
        for bad in [dict(B=""),dict(B="1"),dict(E="other")]:
            with self.assertRaises(ValueError):
                audit.crosswalk(2,{**records,3:dict(records[3],**bad)},doses,M,5,2)

    def test_same_class_can_mask_conflict(self):
        text = "Mean MDCK II/ABGC2 efflux ratios for 5 microM prazosin, SN-38, and Cl 033 were 3.0, plus ratio of ratios"
        a = dict(endpoint=B,ref=51,name="prazosin",concentration=D(5),er=D("3.2"))
        r = audit.abstract_check({1:a},text)
        self.assertEqual((r["differentAtPrintedPrecision"],r["sameCutoffSide"]),(1,1))
        self.assertFalse(r["correctedAutomatically"])
        for rows in [{1:a,2:a},{1:dict(a,concentration=D(1))},{1:dict(a,endpoint=M)}]:
            with self.assertRaises(ValueError):
                audit.abstract_check(rows,text)

    def test_column_tie_does_not_verify_definition(self):
        rows = {1:dict(endpoint=M,ref=19,name="test",concentration=D(10),er=D(3))}
        t = [["thesis.pdf","test","3","3"]]
        result = audit.companion_check(rows,t)
        self.assertEqual(result["matchesBoth"],1)
        self.assertEqual(result["independentlyIdentifiedColumns"],0)
        for invalid in [[],t+t]:
            with self.assertRaises(ValueError):
                audit.companion_check(rows,invalid)

    def test_partial_prior_never_carries_over(self):
        rows = {1:dict(endpoint=M,ref=33,concentration=D(10))}
        previous = dict(doi="mock",matchedNames=9,directionalQuotientsReproduced=9,
                        visualFinalMicromolar="10",matchedProtocolConfirmed=False)
        for change in [dict(matchedNames=8),dict(directionalQuotientsReproduced=8),
                       dict(visualFinalMicromolar="10000"),dict(matchedProtocolConfirmed=True)]:
            with self.assertRaises(ValueError):
                audit.prior_directions(rows,{"33":{"doi":"mock"}},dict(previous,**change))

    def test_packet_and_frozen_denominators(self):
        packet = audit.read((ROOT/"benchmarks/assay-arms.json").read_bytes())
        self.assertEqual(packet["inputsSHA256"],sha256(audit.INPUTS.read_bytes()).hexdigest())
        cfg = audit.read(audit.INPUTS.read_bytes())
        for key in ["publicInputs","codeInputs"]:
            for file,digest in cfg[key].items():
                self.assertEqual(sha256((audit.BASE/file).read_bytes()).hexdigest(),digest)
        self.assertEqual(packet["publications"]["papers"],12)
        self.assertEqual((packet["admissions"],packet["independentPairsEstablished"]),(0,0))
        total = packet["coverage"]
        self.assertEqual([total[k] for k in ["observations","links","onlyPartial",
                          "neitherSideDocumented","bothSidesDocumented"]],[28,17,1,16,0])
        for k,count in total.items():
            self.assertEqual(count,sum(g[k] for g in packet["byTarget"].values()))
        self.assertEqual(packet["readingOrder"]["highestLinkCoverage"],12)


if __name__ == "__main__":
    unittest.main()
