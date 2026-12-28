"""Retrospective citation and endpoint overlap for the public PMC3034772 Table V.

Record linkage only. Never retrieves a source, exports rows or reads predictions.
"""
from collections import defaultdict
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

from benchmarks.perfusion import DOI as SMITH, SOURCES, agrees_log, indexed, printed, require, scale, text
from benchmarks.perfusion_transfer import checked, counts, DIGEST, read

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC3034772.1/PMC3034772.1.xml"
PIN = "d9bd8f5ec9384c98b2ff7ec48dc891733bdb6cd323a0babb3493c00e82851303"
DOI = "10.1007/s11095-010-0280-x"
SOURCE = "10.1016/j.ejps.2009.06.009"
HEADER = ["", "PS (10−4 mLg−1s−1)", "log PS", "Efflux Inhibition", "Ref",
          "log Poin situ (obs)", "log Poin situ (calc)", "obs–calc"]
GROUPS = ("Training set", "External set")
MUTANT = "mdr1a(−/−)"
# Manual public citation triage. These fields are not extracted assay labels.
NOTES = {
    "R29": ("6476141", "Abstract", "Multiple media and perfusion flows. Resolve the exact arm and prior reuse."),
    "R78": ("1190324", "Abstract", "Intracarotid injection. Distinguish uptake kinetics from perfusion PS."),
    "R79": ("827606", "Bibliographic record", "Protocol, animal provenance and specific table unresolved."),
    "R80": ("24981621", "Methods overview, abstract", "Trace the observation to its primary experiment."),
    "R81": ("466480", "Bibliographic record", "Original method and provenance unresolved for the three observations."),
    "R82": ("10727512", "Abstract", "Separate rat perfusion from mouse injection, formulation and verapamil arm."),
    "R84": ("15689167", "Abstract", "Verify parent control versus analogue and the rat perfusion readout."),
    "R87": ("9593963", "Abstract", "Disambiguate IV and carotid perfusion arms and marker corrections."),
}


def group_rows(t, refs):
    """Preserve paper-local citation keys, printed units, group sequence and blank fields."""
    require([text(x) for x in t.findall(".//thead/tr/*")] == HEADER, "Unexpected PS units or columns")
    blocks = []
    for row in t.findall(".//tbody/tr"):
        cells = row.findall("td")
        require(len(cells) == len(HEADER), "Shifted columns")
        name, ps, log, arm, citation = [text(x) for x in cells[:5]]
        if name in GROUPS:
            require(len(blocks) < 2 and name == GROUPS[len(blocks)] and not any(text(x) for x in cells[1:]),
                    "Missing or repeated split boundary")
            blocks.append([])
            continue
        links = cells[4].findall('.//xref[@ref-type="bibr"]')
        require(blocks and name and len(links) == 1, "Missing name, group or unique citation")
        key = links[0].get("rid")
        number = text(links[0])
        require(key in refs and number.isdigit() and key == "R"+number and citation == f"({number})",
                "Unresolved reference")
        blocks[-1].append((name.casefold(), key, arm.replace(" ", ""), ps, log))
    require(len(blocks) == 2 and all(blocks), "Missing comparison group")
    return blocks


def parse(path):
    article = ET.fromstring(checked(path, PIN))
    require(article.findtext('.//article-id[@pub-id-type="doi"]') == DOI, "Unexpected paper")
    refs = article.findall(".//ref-list/ref")
    by_id = {r.get("id"): r for r in refs}
    require(len(refs) == len(by_id) and by_id["R11"].findtext('.//pub-id[@pub-id-type="doi"]') == SOURCE,
            "Source identity changed")
    tables = {t.get("id"): t for t in article.findall(".//table-wrap")}
    train, external = group_rows(tables["T5"], by_id)
    require((len(train), len(external)) == (197, 85), "Unexpected split counts")
    menus = []
    for key in ("T1", "T2"):
        table = tables[key]
        require(text(table.find(".//thead/tr/*")) == "Compound", "Unexpected roster")
        labels = [text(r.find("td")).casefold() for r in table.findall(".//tbody/tr")]
        require(len(labels) == len(set(labels)) == 108 and all(labels), "Unexpected roster counts")
        menus.append(set(labels))
    require(menus[0] == menus[1], "The two property rosters diverged")
    names = {r[0] for r in train + external}
    require(menus[0]-names == {"p-f-phenylalanine"} and
            names-menus[0] == {"p-f-phenylalanine(d)", "p-f-phenylalanine(l)"}, "Review stereochemical labels")
    names, citations, _ = keys(train)
    residual = [r for r in external if r[0] not in names and r[1] not in citations]
    require({r[1] for r in residual} == NOTES.keys(), "Review changed residual bibliography")
    audit = {}
    for ref, (pmid, level, note) in NOTES.items():
        row = by_id[ref]
        require(row.findtext('.//pub-id[@pub-id-type="pmid"]') == pmid, "Citation identity changed")
        audit[ref] = dict(rows=sum(r[1] == ref for r in residual),
                          url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                          evidence=level, unresolved=note)
    return train, external, len(menus[0]), audit


def keys(rows):
    return ({r[0] for r in rows}, {r[1] for r in rows}, {(r[0], r[1]) for r in rows})


def describe(rows):
    names, refs, pairs = keys(rows)
    with localcontext() as ctx:
        ctx.prec = 50
        logarithms = [agrees_log(scale(printed(ps), D("0.0001")), log)
                      for _, _, _, ps, log in rows]
    return dict(rows=len(rows), distinctNames=len(names), references=len(refs),
                nameReferenceLinks=len(pairs), blankIntervention=sum(not r[2] for r in rows),
                explicitMdr1aDeficient=sum(r[2] == MUTANT for r in rows), psLogCheck=counts(logarithms))


def compare(train, external):
    """Partition by name and paper-local citation overlap. Each external row enters one bin."""
    require(train and external, "Expected two nonempty groups")
    names, refs, pairs = keys(train)
    other_names, other_refs, other_pairs = keys(external)
    disposition = dict(sameLink=0, bothSeparately=0, nameOnly=0, citationOnly=0, neither=0)
    for name, ref, *_ in external:
        if (name, ref) in pairs:
            flag = "sameLink"
        elif name in names and ref in refs:
            flag = "bothSeparately"
        elif name in names:
            flag = "nameOnly"
        else:
            flag = "citationOnly" if ref in refs else "neither"
        disposition[flag] += 1
    shared = pairs & other_pairs
    missing = {(name, ref) for name, ref, arm, *_ in external if not arm}
    mutant = {(name, ref) for name, ref, arm, *_ in train if arm == MUTANT}
    return dict(training=describe(train), external=describe(external), pooled=describe(train+external),
                sharedNames=len(names & other_names), sharedCitations=len(refs & other_refs),
                sharedLinks=len(shared), trainingDeficientExternalBlankLinks=len(mutant & missing),
                externalRowDisposition=disposition, confirmedInterventionPairs=0,
                neitherNames=len({n for n, r in other_pairs if n not in names and r not in refs}),
                independentReplicationsVerified=0, trainingAdmissions=0, validationAdmissions=0)


def trace(rows, original):
    """Only compare explicitly deficient arms within the same publication."""
    source = {k.casefold(): v for k, v in original}
    require(len(source) == len(original), "Repeated original label")
    links = defaultdict(list)
    cited = [row for row in rows if row[1] == "R11"]
    for name, _, arm, _, log in cited:
        if arm == MUTANT:
            # Within this one crosswalk the D label is abbreviated differently.
            key = "p-f-phe(d)" if name == "p-f-phenylalanine(d)" else name
            links[key].append(log)
    outcomes = []
    for key, logs in links.items():
        if key not in source or len(logs) != 1:
            outcomes.extend([None]*len(logs))
        else:
            a, b = [D(s.replace("−", "-")) for s in (logs[0], source[key])]
            require(a.is_finite() and b.is_finite(), "Missing log")
            outcomes.append(a == b)
    return dict(rows=len(cited), names=len(keys(cited)[0]), blankIntervention=sum(not r[2] for r in cited),
                deficientLogPsExact=counts(outcomes), originalDeficientRows=len(source),
                originalWithoutUniqueLink=sum(len(links.get(k, ())) != 1 for k in source))


def audit(xml, original_pdf, smith_xml):
    train, external, n, audit_notes = parse(xml)
    _, original, recent = read(original_pdf, smith_xml)
    recent_names = indexed(recent)
    known, citations, _ = keys(train)
    residual = [name for name, key, *_ in external if name not in known and key not in citations]
    cited = [r for r in train + external if r[1] == "R11"]
    require(all(row[2] in (MUTANT, "") for row in cited), "Review other interventions")
    return dict(schema="oxiranyl-perfusion-lineage/1", source=dict(doi=DOI, archive=URL, sha256=PIN),
                smithSource=dict(doi=SMITH, sha256=SOURCES["11650849.xml"][0]),
                earlierStudy=dict(reference="R11", doi=SOURCE, sha256=DIGEST),
                propertyRoster=n, neitherSourceTriage=audit_notes,
                neitherAlsoInSmith=dict(rows=sum(name in recent_names for name in residual),
                                         distinctNames=len(set(residual) & recent_names.keys())),
                crosswalk=trace(train + external, original),
                trainingR11=sum(r[1] == "R11" for r in train),
                externalR11=sum(r[1] == "R11" for r in external),
                primary="0.24", scope="Article-local case-folded names and citations. Blank intervention is unknown. "
                "D and L labels remain separate. Shared sources cannot establish sample reuse. No predictions tested.",
                **compare(train, external))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("Provide Tsinman XML, Dagenais PDF and Smith XML")
    print(json.dumps(audit(*map(Path, sys.argv[1:])), indent=2, sort_keys=True, allow_nan=False))
