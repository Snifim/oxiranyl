"""Rat unbound exposure publication crosswalk. No inference or automatic inclusion."""
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from benchmarks.bbb_atlas import LEDGER, exposure, graph, grouping, require, verified, unique

PAPERS = "6a3714eb3c874b78f49ee29368a75ddcc4edc417171e60566e24c57353188174"
HOLD = "CHEMBL4823491"
OROZCO = "3b74c1aa73661caefb5bc9aa437694ee8e0a15f6ed7016a9f2313898d09c7c60"
RAT_ASSAY = "CHEMBL4376721"
SUPPLEMENT = "https://ars.els-cdn.com/content/image/1-s2.0-S0223523419309651-mmc1.docx"


def citation_index(metadata, rows):
    docs = unique(metadata["resultList"]["result"], "pmid")
    expected = {str(row["pubmed"]) for row in rows}
    require(len(docs) == metadata["hitCount"] and docs.keys() == expected,
            "Unresolved or incomplete publication response")
    ids = {}
    for row in rows:
        pmid = str(row["pubmed"])
        d = docs[pmid]
        require(d["source"] == "MED" and d["id"] == pmid and row["doi"] and
                d["doi"].casefold() == row["doi"].casefold() and
                ids.setdefault(pmid, row["document"]) == row["document"],
                "Publication crosswalk mismatch")
    require(len(set(ids.values())) == len(ids), "Ambiguous document")
    require(len({d["doi"].strip().casefold() for d in docs.values()}) == len(docs),
            "Resolve shared DOI before counting publications")
    return docs


def authors(doc):
    names = {" ".join(r["fullName"].casefold().split()) for r in doc["authorList"]["author"]}
    require(names and "" not in names, "Missing author index")
    return names


def summarize(groups, metadata):
    rows = [r for g in groups for r in g]
    docs = citation_index(metadata, rows)
    reviews = {k for k, doc in docs.items() if "Review" in doc["pubTypeList"]["pubType"]}
    first, flags = Counter(), Counter()
    pair_graphs = defaultdict(Counter)
    for group in groups:
        by_doc = grouping(group, lambda r: str(r["pubmed"]))
        require(len(by_doc) >= 2, "Repeat within one publication only")
        for a, b in combinations(sorted(by_doc), 2):
            left, right = by_doc[a], by_doc[b]
            values = [{Decimal(r["value"]) for r in arm} for arm in (left, right)]
            require(all(v.is_finite() and v >= 0 for arm in values for v in arm),
                    "Invalid unbound measurement")
            overlap = len(authors(docs[a]) & authors(docs[b]))
            flags_here = dict(review=a in reviews or b in reviews,
                              heldAssay=any(r["assay"] == HOLD for r in left + right),
                              sharedAuthor=overlap > 0)
            status = next((k for k, v in flags_here.items() if v), "primaryReviewNeeded")
            first[status] += 1
            same = bool(values[0] & values[1])
            flags.update({**flags_here, "sharedReportedValue": same,
                          "multipleRows": len(left) > 1 or len(right) > 1})
            tally = pair_graphs[(a, b, status, overlap)]
            tally["graphs"] += 1
            tally["sharedReportedValue"] += int(same)
    return dict(graphs=len(groups), activityRecords=len(rows), documents=len(docs),
                reviewPMIDs=sorted(reviews), publicationPairs=len({(a, b) for a, b, _, _ in pair_graphs}),
                graphComparisons=sum(first.values()), firstFlag=first, overlappingFlags=flags,
                pairs=[dict(pmid=[a, b], firstFlag=status, matchingAuthorNames=overlap, **counts)
                       for (a, b, status, overlap), counts in sorted(pair_graphs.items())])


def reported_cv(text):
    if text.strip().casefold() == "n/a":
        return False
    try:
        cv = Decimal(text)
    except InvalidOperation as exc:
        raise ValueError("Unrecognized CV") from exc
    require(cv.is_finite() and cv >= 0, "Invalid CV")
    return True


def cv_index(structures, fractions, concentrations):
    indices = {str(k) for k in range(1, 57)}

    def index(rows):
        require(len(rows) == len(indices) and {r[0] for r in rows} == indices,
                "Unexpected study index")
        return {r[0]: r for r in rows}

    require(structures[0] == ["Compounds", "SMILES Code"], "Changed structure header")
    compounds = index(structures[1:])
    columns = {}
    for table, kind, fields in (
        (fractions, "Fraction", ("%CV Plasma fu", "%CV Brain fu")),
        (concentrations, "Concentration", ("% CV Plasma Concentration", "% CV Brain Concentration")),
    ):
        require(table[0][0] == "Compounds" and all(len(r) == len(table[0]) for r in table),
                "Invalid CV table")
        rows = index(table[1:])
        for name, label in zip(("plasma", "brain"), fields):
            require(table[0].count(label) == 1, "Ambiguous CV header")
            col = table[0].index(label)
            columns[name + kind] = {i for i, row in rows.items() if reported_cv(row[col])}
    return compounds, columns


def supplement(blob, ledger, rats):
    with ZipFile(BytesIO(blob)) as archive:
        doc = ET.fromstring(archive.read("word/document.xml"))

    def text(element):
        return "".join(e.text or "" for e in element.findall(".//{*}t")).strip()

    tables = [[[text(c) for c in row.findall("./{*}tc")] for row in table.findall("./{*}tr")]
              for table in doc.findall(".//{*}tbl")]
    notes = [text(p) for p in doc.findall("./{*}body/{*}p")]
    require(len(tables) == 5 and any("replicates were greater than 1" in s for s in notes)
            and any("replicates were below the limit of quantification" in s for s in notes),
            "Check supplement and missing value definitions")
    compounds, available = cv_index(*tables[1:4])
    paper = {graph(row[1]): k for k, row in compounds.items()}
    require(None not in paper and len(paper) == 56, "Ambiguous study graphs")
    database = [r for r in json.loads(ledger) if r["assay"] == RAT_ASSAY]
    require(len(database) == 56 and all(str(r["pubmed"]) == "31732255" and
            r["species"] == "Rattus norvegicus" and r["endpoint"] == "unbound" and
            r["qualifier"] == "=" for r in database), "Wrong source assay or qualifier")
    mapped = {graph(r["structure"]) for r in database}
    require(None not in mapped and len(mapped) == 56, "Ambiguous database graphs")
    matched = {paper[g] for g in mapped & paper.keys()}
    complete = set.intersection(*available.values())
    comparison = {paper[r["graph"]] for r in rats if str(r["pubmed"]) == "19764786"
                  and r["graph"] in mapped and r["graph"] in paper}
    require(comparison == {"55"}, "Unexpected overlap with four-hour study")
    return dict(assay=RAT_ASSAY, source=SUPPLEMENT, sha256=OROZCO,
                reportedCompounds=len(paper), databasePointValues=len(mapped),
                exactGraphs=len(matched), allFourCVs=len(complete),
                exactGraphsWithAllFourCVs=len(matched & complete),
                numericalCVs={k: len(v) for k, v in available.items()},
                missingBrainConcentrationCVs=len(paper) - len(available["brainConcentration"]),
                matchedMissingBrainConcentrationCVs=len(matched - available["brainConcentration"]),
                comparisonIndex=55,
                comparisonHasBrainConcentrationCV="55" in available["brainConcentration"],
                limitation="Missing brain concentration CV indicates some samples below quantification. "
                           "Missing fraction CV indicates some replicates above one. "
                           "Neither supplies a numerical limit on the ratio.")


def audit(root):
    require(root.is_dir() and not root.is_symlink(), "Use local staged public inputs only")
    digest = json.loads(LEDGER.read_text())["ledger"]
    ledger = verified(root / "assays-local.json", digest)
    literature = json.loads(verified(root / "rat-papers.json", PAPERS))
    screened, _ = exposure(dict(ledger=ledger))
    rats = [r for r in screened if r["species"] == "Rattus norvegicus" and r["endpoint"] == "unbound"]
    groups = grouping(rats, lambda r: r["graph"])
    selected = [g for g in groups.values() if len({r["document"] for r in g}) > 1]
    result = summarize(selected, literature)
    require((len(rats), len(groups), len(selected)) == (504, 448, 17), "Changed graph denominator")
    return dict(schema="oxiranyl-rat-repeat-audit/1", dataSource="ChEMBL 37, EMBL-EBI, CC BY-SA 3.0",
                metadataSource="Europe PMC MED, 28 Dec 2026", query=literature["request"]["queryString"],
                orozco=supplement(verified(root / "orozco.docx", OROZCO), ledger, rats),
                metadataDigest=PAPERS, ledger=digest, admitted=0, independentReplicationVerified=0,
                scope="Post hoc literature screen. Name matches can indicate author overlap. Neither different names nor similar values establish independent replication.",
                **result)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Supply the public input directory")
    print(json.dumps(audit(Path(sys.argv[1])), indent=2, sort_keys=True))
