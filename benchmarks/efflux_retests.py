"""Trace the Kotze MDCK retests without inflating counts by historical links."""
from collections import Counter, defaultdict
from decimal import Decimal as D
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile

from benchmarks.membrane_panels import (
    BCR, CUT, MDR, historical, indexed, key, ratio, require, source, worksheet,
)

PDF = "97ad94e986d4d3cc6c6d6ce6c0a26985d3d15aa64c5a2d61a15f1794280bc349"
# Article, Results, paragraph describing Figure 4. Keep separate from workbook codes.
TEXT_EXCLUSIONS = {"gefitinib", "lopinavir", "ritonavir", "zotepine", "dasatinib"}


def interval(printed):
    value = ratio(printed)
    half = D(5).scaleb(value.as_tuple().exponent - 1)
    require(value > half, "Rounding spans zero")
    return value - half, value + half


def compatible(ab, ba, er):
    """Could B→A divided by A→B give the reported ratio? Closed rounding intervals."""
    alo, ahi = interval(ab)
    blo, bhi = interval(ba)
    elo, ehi = interval(er)
    return blo <= ahi * ehi and bhi >= alo * elo


def section_five(data):
    import pdfplumber
    require(pdfplumber.__version__ == "0.11.9" and sha256(data).hexdigest() == PDF,
            "Review source or PDF reader")
    with pdfplumber.open(BytesIO(data)) as doc:
        page = doc.pages[10]
        cells = page.extract_table()
        require("a One replicate only" in page.extract_text() and len(cells) == 21
                and cells[0][:2] == ["Compound", "Conc.\n[μM]"] and cells[0][-1] == "ER"
                and cells[1][5] == "A B" and cells[1][10] == "B A", "Changed PDF layout")
    fresh = {}
    for row in cells[3:]:
        require(len(row) == 13 and all(re.fullmatch(r"[0-9]+ ± [0-9.]+", row[i]) for i in (2, 7)),
                "Incomplete permeability measurement")
        one = row[0] == "Clomipraminea"
        name = "clomipramine" if one else row[0].casefold()
        require(name not in fresh and name.isalpha(), "Duplicate or malformed retest")
        ab, ba = (row[i].split()[0] for i in (2, 7))
        rec = [ratio(row[i].removeprefix("⟶\n")) for i in (4, 9)]
        fresh[name] = dict(er=ratio(row[-1]), concentration=ratio(row[1]), one=one,
                           compatible=compatible(ab, ba, row[-1]), recovery=rec)
    require(sum(x["one"] for x in fresh.values()) == 1, "Check replicate footnote")
    return fresh


def series(rows):
    groups = defaultdict(list)
    for name, value, ab, ba, er in rows:
        groups[name].append((ratio(value), ratio(er), compatible(ab, ba, er)))
    varied = collisions = same_split = checked = 0
    for observations in groups.values():
        levels = defaultdict(set)
        for conc, er, ok in observations:
            levels[conc].add(er >= CUT)
            checked += ok
        require(len(levels) > 1, "Single concentration is not a series")
        collisions += len(observations) - len(levels)
        same_split += sum(len(v) == 2 for v in levels.values())
        varied += any(d != e and len(a | b) > 1 for d, a in levels.items() for e, b in levels.items())
    return dict(compounds=len(groups), rows=len(rows), extraRowsAtSameConcentration=collisions,
                sameConcentrationSplitLevels=same_split, differentConcentrationsSpan2p5=varied,
                directionalRatiosCompatible=checked)


def section_six(data):
    import pdfplumber
    require(pdfplumber.__version__ == "0.11.9" and sha256(data).hexdigest() == PDF,
            "Review series source")
    with pdfplumber.open(BytesIO(data)) as doc:
        table = [[c for c in r if c] for r in doc.pages[11].extract_table()]
    require(len(table) == 47 and table[0][1] == "Conc.a\n[μM]" and table[0][-1] == "ER"
            and table[1] == ["A B", "B A"], "Unexpected series table")
    measurements = []
    name = None
    for line in table[3:]:
        if len(line) == 9:
            name, *line = line
        require(name and name.isalpha() and len(line) == 8, "Unrecognized concentration row")
        measurements.append((name, line[0], line[1], line[4], line[7]))
    require(len({r[0] for r in measurements}) == 7, "Incorrect series boundaries")
    return series(measurements)


def outliers(book):
    rows = worksheet(book, 7, "ABCDHK")
    require(rows[1]["H"] == "MDCK-MDR1 ER (this study)" and rows[1]["K"] == "Reclassification",
            "Unrecognized retest table")
    found = []
    for i, r in rows.items():
        if i == 1 or not r.get("B"):
            continue
        require(r["B"] in (MDR, BCR) and (not r.get("H") or r["B"] == MDR),
                "Retest under wrong endpoint")
        status = " ".join(r.get("K", "").split())
        require(status in ("", "Excluded", "Not outlier", "Not outlier (Non-significant ER)",
                           "Borderline compound"), "Unknown reclassification")
        found.append(dict(endpoint=r["B"], name=r["A"].strip().casefold(), er=ratio(r["C"]),
                          source=r["D"], status=status, measured=ratio(r["H"]) if r.get("H") else None))
    return indexed(found)


def comparisons(fresh, linked, selected):
    records = [v for name in selected for v in linked[name]]
    cond = Counter()
    for r in records:
        code = r["doseKind"]
        if code == "single":
            code = "matched" if fresh[r["name"]]["concentration"] == r["concentration"] else "different"
        cond[code] += 1
    # Comparisons on this selected set are descriptive, never a performance estimate.
    return dict(retests=len(selected), literatureLinks=len(records), linkedConcentrations=dict(cond),
                linkedReferences=len({r["ref"] for r in records}),
                below2p5=sum(fresh[n]["er"] < CUT for n in selected),
                equal2p5=sum(fresh[n]["er"] == CUT for n in selected),
                above2p5=sum(fresh[n]["er"] > CUT for n in selected))


def reconcile(old, flags, fresh):
    require(flags.keys() <= old.keys(), "Missing S4 match")
    linked = defaultdict(list)
    decisions = defaultdict(set)
    for link, r in flags.items():
        require(link == key(r) == key(old[link]) and r["er"] >= CUT, "Changed historical result")
        decisions[r["endpoint"], r["name"]].add(r["status"])
        if r["measured"] is None:
            continue
        name = r["name"]
        require(r["endpoint"] == MDR and name in fresh
                and abs(fresh[name]["er"] - r["measured"]) < D("1e-12")
                and (fresh[name]["er"].compare(CUT) == r["measured"].compare(CUT)),
                "Retest not traceable to section 5")
        linked[name].append(old[link])
    require(set(linked) == set(fresh), "Unlinked primary measurement")
    names = {n for _, n in decisions}
    excluded = {n for (_, n), codes in decisions.items() if "Excluded" in codes}
    blank = {n for (_, n), codes in decisions.items() if "" in codes}
    kept = {n for n in fresh if not decisions[MDR, n].intersection({"", "Excluded"})} - TEXT_EXCLUSIONS
    recoveries = [v for x in fresh.values() for v in x["recovery"]]
    return dict(
        selectedRows=dict(Counter(x["endpoint"] for x in flags.values())),
        printedNames=len(names), missingDecisionRows=sum(not x["status"] for x in flags.values()),
        missingDecisionNames=len(blank), excludedNames=len(excluded),
        articleExclusionsOutsideS6=len(TEXT_EXCLUSIONS - names),
        articleExclusionsNotMarked=len(TEXT_EXCLUSIONS - excluded),
        sectionFive=dict(measurements=len(fresh), directionalRatiosCompatible=sum(x["compatible"] for x in fresh.values()),
                         singleReplicateFootnotes=sum(x["one"] for x in fresh.values()),
                         recoveryMinPercent=str(min(recoveries)), recoveryMaxPercent=str(max(recoveries))),
        allPrinted=comparisons(fresh, linked, set(fresh)),
        documentedNonexcluded=comparisons(fresh, linked, kept),
        alsoRemovingSingleReplicate=comparisons(fresh, linked, {n for n in kept if not fresh[n]["one"]}),
        independentMatchedReplicationsConfirmed=0,
    )


def audit(root):
    archive = source(root, "kotze.zip")
    old, book = historical(archive)
    with ZipFile(BytesIO(archive)) as z:
        pdf = z.read("supplementary materials/Supplementary Materials S1.pdf")
    return dict(schema="oxiranyl-mdck-retests/1", doi="10.3390/pharmaceutics17111455",
                archiveSHA256=sha256(archive).hexdigest(), pdfSHA256=PDF,
                counts=reconcile(old, outliers(book), section_five(pdf)),
                concentrationSeries=section_six(pdf))


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), indent=2, sort_keys=True))
