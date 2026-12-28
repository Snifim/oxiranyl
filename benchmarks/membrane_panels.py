"""Public panel lineage, with separate endpoints, study labels and nominal doses.

All inputs are pinned. No network requests, predictions or record exports.
"""
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from benchmarks import bbb_atlas as atlas
from benchmarks.bbb_atlas import require, verified, worksheet

MDR, BCR, BIO = "MDR1/Pgp", "BCRP", "Biogen MDR1 log"
CUT = D("2.5")
# Literal first-author labels and row indices in S2 - Supporting References.
# Typo in the BCRP sheet and abbreviated names are mapped explicitly.
SOURCES = {
    "Callegari": 2, "Carrara": 6, "Chang": 7, "Chen 2003": 8, "Chen 2005": 9,
    "Chen at el. 2009": 10, "de Souza": 11, "Eriksson": 14, "Feng 2019": 15,
    "Feng 2008": 16, "Gertz": 18, "Hellinger": 19, "Huang": 21, "Liu": 25,
    "Luo": 26, "Doan": 27, "Mahringer": 28, "Marchetti": 29, "Muenster": 30,
    "Mukkavilli": 31, "Obradovic": 33, "Park": 35, "Poirier": 37, "Polli 2008": 38,
    "Polli 2001": 39, "Simoff": 41, "Tang": 44, "Taub": 45, "Troutman & Thakker": 46,
    "Wager": 47, "Wang": 48, "Wegler": 49, "Xiao": 51, "Ye": 52, "Zhang": 53,
}
NAMES = {"Cetirizinea,c": "Cetirizinea", "Zotepined": "Zotepine"}
PAPERS = {
    "10722238": ("10.3389/fphar.2023.1291246", "2308dede5cbfc48773d2404b2672f2623f0d2858cc3e865bd5f31eff3fa9bea3"),
    "11876671": ("10.1038/s41598-025-90888-2", "1f4d2b0b4be7272f514d3da79003be06eb1befcf94923875a752c5948d7ca32f"),
    "12655371": ("10.3390/pharmaceutics17111455", "886317f0d3f536d1d914be110c89564ed9b7f0973d4d03d3a222e7cca8f64f16"),
    "10779086": ("10.3390/ijms25010479", "f13ec4f28814038001d3077f0b195e4cc5cbe3a79f1ea1ecd1d355e407c341fe"),
    "12648443": ("10.1016/j.bioorg.2025.109190", "ad13699cdaba6c5e56bea1c3edca5da7a90a568538d51c175310774351626453"),
}


def source(root, name):
    specs = json.loads(atlas.SOURCES.read_text())["files"]
    return verified(root / name, specs[name]["sha256"])


def publication(label, refs):
    author, year = label.rsplit(" ", 1)
    short = author.removesuffix(" et al.")
    idx = SOURCES.get(short, SOURCES.get(short + " " + year))
    require(idx in refs and re.fullmatch(r"\d{4}", year), "Unknown source label")
    surname = {"Doan": "Mahar Doan", "Chen at el.": "Chen", "Troutman & Thakker": "Troutman"}.get(short, short)
    ref = refs[idx]["A"]
    require(ref.startswith(surname + ",") and f"({year})" in ref, "Supporting reference changed")
    return idx


def ratio(x):
    v = D(x)
    require(v.is_finite() and v > 0, "Invalid raw ratio")
    return v


def dose(value):
    if value == "n/Ad":
        return "assumed", None
    if value in ("10 or 20c", "0.5 or 2c", "0.01 to 3c"):
        return "ambiguous", None
    require(re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value), "Unexpected concentration")
    return "single", ratio(value)


def verify_literal(formula, stored):
    require(re.fullmatch(r"\d+(?:\.\d+)?/\d+(?:\.\d+)?", formula), "Unsupported ratio formula")
    num, den = (Fraction(ratio(t)) for t in formula.split("/"))
    exact, cached, limit = num / den, Fraction(ratio(stored)), Fraction(CUT)
    require(abs(exact - cached) < Fraction(1, 10**12)
            and (exact < limit, exact == limit) == (cached < limit, cached == limit),
            "Formula cache changes ratio or classification")


def verify_formulas(book):
    with ZipFile(BytesIO(book)) as z:
        for sheet, col, expected in ((2, "D", 0), (3, "D", 3), (5, "C", 6)):
            count = 0
            t = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet}.xml"))
            for c in t.findall(".//{*}c"):
                if c.get("r").rstrip("0123456789") == col and c.find("{*}f") is not None:
                    verify_literal(c.findtext("{*}f"), c.findtext("{*}v"))
                    count += 1
            require(count == expected, "Literal division inventory changed")


def key(row):
    return (row["endpoint"], row["name"], row["source"], row["er"])


def indexed(rows):
    found = {key(r): r for r in rows}
    require(len(found) == len(rows), "Non-unique crosswalk")
    return found


def historical(archive):
    """Pair S1/S2 to S4, preserving row identity and skipping the unrelated MRP2 endpoint."""
    with ZipFile(BytesIO(archive)) as z:
        book = z.read("supplementary materials/Supplementary Materials S2.xlsx")
    verify_formulas(book)
    refs = worksheet(book, 10, "A")
    # S4 C repeats S1/S2, with literal formula cells checked above.
    s4 = worksheet(book, 5, "ABDE")
    require(s4[1]["E"] == "Assay Concentration [μM]", "Concentration units changed")
    with ZipFile(BytesIO(book)) as z:
        grid = ET.fromstring(z.read("xl/worksheets/sheet5.xml"))
        cells = [c for c in grid.findall(".//{*}c") if c.get("r").rstrip("0123456789") == "C"]
        er = {int(c.get("r")[1:]): c.findtext("{*}v") for c in cells}
        require(len(er) == len(cells), "Duplicate S4 value")
    output = []
    for sheet, endpoint, expected in ((2, MDR, 227), (3, BCR, 52)):
        chem = worksheet(book, sheet, "ABCDE")
        require([chem[1][x] for x in "ABCDE"] ==
                ["Compound Name", "ID", "SMILES", "ER", "ER Source"], "Changed ratio columns")
        entries = [v for i, v in chem.items() if i > 1 and v.get("B")]
        selected = [(n, v) for n, v in s4.items() if v.get("B") == endpoint]
        require(len(selected) == len(entries) == expected, "S4 coverage changed")
        for i, (r, (n, s)) in enumerate(zip(entries, selected, strict=True), 1):
            name = r["A"].strip()
            require(r["B"] == str(i) and NAMES.get(name, name) == s["A"].strip()
                    and r["E"] == s["D"] and ratio(r["D"]) == ratio(er[n]), "Unmatched S4 row")
            kind, amount = dose(s["E"])
            output.append(dict(endpoint=endpoint, name=s["A"].strip().casefold(), smiles=r["C"],
                               source=r["E"], ref=publication(r["E"], refs), er=ratio(r["D"]),
                               doseKind=kind, concentration=amount))
    require({r["ref"] for r in output} == set(SOURCES.values()), "Reference inventory changed")
    return indexed(output), book


def repeats(rows, endpoint):
    require(endpoint in (MDR, BCR) and all(r["endpoint"] == endpoint and r["graph"] != "" for r in rows),
            "Mixed endpoint or ratio definition")
    for r in rows:
        ratio(r["er"])
        require((r["doseKind"] == "single") == (r["concentration"] is not None), "Invalid dose link")
    groups = atlas.grouping(rows, lambda r: r["graph"])
    counts = Counter()
    for observations in groups.values():
        pairs = [(a, b) for a, b in combinations(observations, 2) if a["ref"] != b["ref"]]
        same = [(a, b) for a, b in pairs if a["concentration"] is not None
                and a["concentration"] == b["concentration"]]
        for name, subset in (("distinctReferences", pairs), ("sameNominalConcentration", same),
                             ("sameAfterGroupingPolliDoan",
                              [(a, b) for a, b in same if {a["ref"], b["ref"]} != {27, 39}])):
            counts[name] += bool(subset)
            counts[name + "SplitAt2p5"] += any((a["er"] >= CUT) != (b["er"] >= CUT) for a, b in subset)
    return dict(atlas.graph_audit(rows), failedGraphs=sum(not r["graph"] for r in rows),
                bibliographyEntries=len({r["ref"] for r in rows}),
                concentrations=dict(Counter(r["doseKind"] for r in rows)),
                ties=sum(r["er"] == CUT for r in rows), **counts)


def intersections(groups):
    sets = {k: {r["graph"] for r in rows if r["graph"]} for k, rows in groups.items()}
    return {f"{a} | {b}": len(sets[a] & sets[b]) for a, b in combinations(sorted(sets), 2)}


def content(e):
    return " ".join("".join(e.itertext()).split())


def control_ratio(t1, t2):
    pairs = []
    for table in (t1, t2):
        require(table is not None and "10−6 cm/s" in content(table.find(".//tr")[1]), "Control units changed")
        controls = {}
        for row in table.findall(".//tr"):
            name = content(row[0]).removesuffix(" †")
            if name in ("Verapamil", "Theophylline"):
                m = re.fullmatch(r"(\d+\.\d+) \(?±\s*\d+\.\d+\)?(?: \[>?[0-9.]+\])?", content(row[1]))
                require(m and name not in controls, "Missing or repeated control")
                controls[name] = ratio(m[1])
        require(len(controls) == 2, "Incomplete pair")
        pairs.append(controls)
    a, b = pairs
    return dict(orderedPanels=sum(p["Verapamil"] > p["Theophylline"] for p in pairs),
                secondOverFirst={k: str((b[k]/a[k]).quantize(D(".001"))) for k in a})


def protocols(root, other):
    articles = {}
    for k, (doi, digest) in PAPERS.items():
        xml = verified((other if k in ("10779086", "12648443") else root) / (k+".xml"), digest)
        t = ET.fromstring(xml)
        require(t.findtext('.//article-id[@pub-id-type="doi"]') == doi, "Different article")
        articles[k] = t
    for k in ("10722238", "11876671"):
        text = content(articles[k].find("body"))
        require(all(s in text for s in ("porcine brain lipid", "0.05 mM", "60-min", "0.5%",
                                         "caffeine", "progesterone", "carbamazepine")), "Protocol changed")
    require("ER ≥ 2.5" in content(articles["12655371"].find("body")), "Selection changed")
    return control_ratio(articles["10779086"].find('.//table-wrap[@id="ijms-25-00479-t005"]'),
                         articles["12648443"].find('.//table-wrap[@id="T2"]'))


def audit_references(book, mapping):
    """Reconcile article identifiers to the bibliography, without inferring unique experiments."""
    entries = mapping["entries"]
    require(mapping["schema"] == "oxiranyl-s2-references/1" and
            set(entries) == {str(x) for x in SOURCES.values()}, "Incomplete bibliography")
    for field in ("pmid", "doi"):
        require(len({r[field].casefold() for r in entries.values()}) == len(entries), "Repeated publication")
    refs = worksheet(book, 10, "A")
    year, different, absent = [], [], 0
    for idx, entry in entries.items():
        citation = refs[int(idx)]["A"].lower()
        require(entry["pmid"].isdigit() and re.fullmatch(r"10\.\d+/\S+", entry["doi"]), "Invalid ID")
        if f"({entry['year']})" not in citation:
            year.append(idx)
        if "10." not in citation:
            absent += 1
        elif entry["doi"] not in citation:
            different.append(idx)
    return dict(uniqueArticleIDs=len(entries), noDOIInCitation=absent,
                indexedDOINotVerbatim=sorted(different), yearReview=sorted(year))


def protocol_review(rows):
    """Describe candidate leads. Evidence flags concern articles, not adjudicated row labels."""
    flags = Counter()
    pairs = Counter()
    for observations in atlas.grouping(rows, lambda r: r["graph"]).values():
        refs = {tuple(sorted((a["ref"], b["ref"]))) for a, b in combinations(observations, 2)
                if a["endpoint"] == b["endpoint"] and a["ref"] != b["ref"]
                and a["concentration"] is not None and a["concentration"] == b["concentration"]}
        pairs.update(refs)
        for a, b in refs:
            if {a, b} == {30, 51}:
                flags["mouseVersusHuman"] += 1
            elif 49 in (a, b):
                flags["editedBackgroundStudy"] += 1
            elif {a, b} & {9, 16}:
                flags["normalizationReview"] += 1
            else:
                flags["otherUnverified"] += 1
    return dict(referencePairGraphLinks=sum(pairs.values()), flags=dict(flags),
                pairCounts={f"{a}-{b}": n for (a, b), n in sorted(pairs.items())})


def collection_coverage(data):
    """Availability of public measurements. Collection is not a measure of independent labs."""
    field = "LOG MDR1-MDCK ER (B-A/A-B)"
    records = list(atlas.csv_records(data, ["Internal ID", "SMILES", "CollectionName", field]))
    atlas.unique(records, "Internal ID")
    result = {}
    for r in records:
        name = r["CollectionName"].strip()
        require(name and (not r[field] or D(r[field]).is_finite()), "Unexpected collection or log ratio")
        bucket = result.setdefault(name, dict(total=0, measured=0, missing=0))
        bucket["total"] += 1
        bucket["measured" if r[field] else "missing"] += 1
    return result


def verify_index(book, cites, raw):
    """Compare an optional Europe PMC lite response with the manually checked citations."""
    expected = cites["entries"]
    observed = {}
    for r in raw["resultList"]["result"]:
        require(r["source"] == "MED" and r["id"] not in observed, "Repeated or non-MED record")
        observed[r["id"]] = r
    require(raw["hitCount"] == len(observed) == len(expected) and
            set(observed) == {r["pmid"] for r in expected.values()}, "Incorrect publication search")
    refs = worksheet(book, 10, "A")
    for key, entry in expected.items():
        pub = observed[entry["pmid"]]
        require(entry["doi"] == pub["doi"].lower() and entry["year"] == pub["pubYear"],
                "Publication metadata changed")
        ref = refs[int(key)]["A"]
        require(ref.split(",")[0].lower() in pub["authorString"].split(",")[0].lower(),
                "First author mismatch")
        prefix = re.sub("[^a-z0-9]", "", pub["title"].lower())[:27]
        require(len(prefix) == 27 and prefix in re.sub("[^a-z0-9]", "", ref.lower()),
                "Title review needed")


def audit(root, other):
    from rdkit import Chem, rdBase
    data = {n: source(root, n) for n in ("bbb.json", "bbb.csv", "shahpmc.xlsx", "biogen-pin.csv", "kotze.zip")}
    old, book = historical(data["kotze.zip"])
    citations = json.loads(Path(__file__).with_name("membrane-citations.json").read_text())
    verify_index(book, citations, json.loads((other / "indexed.json").read_text()))
    panels = {kind: atlas.membrane(data, kind) for kind in (atlas.BRAIN, atlas.NATURAL)}
    panels[BIO], stats = atlas.biogen(data)
    stats["byCollection"] = collection_coverage(data["biogen-pin.csv"])
    require(sum(r["measured"] for r in stats["byCollection"].values()) == stats["rows"],
            "Availability denominator changed")
    transport = {BIO: stats}
    for kind in (MDR, BCR):
        panels[kind] = [dict(r, graph=atlas.graph(r["smiles"])) for r in old.values()
                        if r["endpoint"] == kind]

    for name, rows in panels.items():
        graphs = {r["graph"] for r in rows if r["graph"]}
        unresolved = {
            g for g in graphs if any(s.specified == Chem.StereoSpecified.Unspecified
                                     for s in Chem.FindPotentialStereo(Chem.MolFromSmiles(g)))
        }
        if name in (MDR, BCR):
            transport[name] = repeats(rows, name)
            clean = [r for r in rows if r["graph"] and r["graph"] not in unresolved and "." not in r["graph"]]
            transport[name]["singleComponentNoStereoFlag"] = repeats(clean, name)
            transport[name]["protocolReviewAfterScreen"] = protocol_review(clean)
        transport.setdefault(name, atlas.graph_audit(rows))["graphsWithUnspecifiedStereo"] = len(unresolved)
    return dict(schema="oxiranyl-membrane-audit/1", rdkit=rdBase.rdkitVersion,
                papers={k: dict(doi=v[0], sha256=v[1]) for k, v in PAPERS.items()},
                bibliography=audit_references(book, citations),
                panelCounts=transport, graphIntersections=intersections(panels),
                ncats=atlas.compare_brain(panels[atlas.BRAIN], panels[atlas.NATURAL]),
                outsideControls=protocols(root, other), admitted=0)


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, sort_keys=True))
