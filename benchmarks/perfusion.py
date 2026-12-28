"""Offline post hoc consistency checks for Smith et al. Tables 2 and 3.

Only aggregates leave the parser. Rounded agreement is not independent evidence.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from statistics import median
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

DOI = "10.1186/s12987-024-00584-y"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11650849.1/"
SOURCES = {
    "11650849.xml": ("795122eecc03fe3c983e7a5c1c6d736b42290f8ea021aeef255a9381e6d374b6",
                     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11650849/fullTextXML"),
    "perf.pdf": ("a15e3664c4d034ae4896bc799f95444830ca7869083f3469791242368c0476b6", PMC+"PMC11650849.1.pdf"),
    "perf.txt": ("220db8d3a7537605b8164f9abedd18c083a39b3670923fc4c2903d73ff3b0329",
                 "Local text from perf.pdf, pdfplumber 0.11.9, page.extract_text()"),
    "perfusion.xlsx": ("8710d4b07d0f96523b9ce65df0365c12121a3deaebc40389227bb58d8463808c",
                       PMC+"12987_2024_584_MOESM1_ESM.xlsx"),
}
# Public, source-specific reading notes, kept separate from computed table counts.
# These are retrospective dispositions, not an exhaustive systematic review.
COMPARATORS = [
    ("Same paper", "https://doi.org/10.1186/s12987-024-00584-y", "Full text and tables",
     "The four diazepam estimates include different flow and protein conditions in one study. "
     "Table 7 compares half-times, a different endpoint."),
    ("Earlier compilation", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3034772/", "Selection methods and Table I",
     "The 282 selected values cover 108 molecules. Inhibited or knockout and wild-type observations "
     "can share compounds across groups. Verify original cohorts and transporter state."),
    ("Uptake rate", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4638185/", "Results, Figure 3 and Table 1",
     "The sucrose study compares inflammatory pain with controls using a time slope. "
     "Neither an intervention nor an uptake clearance alone replicates permeability."),
    ("Flow marker", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3787228/", "Reported clearance comparison",
     "The glyburide study cites diazepam uptake clearance as a flow marker. "
     "It does not supply a separate flow-corrected diazepam permeability estimate in that comparison."),
    ("Tracer identity", "https://pubmed.ncbi.nlm.nih.gov/28238901/", "Abstract",
     "A rat study found radiolabel that did not represent intact sucrose. "
     "This raises an analytical check without establishing contamination in the surveyed data."),
    ("Sampling matrix", "https://pubmed.ncbi.nlm.nih.gov/30115645/", "Abstract",
     "In mice, microdialysate and whole tissue gave different tracer interpretations. "
     "Resolve analyte identity and sampling matrix before pooling."),
]
COLUMNS = {
    2: ["Solute", "Log Poct", "Log Doct pH=7.4", "MW", "fn (%)", "PcS (mL/s/g)", "SD or SE",
        "CV (%)", "N", "Analysis", "Method"],
    3: ["Solute", "PoS (mL/s/g)", "Log PoS", "Pc (cm/s)", "Po(cm/s)", "Log Pc", "Log Po"],
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def printed(s, *, signed=False):
    """Closed rounding interval from the final displayed digit, including exponent."""
    s = s.replace("−", "-")
    require(re.fullmatch(r"-?\d{1,8}(?:\.\d{1,12})?(?:E[+-]?\d{1,2})?", s), "Expected a printed decimal")
    x = D(s)
    half = D("0.5").scaleb(x.as_tuple().exponent)
    require(signed or x > 0, "Expected positive measurement")
    return x - half, x + half


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def scale(a, c):
    return a[0] * c, a[1] * c


def product(a, b):
    return a[0] * b[0], a[1] * b[1]


def agrees_log(x, text):
    # Decimal.log10 is correctly rounded. Expand one unit to avoid an inward cut.
    return overlaps((x[0].log10().next_minus(), x[1].log10().next_plus()), printed(text, signed=True))


def text(node):
    return " ".join("".join(node.itertext()).split())


def extract(table, number, pages):
    header = [text(c) for c in table.findall(".//thead/tr/*")]
    require(header == COLUMNS[number], "Source column or unit changed")
    rows = [[text(c) for c in row.findall("td")] for row in table.findall(".//tbody/tr")]
    # Only normalize whitespace and nonbreaking hyphens in the PDF text.
    def compact(s):
        return " " + " ".join(s.replace("‑", "-").split()) + " "
    proof = compact(pages)
    for row in rows:
        require(len(row) == len(header) and row[0], "Misaligned row")
        require(proof.count(compact(" ".join(row))) == 1, "PDF correspondence failure")
    require(len(rows) == 78, "Changed series size")
    return rows


def indexed(rows):
    index = {r[0].casefold(): r for r in rows}
    require(len(index) == len(rows) and "" not in index, "Missing or repeated name")
    return index


def evaluate(series, derived):
    with localcontext() as ctx:
        ctx.prec = 50
        return _evaluate(series, derived)


def _evaluate(series, derived):
    for table, rows in [(2, series), (3, derived)]:
        require(rows and all(len(r) == len(COLUMNS[table]) for r in rows), "Empty or misaligned table")
    a, b = indexed(series), indexed(derived)
    checks = {}
    coverage = Counter()
    per_row = {}
    def record(key, match):
        if not key.startswith("cv"):
            per_row[key] = match
        d = checks.setdefault(key, dict(compatible=0, review=0, unassessed=0))
        d["unassessed" if match is None else "compatible" if match else "review"] += 1

    sample, fluids = [], Counter()
    fractions = {}
    for name, row in a.items():
        if row[4]:
            fraction = printed(row[4])
            require(D(row[4].replace("−", "-")) <= 100, "Neutral percentage above 100")
            fractions[name] = (fraction[0]/100, min(fraction[1]/100, D(1)))
        mean, spread, cv = map(printed, row[5:8])
        require(re.fullmatch(r"[1-9][0-9]*", row[8]), "Invalid sample count")
        n = int(row[8])
        require(n >= 2, "Invalid reported N")
        sample.append(n)
        fluid = row[10].split(" ")[0]
        require(fluid in {"S", "AB", "S+AB", ""}, "Unrecognized perfusate")
        fluids[fluid or "missing"] += 1
        # Conditional arithmetic only. SD/SE and the sampling unit cannot be inferred.
        record("cvAssumingSD", overlaps(scale(spread, 100), product(cv, mean)))
        root = D(n).sqrt()
        se_as_sd = product(spread, (root.next_minus(), root.next_plus()))
        record("cvAssumingSE", overlaps(scale(se_as_sd, 100), product(cv, mean)))

    for name, row in b.items():
        per_row.clear()
        pos, pc, po = map(printed, (row[1], row[3], row[4]))
        record("logPoS", agrees_log(pos, row[2]))
        record("logPc", agrees_log(pc, row[5]))
        record("logPo", agrees_log(po, row[6]))
        record("PoToPoS", overlaps(scale(po, 100), pos))
        source = a.get(name)
        pcs = printed(source[5]) if source else None
        record("PcToPcS", overlaps(scale(pc, 100), pcs) if pcs else None)
        neutral = fractions.get(name)
        record("neutralPc", overlaps(product(po, neutral), pc) if neutral else None)
        record("neutralPcS", overlaps(product(pos, neutral), pcs) if neutral else None)

        require(len(per_row) == 7, "Changed set of conversions")
        incomplete = None in per_row.values()
        review = False in per_row.values()
        coverage[(incomplete, review)] += 1

    for d in checks.values():
        d["assessed"] = d["compatible"] + d["review"]
    return dict(table2=len(a), table3=len(b), namesExact=len({r[0] for r in series} & {r[0] for r in derived}),
                namesCasefolded=len(a.keys() & b.keys()), absentNeutral=sum(not r[4] for r in series),
                jointChecks=dict(completeCompatible=coverage[False, False],
                                 completeWithFlag=coverage[False, True],
                                 incompleteWithoutFlag=coverage[True, False],
                                 incompleteWithFlag=coverage[True, True],
                                 scope="Table 3 rows across seven transformations, excluding both CV scenarios."),
                missingLink=len(b.keys() - a.keys()),
                linkedWithoutNeutral=sum(not a[name][4] for name in a.keys() & b.keys()),
                fluids=fluids, sampleN=dict(min=min(sample), median=median(sample), max=max(sample)),
                checks=checks)


def audit(folder):
    def checked(name):
        path = folder / name
        require(path.is_file() and not path.is_symlink() and path.resolve().parent == folder.resolve(),
                "Missing or linked audit input")
        require(path.stat().st_size <= 16 * 1024 * 1024, "Unexpected source size")
        body = path.read_bytes()
        require(sha256(body).hexdigest() == SOURCES[name][0], "Review changed bytes of " + name)
        return body

    require(folder.is_dir() and not folder.is_symlink(), "Expected local source directory")
    xml = ET.fromstring(checked("11650849.xml"))
    require(text(xml.find('.//article-id[@pub-id-type="doi"]')) == DOI, "Wrong article")
    require(checked("perf.pdf").startswith(b"%PDF"), "Unexpected article file")
    pages = checked("perf.txt").decode().split("---p")
    def proof(start):
        require(all(pages[i].startswith(f"{i}---\n") for i in (start, start+1)), "Page mismatch")
        return "\n".join(pages[start:start+2])
    tables = {text(t.find("label")): t for t in xml.findall(".//table-wrap")}
    require(len(tables) == 7, "Changed table inventory")
    series = extract(tables["Table 2"], 2, proof(21))
    derived = extract(tables["Table 3"], 3, proof(23))
    summary = evaluate(series, derived)
    require("125 solutes" in text(xml.find(".//abstract")) and "50 additional solutes" in text(xml),
            "Review historical denominators")
    require("SD or SE" in text(tables["Table 2"]) and "average of the different studies" in text(tables["Table 3"]),
            "Check study aggregation")
    with ZipFile(BytesIO(checked("perfusion.xlsx"))) as book:
        strings = [text(s) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        header = {c.get("r"): strings[int(c.findtext("{*}v"))]
                  for c in sheet.findall('.//{*}row[@r="3"]/{*}c') if c.get("t") == "s"}
        require(header["M3"] == "FLOW*" and header["P3"] == "Tracer", "Unexpected supplement")
    times = Counter()
    for tr in tables["Table 7"].findall(".//tbody/tr"):
        cells = [text(c) for c in tr.findall("td")]
        if cells[0]:
            label = cells[-1]
            require("Our Lab" in label or "[" in label, "Missing time source")
            times["internal" if label == "Our Lab" else "mixed" if "Our Lab" in label else "externalCitation"] += 1
    return dict(schema="oxiranyl-perfusion-audit/1", citation="Smith et al. 2024", doi=DOI,
                sourceLicense="CC BY 4.0", adaptations="Table extraction, name linkage and arithmetic audit",
                sources={k:dict(sha256=v[0], source=v[1]) for k,v in SOURCES.items()},
                comparatorReview=[dict(label=label, url=url, evidence=level, reason=reason,
                                       matchedReplicationVerified=False)
                                  for label, url, level, reason in COMPARATORS],
                reviewScope="Selected public contrasts only. Manual reading notes separate from calculated checks.",
                verification="Pinned XML table headers and 156 printed PDF row sequences. Supplement header only.",
                sourceLicenseUrl="https://creativecommons.org/licenses/by/4.0/",
                abstractSolutes=125, discussionAdditionalSolutes=50,
                table5Rows=len(tables["Table 5"].findall(".//tbody/tr")), table7HalfTimeSource=times,
                endpoint="Cerebrovascular permeability-surface area product", units="mL/s/g",
                pH=7.4, assumedSurfaceAreaCm2PerG=100,
                scope="Post hoc audit of printed precision. A compatible transformation is not a replicate.",
                interpretation="The abstract, additional arms and series selected for little evidence of active efflux "
                               "have different denominators. Species, dispersion type and transporter contributions "
                               "are unresolved by row. PcS alone establishes neither uptake clearance nor unbound partition.",
                denominator="Table 2 for conditional CV arithmetic. Table 3 for logarithms and surface/neutral conversions.",
                comparison="Closed half-unit intervals on the last printed digit. Case-folded names only. No imputation.",
                independentReplicationsVerified=0, admittedForTraining=0, admittedForValidation=0,
                primary="0.24", **summary)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Run with the pinned local perfusion source directory")
    print(json.dumps(audit(Path(sys.argv[1])), sort_keys=True, indent=2, allow_nan=False))
