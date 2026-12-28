"""Retrospective cross-check on the public Dagenais 2009 perfusion tables.

No network, model inputs or row export. Only the source extraction needs pdfplumber.
"""
from decimal import Decimal as D, localcontext
from hashlib import sha256
from io import BytesIO
import math
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

from benchmarks.perfusion import DOI, SOURCES, indexed, overlaps, printed, product, require, text

PDF = "https://www.richardbeliveau.org/wp-content/uploads/245.Dagenais.pdf"
DIGEST = "eda34749eb0423e05cdc8d32de836c66dae8e3ee31463a8cac3d976625751a8c"
FLOW = D(430)
HISTORICAL = D(255)
DIVISOR = D(6000)  # mL per 100 g per minute to mL per g per second.
HEADER = "Compound Wild-typeKin(mL/100g/min) SD PgpmutantKin(mL/100g/min) SD Pgpeffect Tperf(s) Cperf(!M)"
ALIAS = {"p-F-Phe(D)": "p-F-d-phenylalanine"}


def log_ps(kin, flow=FLOW):
    """Enclose log10 PS (mL/g/s) conditional on the specified source flow. No clipping."""
    with localcontext() as ctx:
        # printed() limits the decimal exponent to at least -111. Keep tiny uptake
        # resolvable against 430 even after taking a complement close to one.
        ctx.prec = 160
        require(isinstance(flow, D) and flow in (FLOW, HISTORICAL), "Unexpected flow scenario")
        lo, hi = printed(kin)
        require(lo > 0, "Rate must be positive")
        if hi >= flow:
            return None
        q_lower = ((flow - hi) / flow).next_minus()
        q_upper = ((flow - lo) / flow).next_plus()
        require(0 < q_lower <= q_upper < 1, "Unresolved complement")
        lower = (q_upper.ln().copy_negate().next_minus() * flow).next_minus()
        upper = (q_lower.ln().copy_negate().next_plus() * flow).next_plus()
        return ((lower / DIVISOR).next_minus().log10().next_minus(),
                (upper / DIVISOR).next_plus().log10().next_plus())


def duration(method, seconds):
    match = re.fullmatch(r"S (\d+)(?:–(\d+))? s", method)
    if not match:
        return None
    start, end = int(match[1]), int(match[2] or match[1])
    require(0 < start <= end, "Unexpected timing")
    return start <= seconds <= end


def counts(values):
    return dict(total=len(values), compatible=values.count(True), review=values.count(False),
                unassessed=values.count(None))


def compare(pairs, derived, recent):
    with localcontext() as ctx:
        ctx.prec = 160
        return _compare(pairs, derived, recent)


def _compare(pairs, derived, recent):
    require(pairs and derived and recent, "No rows")
    require(all(len(r) == 8 for r in pairs) and all(len(r) == 2 for r in derived)
            and all(len(r) == 11 for r in recent), "Unexpected row width")
    uptake = indexed(pairs)
    indexed(derived)
    series = indexed(recent)
    branches = {key: dict(atOrAboveHistorical=0, meanAtOrAboveAssumption=0,
                          meanPlusSDAtOrAboveAssumption=0, inversionUnavailable=0)
                for key in ("wildType", "deficient")}
    effects, conversions, times = [], [], []
    for key, row in uptake.items():
        wild, wild_sd, mutant, mutant_sd, effect, seconds, concentration = row[1:]
        require(re.fullmatch(r"[1-9][0-9]*", seconds), "Unexpected perfusion duration")
        printed(concentration)
        effects.append(overlaps(product(printed(wild), printed(effect)), printed(mutant)))
        for label, value, sd in (("wildType", wild, wild_sd), ("deficient", mutant, mutant_sd)):
            printed(sd)
            bound = log_ps(value)
            mean = D(value.replace("−", "-"))
            point = branches[label]
            point["atOrAboveHistorical"] += mean >= HISTORICAL
            point["meanAtOrAboveAssumption"] += mean >= FLOW
            point["meanPlusSDAtOrAboveAssumption"] += mean + D(sd.replace("−", "-")) >= FLOW
            point["inversionUnavailable"] += bound is None
        if key in series:
            times.append(duration(series[key][-1], int(seconds)))
    alternatives = []
    names = set()
    aliases = 0
    for name, observed in derived:
        key = ALIAS.get(name, name).casefold()
        require(key not in names, "Ambiguous derived name")
        names.add(key)
        aliases += name in ALIAS
        observation = printed(observed, signed=True)
        converted = log_ps(uptake[key][3]) if key in uptake else None
        conversions.append(overlaps(observation, converted) if converted is not None else None)
        alt = log_ps(uptake[key][3], HISTORICAL) if key in uptake else None
        alternatives.append(overlaps(observation, alt) if alt is not None else None)
    def category(flag):
        return "unassessed" if flag is None else "compatible" if flag else "review"
    transitions = {}
    for before, after in zip(conversions, alternatives, strict=True):
        key = category(before) + "/" + category(after)
        transitions[key] = transitions.get(key, 0) + 1
    return dict(genotypePairs=len(uptake), clearanceRatio=counts(effects), flowChecks=branches,
                studyLogPs=counts(conversions), explicitNameAliases=aliases,
                postHocHistorical=dict(studyLogPs=counts(alternatives), transitions430to255=transitions,
                                       scope="Exploratory sensitivity only. Never choose a separate flow by row."),
                noUptakePair=len(names - uptake.keys()), noDerivedRow=len(uptake.keys() - names),
                smithTable2=len(series), sharedCasefoldedNames=len(times), durationInRange=counts(times),
                matchedIndependentReplicationsVerified=0, trainingAdmissions=0, validationAdmissions=0)


def published_values(page, continuation=False):
    """Read the observed column of reference b. Retain detached negative glyphs."""
    words = page.extract_words()
    if continuation:
        # Page 12 is rotated relative to page 11. Rotate coordinates into reading order.
        points = [(page.height - w["bottom"], w["x0"], w["text"][::-1]) for w in words]
        columns = [(366, 319)]
    else:
        points = [(w["x0"], w["top"], w["text"]) for w in words]
        columns = [(358, 308), (717, 643)]
    result = []
    for x, y, token in points:
        if token != "b":
            continue
        col = next(((ref, obs) for ref, obs in columns if abs(x - ref) < 0.8), None)
        require(col, "Unexpected source marker")
        left, right = (0, 375) if x < 375 else (375, 740)
        cells = sorted((cx, t) for cx, cy, t in points if left < cx < right and abs(cy-y) < .6)
        fields = [t for _, t in cells]
        require(len(fields) == 8 and fields[1:5] == ["Mouse", "mdr1a(", "/", ")"]
                and fields[-1] == "b", "Unresolved genotype or reference")
        value_x, value = cells[-2]
        require(abs(value_x - col[1]) < .9, "Wrong log column")
        # In this PDF the minus font has a +4.48 pt offset from the number.
        # The previous row is -4.09 pt away. Nearest-neighbour would be wrong.
        signs = [(cx, t) for cx, cy, t in points if left < cx < right and 4.25 < cy-y < 4.7]
        require(sum(t == "−−" for _, t in signs) == 1 and
                sum(t == "−" and 4.5 < value_x-cx < 5.5 for cx,t in signs) == 1,
                "Unresolved mutant or log sign")
        require(re.fullmatch(r"[0-9]+\.[0-9]{2}", value), "Unexpected observed log")
        result.append([fields[0], "-" + value])
    return result


def checked(path, digest):
    require(path.is_file() and not path.is_symlink() and path.stat().st_size < 16_777_216, "Missing or linked input")
    body = path.read_bytes()
    require(sha256(body).hexdigest() == digest, "Review changed source")
    return body


def read(pdf, xml):
    import pdfplumber
    require(pdfplumber.__version__ == "0.11.9", "Review reader version")
    article = ET.fromstring(checked(xml, SOURCES["11650849.xml"][0]))
    require(text(article.find('.//article-id[@pub-id-type="doi"]')) == DOI, "Wrong comparator")
    tab, = (t for t in article.findall(".//table-wrap") if text(t.find("label")) == "Table 2")
    recent = [[text(c) for c in row.findall("td")] for row in tab.findall(".//tbody/tr")]
    with pdfplumber.open(BytesIO(checked(pdf, DIGEST))) as doc:
        require(len(doc.pages) == 17, "Unexpected article length")
        pg = doc.pages
        table = pg[9].extract_text().splitlines()
        require(table[1] == "Table2" and table[3] == HEADER, "Changed header or unit")
        pairs = [line.split() for line in table[4:23]]
        require("logPS(obs)(mL/g/s)" in pg[10].extract_text(), "Check training table units")
        values = published_values(pg[10]) + published_values(pg[11], True)
    require((len(pairs), len(values), len(recent)) == (19, 18, 78), "Changed table inventory")
    return pairs, values, recent


def confirm_forward(pairs, derived, summary):
    """Recheck the pinned, moderate-range inputs in the opposite direction."""
    uptake = indexed(pairs)
    transitions = {}
    for name, log_value in derived:
        rate = printed(uptake[ALIAS.get(name, name).casefold()][3])
        obs = printed(log_value, signed=True)
        flags = []
        for f in (430, 255):
            if rate[1] >= f:
                flags.append("unassessed")
                continue
            predicted = [-f * math.expm1(-10**float(x) * 6000 / f) for x in obs]
            margin = min(float(rate[1]) - predicted[0], predicted[1] - float(rate[0]))
            require(abs(margin) > 1e-10, "Forward comparison too close to a rounding boundary")
            flags.append("compatible" if margin > 0 else "review")
        transition = "/".join(flags)
        transitions[transition] = transitions.get(transition, 0) + 1
    require(transitions == summary["postHocHistorical"]["transitions430to255"],
            "Forward check disagrees with inverse calculation")


def run(pdf, xml):
    pairs, derived, recent = read(pdf, xml)
    summary = compare(pairs, derived, recent)
    require(summary["noUptakePair"] == 0 and summary["noDerivedRow"] == 1
            and summary["explicitNameAliases"] == 1, "Unresolved article linkage")
    confirm_forward(pairs, derived, summary)
    return dict(schema="oxiranyl-perfusion-transfer/1",
                source=dict(doi="10.1016/j.ejps.2009.06.009", pdf=PDF, sha256=DIGEST, reader="pdfplumber 0.11.9"),
                comparator=dict(doi=DOI, sha256=SOURCES["11650849.xml"][0]),
                units="Kin in mL/100 g/min. PS in mL/g/s before taking log10.",
                flowAssumption=int(FLOW), historicalMarker=int(HISTORICAL), timeMassDivisor=int(DIVISOR),
                scope="Retrospective arithmetic and protocol screen. Conditional on a fixed assumed flow. "
                      "SD stress checks are descriptive. Neither distinct genotypes nor derived values count as replication.",
                forwardArithmetic="Matched paired counts by mapping printed log PS back to clearance with expm1.",
                primary="0.24", **summary)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Provide the pinned Dagenais PDF and Smith XML")
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, sort_keys=True, allow_nan=False))
