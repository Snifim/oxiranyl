"""Post hoc public endpoint audit. No model, network, or external cohort access.

Run from the root with local copies named in bbb-atlas-sources.json.
Only aggregate diagnostics may be exported. Matches never authorize pooling.
"""
from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from benchmarks.bbb_reporting import table

SOURCES = Path(__file__).with_name("bbb-atlas-sources.json")
PINNED = Path(__file__).with_name("bbb-sources.json")
LEDGER = Path(__file__).with_name("exposure-review-0103.json")
GI, BRAIN, NATURAL = "NCATS GI", "NCATS brain", "NCATS natural products"


def require(ok, message):
    if not ok:
        raise ValueError(message)


LEGACY = ("PAMPA.csv", "abc.xlsx", "regression.tsv", "unbound.pdf")
FILES = {"bbb.csv", "pampa.json", "bbb.json", "shahpmc.xlsx", "kotze.zip", "biogen-pin.csv",
         "friden.pdf", "recordA.json", "friden.txt", "morales.txt", "ko1.pdf", "ko2.xlsx", "ko-record.json",
         "development.json"}


def verified(path, digest):
    require(not path.is_symlink() and path.is_file(), "Expected a regular public input")
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, f"Unexpected bytes for {path.name}")
    return data


def inputs(root):
    audit = json.loads(SOURCES.read_text())
    require(audit["schema"] == "oxiranyl-bbb-atlas-sources/1" and set(audit["files"]) == FILES,
            "Unexpected input manifest")
    require(not root.is_symlink() and root.is_dir(), "Expected local public input directory")
    legacy = json.loads(PINNED.read_text())
    data = {name: verified(root / name, loc["sha256"]) for name, loc in audit["files"].items()}
    # Never enumerate the directory or open the reserved tables.
    for name in LEGACY:
        data[name] = verified(root / name, legacy[name]["sha256"])
    data["ledger"] = verified(root / "assays-local.json", json.loads(LEDGER.read_text())["ledger"])
    return data


def csv_records(data, fields, delimiter=","):
    stream = io.StringIO(data.decode("utf-8-sig"), newline="")
    for _, row in table(stream, delimiter, fields):
        yield row


def unique(rows, key):
    result = {}
    for row in rows:
        k = row[key]
        require(k and k not in result, f"Missing or repeated {key}")
        result[k] = row
    return result


def worksheet(data, sheet, fields):
    """Read only the specified columns of hash-pinned public supplements."""
    with ZipFile(io.BytesIO(data)) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
    fields = set(fields)
    result = {}
    for row in root.findall(".//{*}row"):
        n = int(row.get("r"))
        require(n > 0 and n not in result, "Repeated worksheet row")
        result[n] = record = {}
        for cell in row.findall("{*}c"):
            ref = cell.get("r")
            column = ref.rstrip("0123456789")
            if column not in fields:
                continue
            require(ref == f"{column}{n}" and column not in record, "Cell address mismatch")
            v = cell.findtext("{*}v") or ""
            formula = cell.find("{*}f")
            if formula is not None:
                # Three BCRP ratios are literal divisions. Recheck, never execute a formula.
                match = re.fullmatch(r"(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?)", formula.text or "")
                require(sheet == 3 and column == "D" and match and Decimal(match[2]) > 0,
                        "Unexpected formula")
                require(abs(Decimal(match[1]) / Decimal(match[2]) - Decimal(v)) < Decimal("1e-12"),
                        "Inconsistent cached efflux ratio")
                record["literalRatio"] = True
            if cell.get("t") == "s":
                require(v.isdigit() and int(v) < len(strings), "Invalid shared string")
                v = strings[int(v)]
            else:
                require(cell.get("t") in (None, "n"), "Unexpected cell type")
            record[column] = v.strip()
    return result


@lru_cache(maxsize=30000)
def graph(smiles):
    """Whole as-supplied graph. No salt stripping, charge or tautomer normalization."""
    from rdkit import Chem, rdBase
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles) if smiles else None
    if not mol or not mol.GetNumAtoms():
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def grouping(values, key):
    grouped = defaultdict(list)
    for x in values:
        k = key(x)
        if k is not None:
            grouped[k].append(x)
    return grouped


def graph_audit(records):
    groups = grouping(records, lambda r: r["graph"])
    return dict(rows=len(records), parsedRows=sum(map(len, groups.values())), graphs=len(groups),
                multicomponent=sum("." in g for g in groups),
                repeatedGraphs=sum(len(rr) > 1 for rr in groups.values()))


def permeability(raw):
    if raw == "N/F":
        return "unreported", None
    m = re.fullmatch(r"([<>]?)(\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?)", raw)
    require(m, "Unknown permeability qualifier")
    return {"": "exact", "<": "upperBound", ">": "lowerBound"}[m[1]], Decimal(m[2])


def threshold_call(relation, value, threshold):
    """Check published strata without interpreting bounds as points or settling ties."""
    if relation == "exact" and value != threshold:
        return value > threshold
    if relation == "lowerBound" and value >= threshold:
        return True
    if relation == "upperBound" and value <= threshold:
        return False
    return None


def membrane(data, assay):
    gi = assay == GI
    require(assay in (GI, BRAIN, NATURAL), "Unknown membrane")
    rows = []
    if assay in (GI, BRAIN):
        meta = json.loads(data["pampa.json" if gi else "bbb.json"])["PC_AssayContainer"][0]["assay"]["descr"]
        aid = 1508612 if gi else 1845228
        protocol = meta["protocol"][0]
        require(meta["aid"]["id"] == aid
                and ("gastrointestinal tract" if gi else "porcine brain lipid") in protocol
                and ("30-minute" if gi else "60-minute") in protocol, "Membrane provenance mismatch")
        csv = data["PAMPA.csv" if gi else "bbb.csv"]
        rr = list(csv_records(csv, ["PUBCHEM_RESULT_TAG", "PUBCHEM_SID", "PUBCHEM_CID",
                                    "PUBCHEM_EXT_DATASOURCE_SMILES", "PUBCHEM_ACTIVITY_OUTCOME",
                                    "Phenotype", "Permeability"]))
        require([r["PUBCHEM_RESULT_TAG"] for r in rr[:2]] == ["RESULT_TYPE", "RESULT_DESCR"],
                "Unexpected assay metadata")
        rr = rr[2:]
        unique(rr, "PUBCHEM_SID")
        unique(rr, "PUBCHEM_RESULT_TAG")
        for r in rr:
            category = r["Phenotype"]
            outcome = {"High": "Active", "Moderate": "Active", "Low": "Inactive", "N/F": "Inconclusive"}
            require(category in outcome and outcome[category] == r["PUBCHEM_ACTIVITY_OUTCOME"]
                    and r["PUBCHEM_RESULT_TAG"].isdigit() and r["PUBCHEM_CID"].isdigit()
                    and (not gi or r["Compound QC"] == "QC'ed NCATS"), "Unexpected assay coding")
            rows.append(dict(graph=graph(r["PUBCHEM_EXT_DATASOURCE_SMILES"]), category=category,
                             cid=r["PUBCHEM_CID"], raw=r["Permeability"]))
    else:
        for sheet, category in [(2, "Moderate/High"), (3, "Low")]:
            cells = worksheet(data["shahpmc.xlsx"], sheet, "BCD")
            require(cells[3]["D"] == "SMILES" and cells[3]["C"].startswith("PAMPA-BBB Pe"),
                    "Unexpected natural products sheet")
            for n, row in cells.items():
                if n > 3 and any(row.values()):
                    rows.append(dict(graph=graph(row["D"]), sample=row["B"], raw=row["C"],
                                     category=category))
        unique(rows, "sample")
    for r in rows:
        relation, value = permeability(r.pop("raw"))
        threshold = 100 if gi else 10
        call = threshold_call(relation, value, threshold)
        label = r["category"]
        r.update(relation=relation, value=value, call=call,
                 label=None if label == "N/F" else label == "High" if gi else label != "Low")
        require((label == "N/F") == (value is None), "Missingness disagreement")
    return rows


def membrane_stats(rows, threshold):
    keyed = grouping(rows, lambda r: r["graph"])
    exact = [r for r in rows if r["relation"] == "exact"]
    result = dict(graph_audit(rows), categories=Counter(r["category"] for r in rows),
                  rawRelation=Counter(r["relation"] for r in rows), boundary=threshold,
                  atBoundary=Counter(r["category"] for r in exact if r["value"] == threshold),
                  thresholdMismatches=sum(r["call"] is not None and r["call"] != r["label"] for r in rows),
                  conflictingPublishedCalls=sum(len({r["label"] for r in group} - {None}) > 1
                                                for group in keyed.values()))
    if "cid" in rows[0]:
        by_cid = grouping(rows, lambda r: r["cid"])
        result.update(cids=len(by_cid), conflictingCIDPhenotypes=sum(
            len({r["category"] for r in group} - {"N/F"}) > 1 for group in by_cid.values()))
    return result


def compare_brain(a, b):
    groups = [grouping(rows, lambda r: r["graph"]) for rows in (a, b)]
    common = groups[0].keys() & groups[1].keys()
    flags = Counter()
    for g in common:
        left, right = (d[g] for d in groups)
        if len(left) != 1 or len(right) != 1:
            flags["nonUnique"] += 1
        elif None in (left[0]["call"], right[0]["call"]):
            flags["ambiguous"] += 1
        else:
            flags["sameSide" if left[0]["call"] == right[0]["call"] else "oppositeSides"] += 1
    return dict(shared=len(common), comparisons=flags, independentLabsVerified=0)


def brain_subset(*datasets, review=None):
    """Conservative queue for manual comparison only. Same-lab overlap counts once."""
    groups = grouping([r for rows in datasets for r in rows], lambda r: r["graph"])
    counts = Counter()
    for g, rr in groups.items():
        calls = {r["call"] for r in rr}
        if "." in g:
            counts["multicomponent"] += 1
        elif None in calls:
            counts["ambiguous"] += 1
        elif len(calls) != 1:
            counts["conflicting"] += 1
        elif any(r["call"] != r["label"] for r in rr):
            counts["sourceMismatch"] += 1
        else:
            counts["above10" if True in calls else "below10"] += 1
            if review is not None:
                review[g] = True in calls
    return dict(uniqueGraphs=len(groups), firstDisposition=counts)


def efflux(data, sheet):
    with ZipFile(io.BytesIO(data["kotze.zip"])) as archive:
        book = archive.read("supplementary materials/Supplementary Materials S2.xlsx")
    raw = worksheet(book, sheet, "BCDE")
    require([raw[1][k] for k in "BCDE"] == ["ID", "SMILES", "ER", "ER Source"], "Changed ER header")
    rows = []
    for n, x in raw.items():
        if n == 1 or not any(x.values()):
            continue
        require(x["B"].isdigit() and x["E"] and Decimal(x["D"]) > 0, "Malformed ER")
        rows.append(dict(id=x["B"], graph=graph(x["C"]), er=Decimal(x["D"]),
                         source=x["E"], arithmetic=x.get("literalRatio", False)))
    unique(rows, "id")
    return rows


def repeated_rates(rows):
    # Retain every source, including multiple estimates from one source.
    groups = grouping(rows, lambda r: r["graph"])
    multi = [rr for rr in groups.values() if len({r["source"] for r in rr}) > 1]
    return dict(graph_audit(rows), sourceLabels=len({r["source"] for r in rows}),
                arithmeticRatios=sum(r["arithmetic"] for r in rows),
                multiSourceGraphs=len(multi),
                spansStudyCutoff=sum(min(r["er"] for r in rr) < Decimal("2.5") <=
                                     max(r["er"] for r in rr) for rr in multi))


def biogen(data):
    field = "LOG MDR1-MDCK ER (B-A/A-B)"
    rows = list(csv_records(data["biogen-pin.csv"], ["Internal ID", "SMILES", field]))
    unique(rows, "Internal ID")
    measured = []
    for r in rows:
        if r[field]:
            require(Decimal(r[field]).is_finite(), "Nonfinite Biogen ER")
            measured.append(dict(graph=graph(r["SMILES"])))
    return measured, dict(graph_audit(measured), releaseRows=len(rows), missing=len(rows)-len(measured))


def substrate(data, column):
    sheet = worksheet(data["abc.xlsx"], 2, "DEF")
    require(sheet[3][column] == {"E": "Pgp_substrate", "F": "BCRP_substrate"}[column],
            "Changed substrate header")
    labels = Counter()
    rows = []
    for n, row in sheet.items():
        if n <= 3:
            continue
        y = row.get(column)
        labels[y or "missing"] += 1
        if y in ("0", "1"):
            rows.append(dict(graph=graph(row["D"]), label=y))
    return rows, dict(graph_audit(rows), labels=labels)


def references(data):
    rr = list(csv_records(data["regression.tsv"], ["SMILES", "logBB", "NO.", "reference", "group"], "\t"))
    unique(rr, "NO.")
    for r in rr:
        r["graph"] = graph(r["SMILES"])
        tokens = r["reference"].rstrip("|").split("|")
        require(all(re.fullmatch(r"R\d+", t) for t in tokens), "Unexpected reference key")
        r["distinct"] = len(set(tokens))
        r["repeated"] = r["distinct"] < len(tokens)
    return rr, dict(graph_audit(rr), referenceGroups=Counter(r["group"] for r in rr),
                    repeatedCitationToken=sum(r["repeated"] for r in rr),
                    multipleCitationKeys=sum(r["distinct"] > 1 for r in rr))


def exposure(data):
    ledger = json.loads(data["ledger"])
    unique(ledger, "activity")
    screens = {}
    admitted = [r for r in ledger if r["status"] == r["identityReview"] == "screened"]
    for r in admitted:
        r["graph"] = graph(r["structure"])
        require(r["graph"] and r["qualifier"] == "=" and r["training"] is False, "Ledger drift")
    for species in ("Rattus norvegicus", "Mus musculus"):
        for endpoint in ("total", "unbound"):
            rr = [r for r in admitted if r["endpoint"] == endpoint and r["species"] == species]
            graphs = grouping(rr, lambda r: r["graph"])
            screens[f"{species} {endpoint}"] = dict(
                graph_audit(rr), documents=len({r["document"] for r in rr}),
                multiDocumentGraphs=sum(len({r["document"] for r in group}) > 1 for group in graphs.values()))
    require(sum(r["rows"] for r in screens.values()) == len(admitted), "Unknown context")
    return admitted, screens


def external_table(text):
    lines = text.split("Table S4. External dataset")[1].split("1. de Lange,")[0].splitlines()[4:]
    rows = []
    for line in lines:
        if not line or re.fullmatch(r"S\d+|---p\d+---", line):
            continue
        m = re.fullmatch(r"(.+?) (Rat|Mouse) (Microdialysis|Homogenate binding) ([0-9.]+) (.+)", line)
        require(m and Decimal(m[4]) > 0, "Unexpected Table S4 line")
        rows.append(dict(name=m[1], animal=m[2], method=m[3], reference=m[5]))
    groups = grouping(rows, lambda r: (r["name"], r["animal"], r["method"]))
    return dict(rows=len(rows), methodCounts=Counter(f"{x['animal']} {x['method']}" for x in rows),
                repeatedNameSpeciesMethod=sum(len(g) > 1 for g in groups.values()),
                repeatedRatMicrodialysis=sum(len(g) > 1 and k[1:] == ("Rat", "Microdialysis")
                                            for k, g in groups.items()))


def ratio_columns(line):
    number = r"\d+(?:\.\d+)?"
    field = rf"({number})(?: ± ({number}))? \((\d+)\)"
    # Bind all three tail fields, including the two permitted CSF censoring flags.
    match = re.search(rf" {field} {field} (?:{field}|c)$", line)
    require(match and not line[:match.start()].rstrip().endswith(("<", ">", "−", "-", "~", "≤", "≥")),
            "Qualified, missing or malformed S6 ratio")
    return [match.group(i, i+1, i+2) for i in (1, 4, 7) if match.group(i)]


def primary_table(text):
    lines = text.split("Table S6. Detailed experimental")[1].split("a Data for expressed")[0]
    lines = lines.replace("-\n", "-").splitlines()[4:]
    observations = {}
    for line in lines:
        m = re.match(r"^(.+?) (\d+) ", line)
        require(m, "Unknown S6 name or cassette")
        name = m[1].casefold()
        prior = name in ("indomethacinf", "loperamidef", "moxalactamf")
        name = name[:-1] if prior else name
        require(name not in observations, "Repeated Table S6 entry")
        # Columns after the volume are total, unbound, CSF. Never backfill from CSF.
        if name in ("cefotaxime", "sulphasalazine"):
            require((" b b b " if name == "cefotaxime" else "~ 0.002e e ") in line, "Lost S6 flag")
            observations[name] = {}
            continue
        results = ratio_columns(line)
        require(len(results) == (2 if line.endswith(" c") else 3), "Unresolved S6 columns")
        obs = dict(cassette=int(m[2]), earlier=prior, dose=Decimal(line.split()[len(m[1].split())+1]))
        for key, (value, sd, count) in zip(("total", "unbound"), results[:2], strict=True):
            require((int(count) == 1 and not sd) or (int(count) > 1 and sd and Decimal(sd) >= 0),
                    "Missing dispersion or count")
            obs[key] = Decimal(value)
            obs[key + "N"] = int(count)
        observations[name] = obs
    require(len(observations) == 43, "Unexpected S6 denominator")
    return observations


def agreement(a, b):
    """Compatibility only. Do not infer extra precision or prefer either value."""
    require(a.is_finite() and b.is_finite(), "Invalid concentration ratio")
    if a == b:
        return "Exact"
    step = Decimal(1).scaleb(max(a.as_tuple().exponent, b.as_tuple().exponent))
    return "WithinHalfStep" if abs(a - b) <= step / 2 else "Review"


def reconcile(data):
    text = data["friden.txt"].decode()
    observed = primary_table(text)
    index = json.loads(data["recordA.json"])["compound_records"]
    aliases = {"m3g": "morphine-3-glucuronide", "m6g": "morphine-6-glucuronide",
               "ethyl-phenylmalonamide": "ethyl-2-phenylmalonamide"}
    records = unique(index, "record_id")
    assays = [r for r in json.loads(data["ledger"]) if r["document"] == "CHEMBL1795238"]
    by_record = grouping(assays, lambda x: x["record"])
    require(records.keys() == by_record.keys(), "Record membership mismatch")
    matched = set()
    comparisons = Counter()
    for key, rec in records.items():
        tag = rec["compound_key"].casefold()
        name = aliases.get(tag, tag)
        require(name in observed and name not in matched, "Compound label mismatch")
        matched.add(name)
        endpoints = unique(by_record[key], "endpoint")
        expected = {"total"} if name == "sulphasalazine" else {"total", "unbound"}
        require(endpoints.keys() == expected, "S6 endpoint coverage changed")
        for endpoint, row in endpoints.items():
            require(rec["document_chembl_id"] == row["document"]
                    and rec["molecule_chembl_id"] == row["molecule"] and rec["src_id"] == row["source"]
                    and row["species"] == "Rattus norvegicus"
                    and row["assay"] == {"total": "CHEMBL1798465", "unbound": "CHEMBL1798466"}[endpoint],
                    "Wrong chemical record or assay")
            if name == "cefotaxime":
                require(row["status"] == "missing" and row["value"] is None, "Instability lost")
                comparisons["unstableMissing"] += 1
            elif name == "sulphasalazine":
                require(Decimal(row["value"]) == Decimal("0.002"), "Unexpected approximate value")
                comparisons["sourceApproximation"] += 1
            else:
                require(row["status"] == "screened" and row["qualifier"] == "=", "Unexpected S6 qualifier")
                comparisons[endpoint + agreement(observed[name][endpoint], Decimal(row["value"]))] += 1
    require(matched == set(observed), "Incomplete reference lookup")
    complete = [x for x in observed.values() if x]
    n = Counter(min(x["totalN"], x["unboundN"]) for x in complete)
    return dict(primaryRows=len(observed), numericPairs=len(complete), smallerReportedN=n,
                cassettes=len({x["cassette"] for x in complete}),
                earlierSourceFlag=sum(x["earlier"] for x in complete), comparison=comparisons,
                doseOtherThanNominal=sum(x["dose"] != 2 for x in complete),
                reportedDoseRange=[float(f(x["dose"] for x in complete)) for f in (min, max)],
                literature=external_table(text), morales=morales(data, observed))


def morales(data, observed):
    text = data["morales.txt"].decode()
    require("[3] Fridén, M et al. J. Med. Chem., 52 (2009) 6233." in text, "Source numbering changed")
    cells, matches = Counter(), Counter()
    linked = set()
    for line in text.splitlines():
        m = re.search(r" (MD|Slice|Homog) ([0-9,]+) (\w+) (YES|NO)$", line)
        if not m:
            continue
        cells[f"{m[3]} {m[1]}"] += 1
        if line.startswith("[3] "):
            # The PDF text interleaves a long label and its SMILES. Check the original name prefix.
            name = line.split()[1].casefold()
            if name.startswith("ethyl-2-phenylmalonamidce"):
                name = "ethyl-2-phenylmalonamide"
            require(name in observed and observed[name] and name not in linked
                    and m[3] == "Rat" and m[1] == "Slice", "Unresolved S2 reference")
            linked.add(name)
            matches["exact" if Decimal(m[2].replace(",", ".")) == observed[name]["unbound"]
                    else "different"] += 1
    require(sum(cells.values()) == 157 and len(linked) == 23, "Unexpected S2 coverage")
    return dict(rows=sum(cells.values()), methodCounts=cells, citedS6=len(linked), unbound=matches)


def context_flags(rr):
    """Sensitive textual flags for manual review. Absence does not prove a wild type."""
    patterns = {
        "geneticPerturbation": r"knock[\s-]*out|deficient|null mice|[−-]/[−-]|\bKO\b",
        "coTreatmentOrInhibition": r"co[- ]?admin|inhibitor|elacridar|tariquidar|cyclosporin|pretreat",
        "inVitroLanguage": r"dialysis|incubat|homogenat|slice",
    }
    counts = Counter()
    for group in grouping(rr, lambda r: r["graph"]).values():
        if len({r["document"] for r in group}) < 2:
            continue
        texts = [f"{r['method']} {r['strain'] or ''}" for r in group]
        for key, pattern in patterns.items():
            if any(re.search(pattern, t, re.I) for t in texts):
                counts[key] += 1
        if len({r["strain"] for r in group if r["strain"]}) > 1:
            counts["multipleNamedStrains"] += 1
        if any(not r["strain"] for r in group):
            counts["missingStrain"] += 1
    return counts


def rat_columns(data):
    sheet = worksheet(data["ko2.xlsx"], 7, "ADEHIOQSUW")
    expected = {"A": "DruMAP_ID", "D": "Compound_name_nosalt", "E": "SMILES", "W": "ChEMBL_ID",
                "H": "fup_rat", "I": "fubrain_rat", "O": "WT_Kpbrain", "Q": "WT_Kp,uu,brain",
                "S": "P-gp KO_Kpbrain", "U": "P-gp KO_Kp,uu,brain"}
    require(sheet[2] == expected, "Unexpected rat endpoint columns")
    rows = [v for n, v in sheet.items() if n > 2]
    require(len(rows) == 50, "Changed rat panel")
    for k in "ADW":
        unique(rows, k)
    for r in rows:
        r["name"] = r["D"].casefold()
        r["graph"] = graph(r["E"])
    return rows


def genotype_match(value, wt, ko):
    # Compare to three decimal places in the database, allowing omitted trailing zeros.
    # Be conservative if both arms could yield the same value.
    flags = tuple(abs(value - x) <= Decimal("0.0005") for x in (wt, ko))
    return {(True, False): "WT", (False, True): "KO", (True, True): "both", (False, False): "neither"}[flags]


def bound_correct(total, plasma, brain, reported):
    require(0 < plasma <= 1 and 0 < brain <= 1 and total > 0 and reported > 0, "Invalid fractions")
    expected = total * brain / plasma
    require(abs(expected - reported) <= Decimal("1e-10") * max(expected, reported),
            "Unbound ratio does not reproduce")


def genotype(data):
    rows = rat_columns(data)
    by_name = unique(rows, "name")
    by_id = unique(rows, "W")
    recomputed = Counter()
    for row in rows:
        for total, ratio in [("O", "Q"), ("S", "U")]:
            if row[ratio] != "NA":
                bound_correct(*(Decimal(row[k]) for k in (total, "H", "I", ratio)))
                recomputed[ratio] += 1
    records = unique(json.loads(data["ko-record.json"])["compound_records"], "record_id")
    activities = unique([r for r in json.loads(data["ledger"]) if r["assay"] == "CHEMBL4823491"], "record")
    require(records.keys() == activities.keys() and len(records) == 28, "Unresolved genotype roster")
    used = set()
    counts, matched = Counter(), Counter()
    for key, rec in records.items():
        r = activities[key]
        require(rec["molecule_chembl_id"] == r["molecule"] and rec["src_id"] == r["source"]
                and rec["document_chembl_id"] == r["document"] == "CHEMBL4823245"
                and r["doi"] == "10.1021/acs.jmedchem.0c02011" and r["status"] == "screened"
                and r["endpoint"] == "unbound" and r["species"] == "Rattus norvegicus"
                and "knock out" in r["method"] and r["qualifier"] == "=", "Unexpected assay context")
        name = rec["compound_key"].casefold()
        x = by_name["indometacin" if name == "indomethacin" else name]
        require(x["A"] not in used, "Duplicate experimental identity")
        used.add(x["A"])
        linked = by_id.get(r["molecule"])
        require(linked is None or linked is x, "Conflicting identifiers")
        counts["idMatch" if linked else "reportedParent" if r["reportedParent"] == x["W"] else "nameOnly"] += 1
        require(Decimal(r["value"]) == Decimal(r["value"]).quantize(Decimal("0.001"))
                and abs(Decimal(str(r["sourceFields"]["value"])) - Decimal(r["value"])) <= Decimal("1e-12"),
                "Unexpected reporting precision")
        same = x["graph"] and x["graph"] == graph(r["structure"])
        if same:
            counts["graphMatch"] += 1
        if r["identityReview"] == "screened":
            counts["passesStructureScreen"] += 1
        # Look at responses only after selecting the record by identifier and name.
        result = genotype_match(Decimal(r["value"]), Decimal(x["Q"]), Decimal(x["U"]))
        counts[result] += 1
        if linked and same and r["identityReview"] == "screened":
            matched[result] += 1
    return dict(assay="CHEMBL4823491", document="CHEMBL4823245", sourcePanel=len(rows),
                measuredOrDerived=dict(WT=recomputed["Q"], KO=recomputed["U"]),
                issue="Database specifies P-gp knockout. Compare both source columns. Hold entire assay.",
                databaseRows=len(activities), comparisons={key: counts[key] for key in ("WT", "KO", "neither", "both", "idMatch", "nameOnly",
                             "reportedParent", "graphMatch", "passesStructureScreen")},
                strictIdentityComparisons=matched,
                absoluteTolerance=0.0005, admitted=0, reviewedForTraining=False)



def family_counts(groups, historical, blocked):
    # Family diversity is descriptive. No assumption that an entire scaffold has one label.
    by_family = grouping(groups, lambda pair: pair[0])
    remaining = [(k, flag) for k, flag in groups if k not in historical and k not in blocked]
    return dict(graphs=len(groups), families=len(by_family),
                outsideBothFlags=dict(graphs=len(remaining), families=len({k for k, _ in remaining}),
                                      above10=sum(flag for _, flag in remaining),
                                      below10=sum(not flag for _, flag in remaining)),
                developmentLinked=sum(k in historical for k, _ in groups),
                containsExcluded=sum(k in blocked for k, _ in groups),
                mixedSides=sum(len({flag for _, flag in family}) > 1 for family in by_family.values()),
                largestFamily=max(map(len, by_family.values()), default=0))


def brain_families(data, brain, queue):
    # Use only the established development roster. No model or holdout access.
    from benchmarks.exposure_103 import AUDIT, molecule, roots
    require(sha256(data["development.json"]).hexdigest() == AUDIT, "Changed development roster")
    old = [molecule(row[0]) for row, _ in json.loads(data["development.json"])["records"]]
    require(len(old) == 132 and all(x["reason"] is None for x in old), "Development identity drift")
    all_graphs = {r["graph"] for rows in brain for r in rows} - {None}
    check = {s: molecule(s) for s in sorted(all_graphs)}
    # Link all eligible keys before dropping ambiguous calls or unresolved structures.
    links = [x["keys"] for x in old] + [x["keys"] for x in check.values() if x["keys"]]
    components = roots(links)
    historical = set(components[:len(old)])
    lookup = dict(zip([g for g, r in check.items() if r["keys"]], components[len(old):], strict=True))
    excluded = {lookup[g] for g, x in check.items() if g in lookup and (g not in queue or x["reason"])}
    passed = [(lookup[g], y) for g, y in queue.items() if not check[g]["reason"]]
    return dict(screen=Counter(check[g]["reason"] or "screened" for g in queue),
                developmentGraphs=len(old), passedGraphs=family_counts(passed, historical, excluded))


def atlas(data):
    from rdkit import rdBase
    assays = {k: membrane(data, k) for k in (GI, BRAIN, NATURAL)}
    passive = {k: membrane_stats(rows, 100 if k == GI else 10) for k, rows in assays.items()}
    brain = (assays[BRAIN], assays[NATURAL])
    transport = {}
    assays["Biogen MDR1"], transport["Biogen MDR1"] = biogen(data)
    for i, k in ((2, "Kotze MDR1"), (3, "Kotze BCRP")):
        assays[k] = efflux(data, i)
        transport[k] = repeated_rates(assays[k])
    for k, col in (("Daood Pgp", "E"), ("Daood BCRP", "F")):
        assays[k], transport[k] = substrate(data, col)
    assays["B3DB quantitative"], logbb = references(data)
    sheet = worksheet(data["abc.xlsx"], 5, "CH")
    require(sheet[3]["H"] == "Kp,uu,brain", "Expected rat ratio")
    assays["Daood rat"] = [dict(graph=graph(x["C"])) for n, x in sheet.items()
                            if n > 3 and x.get("H") and Decimal(x["H"]) > 0]
    require(len(assays["Daood rat"]) == 85, "Incomplete S5")
    ledger, screens = exposure(data)
    for key, summary in screens.items():
        rows = [r for r in ledger if f"{r['species']} {r['endpoint']}" == key]
        summary["multiDocumentFlags"] = context_flags(rows)
        assays[key] = rows
    groups = {k: {x["graph"] for x in rows} - {None} for k, rows in assays.items()}
    overlaps = {k: {q: len(g & h) for q, h in groups.items() if q > k} for k, g in groups.items()}
    queue = {}
    summary = brain_subset(*brain, review=queue)
    summary["structureReview"] = brain_families(data, brain, queue)
    return dict(schema="oxiranyl-bbb-atlas/1", rdkit=rdBase.rdkitVersion,
                scope="Retrospective source audit. No training, new measurements or independent validation.",
                definitions=dict(graph="As supplied, isomeric canonical SMILES. Repeats include citations.",
                                 passive="Brain-lipid and GI cutoffs in 10^-6 cm/s. Bounds remain censored.",
                                 families="0.103 structural components within two NCATS brain studies and 132 development records only.",
                                 flags="Overlapping review flags. Unflagged studies can still share sources."),
                sources=sha256(SOURCES.read_bytes()).hexdigest(),
                legacyInputs={name: sha256(data[name]).hexdigest() for name in LEGACY},
                ledger=sha256(data["ledger"]).hexdigest(), primary="0.24",
                admittedForTraining=0, admittedForIndependentValidation=0,
                membrane=passive, sameProgramOverlap=compare_brain(*brain),
                brainLipidReviewOnly=summary, transport=transport,
                b3db=logbb, daoodRat=graph_audit(assays["Daood rat"]),
                chembl=screens, friden=reconcile(data), ratGenotypes=genotype(data), sharedGraphs=overlaps)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Supply the directory containing the pinned public inputs")
    print(json.dumps(atlas(inputs(Path(sys.argv[1]))), indent=2, sort_keys=True, allow_nan=False))
