"""Offline comparison of the 19 frozen ChEMBL groups with manually reviewed publications."""
from collections import Counter
import csv
from decimal import ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
import tempfile

from benchmarks.exposure_methods import number, pinned, require
from benchmarks.exposure_review import LEDGER

ROOT = Path(__file__).resolve().parents[1]
SPEC = "42f7c5282e148d3a0061fab6c6e157fa452717b3c261095e495519b5de76d27c"
SOURCES = "613e718cd891ced9d9e5bdd03ef019394c000bcb9726103b54a1019a3bc59dbc"
QUEUE = "604cebd806b32f0285c1748dff1b1d302b6f7372afe4a4060133d88d4c9c4005"
TABLES = "33b4313f3190e2e0fb72c08145bfac88744b3f6be13f4ba4a67debe18ae92de0"
WIDTH = dict(a=4, b=6, c=2, d=4, e=8)
GROUPS = dict(a=6, b=5, c=4, d=2, e=2)
RDKIT = "2026.09.3"


def unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate key")
        result[key] = value
    return result


def transcription(raw, digest=TABLES):
    tables = json.loads(raw, object_pairs_hook=unique)
    stable = json.dumps(tables, sort_keys=True, separators=(",", ":")).encode()
    require(sha256(stable).hexdigest() == digest, "Review differs from the local transcription")
    return tables


def agreement(printed, database):
    """Compare positive ratios. Database precision may be coarser than the source."""
    target = number(database)
    if printed is None:
        return "unresolved"
    value = number(printed)
    if target == value:
        return "exact"
    if (value.as_tuple().exponent < target.as_tuple().exponent
            and value.quantize(target, rounding=ROUND_HALF_UP) == target):
        return "rounded"
    return "different"


def pair_status(total, unbound):
    order = ("unresolved", "different", "rounded", "exact")
    require(total in order and unbound in order, "Unrecognized agreement")
    return min((total, unbound), key=order.index)


def bounds(display):
    """Closed interval for half a unit at the printed place. Keep trailing zeros."""
    x = number(display)
    radius = Fraction(1, 2 * 10 ** (-x.as_tuple().exponent))
    return Fraction(x) - radius, Fraction(x) + radius


def quotient(numerator, denominator, multiplier=None):
    low, high = bounds(numerator)
    d_low, d_high = bounds(denominator)
    if multiplier is not None:
        a, b = bounds(multiplier)
        low, high = low * a, high * b
    return low / d_high, high / d_low


def overlap(*intervals):
    return max(x[0] for x in intervals) <= min(x[1] for x in intervals)


def arithmetic(k, cells):
    """Numerical triage only. Do not treat these intervals as sampling uncertainty."""
    require(len(cells) == WIDTH[k], "Wrong transcription width")
    for index, value in enumerate(cells):
        if value is None and k == "c" and index == 1:
            continue
        number(value)
    if k == "c":  # No assignment of S4 to a particular dosing arm.
        return {}
    total, unbound, plasma, brain = cells[:4]
    limit = 100 if k in ("b", "e") else 1
    require(max(number(plasma), number(brain)) <= limit, "Unexpected free fraction scale")
    target = bounds(unbound)
    adjusted = quotient(brain, plasma, total)
    result = {}
    if k != "e":
        result["sameSpeciesBinding"] = overlap(target, adjusted)
    if k in ("b", "e"):
        free = quotient(cells[5], cells[4])
        result["reportedFreeConcentrations"] = overlap(target, free)
        if k == "b":
            result["jointMouseTable"] = overlap(target, free, adjusted)
        else:
            # E mixes mouse plasma and rat brain binding. Compare two summaries
            # without assuming mean ratios must equal ratios of means.
            avg_plasma, avg_brain = cells[6:]
            result["mixedBindingReportedRatio"] = overlap(target, adjusted)
            ratio = quotient(avg_brain, avg_plasma)
            binding = quotient(brain, plasma)
            result["mixedBindingRatioOfMeans"] = overlap(
                target, (ratio[0] * binding[0], ratio[1] * binding[1]))
    return result


def record_index(raw, doc):
    response = json.loads(raw, object_pairs_hook=unique)
    meta, records = response["page_meta"], response["compound_records"]
    require(meta["total_count"] == len(records) and meta["offset"] == 0
            and meta["next"] is None and meta["previous"] is None, "Incomplete crosswalk")
    require(all(row["document_chembl_id"] == doc for row in records), "Document mismatch")
    return unique((row["record_id"], row) for row in records)


def match(row, record, activities, *, method_screen="samePointConditions"):
    """Match by identity and source. No searching by value or neutralized parent."""
    require(row["document"] == record["document_chembl_id"]
            and row["compound"] == record["molecule_chembl_id"]
            and int(row["source"]) == record["src_id"]
            and int(row["record"]) == record["record_id"], "Record mismatch")
    require(row["disposition"] == "withhold" and row["method_screen"] == method_screen,
            "Unexpected disposition")
    pair = []
    for role in ("total", "unbound"):
        obj = activities[int(row[role + "_activity"])]
        require(all(str(obj[field]) == row[field] for field in
                    ("record", "document", "source", "doi", "pubmed", "species", "strain"))
                and obj["molecule"] == row["compound"] and obj["endpoint"] == role
                and obj["assay"] == row[role + "_assay"] and obj["qualifier"] == "="
                and obj["units"] is None and obj["status"] == obj["identityReview"] == "screened"
                and obj["training"] is False, "Activity mismatch")
        pair.append(obj)
    require(isinstance(pair[0]["structure"], str) and pair[0]["structure"].strip()
            and pair[0]["structure"] == pair[1]["structure"], "Missing or mismatched structures")
    return pair


def supplements(blobs, tables):
    a = list(csv.reader(io.StringIO(blobs["a-ident.csv"].decode("cp1252"))))
    c = list(csv.reader(io.StringIO(blobs["c-ident.csv"].decode("utf-8-sig"))))
    require(a[1][:3] == ["Compound", "VU Numbers", "SMILES"]
            and [c[0][i] for i in (0, 2, 8, 14)] == ["Compound", "SMILE", "[Brain]/[Plasma]", "Kpuu"],
            "Supplement schema mismatch")
    # A is a multi-table spreadsheet. Only the first block links structures to VU IDs.
    require(len(a) > 38 and not any(a[38]) and all(r[0] and r[1].startswith("VU") and r[2]
            for r in a[2:38]), "Unexpected A identity block")
    # C repeats a label outside this audit. Check uniqueness only within the selected keys
    # and the one conflicting source label. Never choose among multiple representations.
    wanted = set(tables["c"]) | {"16a"}
    return {"a": unique((r[0], r) for r in a[2:38]),
            "c": unique((r[0], r) for r in c[1:] if r and r[0] in wanted)}


def identity_check(k, label, alias, supplemental, graph, structure, cells):
    row = supplemental[k][label]
    if k == "a":
        require(alias.strip() == row[1], "Supplement alias mismatch")
    else:
        if label == "13m":
            require(cells[1] is None and not row[8] and not row[14]
                    and supplemental[k]["16a"][8] and supplemental[k]["16a"][14]
                    and graph(row[2]) != graph(supplemental[k]["16a"][2]),
                    "Disputed labels require renewed review")
        else:
            require(agreement(cells[0], row[8]) in ("exact", "rounded")
                    and agreement(cells[1], row[14]) == "exact", "Supplement numbers changed")
    return graph(row[2]) == graph(structure)


def arm(k, label):
    # The category describes the scope of the published method, never eligibility.
    if k == "c":
        if label == "29c":
            return "serialPeakPlasma", ("30", "ip", "1440")
        issue = {"13d": "unassignedArm", "13m": "labelConflict", "26b": "timeConflict"}
        return issue[label], ("1", "iv", "30")
    if k == "a":
        return ("cassetteContext" if label == "43" else "singleAnimalProtocol"), ("0.2", "iv", "15")
    if k == "e":
        return ("strainInconsistent" if label == "(+)-21a" else "earlySample"), ("2.5", "iv", "5")
    if k == "b":
        return "oralMouseTable", ("10", "po", "240")
    return "timeWindow", ("3", "po", "240")


def examine(k, row, record, pair, tables, supplemental, graph):
    total, unbound = pair
    key, _, alias = record["compound_key"].partition(";")
    label = key.strip()
    cells = tables[k][label]
    context, expected = arm(k, label)
    for endpoint in ("total_", "unbound_"):
        require(tuple(row[endpoint + name] for name in ("dose_mg_kg", "route", "minutes")) == expected
                and row[endpoint + "time_type"] == "point", "Database arm drift")
    checks = arithmetic(k, cells)
    structure = "unavailable"
    if k in supplemental:
        same = identity_check(k, label, alias, supplemental, graph, total["structure"], cells)
        structure = "match" if same else "different"
    left, right = agreement(cells[0], total["value"]), agreement(cells[1], unbound["value"])
    return dict(paper=k, label=label, record=row["record"], total=left, unbound=right,
                pair=pair_status(left, right), structure=structure, context=context,
                arithmetic=checks, disposition="withhold")


def summarize(rows):
    tests = sorted({name for row in rows for name in row["arithmetic"]})
    checks = {}
    for name in tests:
        results = [row["arithmetic"][name] for row in rows if name in row["arithmetic"]]
        checks[name] = dict(examined=len(results), compatible=sum(results),
                            disjoint=len(results) - sum(results))
    return dict(groups=len(rows), arithmetic=checks, **{
        key: dict(Counter(row[key] for row in rows))
        for key in ("total", "unbound", "pair", "structure", "context", "disposition")})


def source_index(ledger, queue, directory):
    pinned(ROOT / "docs/roadmap-exposure-papers.md", SPEC)
    manifest = json.loads(pinned(ROOT / "benchmarks/exposure-paper-sources.json", SOURCES))
    blobs = {name: pinned(directory / name, info["sha256"]) for name, info in manifest["files"].items()}
    activities = unique((obj["activity"], obj) for obj in json.loads(pinned(ledger, LEDGER), object_pairs_hook=unique))
    queue_rows = list(csv.DictReader(io.StringIO(pinned(queue, QUEUE).decode("utf-8"))))
    selected = [r for r in queue_rows if r["structured_agreement"] == "matching point fields"]
    require(len(queue_rows) == 47 and len(selected) == sum(GROUPS.values()), "Queue mismatch")

    index = {}
    for k, count in GROUPS.items():
        citation = manifest["papers"][k]
        records = record_index(blobs[k + "-rec.json"], citation["document"])
        subset = {}
        for row in selected:
            if row["document"] != citation["document"]:
                continue
            require(row["doi"] == citation["doi"], "Citation mismatch")
            record = records[int(row["record"])]
            pair = match(row, record, activities)
            label = record["compound_key"].partition(";")[0].strip()
            require(label and label not in subset, "Invalid or repeated label")
            subset[label] = (row, record, pair)
        require(len(subset) == count, "Document count mismatch")
        index[k] = subset
    return manifest, blobs, index


def template(ledger, queue, directory, output):
    _, _, index = source_index(ledger, queue, directory)
    blank = {k: {label: [""] * WIDTH[k] for label in labels} for k, labels in index.items()}
    with output.open("x", encoding="utf-8") as stream:
        json.dump(blank, stream, indent=2, sort_keys=True)
        stream.write("\n")


def audit(ledger, queue, directory):
    manifest, blobs, index = source_index(ledger, queue, directory)
    tables = transcription((directory / "table-review.json").read_bytes())
    require(set(tables) == set(index) and all(set(tables[k]) == set(index[k]) for k in index),
            "Unmatched labels")
    supplemental = supplements(blobs, tables)
    from rdkit import Chem, rdBase
    require(rdBase.rdkitVersion == RDKIT, "Check the approved RDKit version")

    def graph(smiles):
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smiles)
            require(mol is not None and mol.GetNumAtoms(), "Unparseable structure")
            return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    rows, papers = [], {}
    for k, labels in index.items():
        subset = [examine(k, *group, tables, supplemental, graph) for group in labels.values()]
        papers[k] = dict(**manifest["papers"][k], **summarize(subset))
        rows.extend(subset)
    require(len({(r["paper"], r["record"]) for r in rows}) == sum(GROUPS.values()),
            "Duplicate assignment")
    report = dict(schema="oxiranyl-public-exposure-check/1", plan=SPEC, ledger=LEDGER, queue=QUEUE,
                  sources=SOURCES, transcription=TABLES, rdkit=RDKIT, papers=papers,
                  aggregate=summarize(rows), trainingAdmissions=0, independentValidation=False)
    return report, rows


def main(ledger, queue, directory, dest):
    require(not dest.exists() and not dest.is_symlink(), "Use a new output directory")
    report, rows = audit(ledger, queue, directory)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        for name, obj in (("aggregate", report), ("review-local", rows)):
            (stage / (name + ".json")).write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n",
                                                  encoding="utf-8")
        stage.rename(dest)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--template"]:
        template(*map(Path, sys.argv[2:]))
    else:
        main(*map(Path, sys.argv[1:]))
