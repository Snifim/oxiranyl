"""Offline paper evidence for the complement of the initial 19 ChEMBL pairs."""
from collections import Counter, defaultdict
import csv
import io
import json
from pathlib import Path
import sys
import tempfile

from benchmarks import exposure_papers as prior
from benchmarks.exposure_methods import number, pinned, require

ROOT = prior.ROOT
PLAN = "742803c71aab1acba524c5a82e89798cdc52f7eeb4c427b452a7d44b07621ceb"
MANIFEST = "e1fbbcd0afb3d8af74c7e42148e7ee6fb9de68d7810b31f98f3dfa6ccdaaa09c"
REVIEW = "3989b09a4079a181ee2cf1d9e9e733306c7e1973d21fff7c7ddf47591030a641"
FIRST = "40b573ac4ebfc01d8fc06f80ad73fda0e04db24bb7d6eac9a3574424c382ee4d"
POINT = "samePointConditions"
# Paper conclusions are manual. K spans two contexts for a single source record.
PAPERS = {
    "f": (3, POINT, "otherCollectionTime"),
    "g": (1, POINT, "oralReportSeparateIntraperitonealMethod"),
    "h": (3, POINT, "brainMatrixConflict"),
    "i": (2, POINT, "cassetteDoseOrder"),
    "j": (2, POINT, "otherCompoundPlasmaOnly"),
    "k": (2, None, None),
    "l": (1, "missingTime", "frequencyOnly"),
    "m": (1, "missingTime", "exposureAndOccupancyContexts"),
    "n": (1, "ambiguousEndpoint", "twoDiscreteTimes"),
    "o": (4, "alternativeConditions", "ratioColumnsWithoutArm"),
    "p": (1, "differentConditions", "differentRoutes"),
    "q": (2, "timeWindow", "windowStatisticUnknown"),
    "r": (3, "missingTime", "noExposureTime"),
    "s": (1, "alternativeConditions", "pooledAcrossDoses"),
    "t": (1, "alternativeConditions", "unpairedRanges"),
}
# Nonempty manual inputs only. Q supplies a structure string for one explicit label.
WIDTHS = {"g": 4, "h": 6, "m": 8, "n": 2, "p": 2, "q": 1, "s": 4, "t": 4}
CSV = {
    "h": ("h-si2.csv", 1, "SMILES"), "i": ("i-si2.csv", 9, "SMILES"),
    "j": ("j-si1.csv", 1, "SMILES"), "k": ("k-si2.csv", 1, "Smiles"),
    "o": ("o-si1.csv", 1, "Structure"), "p": ("p-si2.csv", 1, "SMILE"),
    "r": ("r-si2.csv", 1, "SMILES"),
}


def key(row):
    return tuple(row[k] for k in ("document", "source", "compound", "record", "species", "strain"))


def partition(rows, earlier):
    """The old and new reviews must be disjoint and exhaust the original queue."""
    require(len(rows) == len({key(r) for r in rows}) == 47, "Missing or repeated context")
    ids = [int(r[role + "_activity"]) for r in rows for role in ("total", "unbound")]
    require(len(set(ids)) == len(ids), "Activity reused")
    previous = {p["document"]: p["groups"] for p in earlier["papers"].values()}
    already = [r for r in rows if r["structured_agreement"] == "matching point fields"]
    require(len(already) == 19 and Counter(r["document"] for r in already) == previous,
            "Original review changed")
    rest = [r for r in rows if r["structured_agreement"] != "matching point fields"]
    require(all(r["document"] not in previous for r in rest), "Review overlaps prior publications")
    first = [r for r in rest if r["method_screen"] == POINT]
    later = [r for r in rest if r["method_screen"] != POINT]
    require(len(first) == 12 and len(later) == 16, "Unexpected strata")
    return first + later


def scope(k, row):
    if k == "k":
        return {"Mus musculus": ("missingTime", "mouseTimeUnknown"),
                "Rattus norvegicus": (POINT, "ratDiseaseModel")}[row["species"]]
    return PAPERS[k][1:]


# Only these forms identify a numbered label followed by aliases in this snapshot.
ALIASES = {"g": ("8, ML375, VU0483253", "8"), "l": ("8a, PF-04701475", "8a"),
           "p": ("6a; M4K2009", "6a"), "s": ("6c; VU0467485, AZ13713945", "6c")}


def source_label(k, raw):
    if k in ALIASES:
        full, label = ALIASES[k]
        require(raw == full, "Unrecognized source alias")
        return label
    require(raw and raw == raw.strip() and "," not in raw and ";" not in raw, "Ambiguous label")
    return raw


def check_links(selected):
    by_label, by_molecule = {}, {}
    for k, label, _, row, (total, _) in selected:
        identity = row["record"], row["compound"]
        require(by_label.setdefault((k, label), identity) == identity, "Label reused for another record")
        graph = total["structure"], total["groupingParent"]
        require(by_molecule.setdefault(row["compound"], graph) == graph, "Molecule identity drift")
        # This checks the frozen metadata, not whether a paper supports those conditions.
        def arm(role):
            return tuple(row[role + "_" + name] for name in ("dose_mg_kg", "route", "minutes", "time_type"))
        left, right = arm("total"), arm("unbound")
        if k == "p":
            require(left == ("10", "po", "120", "point") and right == ("1", "iv", "120", "point"),
                    "Unexpected split arms")
        else:
            require(left == right, "Different method fields")
        if row["method_screen"] == POINT:
            require(left[-1] == "point" and "unspecified" not in left, "Invalid point conditions")


def inputs(ledger, queue, directory):
    pinned(ROOT / "docs/roadmap-exposure-followup.md", PLAN)
    sources = json.loads(pinned(ROOT / "benchmarks/exposure-followup-sources.json", MANIFEST))
    earlier = json.loads(pinned(ROOT / "benchmarks/exposure-papers-0103.json", FIRST))
    require(earlier["ledger"] == prior.LEDGER and earlier["queue"] == prior.QUEUE,
            "Unrelated initial review")
    blobs = {n: pinned(directory / n, f["sha256"]) for n, f in sources["files"].items()}
    values = json.loads(pinned(ledger, prior.LEDGER), object_pairs_hook=prior.unique)
    activities = prior.unique((r["activity"], r) for r in values)
    rows = list(csv.DictReader(io.StringIO(pinned(queue, prior.QUEUE).decode("utf-8"))))
    papers = sources["papers"]
    by_doc = prior.unique((p["document"], k) for k, p in papers.items())
    records = {k: prior.record_index(blobs[k + "-rec.json"], p["document"]) for k, p in papers.items()}
    selected, blank = [], {k: {} for k in WIDTHS}
    for row in partition(rows, earlier):
        k = by_doc[row["document"]]
        cite = papers[k]
        require((row["doi"], row["pubmed"]) == (cite["doi"], cite["pubmed"]), "Citation drift")
        record = records[k][int(row["record"])]
        method, issue = scope(k, row)
        pair = prior.match(row, record, activities, method_screen=method)
        require(pair[0]["groupingParent"] == pair[1]["groupingParent"]
                and pair[0]["groupingParent"], "Inconsistent parent")
        label = source_label(k, record["compound_key"])
        if k in WIDTHS and (k != "q" or label == "26"):
            require(label not in blank[k], "Repeated transcription key")
            blank[k][label] = [""] * WIDTHS[k]
        selected.append((k, label, issue, row, pair))
    require(Counter(r[0] for r in selected) == {k: v[0] for k, v in PAPERS.items()},
            "Paper coverage mismatch")
    check_links(selected)
    return selected, blank, blobs, papers, earlier


def csv_index(blobs):
    result = {}
    for k, (name, index, field) in CSV.items():
        header, *rows = csv.reader(io.StringIO(blobs[name].decode("latin1")))
        require(header[index] == field and all(len(r) == len(header) for r in rows), "CSV schema")
        if k == "o":
            require(header[8:10] == ["B/P", "Kp,uu"], "Unexpected ratio headings")
        result[k] = prior.unique((v[0].strip(), v) for v in rows if v and v[0].strip())
    return result


def graph_reader():
    from rdkit import Chem, rdBase
    require(rdBase.rdkitVersion == prior.RDKIT, "Unexpected RDKit version")

    def graph(value, *, isomeric=True):
        require(isinstance(value, str) and value.strip(), "Missing structure")
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(value)
            require(mol is not None and mol.GetNumAtoms(), "Unparseable structure")
            return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=isomeric)
    return graph


def stereo_check(csv_rows, graph):
    # Identity joins always use isomeric graphs. Removing stereochemical marks
    # here only diagnoses why the two printed labels must be kept separate.
    a, b = (csv_rows["r"][label][1] for label in ("(R)-31", "(S)-31"))
    return dict(sameWithoutStereo=graph(a, isomeric=False) == graph(b, isomeric=False),
                distinctIsomeric=graph(a) != graph(b))


def range_status(cells, values):
    require(len(cells) == 4 and len(values) == 2, "Expected two ranges")
    endpoints = [number(x) for x in cells]
    status = []
    for value, lo, hi in zip(values, endpoints[::2], endpoints[1::2]):
        require(lo < hi, "Invalid range")
        point = number(value)
        status.append("lower" if point == lo else "upper" if point == hi else
                      "inside" if lo < point < hi else "outside")
    return status


def check_numbers(k, cells, values):
    """No ratio from one arm is combined with a binding study from another."""
    if k == "t":
        return "rangeOnly", {}, range_status(cells, values)
    if k not in ("g", "h", "m", "n", "o", "p", "s"):
        require(cells is None, "No paired numbers supported")
        return "unverified", {}, []
    require(len(cells) == WIDTHS.get(k, 2) and len(values) == 2, "Missing numeric field")
    for v in cells:
        number(v)
    status = prior.pair_status(*(prior.agreement(a, v) for a, v in zip(cells, values)))
    tests = {}
    if k == "m":
        # Reported B/P is a total concentration quotient. The free estimate
        # uses the separate fitted EC50s and percent binding, not that B/P.
        total, free, plasma, brain, ec_plasma, ec_brain, ppb, btb = cells

        def unbound_percent(value):
            low, high = prior.bounds(value)
            require(high < 100, "Invalid binding fraction")
            return 100 - high, 100 - low

        p_low, p_high = unbound_percent(ppb)
        b_low, b_high = unbound_percent(btb)
        ec_low, ec_high = prior.quotient(ec_brain, ec_plasma)
        tests["exposureTotal"] = prior.overlap(prior.bounds(total), prior.quotient(brain, plasma))
        tests["occupancyDerived"] = prior.overlap(
            prior.bounds(free), (ec_low * b_low / p_high, ec_high * b_high / p_low))
    if k in ("g", "h", "s"):
        total, free, plasma_fu, brain_fu = cells[:4]
        require(number(plasma_fu) <= 1 and number(brain_fu) <= 1, "Expected fractions")
        target = prior.bounds(free)
        adjusted = prior.quotient(brain_fu, plasma_fu, total)
        if k == "h":
            concentrations = prior.quotient(cells[5], cells[4])
            tests["matrixUnresolvedBinding"] = prior.overlap(target, adjusted)
            tests["matrixUnresolvedConcentrations"] = prior.overlap(target, concentrations)
            tests["matrixUnresolvedJoint"] = prior.overlap(target, adjusted, concentrations)
        else:
            tests["ratBinding"] = prior.overlap(target, adjusted)
    return status, tests, []


def evaluate(group, reviewed, csv_rows, graph):
    k, label, issue, row, (total, unbound) = group
    source = reviewed.get(k, {}).get(label)
    structure = "unchecked"
    if k in CSV:
        fields = csv_rows[k][label]
        structure = "match" if graph(fields[CSV[k][1]]) == graph(total["structure"]) else "different"
        if k == "o":
            source = fields[8:10]
    elif k == "q" and label == "26":
        structure = "match" if graph(source[0]) == graph(total["structure"]) else "different"
        source = None
    status, checks, bounds = check_numbers(k, source, [total["value"], unbound["value"]])
    return dict(paper=k, label=label, context=key(row), totalActivity=total["activity"],
                unboundActivity=unbound["activity"], parent=total["groupingParent"],
                method=row["method_screen"], issue=issue, numeric=status, arithmetic=checks,
                rangePositions=bounds, structure=structure, disposition="withhold")


def summary(rows):
    arithmetic = {}
    for row in rows:
        for name, passed in row["arithmetic"].items():
            result = arithmetic.setdefault(name, {"examined": 0, "compatible": 0})
            result["examined"] += 1
            result["compatible"] += int(passed)
    record_species, molecule_papers, parent_molecules = (defaultdict(set) for _ in range(3))
    for v in rows:
        record_species[v["context"][:4]].add(v["context"][4])
        molecule_papers[v["context"][2]].add(v["paper"])
        parent_molecules[v["parent"]].add(v["context"][2])
    return dict(groups=len(rows), publications=len({v["paper"] for v in rows}),
                recordCount=len(record_species), moleculeCount=len(molecule_papers),
                groupingParentCount=len(parent_molecules),
                multiSpeciesRecords=sum(len(s) > 1 for s in record_species.values()),
                multiPaperMolecules=sum(len(s) > 1 for s in molecule_papers.values()),
                multiMoleculeParents=sum(len(s) > 1 for s in parent_molecules.values()),
                arithmetic=arithmetic, rangePositions=dict(Counter(
                    pos for v in rows for pos in v["rangePositions"])),
                **{k: dict(Counter(v[k] for v in rows))
                   for k in ("numeric", "structure", "method", "issue", "disposition")})


def run(ledger, queue, directory, output, *, template=False):
    require(not output.exists() and not output.is_symlink(), "Choose a fresh destination")
    selected, blank, blobs, papers, earlier = inputs(ledger, queue, directory)
    if template:
        with output.open("x", encoding="utf-8") as f:
            json.dump(blank, f, sort_keys=True, indent=2)
            f.write("\n")
        return
    reviewed = prior.transcription((directory / "followup-local.json").read_bytes(), REVIEW)
    require(reviewed.keys() == blank.keys() and all(
        reviewed[k].keys() == blank[k].keys() and
        all(len(cells) == WIDTHS[k] for cells in reviewed[k].values()) for k in blank),
        "Unexpected manual inputs")
    csv_rows, graph = csv_index(blobs), graph_reader()
    rows = [evaluate(group, reviewed, csv_rows, graph) for group in selected]
    aggregate = summary(rows)
    combined = Counter(earlier["aggregate"]["pair"])
    combined.update(aggregate["numeric"])
    require(sum(combined.values()) == 47, "Incomplete queue")
    report = dict(schema="oxiranyl-exposure-followup/1", plan=PLAN, manifest=MANIFEST,
                  ledger=prior.LEDGER, queue=prior.QUEUE, initial=FIRST, review=REVIEW,
                  rdkit=prior.RDKIT, trainingAdmissions=0, independentValidation=False,
                  aggregate=aggregate, paperRStereo=stereo_check(csv_rows, graph),
                  matchingDescriptions=summary(rows[:12]),
                  otherDescriptions=summary(rows[12:]), entireQueueNumeric=dict(combined),
                  publications={k: dict(**cite, **summary([r for r in rows if r["paper"] == k]))
                                for k, cite in papers.items()})
    publish(output, report, rows)


def publish(output, report, rows):
    require(not output.exists() and not output.is_symlink(), "Choose a fresh destination")
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir()
        for name, data in (("aggregate", report), ("review-local", rows)):
            (stage / (name + ".json")).write_text(
                json.dumps(data, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        stage.rename(output)


if __name__ == "__main__":
    mode = sys.argv[1:2] == ["--template"]
    run(*map(Path, sys.argv[2 if mode else 1:]), template=mode)
