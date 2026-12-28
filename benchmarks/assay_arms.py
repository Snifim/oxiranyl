"""Offline trace of the frozen transporter screen. Never emit compound rows or fit a model."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re
import sys

from benchmarks import membrane_panels as mp
from benchmarks.bbb_atlas import require, worksheet, verified

BASE = Path(__file__).parent
TARGETS = (mp.MDR, mp.BCR)
INPUTS = BASE / "assay-arm-inputs.json"


def unique(pairs):
    data = dict(pairs)
    require(len(data) == len(pairs), "Duplicate key")
    return data


def read(raw):
    return json.loads(raw, object_pairs_hook=unique)


@dataclass(frozen=True)
class Observation:
    # Sheet, physical row, printed ID, concentration sheet row within the pinned workbook.
    locator: tuple
    endpoint: str
    graph: str
    reference: int
    dose: Decimal


def crosswalk(sheet, records, doses, endpoint, start, count):
    """Map the contiguous, pinned data block. Later worksheet notes are not observations."""
    result = []
    for i in range(count):
        row = i + 2
        original, dose = records.get(row, {}), doses.get(start+i, {})
        require(all(original.get(k) for k in "ABCDE") and all(dose.get(k) for k in "ABDE"),
                "Incomplete source row")
        require(original["B"] == str(i+1) and dose["B"] == endpoint
                and mp.NAMES.get(original["A"], original["A"]) == dose["A"]
                and original["E"] == dose["D"], "Mismatched S4 locator")
        result.append(((sheet, row, i+1, start+i), mp.dose(dose["E"])[1]))
    return result


def screen(raw, expected):
    from rdkit import Chem, rdBase
    require(rdBase.rdkitVersion == expected["rdkit"], "Graph toolkit changed")
    # historical checks all raw/cached ratios and S4 against the hash-pinned source.
    # No numeric value is a key for attaching evidence.
    observations, book = mp.historical(mp.source(raw, "kotze.zip"))
    doses = worksheet(book, 5, "ABDE")
    prior = [r for r in observations.values() if r["ref"] == 33]
    require(len(prior) == len({r["name"] for r in prior}) == 9 and
            all(r["endpoint"] == mp.MDR and r["concentration"] == 10 for r in prior),
            "Historical direction coverage changed")
    selected, details = [], {}
    for sheet, target, start, count in [(2, mp.MDR, 2, 227), (3, mp.BCR, 229, 52)]:
        records = worksheet(book, sheet, "ABCDE")
        locations = crosswalk(sheet, records, doses, target, start, count)
        original = [r for r in observations.values() if r["endpoint"] == target]
        for (loc, dose), r in zip(locations, original, strict=True):
            require(records[loc[1]]["C"] == r["smiles"] and r["concentration"] == dose
                    and r["name"] == doses[loc[-1]]["A"].casefold()
                    and r["source"] == records[loc[1]]["E"], "Unstable observation mapping")
            graph = mp.atlas.graph(r["smiles"])
            if not graph or "." in graph or dose is None:
                continue
            if any(s.specified == Chem.StereoSpecified.Unspecified
                   for s in Chem.FindPotentialStereo(Chem.MolFromSmiles(graph))):
                continue
            selected.append(Observation(loc, target, graph, r["ref"], dose))
            details[loc] = r
    return selected, details


def validate_locator(loc):
    require(type(loc) is tuple and len(loc) == 4 and
            all(type(field) is int and field > 0 for field in loc), "Malformed locator")


def links(rows):
    """A structure/publication pair can contain many dose-matched row pairs."""
    groups, pairs = defaultdict(list), defaultdict(set)
    seen, s4 = set(), set()
    for row in rows:
        validate_locator(row.locator)
        require(row.endpoint in TARGETS and row.graph and type(row.reference) is int
                and row.reference > 0 and row.dose.is_finite() and row.dose > 0, "Invalid arm")
        require(row.locator[:2] not in seen and row.locator[3] not in s4, "Repeated locator")
        seen.add(row.locator[:2])
        s4.add(row.locator[3])
        groups[row.endpoint, row.graph, row.dose].append(row)
    for (target, graph, _), group in groups.items():
        for a, b in combinations(sorted(group, key=lambda x:x.reference), 2):
            if a.reference != b.reference:
                pairs[target, graph, a.reference, b.reference].add((a.locator, b.locator))
    return dict(pairs)


def coverage(pairs, entries):
    """Count document coverage, never method equivalence, numerical agreement or independence.

    Each entry must point to a measurement in the same source, with a specific arm,
    ratio definition and direction. Two directions in unrelated arms cannot combine.
    This audit found no qualifying complete two-sided link.
    """
    refs = {}
    for (_, _, left, right), matches in pairs.items():
        for ids in matches:
            for loc, ref in zip(ids, (left, right), strict=True):
                validate_locator(loc)
                require(refs.setdefault(loc, ref) == ref, "Observation reassigned")
    evidence = defaultdict(set)
    for loc, ref, arm, kind, direction in entries:
        validate_locator(loc)
        require(loc in refs and type(ref) is int and refs[loc] == ref, "Unknown source observation")
        require(isinstance(arm, str) and arm.strip() == arm and arm and
                kind in ("raw", "corrected") and direction in ("AB", "BA"), "Unknown arm")
        key = loc, arm, kind
        require(direction not in evidence[key], "Repeated direction")
        evidence[key].add(direction)
    complete = {loc for (loc, _, kind), directions in evidence.items()
                if kind == "raw" and directions == {"AB", "BA"}}
    # Both sides must be present for the same dose, not on two different row pairs.
    both = sum(any(a in complete and b in complete for a, b in matches)
               for matches in pairs.values())
    some = sum(any(a in complete or b in complete for a, b in matches)
               for matches in pairs.values())
    return dict(observations=len(refs), links=len(pairs), rowPairings=sum(map(len, pairs.values())),
                completeRawDirections=len(complete), bothSidesDocumented=both,
                onlyPartial=some-both, neitherSideDocumented=len(pairs)-some,
                unresolvedLinks=len(pairs)-both)


def workload(pairs, expected, entries):
    result = {}
    for target in TARGETS:
        group = {k:v for k,v in pairs.items() if k[0] == target}
        by_pair = Counter(f"{a}-{b}" for _, _, a, b in group)
        panel = expected["panelCounts"][target]
        check = panel["protocolReviewAfterScreen"]
        graphs = len({g for _,g,_,_ in group})
        require(dict(by_pair) == check["pairCounts"] and len(group) == check["referencePairGraphLinks"]
                and graphs == panel["singleComponentNoStereoFlag"]["sameNominalConcentration"],
                "Frozen screen differs")
        relevant = {loc for matched in group.values() for pair in matched for loc in pair}
        subset = [item for item in entries if item[0] in relevant]
        result[target] = dict(coverage(group, subset), structures=graphs, paperPairs=len(by_pair))
    return result


def reading_order(pairs, limit):
    refs = sorted({ref for _, _, a, b in pairs for ref in (a,b)})
    require(1 <= limit <= len(refs), "Invalid reading budget")
    scores = {}
    for selected in combinations(refs, limit):
        scores[selected] = sum(a in selected and b in selected for _, _, a, b in pairs)
    best = max(scores.values())
    winners = [k for k, v in scores.items() if v == best]
    return dict(highestLinkCoverage=best, choices=len(scores), tiedSets=len(winners),
                oneSet=list(winners[0]))


def availability(records, index, sources, snapshot):
    """Order-independent identity checks catch swapped flags even with unchanged totals."""
    pmc = {r["id"]:r for r in records}
    works = {r["doi"].lower():r for r in index}
    require(len(works) == len(index) == len(pmc) == len(records) == len(snapshot),
            "Index coverage changed")
    for number in sorted(snapshot, key=int):
        meta = sources[number]
        doi = meta["doi"].lower()
        pmid = meta["pmid"]
        work = works.get("https://doi.org/" + doi)
        require(pmid in pmc and work is not None and pmc[pmid]["doi"].lower() == doi,
                f"Index identity changed for reference {number}")
        flags = [loc.get("is_oa") for loc in work["locations"]]
        actual = dict(pmid=pmid, doi=doi, hasSuppl=pmc[pmid].get("hasSuppl"),
                      openLocation=any(flags))
        require(all(type(v) is bool for v in flags) and
                type(snapshot[number]["openLocation"]) is bool and actual == snapshot[number],
                f"Availability changed for reference {number}")
    return dict(papers=len(snapshot),
                fullTextFlaggedOpen=sum(v["openLocation"] for v in snapshot.values()),
                supplementalFlags=dict(Counter(v["hasSuppl"] for v in snapshot.values())))


def publications(ids, folder, sources, digests, snapshot):
    """Resolve all papers separately from evidence availability. Reject shifted abstracts."""
    by_id = {sources[str(n)]["pmid"]:n for n in ids}
    raw = read((folder/"epmc.json").read_bytes())
    records = raw["resultList"]["result"]
    require(len(records) == len(ids) == raw["hitCount"] == len(by_id)
            and set(digests) == {str(n) for n in ids}, "Incomplete papers")
    abstracts = {}
    for r in records:
        require(r["source"] == "MED" and r["id"] in by_id, "Unexpected source")
        ref = by_id[r["id"]]
        meta = sources[str(ref)]
        require(ref not in abstracts and r["doi"].lower() == meta["doi"]
                and r["pubYear"] == meta["year"], "Publication mismatch")
        abstract = r["abstractText"]
        require(sha256(abstract.encode()).hexdigest() == digests[str(ref)], "Recheck abstract")
        abstracts[ref] = abstract
    index = read((folder/"alex.json").read_bytes())["results"]
    require(set(snapshot) == set(digests), "Availability roster changed")
    return abstracts, availability(records, index, sources, snapshot)


def unique_at(rows, target, ref, name, dose):
    matches = [k for k,r in rows.items() if r["endpoint"] == target and r["ref"] == ref
               and r["name"] == name and r["concentration"] == dose]
    require(len(matches) == 1, "Missing or ambiguous source arm")
    return matches[0]


def abstract_check(rows, text):
    """Specific direct mean from PMID 16686368. Never substitute the parental ratio."""
    matches = re.findall(r"Mean MDCK II/ABGC2 efflux ratios for (\d+) microM prazosin, "
                         r"SN-38, and Cl 033 were (\d+\.\d+),", text)
    require(len(matches) == 1 and "ratio of ratios" in text, "Recheck primary abstract")
    dose, value = (mp.ratio(n) for n in matches[0])
    loc = unique_at(rows, mp.BCR, 51, "prazosin", dose)
    printed = rows[loc]["er"]
    # A different printed value is a review flag even if the cutoff decisions agree.
    return dict(observations=1, differentAtPrintedPrecision=int(abs(value-printed) > Decimal("0.05")),
                sameCutoffSide=int((value >= mp.CUT) == (printed >= mp.CUT)),
                correctedAutomatically=False)


def companion_check(rows, transcribed):
    """Manual four-row transcription of two related documents. No inferred column labels."""
    expected = {k for k, r in rows.items() if r["ref"] == 19}
    seen = set()
    direct = corrected = both = 0
    for source, name, raw, net in transcribed:
        require(source in ("thesis.pdf","hellinger.pdf"), "Unknown companion document")
        loc = unique_at(rows, mp.MDR, 19, name, Decimal(10))
        require(loc not in seen, "Duplicate transcription")
        seen.add(loc)
        value = rows[loc]["er"]
        a, b = mp.ratio(raw), mp.ratio(net)
        yes = abs(value-a) < Decimal("1e-12")
        other = abs(value-b) < Decimal("1e-12")
        direct += yes
        corrected += other
        both += yes and other
    require(seen == expected and seen, "Incomplete companion transcription")
    return dict(observations=len(seen), matchesDirect=direct, matchesCorrected=corrected,
                matchesBoth=both, independentlyIdentifiedColumns=0)


def lock_roster(rows, expected):
    # Include dose even though the workbook hash already fixes it. No public row IDs.
    frozen = sorted((loc, r["endpoint"], r["ref"], str(r["concentration"])) for loc,r in rows.items())
    actual = sha256(json.dumps(frozen, separators=(",", ":")).encode()).hexdigest()
    require(actual == expected, "Screened roster changed")


def prior_directions(rows, source, previous):
    """Only the earlier all-observations audit supports a directional coverage carryover.

    An incomplete audit cannot support even one assumed observation. Do not use a
    partial count or select observations by the numerical value of the ratio.
    """
    require(previous["doi"] == source["33"]["doi"] and
            previous["matchedNames"] == previous["directionalQuotientsReproduced"] == 9 and
            previous["visualFinalMicromolar"] == "10" and
            previous["matchedProtocolConfirmed"] is False, "Prior audit is incomplete")
    locs = [loc for loc,r in rows.items() if r["ref"] == 33]
    require(len(locs) == 1 and rows[locs[0]]["endpoint"] == mp.MDR and
            rows[locs[0]]["concentration"] == 10, "Historical scope changed")
    return [(locs[0], 33, "prior-no-inhibitor", "raw", d) for d in ("AB", "BA")]


def audit(raw, folder):
    config = read(INPUTS.read_bytes())
    pins = {k:read(verified(BASE/k, v)) for k,v in config["publicInputs"].items()}
    for name, digest in config["codeInputs"].items():
        verified(BASE/name, digest)
    for name, spec in config["companionSources"].items():
        verified(folder/name, spec["sha256"])
    panel = pins["membrane-panels.json"]
    observations, details = screen(raw, panel)
    pairs = links(observations)
    rows = {loc:details[loc] for matched in pairs.values() for pair in matched for loc in pair}
    refs = {r["ref"] for r in rows.values()}
    texts, availability = publications(refs, folder, pins["membrane-citations.json"]["entries"],
                                       config["abstractSHA256"], config["indexSnapshot"])
    companion = read(verified(folder/"companion.json", config["transcriptionSHA256"]))
    lock_roster(rows, config["linkRosterSHA256"])
    prior = prior_directions(rows, pins["membrane-citations.json"]["entries"],
                             pins["efflux-reference.json"])
    total = coverage(pairs, prior)
    counts = workload(pairs, panel, prior)
    require(len(rows) == total["observations"] == 28 and total["links"] == 17, "Unstable coverage")
    return dict(schema="oxiranyl-assay-arms/1", inputsSHA256=sha256(INPUTS.read_bytes()).hexdigest(),
                publications=availability, byTarget=counts, coverage=total,
                readingOrder=reading_order(pairs, 5), abstract=abstract_check(rows, texts[51]),
                companion=companion_check(rows, companion), admissions=0, independentPairsEstablished=0,
                scope="Open source review plus one earlier arithmetic check. No new complete directional arms.")


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, sort_keys=True))
