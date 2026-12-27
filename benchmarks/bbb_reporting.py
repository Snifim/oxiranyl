"""Offline accounting for future authorized builds. No model or dataset access."""
from collections import Counter, defaultdict
from hashlib import sha256
import csv
import json
import math
from xml.etree import ElementTree as ET
from zipfile import ZipFile

CALLS = ("negative", "positive", "deferred")
REASONS = ("featureFailure", "lowSimilarity", "intermediateScore")


def fingerprint(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def table(stream, delimiter, required):
    reader = csv.reader(stream, delimiter=delimiter, strict=True)
    header = next(reader, [])
    if len(header) != len(set(header)) or not set(required).issubset(header):
        raise ValueError("Missing or duplicate column")
    for line, cells in enumerate(reader, 1):
        if len(cells) != len(header):
            raise ValueError(f"Unexpected field count in record {line}")
        yield line, dict(zip(header, cells, strict=True))


def spreadsheet(path, sheet):
    with ZipFile(path) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        tree = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
        seen = set()
        for row in tree.findall(".//{*}row"):
            number = row.get("r", "")
            if not number.isdigit() or number in seen:
                raise ValueError("Invalid or duplicate spreadsheet row")
            seen.add(number)
            cells = {}
            for c in row.findall("{*}c"):
                column = c.get("r").rstrip("0123456789")
                if column in cells or not column.isalpha() or c.get("r") != column+number:
                    raise ValueError("Invalid or duplicate spreadsheet cell")
                cells[column] = None
                if column in ({"D", "E", "F"} if sheet == 2 else {"C", "H"}):
                    if c.find("{*}f") is not None:
                        raise ValueError("Formula in a source field")
                v = c.find("{*}v")
                if c.get("t") == "inlineStr":
                    cells[column] = "".join(c.itertext())
                elif v is not None and c.find("{*}f") is None:
                    if c.get("t") == "s" and (not (v.text or "").isdigit() or int(v.text) >= len(strings)):
                        raise ValueError("Invalid spreadsheet string reference")
                    cells[column] = strings[int(v.text)] if c.get("t") == "s" else v.text
            yield row.get("r"), cells


def binary(raw, tokens=("0", "1")):
    if raw not in tokens:
        raise ValueError("Unknown class token")
    return tokens.index(raw)


def pampa_reasons(phenotype, qc):
    return [reason for bad, reason in (
        (phenotype not in ("High", "Moderate", "Low"), "ineligiblePhenotype"),
        (qc != "QC'ed NCATS", "failedQC")) if bad]


class Ledger:
    """An observation is a physical source record × endpoint, before exclusions."""
    def __init__(self, pins):
        self.pins = pins
        self.entries = {}

    def observe(self, source, sheet, row, task, raw, *, identifier=None, method=None,
                species=None, units=None, definition=None, study=None, uncertainty=None):
        pin = self.pins[source]
        key = fingerprint([pin["sha256"], sheet, str(row), task])
        if key in self.entries:
            raise ValueError("Repeated observation locator")
        self.entries[key] = dict(id=key, source=source, sourceSHA256=pin["sha256"],
            rights=pin["terms"], table=sheet, row=str(row), sourceId=identifier,
            endpoint=task, sourceStudy=study, method=method, species=species, units=units,
            uncertainty=uncertainty, definition=definition, raw=raw,
            disposition=None, reasons=[], representative=None)
        return self.entries[key]

    @staticmethod
    def exclude(entry, *reasons):
        if not reasons or entry["disposition"] is not None:
            raise ValueError("Invalid exclusion")
        entry.update(disposition="excluded", reasons=list(reasons))

    @staticmethod
    def candidate(entry, identity, value, parent, scaffold):
        if entry["disposition"] is not None:
            raise ValueError("Already classified")
        if type(value) not in (int, float) or not math.isfinite(value) or (
                entry["endpoint"] == "kpuu" and value <= 0):
            Ledger.exclude(entry, "invalidMeasurement")
            return False
        entry.update(identity=identity, value=value, parent=parent, scaffold=scaffold,
                     disposition="pending")
        return True

    def resolve(self):
        groups = defaultdict(list)
        for item in self.entries.values():
            if item["disposition"] == "pending":
                groups[item["endpoint"], item["identity"]].append(item)
            elif not item["disposition"]:
                raise ValueError("Unaccounted source row")
        for values in groups.values():
            if len({(v["value"], v["parent"], v["scaffold"]) for v in values}) != 1:
                for v in values:
                    v.update(disposition="conflict", reasons=["discordantObservations"])
            else:
                for i, v in enumerate(values):
                    v.update(representative=values[0]["id"],
                             disposition="duplicate" if i else "included",
                             reasons=["agreeingDuplicate"] if i else [])
        rows = list(self.entries.values())
        return dict(schema="oxiranyl-bbb-ledger/1", observations=rows,
                    totals=dict(Counter(v["disposition"] for v in rows)),
                    physicalRecords=len({(v["source"], v["table"], v["row"]) for v in rows}))


def decision(score, similarity, rule):
    if score is None:
        return 2, "featureFailure"
    if not (0 <= score <= 1 and 0 <= similarity <= 1 and
            0 <= rule["negative"] < rule["positive"] <= 1 and 0 <= rule["similarity"] <= 1):
        raise ValueError("Invalid policy or score")
    if similarity < rule["similarity"]:
        return 2, "lowSimilarity"
    if score >= rule["positive"]:
        return 1, None
    if score <= rule["negative"]:
        return 0, None
    return 2, "intermediateScore"


def paired(roster, baseline, candidate, expected=None):
    """Strict join. A missing row is never converted to a deferral."""
    def index(rows):
        out = {}
        for row in rows:
            key, y, group = row[:3]
            if not key or key in out or type(y) is not int or y not in (0, 1) or not group:
                raise ValueError("Invalid identity, class or group")
            out[key] = row
        return out

    cohort, old, new = map(index, (roster, baseline, candidate))
    if not cohort or cohort.keys() != old.keys() or cohort.keys() != new.keys():
        raise ValueError("Incomplete pairing")
    reasons = [Counter(), Counter()]
    cells = [[[0]*3 for _ in CALLS] for _ in range(2)]
    for key, row in cohort.items():
        indices = []
        for i, entry in enumerate((old[key], new[key])):
            if entry[:3] != row:
                raise ValueError("Label or group mismatch")
            call, reason = entry[3:]
            if type(call) is not int or call not in range(3) or (
                    reason not in REASONS if call == 2 else reason is not None):
                raise ValueError("Invalid decision or missing reason")
            if reason:
                reasons[i][reason] += 1
            indices.append(call)
        cells[row[1]][indices[0]][indices[1]] += 1

    def rate(a, b):
        return dict(numerator=a, denominator=b, rate=a/b if b else None)

    def margins(i):
        def counts(matrix):
            return list(map(sum, zip(*matrix) if i else matrix))
        (tn, fp, dn), (fn, tp, dp) = map(counts, cells)
        n = len(cohort)
        if sum(reasons[i].values()) != dn+dp or n != tn+fp+dn+fn+tp+dp:
            raise ValueError("Unreconciled deferrals")
        totals = dict(n=n, tn=tn, fp=fp, fn=fn, tp=tp, uncertain=dn+dp, uncertainPositive=dp)
        if expected is not None and any(expected[i][k] != v for k, v in totals.items()):
            raise ValueError("Inconsistent decision margins")
        return dict(**totals, reasons=dict(reasons[i]), coverage=rate(n-dn-dp, n),
                    positiveCoverage=rate(tp+fn, tp+fn+dp), negativeCoverage=rate(tn+fp, tn+fp+dn),
                    precision=rate(tp, tp+fp), calledSpecificity=rate(tn, tn+fp),
                    calledSensitivity=rate(tp, tp+fn), eligibleRecall=rate(tp, tp+fn+dp),
                    eligibleFPR=rate(fp, fp+tn+dn), eligibleTNR=rate(tn, fp+tn+dn))

    return dict(schema="oxiranyl-bbb-pairs/1", order=CALLS, rows="baseline", columns="candidate",
                trueNegativeClass=cells[0], truePositiveClass=cells[1],
                rosterSHA256=fingerprint(sorted(roster)), baseline=margins(0), candidate=margins(1))
