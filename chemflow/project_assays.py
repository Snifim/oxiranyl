"""Lossless measured rows. No unit conversions, imputation, pooling or fitting."""
import csv
import io
import math
from decimal import Decimal, InvalidOperation

FIELDS = ("state", "endpoint", "qualifier", "value", "unit", "target", "assay", "species",
          "construct", "conditions", "time", "source", "replicate", "n",
          "uncertainty_type", "uncertainty", "notes", "scope", "material")
REQUIRED = ("state", "endpoint", "qualifier", "value", "unit", "target", "assay", "source")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def number(value):
    try:
        n = Decimal(value)
        check(n.is_finite() and math.isfinite(float(n)) and "_" not in value,
              "Use finite decimal values.")
        return n
    except (InvalidOperation, OverflowError):
        raise ValueError("Use finite decimal values.") from None


def ambiguous(row):
    return [k for k in ("endpoint","target","assay","species","construct","conditions",
                         "time","source","replicate","material") if row[k] != row[k].strip()]


def validate(row, states, *, historical=False):
    check(set(row) == set(FIELDS) and all(type(x) is str and len(x) <= 1000 and
          not any(ord(c) < 32 and c not in "\r\n" for c in x) for x in row.values()),
          "Invalid assay fields.")
    if not historical:
        check(not ambiguous(row), "Remove leading or trailing spaces in " + ", ".join(ambiguous(row)))
    check(all(row[x].strip() for x in REQUIRED), "Fill all required assay fields.")
    check(row["state"] in states, "Unknown state ID. Copy the full ID from the registry.")
    check(row["scope"] in ("", "state", "compound"), "Select compound or state scope.")
    if row["scope"] == "compound":
        check(row["material"].strip(), "Describe the tested material for a whole compound.")
    check(row["qualifier"] in ("=", "<", ">", "<=", ">=", "~", "≤", "≥"), "Invalid qualifier.")
    check(row["unit"] in ("M", "mM", "µM", "μM", "uM", "nM", "pM", "fM", "%", "ratio",
                          "log10", "unitless", "mg/mL", "µg/mL", "ng/mL", "nm/s", "cm/s"),
          "Unknown unit. Use explicit concentration, %, ratio, unitless, log10 or velocity units.")
    value = number(row["value"])
    check(value >= 0 or row["unit"] in ("log10", "unitless", "%"), "Check negative value.")
    check(not row["n"] or (row["n"].isascii() and row["n"].isdigit() and int(row["n"]) > 0),
          "n must be a positive integer.")
    check((not row["uncertainty_type"] and not row["uncertainty"]) or
          (row["uncertainty_type"] in ("SD", "SE", "SEM") and row["qualifier"] == "=" and
           number(row["uncertainty"]) >= 0), "Specify SD or SE and its magnitude for an exact value.")


def observation_key(row, states=None):
    # A declared replicate is one observation even if two values disagree.
    fields = FIELDS if not row["replicate"].strip() else (
        "state","endpoint","target","assay","species","construct","conditions","time","source","replicate","scope","material")
    row = dict(row, scope=row.get("scope") or "state")
    if row["scope"] == "compound" and isinstance(states, dict):
        row["state"] = states[row["state"]]["compound"]
    return tuple(row.get(k, "") for k in fields)


def escaped(cell):
    return cell.startswith("'") or cell.lstrip().startswith(("=", "+", "-", "@"))


def parse(text, states, existing):
    check(len(text.encode()) <= 2_000_000, "Use a CSV under 2 MB.")
    reader = csv.DictReader(io.StringIO(text.removeprefix("\ufeff"), newline=""), strict=True)
    def conflict_key(row):
        cleaned = dict(row)
        for field in ambiguous(row):
            cleaned[field] = row[field].strip()
        return observation_key(cleaned, states)
    seen = {conflict_key(item["row"]) for item in existing}
    result = []
    try:
        columns = reader.fieldnames or []
        check(len(columns) == len(set(columns)) and set(REQUIRED) <= set(columns) <= set(FIELDS) | {"oxiranyl_csv"},
              "Check headers against the CSV template. Column names must be unique.")
        for line in reader:
            check(None not in line and None not in line.values(), "Wrong number of cells.")
            row = {k: line.get(k, "") for k in FIELDS}
            marker = line.get("oxiranyl_csv")
            check(marker in (None,"","quoted/1"), "Unrecognized CSV escaping.")
            if marker:
                for k, cell in row.items():
                    if cell.startswith("'") and escaped(cell[1:]):
                        row[k] = cell[1:]
            validate(row, states)
            key = conflict_key(row)
            check(key not in seen, "Duplicate or conflicting observation. Give distinct replicates a replicate ID.")
            seen.add(key)
            result.append(row)
            check(len(result) <= 500, "Import up to 500 rows per preview.")
    except (ValueError, csv.Error) as exc:
        raise ValueError(f"CSV line {reader.line_num} · {exc}") from None
    check(result, "Include at least one measurement.")
    return result


def write(rows, fields=FIELDS, spreadsheet=True):
    output = io.StringIO(newline="")
    writer = csv.writer(output, quoting=csv.QUOTE_ALL)
    marked = spreadsheet and fields == FIELDS
    writer.writerow((*fields, "oxiranyl_csv") if marked else fields)
    for row in rows:
        cells = [str(row.get(k, "")) for k in fields]
        if spreadsheet:
            for i, cell in enumerate(cells):
                raw = row.get(fields[i])
                # Typed registry numbers need to stay numbers, including negative
                # charges. A numeric-looking string is still untrusted text.
                if type(raw) in (int, float):
                    check(type(raw) is int or math.isfinite(raw), "Nonfinite registry value.")
                elif escaped(cell):
                    if marked and fields[i] in ("value", "uncertainty"):
                        number(cell)
                    elif not (marked and fields[i] == "qualifier" and cell == "="):
                        cells[i] = "'" + cell
        writer.writerow([*cells, "quoted/1"] if marked else cells)
    return output.getvalue()
