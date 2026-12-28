"""Public study readers. Never fetch inputs or execute spreadsheet formulas."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re

from rdkit import Chem
from chemflow import benchmark_bbb as legacy, bbb_features as f
from chemflow.custom import checked_ligand, check
from benchmarks.bbb_policy import eligible
from benchmarks.bbb_reporting import Ledger, binary, pampa_reasons, spreadsheet, table


def verify(folder):
    sources = json.loads(Path("benchmarks/bbb-sources.json").read_text())
    for key, meta in sources.items():
        if key in {"external.tsv", "S.csv", "PETBD.csv", "rat.docx"}:
            continue
        check(sha256((folder / key).read_bytes()).hexdigest() == meta["sha256"], "Source mismatch: " + key)
    return sources


def accepted(smiles):
    mol = checked_ligand(Chem.MolFromSmiles(smiles))
    check(not mol.HasSubstructMatch(legacy.BACKBONE) or
          len(mol.GetSubstructMatches(legacy.BACKBONE)) < 2, "peptide")
    return Chem.MolToSmiles(mol)


def martins_lines(stream):
    for i, line in enumerate(stream):
        if i in (93, 387):
            name, smiles, y = line.split("\t")
            line = '"' + name.replace('"', '""') + '"\t' + smiles + "\t" + y
        yield line


def read(folder):
    sources = verify(folder)
    training, _ = legacy.read_table(folder/"bbb_martins.tab", True)
    comparison_table, _ = legacy.read_table(folder/"B3DB.tsv", False)
    locked = legacy.filtered(comparison_table, Counter(), set(training), {r[0][3] for r in training.values()})
    locked_groups = {r[3] for r in locked}
    external = [(accepted(r[1]),r[2],r[1]) for r in locked if eligible(r)]
    check(len(locked) == 1424 and len(external) == 867, "Changed archived cohort")
    ledger = Ledger(sources)
    # Logical row ordinals match the frozen legacy reader. The source digest
    # disambiguates ordinals across different source revisions.
    roster = {r[0] for r in locked if eligible(r)}
    comparison_ids = {}
    pool = defaultdict(lambda: defaultdict(list))
    audit = defaultdict(Counter)
    refs = []

    def add(entry, raw, y, source, row, name=""):
        task = entry["endpoint"]
        out = audit[task]
        out["candidateRows"] += 1
        try:
            s = accepted(raw)
        except (ValueError, RuntimeError):
            ledger.exclude(entry, "unsupportedOrUnresolved")
            out["unsupportedOrUnresolved"] += 1
            return
        mol = Chem.MolFromSmiles(s)
        parent, group = f.identity(mol)
        if task == "bbb" and group in locked_groups:
            ledger.exclude(entry, "comparisonScaffold")
            out["comparisonScaffold"] += 1
            return
        if task == "kpuu":
            from rdkit.Chem.MolStandardize import rdMolStandardize
            enumerator = rdMolStandardize.TautomerEnumerator()
            variants = enumerator.Enumerate(mol)
            if variants.status != rdMolStandardize.TautomerEnumeratorStatus.Completed:
                ledger.exclude(entry, "incompleteTautomers")
                out["incompleteTautomers"] += 1
                return
            _, group = f.identity(enumerator.PickCanonical(variants))
        if not ledger.candidate(entry, s, y, parent, group):
            out["invalidMeasurement"] += 1
            return
        pool[task][s].append((y, source, str(row), parent, group))
        if task == "logBB":
            refs.append([s, name, y, str(row)])
    def records(name, columns, delimiter="\t"):
        with (folder/name).open(encoding="utf-8-sig", newline="") as stream:
            if name == "bbb_martins.tab":
                # In the pinned three-column TSV two display names use malformed
                # quotes. Keep the literal name, parse Drug and Y strictly.
                stream = martins_lines(stream)
            yield from table(stream, delimiter, columns)

    def observe(name, i, task, row, definition, units, **extra):
        return ledger.observe(name, "data", i, task, row, identifier=row.get("NO.") or
                              row.get("Drug_ID") or row.get("PUBCHEM_SID"),
                              study=row.get("study_id") or row.get("reference"),
                              uncertainty=row.get("uncertainty") or row.get("SD"),
                              method=extra.pop("method", row.get("method") or row.get("Method")),
                              species=extra.pop("species", row.get("species") or row.get("Species")),
                              definition=definition, units=units, **extra)

    usable = {r[0] for rows in training.values() for r in rows}
    for i, row in records("bbb_martins.tab", ["Drug", "Y"]):
        e = observe("bbb_martins.tab", i, "bbb", row, "Martins Y = 1", "binary")
        label = binary(row["Y"])
        if i not in usable:
            ledger.exclude(e, "legacyInvalid")
        elif i in (1193, 1194, 1492):
            audit["bbb"]["identityDispute"] += 1
            ledger.exclude(e, "identityDispute")
        else:
            add(e, row["Drug"], label, "Martins", i)

    for i, row in records("B3DB.tsv", ["SMILES", "NO.", "BBB+/BBB-", "group", "comments"]):
        e = observe("B3DB.tsv", i, "bbb", row, "B3DB BBB+ = 1", "binary")
        label = binary(row["BBB+/BBB-"], ("BBB-", "BBB+"))
        if i in roster:
            comparison_ids[i] = e["id"]
            e["comparison"] = True
        if row["NO."] in {"1412","3976","1895"}:
            audit["bbb"]["identityDispute"] += 1
            ledger.exclude(e, "identityDispute")
        elif row["group"] == "D" or row["comments"].endswith("?"):
            audit["bbb"]["excludedSource"] += 1
            ledger.exclude(e, "excludedSource")
        else:
            add(e, row["SMILES"], label, "B3DB", row["NO."])
    check(len(comparison_ids) == len(external), "Invalid comparison mapping")

    measurements = list(records("regression.tsv", ["compound_name","Inchi","comments","SMILES","NO.","logBB"]))
    formulas = defaultdict(set)
    for _, row in measurements:
        formula = row["Inchi"].split("/")[1:2]
        formulas[row["compound_name"].strip().casefold()].add(formula[0] if formula else None)
    for i, row in measurements:
        e = observe("regression.tsv", i, "logBB", row, "Total brain to blood", "log10 ratio")
        name = row["compound_name"].strip().casefold()
        if not name or None in formulas[name] or "" in formulas[name] or len(formulas[name]) != 1 or "?" in row["comments"]:
            audit["logBB"]["identityDispute"] += 1
            ledger.exclude(e, "identityDispute")
            continue
        try:
            value = float(row["logBB"])
        except (ValueError, TypeError):
            audit["logBB"]["nonNumeric"] += 1
            ledger.exclude(e, "nonNumeric")
            continue
        add(e, row["SMILES"], value, "B3DB", row["NO."], row["compound_name"])

    fields = ["PUBCHEM_RESULT_TAG", "Phenotype", "Compound QC", "PUBCHEM_SID", "PUBCHEM_EXT_DATASOURCE_SMILES"]
    for i, row in records("PAMPA.csv", fields, ","):
        e = observe("PAMPA.csv", i, "pampa", row, "High vs moderate or low", "binary",
                    method="PAMPA pH 7.4", species="artificial membrane")
        if not row["PUBCHEM_RESULT_TAG"].isdigit():
            ledger.exclude(e, "nonResult")
            continue
        reasons = pampa_reasons(row["Phenotype"], row["Compound QC"])
        if reasons:
            ledger.exclude(e, *reasons)
            audit["pampa"]["noFitOrQC"] += 1
            audit["pampa"]["+".join(reasons)] += 1
            continue
        add(e, row["PUBCHEM_EXT_DATASOURCE_SMILES"], int(row["Phenotype"] == "High"),
            "NCATS", row["PUBCHEM_SID"])

    for i, row in spreadsheet(folder/"abc.xlsx", 2):
        if i == "3":
            check([row[k] for k in "DEF"] == ["SMILES","Pgp_substrate","BCRP_substrate"], "Column change")
        if int(i) < 4:
            continue
        for key, task in (("E","pgp"), ("F","bcrp")):
            e = ledger.observe("abc.xlsx", "S2", i, task, row, definition="Substrate = 1", units="binary")
            if row.get(key) in ("0","1"):
                add(e, row["D"], binary(row[key]), "Daood S2", i)
            else:
                ledger.exclude(e, "unknownLabel" if row.get(key) else "missingLabel")

    for i, raw in enumerate((folder/"kp.txt").read_text().splitlines(), 1):
        text = re.sub(r"^(?:\[\d+\] )+", "", raw)
        m = re.fullmatch(r"(\S+) (\S+) (MD|Slice|Homog) (\d+(?:,\d+)?) Rat (YES|NO)", text)
        e = ledger.observe("kp.txt", "PDFKit", i, "kpuu", raw,
                           identifier=m[1] if m else None, method=m[3] if m else None,
                           species="rat" if m else None, definition="Kp,uu,brain", units="ratio")
        if i == 145:
            ledger.exclude(e, "identityDispute")
            audit["kpuu"]["identityDispute"] += 1
        elif m:
            add(e, m[2], float(m[4].replace(",", ".")), m[3], i)
        else:
            ledger.exclude(e, "otherSpeciesOrLayout")
            if text.endswith((" YES"," NO")):
                audit["kpuu"]["otherSpeciesOrLayout"] += 1
    for i, row in spreadsheet(folder/"abc.xlsx", 5):
        if i == "3":
            check(row["C"] == "SMILES" and row["H"] == "Kp,uu,brain", "Invalid S5")
        if int(i) <= 3:
            continue
        e = ledger.observe("abc.xlsx", "S5", i, "kpuu", row, definition="Kp,uu,brain",
                           species="rat", units="ratio")
        if row.get("H") and re.fullmatch(r"[0-9.eE+-]+", row["H"]):
            add(e, row["C"], float(row["H"]), "Daood S5", i)
        else:
            ledger.exclude(e, "nonNumeric" if row.get("H") else "missingMeasurement")
    accounting = ledger.resolve()
    curated = defaultdict(list)
    for task, grouped in pool.items():
        for s, values in sorted(grouped.items()):
            if len({r[0] for r in values}) != 1:
                audit[task]["disputedRows"] += len(values)
                continue
            audit[task]["duplicateRows"] += len(values)-1
            y, source, row, parent, group = values[0]
            curated[task].append([s,y,parent,group,source,row])
    for task, rows in curated.items():
        check(len({(r[2],r[3]) for r in rows}) == len({r[2] for r in rows}), "Parent crosses groups")
    parents, groups = map(set, zip(*(f.identity(Chem.MolFromSmiles(r[0])) for r in external)))
    check(parents.isdisjoint(r[2] for r in curated["bbb"]) and
          groups.isdisjoint(r[3] for r in curated["bbb"]), "Archived comparison overlap")
    check(len(groups) == 674 and sum(r[1] for r in external)==478, "Comparison identity mismatch")
    refs = [r for r in refs if len(pool["logBB"][r[0]]) == 1]
    check(accounting["totals"].get("included", 0) == sum(map(len, curated.values())),
          "Ledger does not reconcile to model input")
    return dict(tasks=curated, audit=audit, references=refs, comparison=external, sources=sources,
                comparisonIds=[comparison_ids[r[0]] for r in locked if r[0] in roster], ledger=accounting)
