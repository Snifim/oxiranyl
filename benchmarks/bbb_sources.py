"""Public study readers. Never fetch inputs or execute spreadsheet formulas."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from rdkit import Chem
from chemflow import benchmark_bbb as legacy, bbb_features as f
from chemflow.custom import checked_ligand, check
from benchmarks.bbb_policy import eligible


def verify(folder):
    sources = json.loads(Path("benchmarks/bbb-sources.json").read_text())
    for key, meta in sources.items():
        if key in {"external.tsv", "S.csv", "PETBD.csv", "rat.docx"}:
            continue
        check(sha256((folder / key).read_bytes()).hexdigest() == meta["sha256"], "Source mismatch: " + key)
    return sources


def spreadsheet(path, sheet):
    with ZipFile(path) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        tree = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
        for row in tree.findall(".//{*}row"):
            cells = {}
            for c in row.findall("{*}c"):
                v = c.find("{*}v")
                if v is not None and c.find("{*}f") is None:
                    cells[c.get("r").rstrip("0123456789")] = (strings[int(v.text)]
                        if c.get("t") == "s" else v.text)
            yield row.get("r"), cells


def accepted(smiles):
    mol = checked_ligand(Chem.MolFromSmiles(smiles))
    check(not mol.HasSubstructMatch(legacy.BACKBONE) or
          len(mol.GetSubstructMatches(legacy.BACKBONE)) < 2, "peptide")
    return Chem.MolToSmiles(mol)


def read(folder):
    sources = verify(folder)
    training, _ = legacy.read_table(folder/"bbb_martins.tab", True)
    table, _ = legacy.read_table(folder/"B3DB.tsv", False)
    locked = legacy.filtered(table, Counter(), set(training), {r[0][3] for r in training.values()})
    locked_groups = {r[3] for r in locked}
    external = [(accepted(r[1]),r[2],r[1]) for r in locked if eligible(r)]
    check(len(locked) == 1424 and len(external) == 867, "Changed archived cohort")
    pool = defaultdict(lambda: defaultdict(list))
    audit = defaultdict(Counter)
    refs = []

    def add(task, raw, y, source, row, name=""):
        out = audit[task]
        out["candidateRows"] += 1
        try:
            s = accepted(raw)
        except (ValueError, RuntimeError):
            out["unsupportedOrUnresolved"] += 1
            return
        mol = Chem.MolFromSmiles(s)
        parent, group = f.identity(mol)
        if task == "bbb" and group in locked_groups:
            out["comparisonScaffold"] += 1
            return
        if task == "kpuu":
            from rdkit.Chem.MolStandardize import rdMolStandardize
            enumerator = rdMolStandardize.TautomerEnumerator()
            variants = enumerator.Enumerate(mol)
            if variants.status != rdMolStandardize.TautomerEnumeratorStatus.Completed:
                out["incompleteTautomers"] += 1
                return
            _, group = f.identity(enumerator.PickCanonical(variants))
        pool[task][s].append((y, source, str(row), parent, group))
        if task == "logBB":
            refs.append([s, name, y, str(row)])
    for rows in training.values():
        for index, smi, label, _, _ in rows:
            if index in (1193,1194,1492):
                audit["bbb"]["identityDispute"] += 1
                continue
            add("bbb", smi, label, "Martins", index)
    with (folder/"B3DB.tsv").open(encoding="utf-8-sig",newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            smi = row["SMILES"]
            label = int(row["BBB+/BBB-"] == "BBB+")
            if row["NO."] in {"1412","3976","1895"}:
                audit["bbb"]["identityDispute"] += 1
                continue
            if row["group"] == "D" or row["comments"].endswith("?"):
                audit["bbb"]["excludedSource"] += 1
            else:
                add("bbb", smi, label, "B3DB", row["NO."])
    check(len(external) == 867, "Invalid comparison mapping")
    with (folder/"regression.tsv").open(encoding="utf-8-sig",newline="") as stream:
        measurements = list(csv.DictReader(stream, delimiter="\t"))
        formulas = defaultdict(set)
        for row in measurements:
            formulas[row["compound_name"].strip().casefold()].add(row["Inchi"].split("/")[1])
        for row in measurements:
            name = row["compound_name"].strip().casefold()
            if not name or len(formulas[name]) != 1 or "?" in row["comments"]:
                audit["logBB"]["identityDispute"] += 1
                continue
            try:
                value = float(row["logBB"])
            except (ValueError, TypeError):
                audit["logBB"]["nonNumeric"] += 1
                continue
            add("logBB", row["SMILES"], value, "B3DB", row["NO."], row["compound_name"])
    with (folder/"PAMPA.csv").open(newline="") as stream:
        for r in csv.DictReader(stream):
            if not r["PUBCHEM_RESULT_TAG"].isdigit():
                continue
            if r["Phenotype"] not in ("Low","Moderate","High") or r["Compound QC"] != "QC'ed NCATS":
                audit["pampa"]["noFitOrQC"] += 1
                continue
            add("pampa", r["PUBCHEM_EXT_DATASOURCE_SMILES"], int(r["Phenotype"] == "High"),
                "NCATS", r["PUBCHEM_SID"])
    for i, row in spreadsheet(folder/"abc.xlsx", 2):
        if i == "3":
            check([row[k] for k in "DEF"] == ["SMILES","Pgp_substrate","BCRP_substrate"], "Column change")
        if int(i) < 4:
            continue
        for key, task in (("E","pgp"), ("F","bcrp")):
            if row.get(key) in ("0","1"):
                add(task,row["D"],int(row[key]),"Daood S2",i)
    # Only complete lines from the pinned PDFKit extraction. Do not infer missing stereo,
    # join broken lines, translate names to structures or impute missing measurements.
    for i, text in enumerate((folder/"kp.txt").read_text().splitlines(), 1):
        text = re.sub(r"^(?:\[\d+\] )+", "", text)
        m = re.fullmatch(r"(\S+) (\S+) (MD|Slice|Homog) (\d+(?:,\d+)?) Rat (YES|NO)", text)
        if i == 145:
            audit["kpuu"]["identityDispute"] += 1
            continue
        if m:
            add("kpuu",m[2],float(m[4].replace(",", ".")),m[3],i)
        elif text.endswith((" YES"," NO")):
            audit["kpuu"]["otherSpeciesOrLayout"] += 1
    # Appendix S5 is a separate rat measurement source. Never use its prediction columns.
    for i, row in spreadsheet(folder/"abc.xlsx", 5):
        if i == "3":
            check(row["C"] == "SMILES" and row["H"] == "Kp,uu,brain", "Invalid S5")
        if int(i) > 3 and row.get("H") and re.fullmatch(r"[0-9.eE+-]+", row["H"]):
            add("kpuu",row["C"],float(row["H"]),"Daood S5",i)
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
    return dict(tasks=curated, audit=audit, references=refs, comparison=external, sources=sources)
