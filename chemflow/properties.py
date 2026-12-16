"""Optional, offline, single-component 2D descriptors. No endpoint predictions."""
import hashlib
import json
import math
import platform

from . import __version__, lab
from .intake import inspect, integers


def _read_graph(block, record, Chem, desc):
    mol = Chem.MolFromMolBlock("\n".join(block) + "\n", sanitize=False,
                               removeHs=False, strictParsing=True)
    if mol is None:
        raise ValueError("RDKit rejected the V2000 structure")
    symbols = [line[31:34].strip() for line in block[4:4+record["atoms"]]]
    if [a.GetSymbol() for a in mol.GetAtoms()] != symbols:
        raise ValueError("Atom order or symbol changed on import")
    if mol.GetNumBonds() != record["bonds"]:
        raise ValueError("Bond count changed on import")
    for line in block[4+record["atoms"]:-1]:
        a, b, kind = integers(line, 3)
        bond = mol.GetBondBetweenAtoms(a-1, b-1)
        if bond is None or bond.GetBondTypeAsDouble() != (1.5 if kind == 4 else kind):
            raise ValueError("Bond connectivity or type changed on import")
    return _checked_mol(mol, Chem, desc)


def _checked_mol(mol, Chem, desc):
    if any(a.HasQuery() or not a.GetAtomicNum() for a in mol.GetAtoms()):
        raise ValueError("Query atoms and placeholders require review")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Multiple components require manual review")
    if Chem.SanitizeMol(mol, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        raise ValueError("RDKit sanitization failed")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Radicals require manual review")

    # Normalize ordinary explicit hydrogen atoms for consistent rotor counts.
    formula = desc.CalcMolFormula(mol)
    mol = Chem.RemoveHs(mol)
    if desc.CalcMolFormula(mol) != formula:
        raise ValueError("Formula changed during hydrogen normalization")
    return mol, formula


def _describe(block, record, graph=None):
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors as desc

    mol, formula = (_read_graph(block, record, Chem, desc) if graph is None else
                    _checked_mol(Chem.Mol(graph), Chem, desc))
    values = {
        "molar_mass_g_mol": Descriptors.MolWt(mol),
        "clogp": Crippen.MolLogP(mol),
        "tpsa_A2": desc.CalcTPSA(mol, includeSandP=False),
        "hbd": desc.CalcNumHBD(mol),
        "hba": desc.CalcNumHBA(mol),
        "rotatable_bonds": desc.CalcNumRotatableBonds(mol, desc.NumRotatableBondsOptions.Strict),
        "formal_charge": Chem.GetFormalCharge(mol),
    }
    if not all(math.isfinite(v) for v in values.values()):
        raise ValueError("Non-finite descriptor")
    return dict(formula=formula, **values), lab.key_for(mol), desc.CalcExactMolWt(mol)


def properties_json(path, raw, records, graphs=None):
    try:
        from rdkit import rdBase
    except (ImportError, OSError) as exc:
        raise ValueError("RDKit unavailable. Start Oxiranyl with the separate RDKit environment.") from exc

    lines = raw.decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n").split("\n")
    rows, references = [], {}
    for i, record in enumerate(records):
        start = record["first_line"] - 1
        end = start + 5 + record["atoms"] + record["bonds"]
        row = dict(id=record["id"], title=record["title"], first_line=start + 1)
        try:
            values, key, exact_mass = _describe(lines[start:end], record,
                                                None if graphs is None else graphs[i])
        except (ImportError, OSError) as exc:
            raise ValueError("RDKit descriptor modules unavailable. Check the RDKit environment.") from exc
        except ValueError as exc:
            row.update(status="rejected", reason=str(exc))
        except (RuntimeError, OverflowError):
            row.update(status="rejected", reason="RDKit could not process this record")
        else:
            if key and key not in references:
                reference = lab.lookup(key)
                if reference["status"] == "matched":
                    references[key] = reference
            else:
                reference = references[key] if key else {"status": "review"}
            row.update(status="calculated", values=values, exact_mass_Da=exact_mass,
                       lab_status=reference["status"], lab_key=key if key in references else None)
        rows.append(row)

    report = dict(
        schema="oxiranyl-properties/1", input=path.name, sha256=hashlib.sha256(raw).hexdigest(),
        oxiranyl=__version__, python=platform.python_version(), rdkit=rdBase.rdkitVersion,
        records=rows, method="RDKit 2D descriptors, as drawn, sanitized, ordinary H normalized",
        conventions={"clogp": "Wildman-Crippen", "tpsa_A2": "N/O only",
                     "rotatable_bonds": "strict", "molar_mass_g_mol": "average"},
        limitations=["Synthetic checks only. Identity, stereochemistry and protonation unverified.",
                     "No docking, BBB, ADMET, potency or exposure predictions."],
        lab_references=references,
        lab_sources=lab.SOURCES,
        lab_notes=["Exact canonical isomeric structure matches only. Check sample identity and form.",
                   "Molar conversions are per litre of pure solvent. Boiling pressure unspecified."],
        validation="experimental", endpoints={"BBB": "unassessed", "ADMET": "unassessed",
                                               "CNS exposure": "unassessed"},
    )
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def generate_properties(path, output):
    raw, records = inspect(path)
    data = properties_json(path, raw, records)
    output.mkdir(parents=True, exist_ok=False)
    with (output / "properties.json").open("xb") as stream:
        stream.write(data)
    return sum(r["status"] == "rejected" for r in json.loads(data)["records"])
