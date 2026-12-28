"""Offline worksheet import. Preserve drawings and require review before use."""
import base64
from collections import Counter
from fractions import Fraction
import hashlib
import json
import re
from xml.etree import ElementTree as ET

from .intake import records_from_bytes, integers
from . import lab

LIMIT = 48


def ratios(columns):
    """Exact null vector for a unique positive elemental balance, first input = 1."""
    n = len(columns)
    matrix = [[Fraction(c.get(key, 0)) for c in columns] for key in sorted(set().union(*columns))]
    pivot = 0
    # Leave the first species fixed. Any other free variable means ambiguity.
    for j in range(1, n):
        k = next((i for i in range(pivot, len(matrix)) if matrix[i][j]), None)
        if k is None:
            return None
        matrix[pivot], matrix[k] = matrix[k], matrix[pivot]
        row = [v / matrix[pivot][j] for v in matrix[pivot]]
        matrix[pivot] = row
        for i, other in enumerate(matrix):
            if i != pivot and other[j]:
                matrix[i] = [a - other[j]*b for a, b in zip(other, row)]
        pivot += 1
    if any(r[0] for r in matrix[pivot:]):
        return None
    result = [Fraction(1)] + [-row[0] for row in matrix[:pivot]]
    return [float(x) for x in result] if all(0 < x <= 1000 for x in result) else None


# Only present complete, unsigned quantities for explicit assignment. Ignore
# ranges, scientific notation, concentrations expressed as ratios, and free text.
_QUANTITY = re.compile(
    r"(?<![\w.+/−–\-])(\d{1,9}(?:\.\d{1,9})?|\.\d{1,9})\s*"
    r"(equivalents?|equiv|eq|mmol|[µμu]mol|mol|mg|g/mL|g|mL|[µμu]L|M|%)"
    r"(?=$|[\s,;.)])")


def _notes(step, ids):
    notes = []
    for side in ("Above", "Below"):
        for ref in step.get("ReactionStepObjects"+side+"Arrow", "").split():
            for node in ids[ref].iter("t"):
                text = " ".join("".join(node.itertext()).split())
                if not text:
                    continue
                if len(notes) >= 32 or len(text) > 512:
                    raise ValueError("Reduce the number or length of CDXML arrow annotations.")
                candidates = []
                for match in _QUANTITY.finditer(text):
                    value, unit = match.groups()
                    if re.search(r"[\d.]\s*[-–−,]\s*$|[+−\-<>≤≥~]\s*$", text[:match.start()]):
                        continue
                    if re.match(r"\s*/", text[match.end():]):
                        continue
                    unit = unit.replace("μ", "µ").replace("uL", "µL").replace("umol", "µmol")
                    candidates.append(dict(value=value, unit="eq" if unit.startswith("eq") else unit))
                notes.append(dict(ref=ref, side=side, text=text, candidates=candidates))
    return notes


def _cdxml(text, Chem, metadata=None):
    # Read only plain XML. Never resolve a document type, entity or external file.
    if re.search(r'<!ENTITY|<!DOCTYPE[^>]*\[', text, re.I):
        raise ValueError("Export plain CDXML without custom entities.")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError("Malformed CDXML. Export a fresh copy.") from exc
    if root.tag != "CDXML":
        raise ValueError("Expected a ChemDraw CDXML document.")
    fragments = list(root.iter("fragment"))
    steps = list(root.iter("step"))
    if not 1 <= len(fragments) <= LIMIT or len(steps) > 16:
        raise ValueError("Choose a drawing with 1–48 structures and at most 16 steps.")
    ids = {}
    for node in root.iter():
        key = node.get("id")
        if key:
            if key in ids:
                raise ValueError("Duplicate CDXML identifiers. Re-export the drawing.")
            ids[key] = node
    sources = {}
    for frag in fragments:
        key = frag.get("id")
        atoms = frag.findall("n")
        if (not key or not key.isdecimal() or not 1 <= len(atoms) <= 300 or
                any(a.get("NodeType", "Element") != "Element" for a in atoms) or
                frag.find(".//fragment") is not None or
                any(b.get("Order", "1") not in ("1", "2", "3", "1.5") for b in frag.findall("b"))):
            raise ValueError("Expand abbreviations, groups and query atoms in ChemDraw before export.")
        doc = ET.Element("CDXML", BondLength=root.get("BondLength", "14.4"))
        ET.SubElement(doc, "page").append(frag)
        mols = Chem.MolsFromCDXML(ET.tostring(doc, encoding="unicode"), removeHs=False)
        if (len(mols) != 1 or mols[0].GetNumAtoms() != len(atoms) or
                mols[0].GetNumBonds() != len(frag.findall("b")) or
                [a.GetAtomicNum() for a in mols[0].GetAtoms()] !=
                [int(a.get("Element", "6")) for a in atoms]):
            raise ValueError("A ChemDraw structure changed on import. Export expanded structures as RXN.")
        sources[key] = mols[0]
    warnings = ["Review linked arrow text manually. No amounts are assigned from text or drawing positions."]
    if not steps:
        warnings.append("No encoded reaction step. Assign roles manually or export a reaction as RXN.")
        return [[("unassigned", m) for m in sources.values()]], warnings
    result, used = [], set()
    for step in steps:
        parts = []
        for attr, role in (("Reactants", "reactant"), ("Products", "product"),
                           ("ObjectsAboveArrow", "agent"), ("ObjectsBelowArrow", "agent")):
            for key in step.get("ReactionStep"+attr, "").split():
                obj = ids.get(key)
                if obj is None:
                    raise ValueError("Missing ChemDraw step reference. Export the step as RXN.")
                keys = [f.get("id") for f in obj.iter("fragment")]
                if not keys and role != "agent":
                    raise ValueError("A reactant or product has no explicit structure.")
                for k in keys:
                    if k in [p[1] for p in parts]:
                        raise ValueError("A structure appears twice in one step. Check scheme roles.")
                    parts.append((role, k))
                    used.add(k)
        if not {"reactant", "product"}.issubset(r for r, _ in parts):
            raise ValueError("Incomplete step. Export the desired reaction separately as RXN.")
        if metadata is not None:
            metadata.append(dict(sourceId=step.get("id", ""), records=[k for _, k in parts],
                                 notes=_notes(step, ids)))
        result.append([(role, sources[k]) for role, k in parts])
    if used != set(sources):
        warnings.append("Unassigned structures appear in a separate group. Review them before using the table.")
        result.append([("unassigned", m) for k, m in sources.items() if k not in used])
    return result, warnings


def _read(text, suffix, Chem):
    if suffix == ".cdxml":
        return _cdxml(text, Chem)
    if suffix == ".rxn":
        sections = re.split(r'(?m)^\$MOL[ \t]*\n', text)
        head = sections[0].splitlines()
        if len(head) != 5 or head[0].strip() != "$RXN" or head[4][9:].strip():
            raise ValueError("Choose one MDL RXN V2000 reaction.")
        a, b, c = integers(head[4][:6]+(head[4][6:9] if head[4][6:].strip() else "  0"), 3)
        if not a or not b or a+b+c != len(sections)-1 or a+b+c > LIMIT:
            raise ValueError("Check the RXN component counts.")
        parts = []
        for role, block in zip(["reactant"]*a+["product"]*b+["agent"]*c, sections[1:]):
            if not block.rstrip().endswith("M  END") or block.count("M  END") != 1 or "V2000" not in block:
                raise ValueError("Expected one complete V2000 molecule per RXN participant.")
            parts.append((role, Chem.MolFromMolBlock(block, removeHs=False)))
        return [parts], []
    if suffix in (".mol", ".sdf"):
        records = records_from_bytes(text.encode(), suffix)
        if len(records) > LIMIT:
            raise ValueError("Import at most 48 structures at once.")
        lines = text.split("\n")
        parts = []
        for row in records:
            start = row["first_line"]-1
            block = "\n".join(lines[start:start+5+row["atoms"]+row["bonds"]])+"\n"
            parts.append(("unassigned", Chem.MolFromMolBlock(block, removeHs=False)))
        return [parts], ["Assign roles to the imported structures."]
    if suffix not in (".smi", ".rsmi"):
        raise ValueError("Use ChemDraw CDXML, RXN V2000, MOL, SDF or SMILES.")
    fields = text.strip().split(">")
    if len(fields) not in (1, 3) or not fields[0] or not fields[-1] or re.search(r"\s", text.strip()):
        raise ValueError("Paste one SMILES or reactants>agents>products without spaces or names.")
    roles = ["unassigned"] if len(fields) == 1 else ["reactant", "agent", "product"]
    parts = []
    for role, field in zip(roles, fields):
        if field:
            for token in field.split("."):
                if not token or len(token) > 4096 or len(parts) >= LIMIT:
                    raise ValueError("Check the SMILES components. Import at most 48 structures.")
                parts.append((role, Chem.MolFromSmiles(token)))
    return [parts], ["Dots separate structures. Check each component and any omitted counterions."]


def _describe(mol, Chem):
    from rdkit.Chem import Descriptors, rdMolDescriptors, rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    if mol is not None and mol.GetStereoGroups():
        raise ValueError("Review enhanced stereochemistry before using a worksheet participant.")
    if (mol is None or not 1 <= mol.GetNumAtoms() <= 300 or len(Chem.GetMolFrags(mol)) != 1 or
            any(a.HasQuery() or not a.GetAtomicNum() or a.GetNumRadicalElectrons() or
                a.GetIsotope() or a.GetFormalCharge() for a in mol.GetAtoms()) or
            any(b.HasQuery() for b in mol.GetBonds()) or Chem.GetMolSubstanceGroups(mol)):
        raise ValueError("Check structure identity. Use single, neutral, expanded molecules without queries, charges, radicals or isotopes.")
    mol = Chem.Mol(mol)
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    key = lab.key_for(mol)
    name = lab.lookup(key).get("name") or formula
    smiles = Chem.MolToSmiles(mol)
    # Regenerate only the display copy from the graph. No input SVG, aliases
    # or other drawing metadata are embedded in the worksheet.
    depiction = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(depiction)
    rdDepictor.StraightenDepiction(depiction)
    draw = rdMolDraw2D.MolDraw2DSVG(-1, -1, -1, -1, True)
    options = draw.drawOptions()
    mean = rdMolDraw2D.MeanBondLength(depiction) if depiction.GetNumBonds() else 1.5
    rdMolDraw2D.SetACS1996Mode(options, mean)
    options.padding = .10
    draw.DrawMolecule(depiction)
    draw.FinishDrawing()
    # RDKit's flexible canvas rounds to pixels. Set the vector file's
    # physical dimensions in points using its actual mean bond length.
    bonds = [(draw.GetDrawCoords(b.GetBeginAtomIdx()) - draw.GetDrawCoords(b.GetEndAtomIdx())).Length()
             for b in depiction.GetBonds()]
    factor = 14.4 * len(bonds) / sum(bonds) if bonds else 1
    width, height = draw.Width()*factor, draw.Height()*factor
    svg = re.sub(r"width='[0-9]+px' height='[0-9]+px'",
                 f"width='{width:.4f}pt' height='{height:.4f}pt'", draw.GetDrawingText(), count=1)
    svg = svg.replace("font-family:sans-serif", "font-family:Arial,Helvetica,sans-serif")
    svg = svg.replace("stroke-width:0.6px", f"stroke-width:{.6/factor:.4f}px")
    svg = svg.replace("font-size:10px", f"font-size:{10/factor:.4f}px")
    return dict(name=name, formula=formula, smiles=smiles, mw=Descriptors.MolWt(mol),
                review=key is None, width=width, height=height,
                svg=base64.b64encode(svg.encode()).decode()), Counter(
                    a.GetAtomicNum() for a in Chem.AddHs(mol).GetAtoms())


def scheme_json(raw, suffix):
    from rdkit import Chem, rdBase
    if len(raw) > 2*1024*1024 or b"\0" in raw:
        raise ValueError("Use a text export up to 2 MiB. Save binary ChemDraw files as CDXML.")
    text = raw.decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n")
    steps = []
    with rdBase.BlockLogs():
        try:
            metadata = []
            groups, warnings = (_cdxml(text, Chem, metadata) if suffix == ".cdxml"
                                else _read(text, suffix, Chem))
            for index, group in enumerate(groups):
                rows, columns = [], []
                for role, mol in group:
                    row, counts = _describe(mol, Chem)
                    row.update(role=role, equiv=None)
                    rows.append(row)
                    if role in ("reactant", "product"):
                        columns.append({k: -v if role == "product" else v for k, v in counts.items()})
                balanced = ratios(columns) if columns else None
                if balanced:
                    values = iter(balanced)
                    for row in rows:
                        if row["role"] in ("reactant", "product"):
                            row["equiv"] = next(values)
                meta = metadata[index] if index < len(metadata) else {}
                records = meta.pop("records", None)
                for i, row in enumerate(rows):
                    row["record"] = records[i] if records else str(i+1)
                steps.append(dict(rows=rows, balanced=bool(balanced), **meta))
        except (RuntimeError, OverflowError, IndexError, TypeError) as exc:
            raise ValueError("Structure import failed. Review the drawing or export an expanded RXN.") from exc
    return json.dumps(dict(steps=steps, warnings=warnings, sha256=hashlib.sha256(raw).hexdigest(),
                           rdkit=rdBase.rdkitVersion), allow_nan=False).encode()
