"""Local Mac document reader. Keep the source separate from all display copies."""
import base64
import hashlib
import json
import math
import re
from xml.etree import ElementTree as ET

from rdkit import Chem

from .scheme import _cdxml


def _blocks(text, suffix):
    if text.lstrip().startswith("<"):
        groups, _ = _cdxml(text, Chem)
        root = ET.fromstring(text)
        if root.find(".//step") is not None:
            raise ValueError("Open reaction drawings in Stoichiometry.")
        for i, (fragment, (_, mol)) in enumerate(zip(root.iter("fragment"), groups[0], strict=True), 1):
            nodes = fragment.findall("n")
            ids = {node.get("id"): j for j, node in enumerate(nodes)}
            for node, atom in zip(nodes, mol.GetAtoms(), strict=True):
                if (node.get("id") is None or node.get("p") is None or
                        int(node.get("Charge", "0")) != atom.GetFormalCharge() or
                        int(node.get("Isotope", "0")) != atom.GetIsotope()):
                    raise ValueError("Check CDXML positions, charge and isotope labels.")
            for edge in fragment.findall("b"):
                bond = mol.GetBondBetweenAtoms(ids[edge.get("B")], ids[edge.get("E")])
                if bond is None or (not bond.GetIsAromatic() and
                                    bond.GetBondTypeAsDouble() != float(edge.get("Order", "1"))):
                    raise ValueError("Check CDXML bonds.")
            yield mol, dict(title=f"Fragment {i}", format="CDXML", first_line=1,
                            last_line=len(text.splitlines()), fields=[])
        return
    lines = text.split("\n")
    while lines and not lines[-1].strip():
        lines.pop()
    ends = [i for i, s in enumerate(lines) if s.rstrip() == "$$$$"]
    if (ends or suffix == ".sdf") and (not ends or ends[-1] != len(lines)-1):
        raise ValueError("Terminate each SDF record with $$$$.")
    if len(ends) > 256:
        raise ValueError("Split the drawing into files of at most 256 records.")
    start = 0
    for i, end in enumerate(ends or [len(lines)], 1):
        block = lines[start:end]
        fmt = block[3].rstrip()[-5:] if len(block) > 3 else ""
        if fmt not in ("V2000", "V3000"):
            raise ValueError(f"Record {i} needs three header lines and V2000 or V3000 counts.")
        stops = [j for j, s in enumerate(block[4:], 4) if s.rstrip() == "M  END"]
        if len(stops) != 1:
            raise ValueError(f"Check M  END and record separators in record {i}.")
        stop = stops[0]
        fields = []
        for s in block[stop+1:]:
            if s.startswith(">") and ends:
                match = re.search(r"<([^<>]+)>", s)
                if not match:
                    raise ValueError(f"Invalid data field in record {i}.")
                fields.append(dict(header=s, name=match[1], value=[]))
            elif fields:
                fields[-1]["value"].append(s)
            elif s.strip():
                raise ValueError(f"Unexpected data after record {i}.")
        for field in fields:
            field["value"] = "\n".join(field["value"]).rstrip("\n")
        if fmt == "V3000":
            counts = [s.split()[3:5] for s in block[4:stop] if s.startswith("M  V30 COUNTS ")]
            if len(counts) != 1:
                raise ValueError(f"Invalid V3000 counts in record {i}.")
            sizes = list(map(int, counts[0]))
        else:
            sizes = [int(block[3][:3]), int(block[3][3:6])]
        mol = Chem.MolFromMolBlock("\n".join(block[:stop+1])+"\n", sanitize=False,
                                   removeHs=False, strictParsing=True)
        if mol is None or [mol.GetNumAtoms(), mol.GetNumBonds()] != sizes:
            raise ValueError(f"Check atoms and bonds in {fmt} record {i}. Original unchanged.")
        yield mol, dict(title=block[0], format=fmt, first_line=start+1, last_line=end, fields=fields)
        start = end+1


def read(raw, suffix):
    if suffix not in (".mol", ".sdf", ".cdxml") or not 0 < len(raw) <= 8*1024*1024:
        raise ValueError("Select a MOL, SDF or CDXML file up to 8 MiB.")
    text = raw.decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n")
    if "\0" in text:
        raise ValueError("Export a text MOL, SDF or CDXML file.")
    graphs, records = [], []
    total = 0
    for i, (mol, info) in enumerate(_blocks(text, suffix), 1):
        total += mol.GetNumAtoms()
        if not 1 <= mol.GetNumAtoms() <= 4096 or total > 32000:
            raise ValueError("Use 1–4096 atoms per structure and up to 32,000 per file.")
        if (Chem.GetMolSubstanceGroups(mol) or
                any(a.HasQuery() or not a.GetAtomicNum() or a.HasProp("molFileAlias")
                    for a in mol.GetAtoms()) or
                any(b.HasQuery() or b.GetBondTypeAsDouble() not in (1, 1.5, 2, 3)
                    for b in mol.GetBonds())):
            raise ValueError(f"Expand groups and check query atoms or bonds in record {i}.")
        if not mol.GetNumConformers() or any(not math.isfinite(v) or abs(v) > 1e6
                                             for p in mol.GetConformer().GetPositions() for v in p):
            raise ValueError(f"Check coordinates in record {i}.")
        graphs.append(mol)
        records.append(dict(info, id=i, atoms=mol.GetNumAtoms(), bonds=mol.GetNumBonds()))
    return records, graphs


def stereo_labels(mol):
    Chem.AssignCIPLabels(mol)
    labels = []
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels.append([atom.GetIdx(), atom.GetIdx(), atom.GetProp("_CIPCode")])
    for bond in mol.GetBonds():
        if bond.HasProp("_CIPCode"):
            labels.append([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetProp("_CIPCode")])
    return labels


def identity(raw, suffix, index, mol):
    """Hash the ordered source graph, never a canonicalized atom permutation."""
    atoms = [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge(), a.GetNumExplicitHs(),
              a.GetNoImplicit(), a.GetAtomMapNum(), a.GetIsAromatic(), str(a.GetChiralTag()),
              a.GetNumRadicalElectrons()) for a in mol.GetAtoms()]
    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble(),
              str(b.GetStereo()), str(b.GetBondDir()), list(b.GetStereoAtoms()))
             for b in mol.GetBonds()]
    encoded = json.dumps(["ordered/1", atoms, edges], separators=(",", ":")).encode()
    return dict(sourceSHA256=hashlib.sha256(raw).hexdigest(), record=index, suffix=suffix.lower(),
                graphSHA256=hashlib.sha256(encoded).hexdigest())


def preview(records, graphs, index=None, raw=None, suffix=None):
    output = []
    for record, mol in zip(records, graphs, strict=True):
        conf = mol.GetConformer()
        output.append(dict(name=record["title"], format=record["format"], spatial=conf.Is3D(),
                           atoms=[a.GetSymbol() for a in mol.GetAtoms()],
                           labels=[dict(charge=a.GetFormalCharge(), isotope=a.GetIsotope(),
                                        stereo=str(a.GetChiralTag())) for a in mol.GetAtoms()],
                           xyz=conf.GetPositions().tolist(),
                           bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble(),
                                   str(b.GetStereo()), str(b.GetBondDir())] for b in mol.GetBonds()]))
    result = dict(records=output)
    if index is not None:
        from rdkit.Chem import Draw, rdDepictor
        if type(index) is not int or not 0 <= index < len(graphs):
            raise ValueError("Select a valid record.")
        if raw is not None:
            result["identity"] = identity(raw, suffix, index, graphs[index])
        copy = Chem.Mol(graphs[index])
        try:
            if copy.GetNumAtoms() > 500 or Chem.SanitizeMol(copy, catchErrors=True):
                raise ValueError()
            # Only expose assignments from a successfully sanitized copy with
            # unchanged atom identities. Never replace the supplied bond table.
            original = graphs[index]
            if ([(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in copy.GetAtoms()]
                    == [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope())
                        for a in original.GetAtoms()] and
                    [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in copy.GetBonds()]
                    == [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in original.GetBonds()]):
                for label, atom in zip(output[index]["labels"], copy.GetAtoms(), strict=True):
                    label["hybridization"] = str(atom.GetHybridization())
                    label["aromatic"] = atom.GetIsAromatic()
            Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
            result["expectedStereo"] = stereo_labels(Chem.Mol(copy))
            if copy.GetConformer().Is3D():
                rdDepictor.Compute2DCoords(copy)
            img = Draw.MolToImage(copy, size=(850, 650)).convert("RGB")
            result["drawing"] = base64.b64encode(img.tobytes()).decode("ascii")
        except (ValueError, RuntimeError, OverflowError):
            result["warning"] = "2D drawing unavailable. Check valence and size (500 atoms maximum)."
    return json.dumps(result, allow_nan=False).encode()
