"""Local structure annotations. Preview metadata only, never a docking directive."""
from collections import defaultdict
import re
import json
from hashlib import sha256

# Explicit limits keep optional annotations bounded independently of coordinate size.
MAX_SITES, MAX_MEMBERS, MAX_XREF = 512, 8192, 60000


def _text(value, limit=300):
    clean = " ".join(value.split())
    if len(clean) > limit or (clean and not clean.isprintable()):
        raise ValueError("Invalid field")
    return clean


def _category(block, prefix, limit):
    """Use only present columns. An absent optional column must not hide a whole table."""
    table = block.find_mmcif_category("_" + prefix + ".")
    if len(table) > limit:
        raise ValueError("Too many annotations")
    if not table:
        return
    import gemmi
    names = [key.split(".", 1)[1].lower() for key in table.tags]
    for row in table:
        # A question mark is an unknown operation. A dot means inapplicable.
        yield {k: ("?" if v == "?" else gemmi.cif.as_string(v))
               for k, v in zip(names, row, strict=True)
               if v not in (".", "?") or (k == "symmetry" and v == "?")}


def _pdb(text):
    sites, records, bad = {}, defaultdict(list), set()
    current = None
    for line in text.splitlines():
        if line.startswith("REMARK 800 "):
            value = line[11:80].strip()
            key, sep, data = value.partition(":")
            if key.strip() == "SITE_IDENTIFIER" and sep:
                current = data.strip()
                if not current or current in sites:
                    bad.add(current)
                sites[current] = {}
            elif current and sep and key.strip() in ("EVIDENCE_CODE", "SITE_DESCRIPTION"):
                field = "details" if key.strip() == "SITE_DESCRIPTION" else "pdbx_evidence_code"
                if field in sites[current]:
                    bad.add(current)
                sites[current][field] = data.strip()
            elif current and value and "details" in sites[current]:
                sites[current]["details"] = _text(sites[current]["details"] + " " + value)
        elif line.startswith("SITE  "):
            records[line[11:14].strip()].append(line.ljust(61))
        if len(sites) + len(records) > MAX_SITES * 2:
            raise ValueError("Too many site records")
    groups = {}
    for key, lines in records.items():
        members = []
        for index, line in enumerate(lines, 1):
            if line[7:10].strip() != str(index) or line[15:17] != lines[0][15:17]:
                bad.add(key)
            for i in (18, 29, 40, 51):
                if line[i:i+10].strip():
                    members.append(dict(auth_asym_id=line[i+4].strip(), auth_seq_id=line[i+5:i+9].strip(),
                                        auth_comp_id=line[i:i+3].strip(), pdbx_auth_ins_code=line[i+9].strip()))
            if len(members) != index * 4 and index < len(lines):
                bad.add(key)
        if not key or not members or lines[0][15:17].strip() != str(len(members)):
            bad.add(key)
        groups[key] = members
    return sites, groups, bad


def _cif(block):
    sites, groups, bad = {}, defaultdict(list), set()
    for site in _category(block, "struct_site", MAX_SITES):
        key = site.get("id", "")
        if not key or key in sites:
            bad.add(key)
        sites[key] = site
    for row in _category(block, "struct_site_gen", MAX_MEMBERS):
        key = row.get("site_id", "")
        if not key or key not in sites:
            bad.add(key)
        groups[key].append(row)
    for key, site in sites.items():
        total = site.get("pdbx_num_residues")
        if not groups[key] or (total and total != str(len(groups[key]))):
            bad.add(key)
    return sites, groups, bad


def _index(model):
    by_auth, by_label = defaultdict(list), defaultdict(list)
    for chain in model:
        for res in chain:
            if res.het_flag != "A":
                continue
            # Use both keys on the same residue, before any chain exclusions.
            pair = (chain.name, res)
            by_auth[chain.name, str(res.seqid.num)].append(pair)
            if res.subchain and res.label_seq is not None:
                by_label[res.subchain, str(res.label_seq)].append(pair)
    return by_auth, by_label


def _member(row, indices):
    result = _resolve(row, indices)
    if "issue" in result:
        if "auth_asym_id" in row:
            result["sourceChain"] = _text(row["auth_asym_id"], 32)
        prefix = "auth_" if "auth_asym_id" in row else "label_"
        fields = [row.get(prefix + s, "") for s in ("asym_id", "comp_id", "seq_id")]
        identity = _text(" ".join(fields), 64)
        if identity:
            result["issue"] += " · " + ("Label " if prefix == "label_" else "") + identity
    return result


def _resolve(row, indices):
    if row.get("symmetry", "1_555") not in ("1_555", "1555"):
        return dict(issue="Symmetry copy")
    if any(row.get(k) for k in ("pdbx_auth_ins_code", "label_alt_id", "auth_atom_id", "label_atom_id")):
        return dict(issue="Insertion, alternate or atom-specific record")
    pair = None
    for prefix, index in zip(("auth_", "label_"), indices):
        key = (row.get(prefix + "asym_id"), row.get(prefix + "seq_id"))
        if None not in key and row.get(prefix + "comp_id"):
            hits = index.get(key, ())
            if len(hits) != 1:
                return dict(issue="Missing, ambiguous or nonprotein")
            pair = hits[0]
            break
    if pair is None:
        return dict(issue="Incomplete identifiers")
    chain, res = pair
    for prefix, index, key in (("auth_", indices[0], (chain, str(res.seqid.num))),
                               ("label_", indices[1], (res.subchain, str(res.label_seq)))):
        if any(row.get(prefix + k, v) != v
               for k, v in zip(("asym_id", "seq_id", "comp_id"), (*key, res.name))):
            return dict(issue="Identifier conflict")
        if prefix+"seq_id" in row and len(index.get(key, ())) != 1:
            return dict(issue="Ambiguous numbering")
    result = dict(chain=chain, number=res.seqid.num, name=res.name)
    if res.subchain and res.label_seq is not None:
        result["label"] = f"{res.subchain}:{res.label_seq}"
    return result


def _sifts(block, labels):
    """Accept only direct, observed and one-to-one mappings within each polymer copy."""
    import gemmi
    forward, reverse = defaultdict(set), defaultdict(set)
    for row in _category(block, "pdbx_sifts_xref_db", MAX_XREF):
        key = row.get("asym_id"), row.get("seq_id")
        hits = labels.get(key, ())
        if len(hits) != 1:
            continue
        chain, res = hits[0]
        name = gemmi.find_tabulated_residue(res.name)
        letter = name.one_letter_code
        acc, number = row.get("unp_acc", ""), row.get("unp_num", "")
        source = chain, res.seqid.num, res.name
        target = acc, number, letter
        # A rejected alignment still disputes an otherwise unique reverse link.
        reverse[chain, acc, number].add(source)
        if (not name.is_amino_acid() or letter not in "ACDEFGHIKLMNPQRSTVWY" or
                row.get("observed") != "1" or row.get("entity_id") != res.entity_id or
                row.get("mon_id") != res.name or row.get("unp_res") != letter or
                not re.fullmatch(r"[A-Z0-9]{6,10}(?:-[1-9]\d*)?", acc) or
                not re.fullmatch(r"[1-9][0-9]{0,6}", number)):
            forward[source].add(None)
            continue
        forward[source].add(target)
    result = []
    for (chain, num, code), targets in forward.items():
        if len(targets) != 1 or None in targets:
            continue
        (acc, number, letter), = targets
        if len(reverse[chain, acc, number]) == 1:
            result.append([chain, num, code, acc, int(number), letter])
    return result


def annotations(model, block, text):
    """Keep malformed optional evidence out of the selector, without blocking receptor import."""
    result = {}
    if block is None and not (text.startswith("SITE  ") or "\nSITE  " in text or "REMARK 800" in text):
        return result
    indices = _index(model)
    try:
        sites, groups, bad = _cif(block) if block is not None else _pdb(text)
        if len(groups) > MAX_SITES or sum(map(len, groups.values())) > MAX_MEMBERS:
            raise ValueError("Site inventory exceeds the preview limit")
        records = []
        for key, rows in groups.items():
            if key in bad:
                continue
            meta = sites.get(key, {})
            if not meta:
                bad.add(key)
                continue
            evidence = meta.get("pdbx_evidence_code", "").strip().upper()
            members = [_member(r, indices) for r in rows]
            good = [(r["chain"], r["number"]) for r in members if "issue" not in r]
            if len(set(good)) != len(good):
                bad.add(key)
                continue
            records.append(dict(id=_text(key, 32), description=_text(meta.get("details", "")),
                                evidence=evidence if evidence in ("AUTHOR", "SOFTWARE") else "UNKNOWN",
                                members=members))
        if records:
            result["fileSites"] = records
        if bad or sites.keys() - groups.keys():
            result["siteNotice"] = "Some site records were incomplete or inconsistent."
    except (ValueError, RuntimeError, IndexError, OverflowError):
        result["siteNotice"] = "Site metadata unavailable. Check format and size."
    if block is not None:
        try:
            refs = _sifts(block, indices[1])
            if refs:
                result["uniProtMap"] = refs
        except (ValueError, RuntimeError, IndexError, OverflowError):
            result["mapNotice"] = "SIFTS mapping unavailable. Check format and size."
    if result:
        result["annotationSHA256"] = sha256(json.dumps(result, sort_keys=True).encode()).hexdigest()
    return result
