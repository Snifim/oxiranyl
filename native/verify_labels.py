"""Rebuild display labels offline from the two pinned RCSB mmCIF archives."""
import gzip
import hashlib
import json
from pathlib import Path
import sys


def labels(folder, code, model):
    name = code + ".cif.gz"
    raw = (folder / name).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != json.loads(Path("chemflow/public-inputs.json").read_text())[name]["sha256"]:
        raise ValueError("Unexpected archive hash")
    text = gzip.decompress(raw).decode()
    table = text.split("_atom_site.group_PDB", 1)[1].split("#", 1)[0].strip().splitlines()
    headers = ["group_PDB"]
    while table[len(headers)-1].startswith("_atom_site."):
        headers.append(table[len(headers)-1].strip().split(".")[1])
    lookup, extras = {}, []
    for line in table[len(headers)-1:]:
        row = dict(zip(headers, line.split(), strict=True))
        if row["pdbx_PDB_model_num"] != "1":
            continue
        symbol, atom = row["type_symbol"], row["auth_atom_id"]
        chain, number, res = row["auth_asym_id"], int(row["auth_seq_id"]), row["auth_comp_id"]
        xyz = tuple(round(float(row["Cartn_"+k])*1000) for k in "xyz")
        if row["group_PDB"] == "ATOM":
            if code == "8p0t":
                chain, number = row["label_asym_id"], int(row["label_seq_id"])
            key = chain, number, symbol, xyz
            if key in lookup or row["pdbx_PDB_ins_code"] != "?":
                raise ValueError("Ambiguous residue")
            lookup[key] = res, atom
        elif res == "HOH" and symbol == "O" or res == symbol and res in {
                "ZN", "FE", "MN", "MG", "CO", "CU", "NA", "K", "CA", "NI"}:
            extras.append([chain, number, res, atom, *xyz])
    layouts, indices = [], []
    total = 0
    for chain, number, elements, *coords in model["rows"]:
        if len(coords) != 3 * len(elements):
            raise ValueError("Invalid coordinate packing")
        names = [lookup.pop((chain, number, el, tuple(coords[3*i:3*i+3])))
                 for i, el in enumerate(elements)]
        if len({r for r, a in names}) != 1:
            raise ValueError("Mixed residues")
        layout = [names[0][0], *[a for r, a in names]]
        if layout not in layouts:
            layouts.append(layout)
        indices.append(layouts.index(layout))
        total += len(names)
    print(code, total, "matched atoms,", len(indices), "residues,", len(extras), "water/metal sites")
    return dict(archive=digest, source=model["sha256"], layouts=layouts, indices=indices, extras=extras)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    models = {"1iep": json.loads(Path("native/data/abl.json").read_text()),
              "8p0t": json.loads(Path("chemflow/web/protein-display.json").read_text())["8p0t"]}
    result = {code: labels(folder, code, model) for code, model in models.items()}
    Path("native/data/labels.json").write_text(json.dumps(result, separators=(",", ":"))+"\n")
