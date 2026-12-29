"""Explicit file-model chain roles. Never infer an assembly or a chemical graph from PDBQT."""
from collections import OrderedDict
import re

from .contracts import check

SCHEMA = "oxiranyl-receptor-scope/1"
ERROR = "Receptor selection changed. Review all protein chains again."


def chain_annotations(segments, block, pdb):
    """Display hints only. Never infer a subunit from a file name, chain letter or residue."""
    from collections import defaultdict
    entities, labels = defaultdict(list), defaultdict(list)
    if block is not None:
        import gemmi
        for row in block.find("_entity.",["id","type","pdbx_description"]):
            key,kind,text=map(gemmi.cif.as_string,row)
            entities[key].append(text if kind=="polymer" else "")
        for row in block.find("_struct_asym.",["id","entity_id"]):
            label,key=map(gemmi.cif.as_string,row)
            labels[label].append(key)
    else:
        data=" ".join(line[10:80].strip() for line in pdb.splitlines() if line.startswith("COMPND"))
        for section in re.split(r"\bMOL_ID\s*:",data)[1:]:
            fields=section.strip().split(";")
            key=fields[0].strip()
            if not key.isdigit():
                continue
            for field in fields[1:]:
                name,_,value=field.partition(":")
                if name.strip()=="MOLECULE":
                    entities[key].append(value.strip())
                if name.strip()=="CHAIN":
                    for chain in value.split(","):
                        labels[chain.strip()].append(key)
    out={}
    for author,(_,subchain) in segments.items():
        keys=labels[subchain if block is not None else author]
        if len(keys)!=1 or keys[0] in ("",".","?") or len(entities[keys[0]])!=1:
            continue
        text=" ".join(entities[keys[0]][0].split())
        if not text or text in ("?",".") or len(text)>300:
            continue
        out[author]=dict(name=text,entity=keys[0],label=subchain if block is not None else None)
    return out


def inventory(model):
    """Author-chain identities in file order. Include every atom position and label in the digest."""
    from .study_plan import digest
    grouped = OrderedDict()
    for row, names in zip(model["rows"], model["labels"], strict=True):
        chain, number, elements, *xyz = row
        check(type(chain) is str and type(number) is int and len(elements)+1 == len(names)
              and len(xyz)==3*len(elements) and all(type(x) is int for x in xyz)
              and len(set(names[1:]))==len(elements), ERROR)
        group = grouped.setdefault(chain, [])
        group.append([row, names])
    result = []
    for chain, rows in grouped.items():
        check(len({row[1] for row,_ in rows})==len(rows), ERROR)
        result.append(dict(chain=chain, residues=len(rows), heavy=sum(len(r[2]) for r,_ in rows),
                           first=rows[0][0][1], last=rows[-1][0][1], atomsSHA256=digest(rows)))
    return result


def checked_roles(chains, roles):
    check(type(roles) is dict and len(roles) == len(chains)
          and set(roles)=={row["chain"] for row in chains}
          and all(v in ("retain","exclude") for v in roles.values()), ERROR)
    retained = {key for key, value in roles.items() if value=="retain"}
    check(retained, "Retain at least one receptor chain.")
    check(all(len(key)<=1 and key==key.strip() and key.isascii() for key in retained),
          "A retained chain cannot be represented unambiguously in a PDBQT chain column.")
    return retained


def select(model, lookup, selection):
    """Filter before site selection, display and analysis. Keep an inventory of excluded chains."""
    chains = inventory(model)
    check(type(selection) is dict and set(selection)=={"modelSHA256","roles"} and
          selection["modelSHA256"]==model["sha256"], ERROR)
    keep = checked_roles(chains, selection["roles"])
    check(all(key[0] in selection["roles"] for key in lookup), ERROR)
    rows = [(row, names) for row,names in zip(model["rows"],model["labels"],strict=True) if row[0] in keep]
    check(len(rows)>=2,"Retain a receptor with at least two residues.")
    selected = {key:value for key,value in lookup.items() if key[0] in keep}
    scope = dict(schema=SCHEMA, selection=selection, chains=chains, assemblyVerified=False,
                 graphVerified=False, frame="source-model")
    model = dict(model, rows=[row for row,_ in rows], labels=[names for _,names in rows],
                 ranges=[r for r in model["ranges"] if r[0] in keep],
                 partialOccupancy=[row for row in model["partialOccupancy"] if row[0] in keep],
                 chains=len(keep), residues=len(rows), heavyAtoms=len(selected), receptorScope=scope)
    check(len(selected)==sum(r["heavy"] for r in chains if r["chain"] in keep), ERROR)
    return model, selected


def prepared(model, plan, files):
    """Reconcile a scoped archive. Portable records also retain the actual PDBQT."""
    from . import custom
    from .study_plan import digest
    scope = model.get("receptorScope")
    if scope is None:
        check("receptorScopeSHA256" not in plan, ERROR)
        return
    check(scope["schema"]==SCHEMA and scope["assemblyVerified"] is False and scope["graphVerified"] is False
          and scope["frame"]=="source-model" and plan.get("receptorScopeSHA256")==digest(scope)
          and scope["selection"]["modelSHA256"]==model["sha256"], ERROR)
    chains = scope["chains"]
    keep = checked_roles(chains, scope["selection"]["roles"])
    for row in chains:
        check(set(row)=={"chain","residues","heavy","first","last","atomsSHA256"}
              and all(type(row[k]) is int for k in ("residues","heavy","first","last"))
              and row["residues"]>0 and row["heavy"]>=4*row["residues"]
              and re.fullmatch("[a-f0-9]{64}",row["atomsSHA256"]),ERROR)
    check([r for r in chains if r["chain"] in keep]==inventory(model)
          and model["chains"]==len(keep) and model["residues"]==len(model["rows"])
          and not model["partialOccupancy"] and all(r[0] in keep for r in model["ranges"]), ERROR)
    inv = plan["inventory"]
    check(not inv["omitted"] and type(inv["matched"]) is int and type(plan["retained"]) is int
          and plan["retained"]==inv["matched"]==model["heavyAtoms"]==
          sum(r["heavy"] for r in chains if r["chain"] in keep), ERROR)
    if files is None:
        return
    # Rebuild with the bundled parser. Never derive a new tolerance from
    # rounded display coordinates or trust the excluded inventory on its own.
    from .mac_study import model_for
    original, lookup = model_for(dict(action="study_review",protein=files["protein"],
                                     coordinates=files["coordinates"],modelIndex=model["modelIndex"],
                                     receptorSelection=scope["selection"]))
    check(digest(original)==digest(model),ERROR)
    elements = {}
    for row,names in zip(model["rows"],model["labels"],strict=True):
        for atom,element in zip(names[1:],row[2],strict=True):
            key = (row[0],row[1],names[0],atom)
            check(key in lookup and key not in elements,ERROR)
            elements[key] = element
    observed = dict(elements=elements,hydrogens=0)
    custom.validate_receptor(files["receptor"],lookup,plan["center"],plan["size"],
                             inventory=observed,complete=True)
    check(digest(observed)==digest(inv),ERROR)
