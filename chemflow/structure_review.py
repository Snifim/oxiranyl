"""Inventory before strict import. A reviewed view is the original text plus a bounded recipe."""
from collections import Counter
from itertools import product
import json
import math

from .custom import digest
from .sar import check

MARK = "OXIRANYL_STATE_1 "
LIMIT = 24_000_000
BACKBONE = {"N", "CA", "C", "O"}
LYS_STUB = BACKBONE | {"CB", "CG"}


def marker(fmt):
    return "\n" + ("# " if fmt == "cif" else "REMARK 999 ") + MARK


def encode(raw, recipe):
    return raw + marker(recipe["format"]) + json.dumps(
        recipe, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"


def unpack(text, fmt, index):
    if MARK not in text:
        return text, None
    raw, sep, body = text.rpartition(marker(fmt))
    check(sep and MARK not in raw and len(body) <= 500000, "Invalid structure recipe.")
    rec = json.loads(body)
    check(type(rec) is dict and set(rec) - {"fragmentEnds"} == {"format", "model", "source", "states", "tail", "view"}
          and ("fragmentEnds" not in rec or (type(rec["fragmentEnds"]) is list and rec["fragmentEnds"]))
          and rec["format"] == fmt and type(rec["model"]) is int and rec["model"] == index
          and rec["source"] == digest(raw) and encode(raw, rec) == text,
          "Structure recipe does not match this source and model.")
    return raw, rec


def label(c, r):
    return f"{c.name or '–'}:{r.seqid} {r.name}"


def valid(a):
    return (math.isfinite(a.occ) and 0 < a.occ <= 1.0001 and
            all(math.isfinite(v) and abs(v) < 100000 for v in a.pos.tolist()))


def alt(a):
    return a.altloc.strip("\0 ")


def duplicate_positions(r):
    return sorted(k for k,n in Counter((a.name, alt(a)) for a in r).items() if n>1)


def alternatives(r):
    groups = sorted({alt(a) for a in r} - {""})
    names = {a.name for a in r}
    if not groups:
        return []
    # One incomplete state is missing evidence, not a single conformer at unit occupancy.
    disordered = {a.name for a in r if alt(a)}
    complete = len(groups) >= 2 and all(
        abs(sum(a.occ for a in r if a.name == name and alt(a)) - 1.) <= .0001
        and len({alt(a) for a in r if a.name == name and alt(a)}) >= 2
        and all(valid(a) for a in r if a.name == name)
        for name in disordered)
    rows = []
    for g in groups:
        atoms = [a for a in r if alt(a) in ("", g)]
        selected = [a for a in atoms if alt(a)]
        occ = [a.occ for a in selected if math.isfinite(a.occ)]
        mean = sum(occ) / len(occ) if occ else 0.
        ok = (complete and occ and max(occ)-min(occ) <= .0001 and len(names) == len(atoms) and names == {a.name for a in atoms}
              and all(valid(a) for a in atoms)
              and all(len({b.element.name for b in r if b.name == a.name}) == 1 for a in atoms))
        rows.append(dict(state=g, occupancy=round(mean, 6), count=len(selected), usable=bool(ok)))
    return rows


def proteins(model):
    return [(c, r) for c in model for r in c if r.het_flag == "A"]


def view_hash(model):
    return digest(json.dumps([(c.name, str(r.seqid), r.name, a.name, a.element.name,
                               a.pos.tolist(), a.occ, alt(a)) for c, r in proteins(model)
                              for a in r], separators=(",", ":"), allow_nan=False))


def lysine_tail(st, index, c, r):
    """A single, declared sensitivity model. No optimization against the docked pose."""
    import gemmi
    import numpy as np
    from scipy.spatial import cKDTree
    key = label(c, r)
    check(not st.connections and r.name == "LYS" and len(r) == 6
          and {a.name for a in r} == LYS_STUB and all(
              valid(a) and abs(a.occ - 1) < 1e-4 and not alt(a) and not a.charge
              and a.element.name == a.name[0] for a in r),
          "Only one unlinked, full-occupancy lysine ending at CG is supported.")
    others = [a for ch in st[index] for residue in ch if label(ch, residue) != key for a in residue
              if not a.element.is_hydrogen]
    check(others and all(valid(a) and not a.element.is_metal for a in others),
          "Review metals or unreliable coordinates separately before modeling a lysine.")
    tree = cKDTree([a.pos.tolist() for a in others])
    p = {a.name: np.array(a.pos.tolist()) for a in r}
    check(all(1.35 < math.dist(p[a], p[b]) < 1.7 for a,b in (("CA","CB"),("CB","CG")))
          and tree.query(p["CG"])[0] > 2.1, "Check the lysine anchor geometry or covalent links.")

    def unit(x):
        size = np.linalg.norm(x)
        check(size > .01, "Degenerate lysine anchor.")
        return x / size

    def add(a, b, c, torsion, length, angle):
        axis = unit(c - b)
        normal = unit(np.cross(b - a, axis))
        theta, phi = map(math.radians, (angle, torsion))
        side = math.cos(phi)*np.cross(normal, axis) + math.sin(phi)*normal
        return c + length * (math.sin(theta)*side - math.cos(theta)*axis)

    trials = []
    for angles in product((180, 60, -60), repeat=3):
        cd = add(p["CA"], p["CB"], p["CG"], angles[0], 1.52, 111.)
        ce = add(p["CB"], p["CG"], cd, angles[1], 1.52, 111.)
        nz = add(p["CG"], cd, ce, angles[2], 1.49, 111.)
        xyz = np.round([cd, ce, nz], 3)
        clearance = float(min(tree.query(xyz)[0]))
        if clearance < 3.1:
            continue
        if any(math.dist(q, p[k]) < 2.85 for q, keys in zip(xyz, (
                BACKBONE, BACKBONE | {"CB"}, LYS_STUB)) for k in keys):
            continue
        trials.append((angles.count(180), clearance, angles, xyz))
    check(trials, "No clash-screened lysine trial. Use a separately reviewed structure.")
    _, distance, angles, xyz = max(trials, key=lambda x: x[:2])
    for name, point in zip(("CD", "CE", "NZ"), xyz):
        a = gemmi.Atom()
        a.name, a.element = name, gemmi.Element(name[0])
        a.pos, a.occ = gemmi.Position(*point), 1.
        r.add_atom(a)
    return dict(residue=key, chi=list(angles), clearance=round(distance, 3), passing=len(trials),
                added=xyz.tolist())


def apply(st, rec, verify=True, block=None):
    from scipy.spatial import cKDTree
    model = st[rec["model"]]
    rows = proteins(model)
    check(len(rows) <= 15000 and all(len(r)<=256 for _,r in rows),
          "Model too large for review.")
    states, tail = rec["states"], rec["tail"]
    check(type(states) is dict and type(tail) is str and (states or tail or rec.get("fragmentEnds"))
          and len({label(c, r) for c, r in rows}) == len(rows), "Ambiguous residue identity.")
    selected, moved, affected = {}, set(), []
    for i, (c, r) in enumerate(rows):
        options = alternatives(r)
        if not options:
            continue
        k = label(c, r)
        g = states.get(k)
        check(any(x["state"] == g and x["usable"] for x in options),
              f"Choose a complete measured alternate at {k}.")
        selected[k] = g
        affected.append(k)
        for j in reversed(range(len(r))):
            a = r[j]
            if alt(a) == g:
                moved.add((i, a.name))
                a.altloc, a.occ = "\0", 1.
            elif alt(a):
                del r[j]
    check(selected == states, "Unexpected alternate selection.")
    if moved:
        atoms = [(i, a) for i, (_, r) in enumerate(rows) for a in r
                 if valid(a) and not a.element.is_hydrogen]
        tree = cKDTree([a.pos.tolist() for _, a in atoms])
        for i, a in atoms:
            if (i, a.name) not in moved:
                continue
            for j in tree.query_ball_point(a.pos.tolist(), 2.1):
                n, b = atoms[j]
                if i == n:
                    continue
                if (abs(i-n) == 1 and rows[i][0].name == rows[n][0].name
                        and (a.name,b.name) == (("C","N") if i<n else ("N","C"))
                        and 1.15 < a.pos.dist(b.pos) < 1.55):
                    continue
                check(False, f"Possible link or alternate conflict between {label(*rows[i])} {a.name} and "
                      f"{label(*rows[n])} {b.name}. Review the coupled states.")
    modeled = None
    if tail:
        hits = [(c, r) for c, r in rows if label(c, r) == tail]
        check(len(hits) == 1 and tail not in affected, "Lysine anchor missing or disordered.")
        modeled = lysine_tail(st, rec["model"], *hits[0])
    if "fragmentEnds" in rec:
        from .fragment_ends import propose
        check(not states and not tail, "Fragment ends require an otherwise unchanged source.")
        propose(st, rec["model"], block, approved=rec["fragmentEnds"])
    result = view_hash(model)
    if verify:
        check(result == rec["view"], "Reconstructed geometry differs. Inspect the original again.")
    return result, modeled


def read(text, fmt, index):
    import gemmi
    raw, rec = unpack(text, fmt, index)
    block = gemmi.cif.read_string(raw).sole_block() if fmt == "cif" else None
    st = gemmi.make_structure_from_block(block) if block is not None else gemmi.read_pdb_string(raw)
    check(type(index) is int and 0 <= index < len(st), "Select an available model.")
    if rec:
        if rec["tail"]:
            check(not any(line.startswith(("LINK  ", "CONECT", "SSBOND")) for line in raw.splitlines())
                  and (block is None or not block.find_values("_struct_conn.id")),
                  "Linked lysine model requires separate review.")
        apply(st, rec, block=block)
    return st, block


def inventory(st, index, raw, fmt, block=None):
    from meeko import ResidueChemTemplates
    from scipy.spatial import cKDTree
    templates = ResidueChemTemplates.create_from_defaults().residue_templates
    model = st[index]
    rows = proteins(model)
    check(0 < len(rows) <= 15000, "Choose a model containing up to 15,000 protein residues.")
    seen = Counter((c.name, r.seqid.num) for c, r in rows)
    lengths = {sub:len(e.full_sequence) for e in st.entities for sub in e.subchains if e.full_sequence}
    issues, groups, tails, notes, sites = [], [], [], [], []
    links = bool(st.connections) or (fmt == "pdb" and any(
        line.startswith(("LINK  ", "SSBOND", "CONECT")) for line in raw.splitlines()))
    if links:
        notes.append("Explicit connections · review separately before preparation")
        for conn in st.connections:
            notes.append(f"{conn.type.name} · {conn.partner1} ↔ {conn.partner2}")
    atoms = [(i, a) for i, (_, r) in enumerate(rows) for a in r
             if valid(a) and not a.element.is_hydrogen]
    tree = cKDTree([a.pos.tolist() for _, a in atoms]) if atoms else None
    from .receptor_scope import chain_annotations
    segments = {}
    for c,r in rows:
        segments.setdefault(c.name,set()).add(r.subchain)
    annotations=chain_annotations({name:(None,next(iter(parts))) for name,parts in segments.items()
                                   if len(parts)==1},block,raw)
    environment, components, memberships = [], [], {}
    for c in model:
        for r in c:
            if r.het_flag == "A":
                continue
            kind = "Water" if r.is_water() else ("Metal-containing" if any(a.element.is_metal for a in r) else "Component")
            environment.extend((label(c,r),kind,a) for a in r if valid(a) and not a.element.is_hydrogen)
            if r.is_water():
                continue
            heavy = [a for a in r if not a.element.is_hydrogen]
            if any(a.element.is_metal for a in heavy):
                notes.append(label(c,r) + " · metal coordination needs review")
            if len(heavy) >= 6:
                components.append((c,r,heavy))
    check(len(components) <= 2048, "Too many components for a bounded review.")
    env = cKDTree([a.pos.tolist() for _,_,a in environment]) if environment else None
    discarded = sum(1 for c in model for r in c for a in r if not a.element.is_hydrogen and not valid(a))
    if discarded:
        notes.append(f"{discarded} heavy atom records omitted from distance checks · invalid position or occupancy")
    nearest, budget = {}, 2_000_000
    for c, r, heavy in components:
        key = label(c,r)
        if (r.name == "X5C" or len({a.name for a in heavy}) != len(heavy)
                or any(alt(a) or not valid(a) or abs(a.occ-1) > .0001 for a in heavy)):
            notes.append(key + " · linked, ambiguous or partial component. No automatic site.")
            continue
        if tree is None:
            continue
        points = [a.pos.tolist() for a in heavy]
        hits, nitrogens, nearby = {}, {}, {}
        for xyz in points:
            close = tree.query_ball_point(xyz, 5.)
            others = env.query_ball_point(xyz,5.) if env else []
            budget -= len(close)+len(others)
            check(budget>=0,"Too many local contacts. Inspect a smaller structure.")
            for j in others:
                name,kind,a=environment[j]
                if name!=key:
                    nearby[kind,name]=min(nearby.get((kind,name),math.inf),math.dist(a.pos.tolist(),xyz))
            for j in close:
                i, a = atoms[j]
                dist=math.dist(a.pos.tolist(), xyz)
                hits[i] = min(hits.get(i, math.inf), dist)
                if rows[i][1].name=="HIS" and a.name in ("ND1","NE2"):
                    atom=f"{label(*rows[i])} {a.name} {alt(a)}".strip()
                    nitrogens[atom]=min(nitrogens.get(atom,math.inf),dist)
        if not hits:
            notes.append(key + " · no measured protein neighbor within 5 Å")
            continue
        check(len(hits)+len(nearby)<=5000 and sum(len(s["residues"])+len(s["environment"]) for s in sites)
              +len(hits)+len(nearby)<=50000,"Too many neighbors for inspection.")
        for i, dist in hits.items():
            memberships.setdefault(i,[]).append(len(sites))
            nearest[i] = min(nearest.get(i, (math.inf,"")), (dist,key))
        sites.append(dict(component=key, identity=[c.name,r.seqid.num,r.seqid.icode.strip(),r.name,len(heavy)], chains=sorted({rows[i][0].name for i in hits}),
                          residues=[f"{label(*rows[i])} {hits[i]:.2f} Å" for i in sorted(hits,key=hits.get)],
                          heavy=len(heavy), localIssues=[],
                          subunits=[f"{ch} · {annotations[ch]['name']}" for ch in sorted({rows[i][0].name for i in hits}) if ch in annotations],
                          histidines=[f"{atom} · {dist:.2f} Å" for atom,dist in sorted(nitrogens.items())],
                          environment=[f"{kind} · {name} · {nearby[kind,name]:.2f} Å"
                              for kind,name in sorted(nearby,key=nearby.get)]))
    for i,(c,r) in enumerate(rows):
        k = label(c,r)
        problem = []
        if r.seqid.icode.strip() or seen[c.name,r.seqid.num] > 1:
            problem.append("insertion or duplicate number")
        if len(r) > 256:
            raise ValueError("Residue too large to inspect.")
        options = alternatives(r)
        if options:
            duplicates = duplicate_positions(r)
            if duplicates:
                problem.append("duplicate atom positions · " +
                               ", ".join(f"{name} {g}".strip() for name, g in duplicates))
                for option in options:
                    option["usable"] = False
            groups.append(dict(residue=k, options=options))
            problem.append("alternate positions" if any(o["usable"] for o in options) else
                           "unresolved alternates · check complete sets and occupancy totals")
        names = {a.name for a in r if valid(a) and not a.element.is_hydrogen}
        missing = BACKBONE - names
        if missing:
            problem.append("missing backbone " + ", ".join(sorted(missing)))
        t = templates.get("HIE" if r.name == "HIS" else r.name)
        if t is None:
            problem.append("unsupported chemistry")
        else:
            expected = {a for a in t.atom_names if not a.startswith("H")}
            if side := expected - names - BACKBONE:
                problem.append("missing side chain " + ", ".join(sorted(side)))
            if extra := names - expected - {"OXT"}:
                problem.append("unexpected " + ", ".join(sorted(extra)))
        if len(set((a.name,alt(a)) for a in r)) != len(r):
            problem.append("duplicate atom identity")
        if any(a.element.is_hydrogen or a.charge for a in r):
            problem.append("explicit hydrogens or formal charges")
        abnormal = [a.name for a in r if not valid(a) or (not alt(a) and abs(a.occ-1)>.0001)]
        if abnormal:
            problem.append("occupancy or coordinates · " + ", ".join(abnormal))
        if (r.name == "LYS" and names == LYS_STUB and len(r)==6 and not options
                and not links and not abnormal and not r.seqid.icode.strip()):
            tails.append(k)
        if i == 0 or rows[i-1][0].name != c.name:
            if (r.label_seq or 1)>1:
                problem.append("unobserved N-terminal sequence")
        else:
            prior = rows[i-1][1]
            if prior.seqid.num+1 != r.seqid.num or (prior.label_seq and r.label_seq and
                                                     prior.label_seq+1 != r.label_seq):
                problem.append("sequence break after " + str(prior.seqid))
            if not any(1.15 < a.pos.dist(b.pos) < 1.55 for a in prior if a.name=="C" and valid(a)
                       for b in r if b.name=="N" and valid(b)):
                problem.append("broken or unmeasured peptide link")
        if i+1 == len(rows) or rows[i+1][0].name != c.name:
            if "OXT" not in names:
                problem.append("OXT absent · confirm terminal chemistry externally")
            if r.label_seq and lengths.get(r.subchain,0)>r.label_seq:
                problem.append("deposited sequence continues past observed end")
        if problem:
            loc = f"{nearest[i][1]} · {nearest[i][0]:.2f} Å" if i in nearest else "No measured site contact ≤5 Å"
            issues.append(dict(residue=k, detail=" · ".join(problem), location=loc))
            for idx in memberships.get(i,[]):
                sites[idx]["localIssues"].append(k+" · "+issues[-1]["detail"])
            if options:
                groups[-1]["location"] = loc
    from .site_inspection import inventory as evidence
    return dict(issues=issues, groups=groups, tails=tails, notes=notes, sites=sites,
                **evidence(rows, groups),
                residues=len(rows), modelCount=len(st), modelIndex=index)


def process(job):
    from .mac_study import model_for
    fmt, raw, index = job["protein"], job["coordinates"], job["modelIndex"]
    check(fmt in ("cif","pdb") and 0 < len(raw.encode()) <= LIMIT and MARK not in raw,
          "Review the original PDB or mmCIF up to 24 MB.")
    source = digest(raw)
    check(job["source"] == source, "Source changed. Reopen the protein.")
    st, block = read(raw, fmt, index)
    response = dict(request=job["request"], source=source, modelIndex=index)
    if job["action"] == "study_inspect":
        response.update(inventory(st, index, raw, fmt, block))
        if block is not None and any("unobserved N-terminal" in i["detail"] for i in response["issues"]):
            from .fragment_ends import propose
            try:
                response["fragmentEnds"] = propose(st, index, block)
            except ValueError as exc:
                response["fragmentReason"] = str(exc)
        return response
    check(job["action"] == "study_resolve", "Unknown inspection request.")
    states, tail = job["states"], job["tail"]
    check(type(states) is dict and type(tail) is str, "Missing state choices.")
    text = raw
    ends = job.get("fragmentEnds", [])
    check(type(ends) is list, "Invalid fragment request.")
    if states or tail or ends:
        for c, r in proteins(st[index]):
            if label(c, r) in states:
                check(not duplicate_positions(r), f"Duplicate atom positions at {label(c,r)}. Inspect the source.")
        rec = dict(source=source, format=fmt, model=index, states=states, tail=tail)
        if ends:
            rec["fragmentEnds"] = response["fragmentEnds"] = ends
        rec["view"], response["modeled"] = apply(st, rec, verify=False, block=block)
        if states:
            from .site_inspection import peptide_guard
            peptide_guard(st[index], states)
        text = encode(raw, rec)
    model, _ = model_for(dict(action="study_structure", protein=fmt, coordinates=text, modelIndex=index))
    response.update(states=states, tail=tail, coordinates=text, model=dict(model, action="structure"))
    return response
