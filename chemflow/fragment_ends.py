"""An explicit isolated-fragment hypothesis for a restricted class of mmCIF inputs."""
from collections import Counter
import json
import math

from .contracts import check
from .structure_review import alt, label, valid
from .rigid_receptor import STANDARD


def oxygen_position(points):
    import numpy as np
    ca, c, o = (np.asarray(points[k]) for k in ("CA", "C", "O"))
    left, right = c - ca, c - o
    a, b = np.linalg.norm(left), np.linalg.norm(right)
    check(1.35 < a < 1.70 and 1.10 < b < 1.40, "Check terminal bond lengths.")
    u, v = left / a, right / b
    check(math.cos(math.radians(140)) < u @ v < math.cos(math.radians(100)),
          "Check terminal carbonyl angle.")
    return (c + 1.25 * (u + v) / np.linalg.norm(u + v)).round(3).tolist()


def check_labels(block, model, chains):
    """Gemmi exposes one label per residue. Require agreement on every original ATOM row."""
    import gemmi
    expected = Counter((c.name, str(r.seqid.num), r.subchain, r.entity_id, str(r.label_seq), r.name, a.name)
                       for rows in chains.values() for c,r in rows for a in r)
    columns = ["group_PDB","pdbx_PDB_model_num","auth_asym_id","auth_seq_id","label_asym_id",
               "label_entity_id","label_seq_id","label_comp_id","label_atom_id"]
    for row in block.find("_atom_site.",columns):
        if row[0] == "ATOM" and row[1] == str(model.num):
            key = tuple(gemmi.cif.as_string(row[i]) for i in range(2,len(columns)))
            check(expected[key] == 1, "Conflicting atom or polymer sequence labels.")
            del expected[key]
    check(not expected, "Missing original atom or polymer sequence labels.")


def propose(st, index, block, approved=None):
    """Recalculate the entire receipt before adding any atom. Never complete a missing sequence."""
    import gemmi
    from meeko import ResidueChemTemplates
    from scipy.spatial import cKDTree

    check(block is not None and not st.connections and not block.find_values("_struct_conn.id"),
          "Requires unlinked mmCIF with declared polymer sequences.")
    templates = ResidueChemTemplates.create_from_defaults().residue_templates
    chains, components, environment = {}, [], []
    for chain in st[index]:
        for r in chain:
            check(len(r) and all(valid(a) and not alt(a) and not a.element.is_metal
                  and not a.element.is_hydrogen and a.element.atomic_number > 0 for a in r),
                  "Resolve metals, disorder, explicit H or invalid coordinates first.")
            environment.extend((r, a.name, a.pos.tolist()) for a in r)
            if r.het_flag == "A":
                chains.setdefault(chain.name, []).append((chain, r))
            elif not r.is_water():
                check(r.entity_type != gemmi.EntityType.Polymer and r.name != "X5C"
                      and len({a.name for a in r}) == len(r) and all(abs(a.occ-1) < .0001 for a in r),
                      "Resolve modified residues or incomplete components separately.")
                if len(r) >= 6:
                    components.extend(a.pos.tolist() for a in r)
    check(components and 0 < len(chains) <= 62, "Requires protein and a measured site component.")
    check_labels(block, st[index], chains)
    contacts = cKDTree(components)
    tree = cKDTree([a[-1] for a in environment])
    receipt, pending = [], []
    for name, rows in chains.items():
        chain, first = rows[0]
        last = rows[-1][1]
        entity = st.get_entity_of(chain.get_subchain(first.subchain))
        check(entity and entity.entity_type == gemmi.EntityType.Polymer and
              entity.polymer_type == gemmi.PolymerType.PeptideL and len(rows) >= 2 and
              first.label_seq and last.label_seq and first.label_seq > 1 and
              last.label_seq < len(entity.full_sequence),
              "Requires evidence for missing sequence at both ends of every peptide.")
        prior = None
        check(first.entity_id and entity.name==first.entity_id and sum(
              first.subchain in e.subchains for e in st.entities) == 1,
              "Require an unambiguous polymer subchain.")
        sequence = [tuple(row) for row in block.find("_entity_poly_seq.",["entity_id","num","mon_id"])
                    if row[0]==entity.name]
        check(sequence == [(entity.name,str(i),aa) for i,aa in enumerate(entity.full_sequence,1)],
              "Unresolved declared polymer sequence.")
        for i, (ch, r) in enumerate(rows):
            check(ch == chain and r.entity_id==entity.name and r.subchain == first.subchain and not r.seqid.icode.strip()
                  and r.seqid.num == first.seqid.num+i and r.label_seq == first.label_seq+i
                  and r.label_seq <= len(entity.full_sequence) and r.name in STANDARD
                  and entity.full_sequence[r.label_seq-1] == r.name,
                  "Unresolved polymer identity or sequence gap.")
            template = templates["HIE" if r.name == "HIS" else r.name]
            required = {k for k in template.atom_names if not k.startswith("H")}
            points = {a.name:a.pos.tolist() for a in r}
            check(len(points) == len(r) and set(points) == required and all(
                  not a.charge and a.element.name == a.name[0] and abs(a.occ-1) < .0001 for a in r),
                  f"Requires complete standard heavy atoms without OXT at {label(ch,r)}.")
            if prior is not None:
                check(1.15 < math.dist(prior, points["N"]) < 1.55, "Broken peptide link.")
            prior = points["C"]
        n = first["N"][0].pos.tolist()
        bonded = {"CA","CD"} if first.name == "PRO" else {"CA"}
        for j in tree.query_ball_point(n, 2.2):
            residue, atom, pos = environment[j]
            if residue == first and atom == "N":
                continue
            if residue == first and atom in bonded and 1.30 < math.dist(n,pos) < 1.65:
                continue
            check(False, "Isolated N terminus conflicts with an observed atom.")
        check(all(1.30 < math.dist(n,first[k][0].pos.tolist()) < 1.65 for k in bonded),
              "Check N-terminal geometry.")
        xyz = oxygen_position(points)
        for j in tree.query_ball_point(xyz, 2.2):
            residue, atom, pos = environment[j]
            # Carbonyl O and CA are two bonds away. An ideal O–C–O spans 2.17 Å.
            if residue == last:
                if atom == "C" or (atom in ("O", "CA") and math.dist(xyz, pos) > 1.95):
                    continue
            check(False, "Proposed OXT conflicts with an observed atom.")
        check(all(math.dist(xyz, pos) > 2.2 for _, pos in pending), "OXT additions conflict.")
        ends = [a.pos.tolist() for r in (first, last) for a in r] + [xyz]
        nearest = float(contacts.query(ends)[0].min())
        check(nearest >= 10, "A fragment end is within 10 Å of a measured component.")
        receipt.append(dict(chain=name, first=label(chain,first), last=label(chain,last),
                            before=first.label_seq-1, after=len(entity.full_sequence)-last.label_seq,
                            oxygen=xyz, distance=round(nearest,4)))
        pending.append((last, xyz))
    if approved is not None:
        check(json.dumps(approved,sort_keys=True) == json.dumps(receipt,sort_keys=True),
              "Fragment boundaries changed. Inspect the original again.")
        for last, xyz in pending:
            atom = gemmi.Atom()
            atom.name, atom.element = "OXT", gemmi.Element("O")
            atom.pos, atom.occ = gemmi.Position(*xyz), 1.
            last.add_atom(atom)
    return receipt


def check_site(model, site, anchor):
    check(site == "component" and model["components"][anchor]["heavy"] >= 6,
          "For isolated fragments choose a measured component with at least six heavy atoms.")
    roles = model.get("receptorScope", {}).get("selection", {}).get("roles", {})
    check(roles and all(v == "retain" for v in roles.values()),
          "Keep all protein chains for this fragment hypothesis.")
