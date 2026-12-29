"""Reviewable, offline Meeko preparation of complete standard protein chains."""
from collections import Counter, defaultdict
from importlib.metadata import version
import math
import re

from . import custom
from .contracts import check

STANDARD = frozenset("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
HISTIDINE = {"HID": {"ND1"}, "HIE": {"NE2"}, "HIP": {"ND1", "NE2"}}
METHOD = "oxiranyl-rigid/1"
LIMIT = 12_000_000


def source_checks(job, model, lookup):
    """Check records that the heavy-atom display model cannot represent."""
    from .structure_review import read
    from scipy.spatial import cKDTree
    roles = model["receptorScope"]["selection"]["roles"]
    check(not model["partialOccupancy"], "Resolve partial occupancy before preparing this protein.")
    check("X5C" not in model["excluded"], "X5C adduct present. Free receptor chemistry unresolved.")
    text = job["coordinates"]
    st, block = read(text, job["protein"], model["modelIndex"])
    from .structure_review import unpack
    _, recipe = unpack(text, job["protein"], model["modelIndex"])
    if recipe and recipe.get("fragmentEnds"):
        check(roles and all(v == "retain" for v in roles.values()),
              "Keep all protein chains for this fragment hypothesis.")
    if job["protein"] == "pdb":
        check(not any(line.startswith(("LINK  ", "SSBOND", "CONECT")) for line in text.splitlines()),
              "Explicit links or connectivity require a separately reviewed PDBQT.")
    else:
        check(not block.find_values("_struct_conn.id"), "Review structure connections in a separate PDBQT.")
    check(not st.connections, "Review explicit structure connections in a separate PDBQT.")
    excluded = []
    for chain in st[model["modelIndex"]]:
        for res in chain:
            keep = res.het_flag == "A" and roles.get(chain.name) == "retain"
            for atom in res:
                if keep:
                    check(not atom.element.is_hydrogen, "Source contains hydrogens. Use a reviewed PDBQT to preserve protonation.")
                    check(atom.charge == 0 and not atom.altloc.strip("\0 "),
                          "Explicit atom charges or alternate locations need separate review.")
                elif not atom.element.is_hydrogen and res.name not in ("HOH", "WAT"):
                    check(not atom.element.is_metal, "Metal present. Review coordination and prepare a separate PDBQT.")
                    excluded.append(atom.pos.tolist())
    if excluded:
        check(all(math.isfinite(v) for p in excluded for v in p),
              "Cannot check excluded component coordinates.")
        nearest, _ = cKDTree(list(lookup.values())).query(excluded)
        check(nearest.min() > 2.1, "Possible link across excluded atoms within 2.1 Å. Review a separate PDBQT.")


def chains_and_templates(model, lookup, histidines, templates):
    import numpy as np
    chains = defaultdict(list)
    for row, labels in zip(model["rows"], model["labels"], strict=True):
        chain, n, elements = row[:3]
        check(re.fullmatch("[A-Za-z0-9]",chain) and 1 <= n <= 9999,
              "Use one-character chain IDs and positive residue numbers up to 9999.")
        aa, *atoms = labels
        check(aa in STANDARD, f"Unsupported residue at {chain}:{n}. Review a separate PDBQT.")
        coords = {}
        for name, el in zip(atoms, elements, strict=True):
            point = lookup[chain,n,aa,name]
            check(re.fullmatch("[CNOS][A-Z0-9]{0,2}",name) and el == name[0] and
                  max(map(abs,point)) < 999, f"Check atom identity or coordinates at {chain}:{n}.")
            coords[name] = np.asarray(point)
        chains[chain].append((n,aa,coords))
    sites = {f"{c}:{n}" for c, rows in chains.items() for n, aa, _ in rows if aa == "HIS"}
    check(type(histidines) is dict and set(histidines) == sites and
          all(type(x) is str and x in HISTIDINE for x in histidines.values()),
          "Choose HID, HIE or HIP for each retained histidine.")
    lines, assignment, links, sulfurs = [], {}, set(), []
    for c, rows in chains.items():
        check(len(rows) >= 2, f"Chain {c} needs distinct N and C termini.")
        for i, (n, aa, coords) in enumerate(rows):
            key = f"{c}:{n}"
            if i:
                prev, _, prior = rows[i-1]
                check(n == prev+1 and 1.15 < math.dist(prior["C"],coords["N"]) < 1.55,
                      f"Numbering gap or broken peptide before {key}. Review chain continuity.")
                links.add((f"{c}:{prev}",key))
            prefix = "N" if not i else "C" if i == len(rows)-1 else ""
            name = prefix + histidines.get(key, aa)
            # Pass only concrete, installed templates. Unknown residues must never
            # enter Polymer's automatic chemical component lookup.
            check(name in templates.residue_templates, f"No installed template for {key} {name}.")
            template = templates.residue_templates[name]
            expected = {a for a in template.atom_names if not a.startswith("H")}
            missing = sorted(expected - coords.keys())
            extra = sorted(coords.keys() - expected)
            check(not missing and not extra, f"{key} {aa} · missing {', '.join(missing) or 'none'} · "
                  f"unexpected {', '.join(extra) or 'none'}. Review termini and side chains externally.")
            if aa != "GLY":
                check(np.linalg.det([coords[k]-coords["CA"] for k in ("N","C","CB")]) > .5,
                      f"Check L stereochemistry at {key}.")
            if aa in ("THR", "ILE"):
                # Conventional PDB branch names. In ILE, CG1 carries CD1.
                gamma = "OG1" if aa == "THR" else "CG1"
                volume = np.linalg.det([coords[k]-coords["CB"] for k in ("CA",gamma,"CG2")])
                check(volume > .5, f"Check Cβ stereochemistry and branch names at {key} {aa}.")
                if aa == "ILE":
                    check(1.3 < math.dist(coords["CG1"],coords["CD1"]) < 1.75,
                          f"Check the ILE CG1 to CD1 bond at {key}.")
            if aa == "CYS":
                check(all(math.dist(coords["SG"],p) > 2.5 for p in sulfurs),
                      "Possible disulfide. Use a separately reviewed linked receptor.")
                sulfurs.append(coords["SG"])
            assignment[key] = name
            for atom,(x,y,z) in coords.items():
                lines.append(f"ATOM  {len(lines)+1:5d} {(' '+atom):4s} {aa} {c}{n:4d}    "
                             f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom[0]:>2s}")
        lines.append("TER")
    return "\n".join(lines+["END",""]), assignment, links


def preserve_labels(polymer):
    """Restore source names only for allowed symmetry exchanges. Never move an atom."""
    exchanges = {"ASP":[{"OD1","OD2"}], "GLU":[{"OE1","OE2"}], "ARG":[{"NH1","NH2"}],
                 "VAL":[{"CG1","CG2"}], "LEU":[{"CD1","CD2"}],
                 "PHE":[{"CD1","CD2"},{"CE1","CE2"}], "TYR":[{"CD1","CD2"},{"CE1","CE2"}]}
    count = 0
    for key,m in polymer.monomers.items():
        for atom in m.molsetup.atoms:
            if atom.is_ignore or atom.atomic_num == 1:
                continue
            source = m.mapidx_to_raw[m.molsetup_mapidx[atom.index]]
            raw = m.raw_rdkit_mol.GetAtomWithIdx(source)
            name = raw.GetPDBResidueInfo().GetName().strip()
            old = atom.pdbinfo.name.strip()
            if name == old:
                continue
            allowed = exchanges.get(m.input_resname,[]) + [{"O","OXT"}]
            check({old,name} in allowed and raw.GetAtomicNum() == atom.atomic_num,
                  f"Unresolved atom assignment at {key} {name}.")
            atom.pdbinfo = atom.pdbinfo._replace(name=name)
            count += 1
    return count


def verify(text, model, lookup, polymer, assignment, links, histidines):
    """Check the emitted rigid file, including polar hydrogens and per-atom charges."""
    check(not polymer.get_ignored_monomers() and set(polymer.monomers) == set(assignment),
          "Preparation omitted residues.")
    edges = set()
    for (left,right), pairs in polymer.bonds.items():
        check(len(pairs)==1, "Unexpected multiple inter-residue bonds.")
        i,j = pairs[0]
        a,b = (polymer.monomers[k].raw_rdkit_mol.GetAtomWithIdx(idx).GetPDBResidueInfo().GetName().strip()
               for k,idx in ((left,i),(right,j)))
        check({a,b}=={"C","N"}, "Unexpected crosslink. Review connectivity.")
        edges.add((left,right) if a=="C" else (right,left))
    check(edges == links, "Unexpected chain break or extra bond.")
    inventory = dict(hydrogens=0, elements={k:k[3][0] for k in lookup})
    custom.validate_receptor(text,lookup,next(iter(lookup.values())),32,inventory=inventory,complete=True)
    expected, parents, charges = {}, {}, defaultdict(float)
    for key,monomer in polymer.monomers.items():
        check(monomer.residue_template_key == assignment[key], f"Unexpected template at {key}.")
        atoms = monomer.molsetup.atoms
        for atom in atoms:
            if atom.is_ignore:
                continue
            identity = (key,atom.pdbinfo.name.strip())
            check(identity not in expected, "Ambiguous prepared atom names.")
            expected[identity] = atom
            if atom.atom_type == "HD":
                check(len(atom.graph)==1, f"Ambiguous donor at {key}.")
                parent = atoms[atom.graph[0]]
                check(not parent.is_ignore and parent.atomic_num in (7,8,16), f"Unexpected hydrogen parent at {key}.")
                parents[identity] = (key,parent.pdbinfo.name.strip())
    points = {}
    for line in text.splitlines():
        check(line.startswith("ATOM  "), "Unexpected flexible or nonprotein output.")
        key = f"{line[21]}:{int(line[22:26])}"
        identity = (key,line[12:16].strip())
        atom = expected.get(identity)
        check(atom is not None and identity not in points, "Unmatched output atom.")
        q = float(line[70:76])
        xyz = custom.xyz(line)
        check(math.isfinite(q) and abs(q-atom.charge) <= 0.000501 and
              line[77:].strip() == atom.atom_type and math.dist(xyz,atom.coord)<.001,
              f"Prepared charge, type or coordinate mismatch at {key}.")
        points[identity] = xyz
        charges[key] += q
    check(expected.keys()==points.keys() and len(parents)==inventory["hydrogens"]>0,
          "Incomplete prepared atom inventory.")
    for identity,parent in parents.items():
        check(parent in points and .7 < math.dist(points[identity],points[parent]) < 1.6,
              f"Invalid polar hydrogen geometry at {identity[0]}.")
    for key,form in histidines.items():
        for atom in ("ND1","NE2"):
            protonated = atom in HISTIDINE[form]
            check(((key,atom) in parents.values()) == protonated and
                  expected[key,atom].atom_type == ("N" if protonated else "NA"),
                  f"Histidine donor or acceptor mismatch at {key}.")
    for key,charge in charges.items():
        formal = sum(a.GetFormalCharge() for a in polymer.monomers[key].rdkit_mol.GetAtoms())
        check(abs(charge-formal)<.02, f"Nonintegral residue charge at {key}.")
    return len(parents), round(math.fsum(charges.values()),4)


def prepare(job, model, lookup):
    from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer, ResidueChemTemplates
    from rdkit import rdBase
    selection = model.get("receptorScope",{}).get("selection")
    check(selection and selection == job.get("receptorSelection"), "Apply the chain selection first.")
    check(len(model["rows"]) <= 1500 and len(lookup)<=15000,
          "Local preparation supports up to 1500 residues and 15000 heavy atoms. Review a smaller model or import a PDBQT.")
    hist = job.get("histidines")
    binding = dict(model=model["sha256"],file=model["fileSHA256"],index=model["modelIndex"],
                   selection=selection,histidines=hist,request=job.get("request"))
    check(type(binding["request"])==int and binding["request"]>0, "Missing preparation request.")
    source_checks(job,model,lookup)
    templates = ResidueChemTemplates.create_from_defaults()
    pdb, assigned, links = chains_and_templates(model,lookup,hist,templates)
    try:
        polymer = Polymer.from_pdb_string(pdb,templates,MoleculePreparation(
            charge_model="gasteiger",compute_charges=False),set_template=assigned,
            allow_bad_res=False,forgive_extra_bonds=False)
        renamed = preserve_labels(polymer)
        text, flex = PDBQTWriterLegacy.write_from_polymer(polymer)
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError("Could not match all installed protein templates. Check atom names, bonding and termini.") from exc
    check(not flex and text and len(text)<LIMIT,"Rigid preparation did not produce one bounded receptor.")
    polar, total = verify(text,model,lookup,polymer,assigned,links,hist)
    labels = sorted(k for k,v in selection["roles"].items() if v=="retain")
    provenance = [f"REMARK {METHOD} Meeko {version('meeko')} RDKit {rdBase.rdkitVersion}",
                  "REMARK template Gasteiger charges, polar H, rigid protein, free charged termini",
                  "REMARK ASP- GLU- LYS+ ARG+ neutral CYS, hetero components excluded",
                  f"REMARK model {model['modelIndex']+1} file {model['fileSHA256']}",
                  f"REMARK modelSHA256 {model['sha256']}",
                  "REMARK retained "+",".join(labels)]
    provenance.extend(f"REMARK histidine {k} {v}" for k,v in sorted(hist.items()))
    receptor = "\n".join(provenance + [line.rstrip() for line in text.splitlines()]) + "\n"
    check(len(receptor)<=LIMIT and receptor.isascii(),"Generated receptor exceeds file limits.")
    return dict(binding=binding, method=METHOD, meeko=version("meeko"), rdkit=rdBase.rdkitVersion,
                receptor=receptor, receptorSHA256=custom.digest(receptor), heavy=len(lookup), polar=polar,
                partialChargeSum=total, restoredNames=renamed, chains=labels, templates=dict(Counter(assigned.values())))
