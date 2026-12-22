"""Local AmberTools adapter. Only fixed files, generated numeric records and internal names."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from .records import digest, require


def runtime():
    home = Path(__file__).resolve().parents[2] / "amber"
    manifest = home / "manifest.json"
    require(manifest.is_file(), "Custom preparation requires the Mac build with AmberTools 24.8.")
    files = json.loads(manifest.read_bytes())
    for path, expected in files.items():
        f = (home / path).resolve()
        require(f.is_relative_to(home) and f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest() == expected,
                "AmberTools files changed. Reinstall the verified local build.")
    for tool in ("antechamber", "bondtype", "atomtype", "am1bcc", "parmchk2", "teLeap", "sqm"):
        require(str((home / "bin" / tool).resolve().relative_to(home)) in files,
                "Missing verified AmberTools executable.")
    return home, digest(files)


def parameterize(pdb, ligand, charge):
    from rdkit import Chem, rdBase
    home, sha = runtime()
    with TemporaryDirectory(prefix="ox-md-") as tmp:
        work = Path(tmp)
        # AmberTools can call other programs internally. Neither user paths nor
        # chemistry strings enter tool commands, environment or LEaP commands.
        (work / "amber").symlink_to(home, target_is_directory=True)
        env = dict(AMBERHOME="./amber", PATH="./amber/bin:/usr/bin:/bin", HOME=".",
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", LC_ALL="C")

        def run(name, *args):
            try:
                with (work / "log").open("wb") as log:
                    subprocess.run(["./amber/bin/"+name, *args], cwd=work, env=env, stdin=subprocess.DEVNULL,
                                   stdout=log, stderr=subprocess.STDOUT, timeout=300, check=True)
                return (work / "log").read_text(errors="replace")
            except (OSError, subprocess.SubprocessError):
                raise ValueError(f"{name} failed or timed out. Check the model and parameter coverage.") from None

        kek = Chem.Mol(ligand)
        Chem.Kekulize(kek, clearAromaticFlags=True)
        Chem.MolToMolFile(kek, str(work / "lig.mol"))
        (work / "chain.pdb").write_text(pdb)
        run("antechamber", "-i","lig.mol","-fi","mdl","-o","lig.mol2","-fo","mol2",
            "-at","gaff2","-c","bcc","-nc",str(charge),"-rn","LIG","-pf","y")
        sqm = (work / "sqm.out").read_text()
        q = re.search(r"Total Mulliken Charge\s*=\s*([-+.\d]+)", sqm)
        require("geometry converged" in sqm and q and abs(float(q[1])-charge) < .001,
                "AM1 charge or convergence failed. No parameters accepted.")
        run("parmchk2", "-i","lig.mol2","-f","mol2","-o","lig.frcmod","-s","gaff2")
        terms = (work / "lig.frcmod").read_text()
        require(terms.strip() and "ATTN" not in terms.upper() and "NEED REVISION" not in terms.upper(),
                "Unassigned GAFF2 parameters. Custom MD blocked.")
        header, body = (work / "lig.mol2").read_text().split("@<TRIPOS>ATOM\n")
        body, tail = body.split("@<TRIPOS>BOND\n")
        rows = [r.split() for r in body.splitlines() if r.strip()]
        require(len(rows) == ligand.GetNumAtoms(), "Ligand atom loss during typing.")
        for i, (a, row) in enumerate(zip(ligand.GetAtoms(), rows)):
            require(int(row[0]) == i+1 and row[1].rstrip("0123456789").upper() == a.GetSymbol().upper()
                    and math.dist(list(map(float, row[2:5])), ligand.GetConformer().GetAtomPosition(i)) < .001,
                    "Atom order or coordinates changed during typing.")
            row[1] = a.GetSymbol()+str(i+1)
        typed = {}
        for line in tail.split("@<TRIPOS>", 1)[0].strip().splitlines():
            fields = line.split()
            edge = tuple(sorted((int(fields[1])-1, int(fields[2])-1)))
            require(edge not in typed, "Duplicate ligand bond during typing.")
            typed[edge] = fields[3].lower()
        require(len(typed) == ligand.GetNumBonds(), "Bond inventory changed during typing.")
        for bond in ligand.GetBonds():
            pair = tuple(sorted((bond.GetBeginAtomIdx(),bond.GetEndAtomIdx())))
            allowed = {"ar"} if bond.GetIsAromatic() else {str(int(bond.GetBondTypeAsDouble()))}
            if bond.GetBondTypeAsDouble() == 1. and {ligand.GetAtomWithIdx(i).GetSymbol() for i in pair} == {"C","N"}:
                allowed.add("am")
            require(typed.get(pair) in allowed, "Ambiguous bond orders after typing. Check ligand chemistry.")
        charges = [float(row[8]) for row in rows]
        # SQM prints each Mulliken value to 0.001 e. BCC transfers conserve
        # net charge. Check both rounding budgets before any equal offset.
        mulliken = re.findall(r"^\s*(\d+)\s+([A-Za-z]+)\s+([-+]?\d+\.\d+)\s*$",
                              sqm.split("Mulliken Charge", 1)[1].split("Total Mulliken")[0], re.M)
        require(len(mulliken) == len(rows) and all(int(k) == i+1 and
                el.upper() == ligand.GetAtomWithIdx(i).GetSymbol().upper()
                for i, (k, el, _) in enumerate(mulliken)), "AM1 atom map changed.")
        printed = sum(float(v) for _, _, v in mulliken)
        require(abs(printed-charge) <= .0005*len(rows)+1e-8 and
                abs(sum(charges)-printed) <= .00005*len(rows)+1e-8 and
                abs(sum(charges)-charge) <= .01, "AM1-BCC sum exceeds the verified rounding budget.")
        offset = (charge-sum(charges))/len(rows)
        for row, value in zip(rows, charges):
            row[8] = f"{value+offset:.10f}"
        (work / "named.mol2").write_text(header+"@<TRIPOS>ATOM\n"+"\n".join(" ".join(r) for r in rows)
                                         +"\n@<TRIPOS>BOND\n"+tail)
        (work / "make.in").write_text("""source leaprc.protein.ff14SB
source leaprc.gaff2
loadamberparams lig.frcmod
lig = loadmol2 named.mol2
rec = loadpdb chain.pdb
complex = combine {rec lig}
check complex
saveamberparm complex full.prmtop full.inpcrd
quit
""")
        log = run("teLeap", "-I./amber/dat/leap/cmd", "-I./amber/dat/leap/parm",
                  "-I./amber/dat/leap/lib", "-f", "make.in")
        result = re.search(r"Errors = 0; Warnings = (\d+)", log)
        require(result and "FATAL" not in log and "Could not find" not in log,
                "LEaP could not resolve this complex. Review atom names and missing terms.")
        prm = (work / "full.prmtop").read_text()
        # Remove only the variable timestamp. Parameters and coordinates are preserved.
        prm = prm.split("DATE =", 1)[0]+"DATE = 01/01/00  00:00:00                  \n"+prm.split("\n", 1)[1]
        notes = []
        for warning in log.split("Warning!")[1:]:
            first = warning.strip().split("\n\n", 1)[0].split("Checking parameters for unit", 1)[0]
            notes.append(" ".join(line.strip(" -") for line in first.splitlines()
                                  if "/" not in line)[:300])
        require(len(notes) == int(result[1]) and len(notes) <= 300,
                "Too many or unreadable LEaP warnings. Review the input.")
        return dict(prm=prm, crd=(work / "full.inpcrd").read_text(), terms=terms, warnings=int(result[1]),
                    notes=notes, chargeSum=sum(charges),
                    offset=offset, atomTypes=[r[5] for r in rows], runtime=sha,
                    rdkit=rdBase.rdkitVersion, ambertools="24.8")


def rebuild(package):
    """Re-open the exact retained topology. Never re-type a system during playback or restart."""
    from .complexes import attach
    from scipy.spatial import cKDTree
    src = package["source"]
    doc, (system, info) = attach(dict(topology=package["prm"], coordinates=package["crd"],
                                      ligand="LIG", source="Docking "+src["pose"], reviewed=True, confirmed=True))
    g = doc["topology"]
    n, atoms, x = g["split"], g["atoms"], doc["xyz"]
    sequence = package["sequence"]
    original = {(i,k):(e,xyz) for i,k,e,xyz in package["protein"]}
    chain = package["chain"]
    added_oxt = False
    aliases = {"HIE":"HIS", "HID":"HIS", "HIP":"HIS"}
    for i, a in enumerate(atoms[:n]):
        _, pos, key = a["id"].split(":")
        number, name = sequence[int(pos)-1]
        require(a["residue"] in (name, aliases.get(name, name)), "Protein residue identity changed.")
        a.update(id=f"{chain}:{number}:{key}", residue=name)
        if a["element"] == "H":
            continue
        if key == "OXT" and number == sequence[-1][0] and (number,key) not in original:
            added_oxt = True
            continue
        match = original.pop((number, key), None)
        require(match and a["element"] == match[0] and math.dist(match[1], x[i]) < .001,
                f"Unmatched protein atom {number} {key}. Supply a complete protein.")
    require(not original, "Protein atoms were lost during preparation.")
    ligand = package["ligand"]
    require(len(atoms)-n == len(ligand), "Ligand particle count changed.")
    for i, (atom, (el, point)) in enumerate(zip(atoms[n:], ligand)):
        name = el+str(i+1)
        require(atom["element"] == el and atom["id"].split(":")[-1] == name
                and math.dist(point, x[n+i]) < .001, "Ligand atom identity or position changed.")
        atom["id"] = "Lig:1:"+name
        if el != "H":
            atom["poseIndex"] = i
    edges = {tuple(sorted((i-n,j-n))) for i,j,_ in g["bonds"] if i >= n and j >= n}
    orders = package["orders"]
    require(len(orders) == len(edges) and edges == {tuple(sorted((i,j))) for i,j,_ in orders},
            "Prepared ligand connectivity differs from the selected pose.")
    g["bonds"] = [b for b in g["bonds"] if max(b[:2]) < n] + [[i+n,j+n,v] for i,j,v in orders]
    charges = info["partialCharges_e"]
    expected = sum(1 if r in ("ARG","LYS","HIP") else -1 if r in ("ASP","GLU") else 0 for _,r in sequence)
    require(abs(sum(charges[n:])-src["charge"]) < 1e-5 and abs(sum(charges[:n])-expected) < 1e-4,
            "Unexpected receptor or ligand charge. Check protonation.")
    heavy = [i for i,a in enumerate(atoms) if a["element"] != "H"]
    rec = np.array([x[i] for i in heavy if i<n])
    lig = np.array([x[i] for i in heavy if i>=n])
    nearest = float(cKDTree(rec).query(lig)[0].min())
    require(1.4 < nearest <= 6, "No plausible noncovalent interface. Check overlap or separation.")
    # Check the same box bound as solvent.prepare before creating a batch.
    from scipy.spatial.distance import pdist
    require(np.max(pdist(np.array(x))) <= 88., "Custom CPU solvent box would exceed 10 nm.")
    g.update(example="docking", ligand="Lig", regions={key:[n+i for i in ids]
             for key,ids in package["groups"].items()}, additionalAcceptors=[n+i for i in package["acceptors"]])
    identity = digest(package)
    g["source"].update(docking=src, preparation=identity)
    doc["revision"] = digest(g)
    report = dict(**src, preparation=identity, field="ff14SB + GAFF2 / AM1-BCC", receptorCharge=expected,
                  ligandCharge=sum(charges[n:]), atomCount=len(atoms), residues=len(sequence),
                  first=sequence[0][0], last=sequence[-1][0], chain=chain, nearest=nearest, addedOXT=added_oxt,
                  terms=package["terms"], warnings=package["warnings"], notes=package["notes"],
                  offset=package["offset"], originalCharge=package["chargeSum"], runtime=package["runtime"],
                  ambertools=package["ambertools"], rdkit=package["rdkit"], system=info["system"],
                  ligandAtoms=[[a["id"].split(":")[-1], t, v] for a,t,v in
                               zip(atoms[n:], package["atomTypes"], charges[n:], strict=True)])
    return doc, system, report
