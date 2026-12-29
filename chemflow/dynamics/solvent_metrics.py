"""Read-only analysis of validated frames already in the original receptor Cα frame."""
import hashlib
import json
from collections import defaultdict

import numpy as np

from . import complexes, ligand_motion
from .records import require


def fragment_map(doc):
    """Indices into the pinned solute. No atom names guessed from element or proximity."""
    g = doc["topology"]
    n = g["split"]
    atoms = g["atoms"]
    ids = [i for i in range(n, len(atoms)) if atoms[i]["element"] != "H"]
    if g.get("example") == "docking":
        groups = g["regions"]
    elif g.get("example") == "1IEP":
        # Disjoint assignment using the pinned STI chemical component names.
        regions = {
            "Pyridine": "C1 C2 N3 C4 C5 C6",
            "Pyrimidine": "C7 N8 C9 N10 C11 C12",
            "Methylphenyl + NH": "N13 C14 C15 C16 C17 C18 C19 C20",
            "Amide": "N21 C22 O29",
            "Benzyl": "C23 C25 C26 C27 C28 C29 C46",
            "N-methylpiperazine": "N48 C49 C50 N51 C52 C53 C54",
        }
        by_name = {atoms[i]["depositedName"]: i for i in ids}
        require(len(by_name) == len(ids) == 37, "STI mapping changed.")
        groups = {k: [by_name.get(name) for name in names.split()] for k, names in regions.items()}
    else:
        groups = defaultdict(list)
        for i in ids:
            a = atoms[i]
            groups[a["residue"] + " " + a["id"].rsplit(":", 1)[0]].append(i)
    all_indices = sum(groups.values(), [])
    require(len(all_indices) == len(ids) and set(all_indices) == set(ids),
            "Incomplete or ambiguous fragment map.")
    return dict(groups)


def rmsf(x):
    """Population RMS fluctuation of each atom about its own trajectory mean, Å."""
    centered = x - x.mean(axis=0, dtype=np.float64)
    return np.sqrt(np.einsum("fij,fij->i", centered, centered) / len(x))


def displacement(x, reference, ids):
    diff = x[:, ids] - reference[ids]
    return np.sqrt(np.einsum("fij,fij->f", diff, diff) / len(ids))


def values(a):
    require(np.isfinite(a).all(), "Non-finite analysis value.")
    return np.round(a, 6).tolist()


def geometry_trace(x, ids):
    """Track the exact donor, explicit hydrogen and acceptor, including failed frames."""
    d, h, a = [x[:, i].astype(np.float64) for i in ids]
    u, v = d - h, a - h
    dh, ha, da = [np.linalg.norm(side, axis=1) for side in (u, v, d - a)]
    require(np.all(dh * ha > 0), "Degenerate hydrogen geometry.")
    cos = np.einsum("ij,ij->i", u, v) / (dh * ha)
    return dict(da=values(da), ha=values(ha), dh=values(dh),
                angle=values(np.rad2deg(np.arccos(np.clip(cos, -1, 1)))))


def diagnostic_flags(plan, offset, change, readings):
    """Flags required by the saved solvent protocol, including the equality boundaries."""
    issues = []
    if plan["equil"] * plan.get("timestepFs",1) < 50000:
        issues.append("Preparation below 50 ps per stage")
    if abs(offset) > 5:
        issues.append("Mean temperature outside ±5 K")
    if change is None:
        issues.append(f"Late NPT unavailable · {readings} of 5 required readings saved")
    elif abs(change) > 2:
        issues.append("Late density change above 2%")
    return issues


def late_npt(log, leg, plan):
    """Do not turn duplicate checkpoint readings into a complete late window."""
    require(all(type(r.get("leg")) is int for r in log if r["phase"] == "NPT"),
            "Inconsistent NPT diagnostic leg.")
    rows = [r for r in log if r["phase"] == "NPT" and r["leg"] == leg]
    eq = plan["equil"]
    previous = eq
    for r in rows:
        require(type(r.get("step")) is int and previous < r["step"] <= 2*eq,
                "Inconsistent NPT diagnostic steps.")
        previous = r["step"]
    expected = {eq + (i * eq + 9) // 10 for i in range(6, 11)}
    return [r for r in rows if r["step"] in expected]


def review(run, tail, plan):
    require(all(r["density"] > 0 for r in tail), "Invalid NPT density.")
    # Older workers could save only the final NPT reading. Production samples
    # cannot stand in for missing equilibration data.
    change = mean_k = mean_bar = None
    if len(tail) == 5:
        first, last = tail[0]["density"], tail[-1]["density"]
        change = 100 * (last - first) / first
        mean_k = float(np.mean([r["kelvin"] for r in tail]))
        mean_bar = float(np.mean([r["bar"] for r in tail]))
    offset = run["means"]["kelvin"] - run["temperature"]
    trace = run["traces"]["kelvin"]
    half = len(trace) // 2
    drift = float(np.mean(trace[-half:]) - np.mean(trace[:half]))
    issues = diagnostic_flags(plan, offset, change, len(tail))
    return dict(tailMeanK=mean_k, densityChangePct=change, tailMeanBar=mean_bar,
                tailSamples=len(tail),
                offsetK=offset, halfChangeK=drift, flags=issues)


def tracks(doc, runs):
    atoms = doc["topology"]["atoms"]
    idx = {a["id"]: i for i, a in enumerate(atoms)}
    require(len(idx) == len(atoms), "Non-unique atom IDs.")
    split = doc["topology"]["split"]
    pairs = {}
    for run in runs:
        for residue, entry in run["fp"].items():
            for name in entry["triples"]:
                ids = [idx.get(k) for k in name.split(" · ")]
                require(len(ids) == 3 and None not in ids, "Unknown hydrogen geometry.")
                d, h, a = ids
                require(atoms[d]["element"] in ("N", "O") and atoms[h]["element"] == "H"
                        and atoms[a]["element"] in ("N", "O") and
                        (d < split) == (h < split) != (a < split)
                        and atoms[min(d, a)]["id"].rsplit(":", 1)[0] == residue,
                        "Invalid donor or acceptor mapping.")
                pairs[name] = dict(residue=residue, ids=ids)
    return pairs


def pair_parameters(system, split):
    from .solvent import nonbonded
    from openmm import unit
    nb = nonbonded(system)
    require(not nb.getNumParticleParameterOffsets() and not nb.getNumExceptionParameterOffsets(),
            "Unsupported charge offsets.")
    for j in range(nb.getNumExceptions()):
        i, k = nb.getExceptionParameters(j)[:2]
        require((i < split) == (k < split), "Cross-chain exception in the solute.")
    return np.array([[q.value_in_unit(unit.elementary_charge), s.value_in_unit(unit.nanometer),
                      e.value_in_unit(unit.kilojoule_per_mole)]
                     for q, s, e in (nb.getParticleParameters(i) for i in range(nb.getNumParticles()))]).T


def checked_frames(db, atoms, i, n, records=None):
    x = np.empty((n, len(atoms), 3), dtype=np.float32)
    samples = db.execute("SELECT sample,coords,metrics,hash FROM frames WHERE leg=? ORDER BY sample", (i,))
    seen = 0
    for j, buf, text, sha in samples:
        require(j == seen < n and len(buf) == 12 * len(atoms) and
                hashlib.sha256(buf + text.encode()).hexdigest() == sha, "Damaged coordinates.")
        if records is not None:
            record = json.loads(text)
            require(record["leg"] == i and record["sample"] == j and record["volume"] > 0,
                    "Frame order or box changed.")
            records.append(record)
        x[j] = np.frombuffer(buf, "<f4").reshape(-1, 3)
        seen += 1
    require(seen == n and np.isfinite(x).all(), "Incomplete coordinate grid.")
    return x


def analyze(db, doc, system, result):
    g = doc["topology"]
    atoms, split = g["atoms"], g["split"]
    ref = np.asarray(doc["xyz"])
    from .contact_detail import annotate
    annotate(g, result)
    groups = fragment_map(doc)
    ligand = sorted(sum(groups.values(), []))
    origin = ref[ligand].mean(axis=0)
    center = ref[[i for i,a in enumerate(atoms[:split]) if a["id"].endswith(":CA")]].mean(axis=0)
    require(np.isfinite(center).all(), "Missing alignment center.")
    result.update(proteinCenter=values(center), inputLigand=values(ref[split:]),
                  migrationUnits="Heavy-atom centroid in the fitted image, Å from input centroid. "
                                 "Periodic image changes can cause jumps. No unwrapped diffusion path.")
    runs = result["runs"]
    pairs = tracks(doc, runs)
    params = pair_parameters(system, split)
    residues = set(result["residues"])
    subset = [i for i, a in enumerate(atoms[:split]) if a["id"].rsplit(":", 1)[0] in residues]
    result.update(fragments=groups, hydrogenTracks=pairs, analysisVersion="0.28.0",
                  motion=ligand_motion.describe(doc),
                  analysisUnits=dict(rmsf="Å about each atom mean, population convention",
                    fragmentRmsd="Å from input pose after protein Cα fit, no fragment fit",
                    geometry="D–A, H–A, D–H in Å and D–H–A in degrees. Saved hits define occupancy.",
                    pairMeans="kJ/mol, isolated direct Coulomb and LJ, all atoms, contact residues only. "
                              "No PME, solvent, entropy or binding free energy."))
    for i, run in enumerate(runs):
        n = len(run["traces"]["ps"])
        x = checked_frames(db, atoms, i, n)
        ligand_motion.append(result["motion"], doc, x)
        centers = x[:,ligand].mean(axis=1,dtype=np.float64)
        run["centroids"] = values(centers)
        run["traces"]["migration"] = values(np.linalg.norm(centers-origin, axis=1))
        run["fitRadius"] = float(max(np.linalg.norm(frame-center,axis=1).max() for frame in x))
        run["rmsf"] = values(rmsf(x))
        run["fragmentRmsd"] = {k: values(displacement(x, ref, ids)) for k, ids in groups.items()}
        run["geometry"] = {}
        for name, track in pairs.items():
            hits = run["fp"].get(track["residue"], {}).get("triples", {}).get(name, [])
            trace = geometry_trace(x, track["ids"])
            # Fitted Cartesian frames cannot reconstruct other periodic images.
            # Never draw a remote image as a hydrogen bond or invent a missing distance.
            if any(trace["da"][j] > 3.501 for j in hits):
                run["geometry"][name] = dict(unavailable="Different periodic image", hits=hits)
            else:
                run["geometry"][name] = dict(**trace, hits=hits)
        totals = defaultdict(lambda: np.zeros(2))
        if subset:
            for frame in x:
                for key, v in complexes.pair_terms(None, doc, frame.astype(float), params, subset).items():
                    totals[key] += v
        run["pairMeans"] = {k: values(v / n) for k, v in totals.items()}
        tail = late_npt(result["log"], i, result["plan"])
        run["diagnostics"] = review(run, tail, result["plan"])
        # This protocol samples the same State at the phase boundary.
        if len(tail) == 5 and not boundary_matches(run["traces"], tail[-1]):
            run["diagnostics"]["flags"].append("Inconsistent NPT / production boundary")


def boundary_matches(traces, last):
    return all(abs(traces[field][0] - last[field]) <= 1e-6
               for field in ("kelvin", "bar", "density"))
