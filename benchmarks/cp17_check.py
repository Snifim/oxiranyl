"""Offline readback of fixed CP-17 coordinates in PyMOL. No search or ligand fit."""
import collections
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

WEB = Path(__file__).resolve().parents[1] / "chemflow/web"
EXPECTED = {
    "tv-results.json": "9424c7a27eeb041a48b3ce92f6fff3ec17187c18484d9ff957e0b1257fc653c1",
    "tv20s.json": "48a7abe5a2a6266972683ddce1f6637f8f7b74a13ec2c13ac2658bb04b270fe2",
    "8p0t.cif.gz": "1c5b22afdff4d377d8c1f734cd66e517ea7be48fbd9c9f1f43cde60ba13e1346",
    "X5C.cif": "68c544cacec9377583c1c29dfbee7db86ba095746426d90723d60023d37e0bf6",
    "report.xml.gz": "9dce2fb146149c618d1e9f9dd6e4572e5f6ed7eb210a697ce48b8b0eded9d5fd",
}
TOL = 0.0001


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ordered(reference, names):
    require(len(names) == len(set(names)) == 44 and set(names) <= reference.keys(),
            "Invalid scaffold map")
    return [reference[k] for k in names]


def arithmetic(a, b):
    require(len(a) == len(b) == 44, "Incomplete point set")
    return math.sqrt(sum(math.dist(x, y)**2 for x, y in zip(a, b)) / len(a))


def inventory(free, bound):
    # Only non-hydrogen atoms. The carbonyl oxygen is part of the in-chain residue.
    parent = collections.Counter(free)
    residue = collections.Counter(C=4, N=1, O=2)
    product = collections.Counter(bound)
    expected = parent + residue
    delta = {k: product[k] - expected[k] for k in sorted(product.keys() | expected.keys())}
    return dict(parent=dict(parent), residue=dict(residue), expected=dict(expected),
                deposited=dict(product), difference=delta, searchExecuted=False,
                status="identity conflict" if any(delta.values()) else "requires independent review")


def check_inputs(archive, public):
    paths = [archive, public/"X5C.cif", public/"report.xml.gz", WEB/"tv-results.json", WEB/"tv20s.json"]
    require({p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths} == EXPECTED,
            "Source hash changed. Review before use.")
    saved = json.loads(paths[3].read_bytes())
    tv = json.loads(paths[4].read_bytes())
    require(saved["sha256"] == tv["sha256"] == EXPECTED[archive.name] and
            (saved["entry"], saved["chain"], saved["reference"]) == ("8P0T", "L", "DA"),
            "Reference changed")
    site, = [s for s in tv["sites"] if s["chain"] == "L" and s["component"] == "DA"]
    ref = dict(zip(tv["names"], site["xyz"]))
    elements = dict(zip(tv["names"], tv["atoms"]))
    require(len(ref) == len(elements) == 57, "Incomplete snapshot")
    # Parse only atom records in this exact hash-pinned CCD file.
    records = [line.split() for line in paths[1].read_text().splitlines() if line.startswith("X5C ")]
    ccd = {row[1]: row[3] for row in records if len(row) == 21 and row[3] in ("C", "N", "O")}
    require(ccd == elements, "CCD and snapshot element names differ")
    with gzip.open(paths[2]) as f:
        group, = [node for node in ET.parse(f).iter() if node.get("resname") == "X5C"
                  and node.get("chain") == "L" and node.get("said") == "DA" and node.get("model") == "1"]
    fit = dict(inclusion=float(group.get("residue_inclusion")), qScore=float(group.get("Q_score")))
    parent = saved["variants"]["parent"]
    require(sorted(r["seed"] for r in parent["runs"]) == [17001, 17002, 17003], "Incomplete runs")
    names = saved["scaffold"]
    ordered(ref, names)
    require([elements[n] for n in names] == parent["atoms"][:44], "Scaffold elements differ")
    return parent, names, ref, elements, fit


def model(cmd, key, xyz, symbols, edges=()):
    from chempy import Atom, Bond
    from chempy.models import Indexed
    require(len(xyz) == len(symbols), "Length mismatch")
    obj = Indexed()
    for i, (p, element) in enumerate(zip(xyz, symbols)):
        atom = Atom()
        atom.name, atom.symbol, atom.coord = f"P{i:02d}", element, list(p)
        atom.resn, atom.resi, atom.hetatm = "LIG", "1", 1
        obj.atom.append(atom)
    for a, b in edges:
        bond = Bond()
        bond.index, bond.order = [a, b], 1  # Display connectivity only
        obj.bond.append(bond)
    cmd.load_model(obj, key, state=1, zoom=0)
    check_object(cmd, key, xyz, symbols)


def check_object(cmd, key, xyz, symbols):
    atoms = cmd.get_model(key, 1).atom
    require([(a.name, a.symbol) for a in atoms] == [(f"P{i:02d}", e) for i, e in enumerate(symbols)],
            "PyMOL atom order changed")
    require(max(math.dist(a.coord, p) for a, p in zip(atoms, xyz)) < TOL, "Coordinates changed")


def measure(cmd, a, b, symbols):
    model(cmd, "check_a", a, symbols)
    model(cmd, "check_b", b, symbols)
    value = cmd.rms_cur("check_a", "check_b", mobile_state=1, target_state=1,
                        cycles=0, matchmaker=-1, quiet=1)
    cmd.delete("check_a")
    cmd.delete("check_b")
    require(abs(value - arithmetic(a, b)) < TOL, "PyMOL and arithmetic disagree")
    return value


def run(archive, public, folder):
    import pymol2
    parent, names, ref, elements, fit = check_inputs(archive, public)
    folder.mkdir(exist_ok=False)
    session = folder/"CP-17 comparison.pse"
    with pymol2.PyMOL() as instance:
        cmd = instance.cmd
        cmd.set("cif_use_auth", 0)
        cmd.load(str(archive.resolve()), "entry")
        cmd.create("Deposited", "entry and chain DA and resn X5C and present and not hydro")
        cmd.create("Pocket", "byres ((entry and polymer.protein and present) within 8 of Deposited)")
        cmd.delete("entry")
        atoms = cmd.get_model("Deposited", 1).atom
        require(len(atoms) == 57 and {a.name: a.symbol for a in atoms} == elements,
                "Incomplete or altered reference")
        coords = {a.name: a.coord for a in atoms}
        delta = max(math.dist(coords[k], ref[k]) for k in ref)
        require(delta < TOL, "Wrong frame")
        identity = inventory(parent["atoms"], [a.symbol for a in atoms])
        native = ordered(coords, names)
        flipped = ordered(coords, names[:-5] + names[-5:][::-1])
        symbols = parent["atoms"][:44]
        shift = measure(cmd, [[x+3, y, z] for x,y,z in native], native, symbols)
        require(abs(shift-3) < TOL, "Shift control failed")
        rows = []
        for pose in parent["runs"]:
            key = "Seed_" + str(pose["seed"])
            model(cmd, key, pose["xyz"], parent["atoms"], parent["bonds"])
            points = [a.coord for a in cmd.get_model(key, 1).atom][:44]
            values = [measure(cmd, points, b, symbols) for b in (native, flipped)]
            best = min(values)
            require(abs(best - pose["rmsd"]) < TOL, "RMSD differs from saved value")
            rows.append(dict(seed=pose["seed"], saved=pose["rmsd"], pymol=round(best, 6),
                             savedClashes=pose["clashes"], passes=best <= 2 and pose["clashes"] == 0))
        cmd.bg_color("white")
        for key, value in dict(orthoscopic=1, scene_buttons=1, stick_radius=.155,
                               cartoon_transparency=.42, depth_cue=0, ray_shadows=0).items():
            cmd.set(key, value)
        cmd.color("gray80", "Pocket")
        cmd.color("magenta", "Deposited")
        cmd.color("orange", "Seed_*")
        cmd.hide("everything", "all")
        cmd.show("cartoon", "Pocket")
        cmd.show("sticks", "Deposited or Seed_*")
        cmd.orient("Deposited or Seed_*")
        cmd.zoom("Deposited or Seed_*", 3)
        for row in rows:
            key = "Seed_" + str(row["seed"])
            cmd.disable("Seed_*")
            cmd.enable(key)
            cmd.scene(key, "store", message=f"Saved noncovalent pose in orange. X5C in magenta. {row['pymol']:.2f} A, 44 atoms, no fit.")
        cmd.scene("Seed_" + str(rows[0]["seed"]), "recall", animate=0)
        cmd.save(str(session.resolve()))
        version = cmd.get_version()[0]
    with pymol2.PyMOL() as reopened:
        c = reopened.cmd
        c.load(str(session.resolve()))
        require(len(c.get_scene_list()) == 3, "Incomplete scenes")
        for pose in parent["runs"]:
            key = "Seed_" + str(pose["seed"])
            c.scene(key, "recall", animate=0)
            visible = set(c.get_names("objects", enabled_only=1))
            require(visible == {"Pocket", "Deposited", key}, "Wrong visible objects")
            check_object(c, key, pose["xyz"], parent["atoms"])
    result = dict(schema="oxiranyl-cp17-readback/1", entry="8P0T", author="L", component="DA",
                  pymolVersion=version, referenceMaxDeviation=round(delta, 8), shiftControl=round(shift, 6),
                  atoms=44, fitted=False, independentSearch=False, controls=rows,
                  covalent=identity, archiveFit=fit, inputs=EXPECTED)
    (folder/"comparison.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(json.dumps(rows), identity["status"])


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("Supply the pinned 8p0t.cif.gz, public evidence directory and fresh output directory.")
    run(*map(Path, sys.argv[1:]))
