"""Read-only Mac packaging check. No worker, chemistry, installer or network calls."""
import argparse
from base64 import urlsafe_b64encode
import csv
from hashlib import sha256
import io
from datetime import date
import json
import os
from pathlib import Path
import plistlib
import re
import subprocess
import sys
import tomllib

from review_gate import record
from verify_phase1 import ROOT, git, require, sha

RES = "Resources/"
PROP = RES + "properties/"
CF = PROP + "chemflow/"
LIB = RES + "library/"
WEB = LIB + "chemflow/web/"
RUNNERS = ("MacOS/Oxiranyl", "MacOS/LibraryWindow", "MacOS/vina", LIB+"python/bin/python3.12")
MODEL_FILES = ("bbb-research-091.json.gz", "logd-091.json.gz")


def sources(rev):
    """Expected verbatim project assets relative to Contents, including renamed workers."""
    expected = {}
    def add(source, dest):
        require(dest not in expected, "Duplicate asset destination")
        expected[dest] = source

    def files(source, target, names):
        for name in names.split():
            add(source+"/"+name, target+name)

    add("native/macos/Info.plist", "Info.plist")
    add("native/worker.py", PROP+"worker.py")
    add("native/macos/library_boot.py", LIB+"library_boot.py")
    add("chemflow/__init__.py", LIB+"chemflow/__init__.py")
    files("chemflow/web",WEB,"library.css library.js library.html")
    files("chemflow",CF,"""__init__.py atom_preview.py bbb_features.py bbb_panel.py bbb_research.py
        custom.py intake.py lab.py ligand_review.py local_bbb.py mac_study.py molecules.py
        pose_families.py project_assays.py project_links.py projects.py properties.py report.py
        research.py sar.py scheme.py studies.py study_plan.py study_record.py bbb-forest.json.gz
        bbb-panel.json.gz bbb-policy.json.gz lab-reference.zip imatinib-graph.json public-inputs.json""")
    files("benchmarks",CF,"mac-bbb.json mac-bbb-024.json pose_audit.py ranking_study.py")
    files("docs",RES,"bbb-025-credits.md data-091.md evidence-092.md evidence-093.md evidence-094.md")
    if "receptor_scope.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/receptor_scope.py", CF+"receptor_scope.py")
        add("docs/evidence-095.md", RES+"evidence-095.md")
    if "evidence-096.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-096.md", RES+"evidence-096.md")
    if "evidence-097.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-097.md", RES+"evidence-097.md")
    if "evidence-0102.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0102.md", RES+"evidence-0102.md")
    if "evidence-0103.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0103.md", RES+"evidence-0103.md")
    if "evidence-0104.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0104.md", RES+"evidence-0104.md")
    if "evidence-0105.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0105.md", RES+"evidence-0105.md")
    if "evidence-0106.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0106.md", RES+"evidence-0106.md")
    if "rigid_receptor.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/rigid_receptor.py", CF+"rigid_receptor.py")
        add("docs/evidence-0111.md", RES+"evidence-0111.md")
    if "structure_review.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/structure_review.py", CF+"structure_review.py")
        add("docs/evidence-0112.md", RES+"evidence-0112.md")
    if "fragment_ends.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/fragment_ends.py", CF+"fragment_ends.py")
        add("chemflow/ligand_starts.py", CF+"ligand_starts.py")
        add("docs/evidence-0113.md", RES+"evidence-0113.md")
    if "evidence-0110.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0110.md", RES+"evidence-0110.md")
    if "evidence-0101.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0101.md", RES+"evidence-0101.md")
    if "campaign.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/campaign.py", CF+"campaign.py")
        add("docs/evidence-0100.md", RES+"evidence-0100.md")
    if "site_inspection.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/site_inspection.py",CF+"site_inspection.py")
        add("docs/evidence-0151.md",RES+"evidence-0151.md")
    if "evidence-0152.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0152.md",RES+"evidence-0152.md")
    if "pocket_search.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/pocket_search.py",CF+"pocket_search.py")
        add("docs/evidence-0150.md",RES+"evidence-0150.md")
    if "series_evidence.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/series_evidence.py", CF+"series_evidence.py")
        add("chemflow/series_print.py", CF+"series_print.py")
        add("docs/evidence-0120.md", RES+"evidence-0120.md")
    if "evidence-0992.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0992.md", RES+"evidence-0992.md")
    if "evidence-0991.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-0991.md", RES+"evidence-0991.md")
    if "evidence-099.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-099.md", RES+"evidence-099.md")
        add("chemflow/project_report.py", CF+"project_report.py")
    if "evidence-098.md" in git("ls-tree","--name-only",rev+":docs").decode().splitlines():
        add("docs/evidence-098.md", RES+"evidence-098.md")
        add("chemflow/project_diagnostics.py", CF+"project_diagnostics.py")
    if "project_backup.py" in git("ls-tree","--name-only",rev+":chemflow").decode().splitlines():
        add("chemflow/project_backup.py", CF+"project_backup.py")
    files("benchmarks",RES,"atlas-091.json bbb-sources.json")
    files("chemflow/dynamics",CF+"dynamics/","abl16.json gcg.json helix.json")
    files("native/data",CF+"dynamics/data/","abl.json docking.json labels.json")
    files("chemflow/web",CF+"dynamics/data/","tv-results.json tv20s.json")
    for area, prefix in (("library",LIB),("dynamics",PROP)):
        base = "chemflow/"+area
        children = git("ls-tree","--name-only",rev+":"+base).decode().splitlines()
        files(base,prefix+base+"/"," ".join(p for p in children if p.endswith(".py")))
    return expected


def regular(root, name, allow_empty=False):
    parts = Path(name).parts
    require(parts and not Path(name).is_absolute() and ".." not in parts, "Invalid asset name")
    p = root
    for part in parts:
        p = p/part
        require(not p.is_symlink(), "Linked bundle content")
    require(p.is_file() and (allow_empty or p.stat().st_size), "Missing or empty bundle content · "+name)
    return p


def check_module_files(root, prefix, inventory):
    folder = root/prefix
    require(folder.is_dir() and not folder.is_symlink(), "Missing module tree")
    found = set()
    for p in folder.rglob("*"):
        require(not p.is_symlink(), "Linked module")
        if not p.is_dir():
            found.add(p.relative_to(root).as_posix())
    require(found=={k for k in inventory if k.startswith(prefix)}, "Module inventory differs · "+prefix)


def check_binary_info(arch, libraries):
    require(arch.strip()=="arm64", "Unexpected executable architecture")
    deps = libraries.splitlines()[1:]
    require(deps and all(s.strip().startswith(("/usr/lib/", "/System/Library/")) for s in deps),
            "Unreviewed executable dependency")


def check_build(meta, plist, version, revision):
    require(meta["gitCommit"]==revision and meta["dirty"] is False
            and meta["application"]==version==plist["CFBundleShortVersionString"]
            and meta["build"]==plist["CFBundleVersion"] and plist["CFBundleExecutable"]=="Oxiranyl"
            and plist["LSMinimumSystemVersion"]=="14.0", "Build identity mismatch")
    date.fromisoformat(meta["buildDateUTC"])


def check_assets(root, expected):
    observed = {}
    for name, digest in sorted(expected.items()):
        value = sha(regular(root,name).read_bytes())
        require(digest==value, "Asset differs · "+name)
        observed[name] = value
    return observed


def external_pins(recipe, academic):
    expected = {}
    for src, target in (("vina-1.2.7-arm64", "MacOS/vina"), ("vina-license", PROP+"Vina-LICENSE.txt"),
                        *((f"openmm-{key}.txt",PROP+f"openmm-{key}.txt") for key in ("GPL","LGPL","Licenses"))):
        hashes = re.findall(r"^fetch [^\n]+ "+re.escape(src)+r" ([a-f0-9]{64})$", recipe, re.M)
        require(len(hashes)==1,"Expected one download pin per component")
        expected[target] = hashes[0]
    if academic:
        for glob, name in zip(("bbb-*","logd-*"),MODEL_FILES):
            matches = re.findall(re.escape(glob)+r"\) pin=([a-f0-9]{64}) ;;", recipe)
            require(len(matches)==1,"Unverified academic asset")
            expected[CF+name]=matches[0]
    return expected


PACKAGES = {
    LIB: {"truststore-0.10.5": ("truststore",)},
    PROP: {"gemmi-0.7.5":("gemmi",), "meeko-0.8.0":("meeko",), "numpy-2.5.5":("numpy",),
           "openmm-8.6.1":("openmm","simtk","OpenMM.libs"), "pillow-13.0.0":("PIL",),
           "rdkit-2026.9.3":("rdkit","rdkit-stubs"), "scipy-1.18.1":("scipy",)},
}


def distribution(root, name, packages):
    info = name+".dist-info"
    record_name = info+"/RECORD"
    raw = regular(root, record_name).read_bytes()
    inventory = set()
    for row in csv.reader(io.StringIO(raw.decode("utf-8")), strict=True):
        require(len(row)==3, "Incomplete distribution record")
        file, digest, length = row
        require(file not in inventory and file.split("/")[0] in (*packages,info)
                and Path(file).as_posix()==file, "Duplicate or unexpected distribution entry")
        inventory.add(file)
        if file==record_name:
            require(not digest and not length,"Unexpected RECORD entry")
            continue
        content = regular(root,file,allow_empty=True).read_bytes()
        actual = urlsafe_b64encode(sha256(content).digest()).decode("ascii").rstrip("=")
        require(digest=="sha256="+actual and length==str(len(content)),
                "Changed wheel member · "+name)
    require({record_name,info+"/METADATA",info+"/WHEEL",packages[0]+"/__init__.py"} <= inventory,
            "Missing distribution files")
    for package in (*packages,info):
        check_module_files(root,package+"/",inventory)
    return dict(matchedFiles=len(inventory)-1, recordSHA256=sha(raw))


def check_import_roots(contents, assets, amber):
    """Workers import from these directories, so unlisted siblings matter."""
    for prefix, packages in PACKAGES.items():
        folder = contents/prefix
        require(folder.is_dir() and not folder.is_symlink(), "Missing worker root")
        allowed_dirs = {name for modules in packages.values() for name in modules}
        allowed_dirs.update(name+".dist-info" for name in packages)
        if prefix == LIB:
            allowed_dirs.add("python")
        if prefix == PROP and amber:
            allowed_dirs.add("amber")
        allowed_files = set()
        for path in assets:
            if path.startswith(prefix):
                child, sep, _ = path[len(prefix):].partition("/")
                (allowed_dirs if sep else allowed_files).add(child)
        require({p.name for p in folder.iterdir()} == allowed_dirs | allowed_files,
                "Missing or unexpected worker root entry · "+prefix)
        for child in folder.iterdir():
            require(not child.is_symlink() and
                    (child.is_dir() if child.name in allowed_dirs else child.is_file()),
                    "Linked or invalid worker root entry · "+child.name)


def wheel_inventory(contents):
    report = {}
    for prefix, packages in PACKAGES.items():
        root = contents/prefix
        require({p.name for p in root.glob("*.dist-info")}=={k+".dist-info" for k in packages},
                "Missing or unexpected distribution version")
        for name, modules in packages.items():
            report[name] = distribution(root,name,modules)
    return report


def amber_inventory(contents, required):
    folder = contents/PROP/"amber"
    if not required:
        require(not folder.exists() and not folder.is_symlink(), "Unexpected local Amber runtime")
        return None
    manifest = regular(contents,PROP+"amber/manifest.json")
    values = record(manifest.read_bytes())
    mandatory = {"bin/teLeap","bin/sqm"}
    links = set()
    for item in ("cmd/leaprc.protein.ff14SB","cmd/leaprc.gaff2","lib/amino12.lib","lib/aminoct12.lib",
                 "lib/aminont12.lib","parm/parm10.dat","parm/frcmod.ff14SB","parm/gaff2.dat"):
        mandatory.add("dat/leap/"+item)
    for name in ("antechamber","am1bcc","atomtype","bondtype","parmchk2"):
        target = "wrapped_progs/"+name
        mandatory.add("bin/"+target)
        link = folder/"bin"/name
        links.add("bin/"+name)
        require(not link.parent.is_symlink() and link.is_symlink() and os.readlink(link)==target,
                "Unexpected local Amber link")
    require(mandatory<=values.keys() and any(k.startswith("dat/antechamber/") for k in values),
            "Incomplete local Amber manifest")
    observed = set()
    for path in folder.rglob("*"):
        key = path.relative_to(folder).as_posix()
        if path.is_symlink():
            require(key in links, "Unexpected local Amber link")
        elif not path.is_dir():
            observed.add(key)
    require(observed==set(values)|{"manifest.json"} and "manifest.json" not in values,
            "Unexpected Amber inventory")
    check_assets(folder, values)
    require(all(os.access(folder/k,os.X_OK) for k in mandatory if k.startswith("bin/")),
            "Non-executable Amber program")
    return dict(manifestSHA256=sha(manifest.read_bytes()), matchedEntries=len(values),
                independentlyPinned=False)


def verify(app, rev, academic, require_amber):
    require(re.fullmatch("[a-f0-9]{40}",rev) and git("rev-parse","--verify",rev+"^{commit}").decode().strip()==rev,
            "Full published source revision required")
    require(sys.platform=="darwin" and app.name=="Oxiranyl.app" and ".." not in app.parts
            and (app==Path("/Applications/Oxiranyl.app") or app.is_relative_to(ROOT/"build"))
            and not any(p.is_symlink() for p in (app,*app.parents)), "Use a local Mac build or installed Oxiranyl")
    def show(path):
        return git("show",rev+":"+path)
    def signature(path):
        subprocess.run(["/usr/bin/codesign","--verify","--strict",path], check=True)
    signature(app)
    root = app/"Contents"
    require(root.is_dir() and not root.is_symlink(),"Missing bundle contents")
    project = sources(rev)
    expected = {target:sha(show(src)) for target,src in project.items()}
    pins = external_pins(show("native/macos/library.sh").decode(),academic)
    hashes = check_assets(root,expected | pins)
    meta = record(regular(root,CF+"build.json").read_bytes())
    plist = plistlib.loads(regular(root,"Info.plist").read_bytes())
    check_build(meta,plist,tomllib.loads(show("native/Cargo.toml").decode())["package"]["version"],rev)
    for name in (CF+"build.json", WEB+"3Dmol-min.js", LIB+"3Dmol-LICENSE.txt", RES+"Oxiranyl.icns"):
        hashes[name]=sha(regular(root,name).read_bytes())
    for prefix in (CF,LIB+"chemflow/"):
        check_module_files(root,prefix,hashes)
    for name in RUNNERS:
        p = regular(root,name)
        require(os.access(p,os.X_OK), "Non-executable binary")
        signature(p)
        check_binary_info(subprocess.check_output(["/usr/bin/lipo","-archs",p],text=True),
                          subprocess.check_output(["/usr/bin/otool","-L",p],text=True))
        hashes[name]=sha(p.read_bytes())
    check_import_roots(root, hashes, require_amber)
    amber = amber_inventory(root, require_amber)
    wheels = wheel_inventory(root)
    signature(app)
    return dict(application=meta, inspectedWith=git("rev-parse","HEAD").decode().strip(),
                projectFiles=len(project), pinnedComponents=len(pins), hashes=hashes,
                executableChecks=list(RUNNERS), localAmber=amber, academicAssets=academic,
                localDistributions=wheels, archivesIndependentlyVerified=False,
                releaseAuthorized=False, scientificValidation=False,
                limitations="First-party assets, selected pins and local file manifests only. No independent archive verification, rebuild attestation or approval.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("app", type=Path)
    cli.add_argument("revision")
    cli.add_argument("--local-academic",action="store_true",help="Expect the two pinned optional research assets")
    cli.add_argument("--local-amber",action="store_true",help="Require the local Amber runtime and manifest")
    args = cli.parse_args()
    try:
        print(json.dumps(verify(ROOT/args.app,args.revision,args.local_academic,args.local_amber),sort_keys=True,indent=2))
    except (ValueError,KeyError,OSError,subprocess.SubprocessError) as exc:
        raise SystemExit(f"Mac inventory incomplete · {exc}") from None
