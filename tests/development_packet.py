"""Inspect one clean local software run. No signatures, approvals or gate changes."""
import argparse
from datetime import datetime, timedelta
import platform
import json
from pathlib import Path
import re
import subprocess
import tomllib

import review_gate
import standard_suite
from verify_phase1 import ROOT, git, require, sha, snapshot

# Named highlights for the handoff. Every test is checked against the full roster.
FEATURES = {
    "components": ("test_component_audit.Components.test_reference_peptide_marked_protein",
                   "test_component_audit.Components.test_contract_and_covalent_boundary",
                   "test_component_audit.Components.test_unresolved_graphs_and_malformed_data"),
    "receptor": ("test_receptor_scope.ChainSelection.test_excluded_peptide_and_distant_omission",
                 "test_receptor_scope.ChainSelection.test_portable_source_reconstruction"),
    "ranking": ("test_ranking_study.RankingStudy.test_prior_receipts_and_coordinate_identity",
                "test_ranking_study.RankingStudy.test_ten_families_same_draws_and_cross_case_swap",
                "test_product_validation.TestPanel.test_held_parser_reference"),
    "SAR": ("test_sar.InventoryTests.test_bound_bridges",
            "test_sar.InventoryTests.test_threshold_and_range",
            "test_research.BoundControls.test_decimal_order_and_cliff",
            "test_research.BoundControls.test_ledger_conservation",
            "test_sar_roster.Roster.test_censored_bridge",
            "test_sar_roster.Roster.test_cross_series_support_and_collisions",
            "test_research.BoundControls.test_representative_overlap_and_placeholder_replicates",
            "test_research.BoundControls.test_full_inventory_beyond_pair_limit"),
    "BBB": ("test_intake_093.Intake.test_aliased_sources_and_dependency",
            "test_intake_093.Intake.test_block_transitive_prior_even_via_excluded_rows"),
    "checkpoints": ("test_solvent_controls.SolventControls.test_atom_inspector_upgrade_preserves_timestep_and_checkpoint",
                    "test_solvent_controls.SolventControls.test_progress_and_playback_defaults",
                    "test_solvent_controls.SolventControls.test_planned_temperatures_and_reviewed_seeds",
                    "test_solvent_controls.SolventControls.test_npt_readings_are_distinct_and_scoped"),
}
BASE = "72d905089126adfb9b8c6b6a29c1607fbf2d92f4"


def check_log(text, run, relative_root):
    lines=text.splitlines()
    require(lines and lines[0]=="python -B -S -m unittest discover -s tests -v exited 0","Missing suite start")
    headers=[s for s in lines if s.startswith("python ") and " exited " in s]
    require(headers==[c["command"].replace("<run>",relative_root)+" exited 0" for c in run["commands"]],
            "Unexpected or truncated command log")
    summaries=[i for i,s in enumerate(lines) if s.startswith("Ran ")]
    require(len(summaries)==1 and summaries[0]<lines.index(headers[1]),"Unexpected suite summary")
    total=summaries[0]
    passed, skipped = set(), []
    for line in lines[1:]:
        if line.startswith("Ran "):
            break
        match=re.fullmatch(r"(test_\w+) \((test_[\w.]+)\) \.\.\. (ok|skipped .+)",line)
        if not match:
            require(not line.startswith("test_"),"Incomplete test result")
            continue
        name, identity, status = match.groups()
        require(identity.endswith("."+name) and identity not in passed,"Duplicate or ambiguous test")
        if status=="ok":
            passed.add(identity)
        else:
            skipped.append(f"{name} ({identity})")
    n=len(passed)+len(skipped)
    require(len(passed)==run["passed"] and skipped==run["skipped"] and len(set(skipped))==len(skipped)
            and not any(line.split("(")[1][:-1] in passed for line in skipped)
            and re.fullmatch(rf"Ran {n} tests in .+s",lines[total])
            and [s for s in lines[total+1:lines.index(headers[1])] if s]==[f"OK (skipped={len(skipped)})"],
            "Test totals disagree")
    for area, identities in FEATURES.items():
        require(set(identities)<=passed,"Missing expected controls for "+area)
    expected, digest = standard_suite.roster()
    standard_suite.match_tests(expected, passed, [s.split("(")[1][:-1] for s in skipped])
    return digest


def corroborate_log(root, run):
    current = review_gate.read(root/"checks.txt")
    require(sha(current) == run["log_sha256"], "Log changed during inspection")
    return check_log(current.decode(), run, root.relative_to(ROOT).as_posix())


def check_environment(run):
    require(type(run["schema"]) is int and type(run["passed"]) is int and
            run["python"] == platform.python_version() and
            run["platform"] == [platform.system(), platform.release(), platform.machine()],
            "Unexpected software environment")
    require(isinstance(run["utc"],str) and datetime.fromisoformat(run["utc"]).utcoffset()==timedelta(0)
            and not ("failure" in run), "Invalid software record")


def check_rendering(report, markdown):
    """Check all bytes, including text outside the embedded JSON block."""
    data = review_gate.record(report)
    require(report == (json.dumps(data, indent=2, sort_keys=True) + "\n").encode(),
            "Unexpected JSON encoding")
    header = b"# ChemFlow inspection\n\n## Input, checks and limitations\n\n~~~json\n"
    require(markdown == header + report + b"~~~\n", "Changed Markdown report")


def inventory(root):
    names={"checks.txt","evidence.json","synthetic1","synthetic2","pair1","pair2"}
    require(not root.is_symlink() and root.is_dir() and {p.name for p in root.iterdir()}==names,
            "Unexpected software artifacts")
    for p in root.iterdir():
        require(not p.is_symlink(),"Linked software artifact")
        if p.name in ("checks.txt","evidence.json"):
            require(p.is_file() and p.stat().st_nlink==1,"Invalid log or evidence file")
        else:
            source="source.sdf" if p.name.startswith("pair") else "source.mol"
            require(p.is_dir() and {x.name for x in p.iterdir()}=={source,"report.json","report.md"}
                    and all(not x.is_symlink() and x.is_file() and x.stat().st_nlink==1 for x in p.iterdir()),
                    "Unexpected fixture entry")


def readiness():
    claims=review_gate.record(review_gate.read(ROOT/"benchmarks/readiness-097.json"))
    expected={"reproducibility","SAR","BBB","auxiliary","poses","selection","sampling","release"}
    rows=claims["claims"]
    require(claims["schema"]=="oxiranyl-readiness/1" and len(rows)==len(expected)
            and {row["id"] for row in rows}==expected and claims["releaseAuthorized"] is False
            and claims["scientificPromotion"] is False,"Missing or misleading development status")
    for row in rows:
        require(all(isinstance(row[k],str) and row[k].strip() for k in
                    ("claim","source","evidence","denominator","limitations","owner","next")),
                "Unresolved inventory item")
        path=Path(row["source"])
        require(not path.is_absolute() and ".." not in path.parts and path.parts[0] in
                ("docs","tests","benchmarks","examples","native"),"Expected repository evidence")
        require(sha(review_gate.read(ROOT/path))==row["sha256"],"Stale claim source")
    return claims


def packet(root, expected, base=BASE):
    require(re.fullmatch("[a-f0-9]{40}",expected) and re.fullmatch("[a-f0-9]{40}",base)
            and base!=expected,"Exact distinct revisions required")
    require(snapshot()==dict(revision=expected,dirty=False),"Unexpected source revision or working changes")
    require(git("merge-base",base,expected).decode().strip()==base,"Unrelated base")
    require(root.parent==ROOT/"build" and re.fullmatch("verify-[a-z0-9_-]+",root.name)
            and not root.parent.is_symlink(),"Use this checkout's build/verify-* directory")
    inventory(root)
    run,digest=review_gate.software(root,expected)
    require(len(run["commands"])==7 and set(run["outputs"])=={"synthetic1","synthetic2","pair1","pair2"},
            "Expected the base software run")
    check_environment(run)
    for name, files in run["outputs"].items():
        rendered = [review_gate.read(root/name/leaf) for leaf in ("report.json","report.md")]
        check_rendering(*rendered)
        require([sha(data) for data in rendered] == [files["report.json"],files["report.md"]],
                "Reports changed during inspection")
    roster = corroborate_log(root, run)
    require(sha(review_gate.read(root/"evidence.json")) == digest, "Evidence changed during inspection")
    paths=[ROOT/"pyproject.toml",ROOT/"native/Cargo.toml",ROOT/"native/Cargo.lock",
           *sorted((ROOT/"environments").glob("*.txt"))]
    require(run["dependencies"]=={p.relative_to(ROOT).as_posix():sha(review_gate.read(p)) for p in paths},
            "Dependency declarations changed")
    source=tomllib.loads((ROOT/"native/Cargo.toml").read_text(encoding="utf8"))["package"]["version"]
    claims=readiness()
    require(claims["version"]==source,"Outdated inventory")
    tree=git("rev-parse","HEAD^{tree}").decode().strip()
    patch=git("diff","--no-ext-diff","--no-textconv","--binary","--full-index",base,expected)
    require(patch and snapshot()==dict(revision=expected,dirty=False),"Empty patch or source changed during inspection")
    return dict(type="Development software inventory",revision=expected,tree=tree,base=base,
                version=source,patchSHA256=sha(patch),softwareSHA256=digest,features=FEATURES,
                rosterSHA256=roster,outputs=run["outputs"],utc=run["utc"],logSHA256=run["log_sha256"],
                platform=run["platform"],python=run["python"],dependencies=run["dependencies"],
                readiness=claims,passed=run["passed"],skipped=run["skipped"],independentReview=False,
                scientificValidation=False,releaseAuthorized=False)


def compare(first, repeat):
    # A local repeat is useful even though neither run is an independent attestation.
    variable = {"utc","softwareSHA256","logSHA256"}
    require(first.keys()==repeat.keys() and all(first[k]!=repeat[k] for k in variable)
            and datetime.fromisoformat(first["utc"]) < datetime.fromisoformat(repeat["utc"]),
            "Missing distinct repeat in chronological order")
    require(all(first[k]==repeat[k] for k in first.keys()-variable), "Local repeat disagrees")
    return dict(first, repeat={k:repeat[k] for k in sorted(variable)}, localRepeatMatched=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument("run",type=Path)
    parser.add_argument("revision")
    parser.add_argument("--base",default=BASE)
    parser.add_argument("--repeat",type=Path,help="Later separate standard run on this checkout")
    args=parser.parse_args()
    try:
        result = packet(ROOT/args.run,args.revision,args.base)
        if args.repeat:
            result = compare(result, packet(ROOT/args.repeat,args.revision,args.base))
        print(json.dumps(result,indent=2))
    except (OSError,ValueError,TypeError,KeyError,subprocess.SubprocessError) as exc:
        raise SystemExit(f"Incomplete software inventory · {exc}") from None
