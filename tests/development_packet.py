"""Inspect one clean local software run. No signatures, approvals or gate changes."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tomllib

import review_gate
from verify_phase1 import ROOT, git, require, sha, snapshot

# Curated checks expected to run, including negative controls. The full suite
# still runs separately. A higher passing count cannot replace a missing test.
FEATURES = {
    "ranking": ("test_ranking_study.RankingStudy.test_prior_receipts_and_coordinate_identity",
                "test_ranking_study.RankingStudy.test_ten_families_same_draws_and_cross_case_swap",
                "test_product_validation.TestPanel.test_held_parser_reference"),
    "SAR": ("test_research.BoundControls.test_representative_overlap_and_placeholder_replicates",
            "test_research.BoundControls.test_full_inventory_beyond_pair_limit"),
    "BBB": ("test_intake_093.Intake.test_aliased_sources_and_dependency",
            "test_intake_093.Intake.test_block_transitive_prior_even_via_excluded_rows"),
    "checkpoints": ("test_solvent_controls.SolventControls.test_atom_inspector_upgrade_preserves_timestep_and_checkpoint",),
}
BASE = "f08cdda0b3d34ff50b73ed1903ef16c470bef679"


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
    claims=review_gate.record(review_gate.read(ROOT/"benchmarks/readiness-094.json"))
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
    check_log(review_gate.read(root/"checks.txt").decode(),run,root.relative_to(ROOT).as_posix())
    paths=[ROOT/"pyproject.toml",ROOT/"native/Cargo.toml",ROOT/"native/Cargo.lock",
           *sorted((ROOT/"environments").glob("*.txt"))]
    require(run["dependencies"]=={p.relative_to(ROOT).as_posix():sha(review_gate.read(p)) for p in paths},
            "Dependency declarations changed")
    source=tomllib.loads((ROOT/"native/Cargo.toml").read_text(encoding="utf8"))["package"]["version"]
    claims=readiness()
    require(claims["version"]==source,"Outdated inventory")
    tree=git("rev-parse","HEAD^{tree}").decode().strip()
    patch=git("diff","--no-ext-diff","--no-textconv","--binary","--full-index",base,expected)
    require(snapshot()==dict(revision=expected,dirty=False),"Source changed during inspection")
    return dict(type="Development software inventory",revision=expected,tree=tree,base=base,
                version=source,patchSHA256=sha(patch),softwareSHA256=digest,features=FEATURES,
                readiness=claims,passed=run["passed"],skipped=run["skipped"],independentReview=False,
                scientificValidation=False,releaseAuthorized=False)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument("run",type=Path)
    parser.add_argument("revision")
    parser.add_argument("--base",default=BASE)
    args=parser.parse_args()
    try:
        print(json.dumps(packet(ROOT/args.run,args.revision,args.base),indent=2))
    except (OSError,ValueError,TypeError,KeyError,subprocess.SubprocessError) as exc:
        raise SystemExit(f"Incomplete software inventory · {exc}") from None
