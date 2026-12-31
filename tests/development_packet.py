"""Inspect one clean local software run. No signatures, approvals or gate changes."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import re
import subprocess
import tomllib

import exposure_packet
import review_gate
from review_gate import check_rendering, inventory
import standard_suite
from verify_phase1 import ROOT, git, require, sha, snapshot

# Named highlights for the handoff. Every test is checked against the full roster.
FEATURES = {
    "labRecords": (
        "test_projects.Projects.test_recovery_rejects_broken_history_before_promoting",
        "test_projects.Projects.test_registry_csv_signed_values_and_record_numbers",
    ),
    "studyReport": (
        "test_project_report.StudyReport.test_batch_identity_and_repeated_revisions",
        "test_project_report.StudyReport.test_changed_summary_or_cross_state_batch",
        "test_project_report.StudyReport.test_exact_state_and_missing_archive",
        "test_project_report.StudyReport.test_no_unverified_result_embedded_in_research",
        "test_project_report.StudyReport.test_read_only_archived_and_stale",
        "test_project_report.StudyReport.test_reversed_history_keeps_counts_and_warnings",
        "test_project_report.StudyReport.test_size_limit_and_mismatched_conversion",
    ),
    "registryBackups": (
        "test_project_backup.Copies.test_empty_or_missing_never_creates_registry",
        "test_project_backup.Copies.test_failed_publication_and_copy_recheck",
        "test_project_backup.Copies.test_historical_only_blob_and_index_damage",
        "test_project_backup.Copies.test_older_than_display_window_and_manual_recovery",
        "test_project_backup.Copies.test_v1_no_migration_or_overwrite",
        "test_project_backup.Copies.test_wal_uncommitted_writer",
    ),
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
    "diagnosticRecords": (
        "test_project_diagnostics.DiagnosticRecords.test_channel_grid_and_leg_integrity",
        "test_project_diagnostics.DiagnosticRecords.test_boundary_is_shared_even_after_resealing",
        "test_project_diagnostics.DiagnosticRecords.test_corrupt_or_swapped_record",
        "test_project_diagnostics.DiagnosticRecords.test_incomplete_never_looks_clear",
        "test_project_diagnostics.DiagnosticRecords.test_legacy_and_new_summary_shapes",
        "test_project_diagnostics.DiagnosticRecords.test_missing_status_and_flags",
        "test_project_diagnostics.DiagnosticRecords.test_summary_rounding_cannot_hide_required_flags"),
    "checkpoints": ("test_solvent_controls.SolventControls.test_atom_inspector_upgrade_preserves_timestep_and_checkpoint",
                    "test_solvent_controls.SolventControls.test_progress_and_playback_defaults",
                    "test_solvent_controls.SolventControls.test_planned_temperatures_and_reviewed_seeds",
                    "test_solvent_controls.SolventControls.test_npt_readings_are_distinct_and_scoped"),
}
BASE = "80d30fc7ccaccac6cf746779602f6ac26ba35f76"


def check_log(text, run, relative_root):
    passed, digest = standard_suite.recorded(text,run,relative_root)
    for area, identities in FEATURES.items():
        require(set(identities)<=passed,"Missing expected controls for "+area)
    return digest


def corroborate_log(root, run):
    current = review_gate.read(root/"checks.txt")
    require(sha(current) == run["log_sha256"], "Log changed during inspection")
    return check_log(current.decode(), run, root.relative_to(ROOT).as_posix())


def check_perfusion(audit):
    """Verify the frozen audit and its zero admissions without touching any study data."""
    require(audit.get("schema") == "oxiranyl-perfusion-audit/1" and audit.get("primary") == "0.24"
            and audit.get("table2") == audit.get("table3") == 78 and audit.get("units") == "mL/s/g",
            "Unexpected perfusion endpoint")
    for key in ("independentReplicationsVerified", "admittedForTraining", "admittedForValidation"):
        require(type(audit.get(key)) is int and audit[key] == 0, "Unsupported perfusion admission")
    joint = audit["jointChecks"]
    require([joint.get(k) for k in ("completeCompatible", "completeWithFlag",
             "incompleteWithoutFlag", "incompleteWithFlag")] == [67, 8, 2, 1],
            "Changed perfusion coverage")
    require(len(audit["comparatorReview"]) == 6 and
            all(x.get("matchedReplicationVerified") is False for x in audit["comparatorReview"]),
            "Unexpected replication claim")


ASSAY_FILES = (
    "benchmarks/membrane-panels.json", "benchmarks/efflux-retests.json",
    "benchmarks/efflux-reference.json", "docs/membrane-panels.md",
    "docs/evidence-0105.md", "tests/check_membrane_panels.py",
    "native/src/research_data/development/assays.rs",
    "native/src/research_data/development/assays/public.rs",
    "native/src/research_data/development/assays/view.rs",
    "native/src/research_data/development/assays/tests.rs",
    "benchmarks/assay-arms.json", "tests/check_assay_arms.py", "docs/assay-arms.md",
    "docs/evidence-0106.md", "examples/assays/directional.csv",
    "native/src/research_data/development/assays/worksheet.rs",
    "native/src/research_data/development/assays/worksheet/input.rs",
    "native/src/research_data/development/assays/worksheet/display.rs",
    "native/src/research_data/development/assays/worksheet/tests.rs",
    "docs/evidence-0110.md", "docs/bbb-0110-plan.md", "benchmarks/paired_110.py",
    "benchmarks/paired-0110.json", "tests/check_lab_0110.py",
    "native/src/research_data/development/fusion.rs",
    "native/src/study/pocket_review.rs", "native/src/projects/overview.rs",
    "chemflow/campaign.py", "native/src/navigation_routes.rs",
    "native/src/study/protocol/sites.rs", "native/src/document/checks.rs",
    "chemflow/rigid_receptor.py", "native/src/study/preparation.rs", "native/src/study.rs",
    "chemflow/mac_study.py", "tests/check_rigid_0111.py", "docs/evidence-0111.md",
    "examples/tutorial/08-complete-peptide.pdb", "tests/fixtures/rigid-0111.pdbqt",
    "chemflow/structure_review.py", "chemflow/custom.py", "chemflow/study_record.py",
    "chemflow/study_plan.py", "native/src/study/inspection.rs", "native/src/study/reference_delta.rs",
    "native/src/study/protocol.rs", "benchmarks/receptor_panel_0112.py", "benchmarks/receptor_panel_0112.sh",
    "benchmarks/receptor-results-0112.json", "benchmarks/component-pins-0112.json",
    "benchmarks/receptor_coverage_0111.py", "benchmarks/receptor_sites_0111.rs",
    "benchmarks/receptor-panel-0111.json", "tests/check_receptor_0112.py", "docs/evidence-0112.md",
    "chemflow/fragment_ends.py", "chemflow/ligand_starts.py", "native/src/study/starts.rs",
    "benchmarks/jq1_0113.py", "benchmarks/jq1-results-0113.json", "benchmarks/fragment_0113.py",
    "benchmarks/fragment_0113.sh", "benchmarks/fragment-results-0113.json",
    "tests/check_receptor_0113.py", "docs/evidence-0113.md", "docs/roadmap-0113-spec.md",
    "chemflow/series_evidence.py", "chemflow/series_print.py", "chemflow/projects.py",
    "native/src/projects/evidence.rs", "native/src/projects/campaign.rs", "native/src/projects.rs",
    "native/src/main.rs", "native/src/view.rs", "native/src/study/inspection/choices.rs", "native/src/study/cavities/evidence.rs",
    "tests/check_wire_0160.py", "benchmarks/nearby-replay-0160.json",
    "tests/check_wire_0152.py", "benchmarks/nearby-lock-0152.json", "benchmarks/nearby_0152.py", "tests/check_lab_0152.py",
    "benchmarks/nearby-predictions-0152.json", "benchmarks/nearby-results-0152.json",
    "native/src/study/cavities/nearby.rs", "docs/evidence-0152.md", "docs/roadmap-0152-spec.md",
    "chemflow/site_inspection.py", "tests/check_lab_0151.py", "docs/evidence-0151.md", "docs/roadmap-0151-spec.md",
    "chemflow/pocket_search.py", "native/src/study/cavities.rs", "native/src/study/box_tools.rs",
    "native/src/jobs.rs", "tests/check_lab_0150.py", "docs/evidence-0150.md", "docs/roadmap-0150-spec.md",
    "tests/check_lab_0120.py", "docs/evidence-0120.md", "docs/roadmap-0120-spec.md",
    "native/src/pocket.rs", "tests/standard_suite.txt",
    "chemflow/project_diagnostics.py", "chemflow/web/library.html", "chemflow/web/library.js",
    "tests/components_0200.json",
    "tests/usage_0200.json",
    "tests/test_workspace_0200.py",
    "docs/evidence-0200.md", "docs/evidence-0201.md", "docs/evidence-0202.md",
    "examples/tutorial/09-named-region.pdb", "docs/evidence-0211.md", "chemflow/site_annotations.py", "tests/check_regions_0211.py",
    "native/src/study/protocol/sites/regions.rs",
    "docs/evidence-0210.md", "native/src/dynamics/solvent/links.rs",
    "chemflow/local_bbb.py",
    "chemflow/bbb_panel.py",
    "chemflow/project_report.py",
    "chemflow/dynamics/solvent_runs.py",
    "native/src/projects/study_report.rs",
    "native/src/bbb_reporting.rs",
    "native/src/dynamics/solvent/report.rs",
    "native/src/overlays.rs",
    "tests/test_solvent_controls.py",
    "native/src/worksheet/tests.rs",
    "native/src/shell.rs",
    "native/src/dynamics/refine.rs",
    "tests/verify_mac_study.py",
    "docs/evidence-0160.md", "docs/roadmap-0160-spec.md", "chemflow/contracts.py",
    "tests/test_lab_0160.py", "tests/check_library_async.cjs", "native/src/projects/creation.rs",
    "native/src/recovery.rs", "chemflow/library/store.py", "native/macos/guides.txt",
    "docs/evidence-0153.md", "docs/roadmap-0153-spec.md", "native/src/analysis_panel.rs",
    "native/src/bbb.rs", "native/src/bbb_panel.rs", "native/src/document.rs",
    "native/src/dynamics.rs", "native/src/dynamics/solvent.rs", "native/src/dynamics/solvent/evidence.rs",
    "native/src/dynamics/solvent/handoff.rs", "native/src/guide.rs", "native/src/research_data/development.rs",
    "native/src/smoke.rs", "native/src/study/eligibility.rs", "native/src/study/subunits.rs",
    "native/src/navigation.rs", "native/macos/commands.m", "native/src/projects/catalog.rs", "tests/test_roadmap.py",
    "native/src/table.rs", "native/src/validation.rs", "native/src/validation/site_pairs.rs",
    "native/src/chart.rs", "native/src/worksheet/panel.rs",
    "native/src/worksheet.rs", "tests/check_library_search.cjs", "tests/test_project_diagnostics.py",
    "chemflow/web/library.css",
    "native/src/appearance.rs",
    "native/src/appearance/section.rs",
    "native/src/chemistry.rs",
    "native/src/data.rs",
    "native/src/mesh.rs",
    "native/src/pocket/wire.rs",
    "native/src/projects/research.rs",
    "native/src/projects/research/review.rs",
    "native/src/render.rs",
    "native/src/render/colors.rs",
    "native/src/scene.wgsl",
    "native/src/smoke/design.rs",
    "native/src/ui_test.rs",
    "native/src/variant.rs",
    "chemflow/research.py", "tests/test_research.py",
)


def check_assays(panels, retests, reference):
    """Pin denominators separately for structures, measurements and literature links."""
    def counts(row, names, expected):
        observed = [row.get(k) for k in names.split()]
        require(all(type(n) is int for n in observed) and observed == expected,
                "Unexpected membrane evidence counts")

    require(panels.get("schema") == "oxiranyl-membrane-audit/1"
            and retests.get("schema") == "oxiranyl-mdck-retests/1", "Unknown assay schema")
    counts(panels, "admitted", [0])
    for target, initial, screened, flags in [
        ("MDR1/Pgp", [227, 227, 0, 107, 3, 48, 23, 22, 5], [8, 1],
         {"normalizationReview": 2, "otherUnverified": 10}),
        ("BCRP", [52, 50, 2, 32, 0, 9, 0, 5, 0], [4, 0],
         {"editedBackgroundStudy": 4, "mouseVersusHuman": 1}),
    ]:
        row = panels["panelCounts"][target]
        key = "sameNominalConcentration sameNominalConcentrationSplitAt2p5"
        counts(row, "rows parsedRows failedGraphs graphs ties distinctReferences "
               "distinctReferencesSplitAt2p5 " + key, initial)
        counts(row["singleComponentNoStereoFlag"], key, screened)
        review = row["protocolReviewAfterScreen"]
        counts(review, "referencePairGraphLinks", [sum(flags.values())])
        counts(review["flags"], " ".join(flags), list(flags.values()))
    counts(panels["ncats"], "shared independentLabsVerified", [6, 0])
    counts(panels["ncats"]["comparisons"], "sameSide oppositeSides", [4, 2])
    require(panels["outsideControls"]["secondOverFirst"] ==
            {"Theophylline": "1.100", "Verapamil": "2.118"}, "Changed PAMPA controls")
    groups = retests["counts"]
    counts(groups["selectedRows"], "MDR1/Pgp BCRP", [53, 6])
    counts(groups, "missingDecisionRows independentMatchedReplicationsConfirmed", [5, 0])
    for key, expected, links in [
        ("allPrinted", [29, 18, 12, 0, 6], [1, 17, 4, 7]),
        ("documentedNonexcluded", [22, 16, 12, 0, 4], [1, 12, 4, 5]),
        ("alsoRemovingSingleReplicate", [21, 15, 11, 0, 4], [1, 12, 3, 5]),
    ]:
        counts(groups[key], "literatureLinks retests below2p5 equal2p5 above2p5", expected)
        counts(groups[key]["linkedConcentrations"], "matched different assumed ambiguous", links)
    counts(reference, "matchedNames directionalQuotientsReproduced tableS6WorkbookLinks", [9, 9, 7])
    require(reference.get("matchedProtocolConfirmed") is False and
            reference.get("visualFinalMicromolar") == "10", "Unexpected reference protocol")


def readiness():
    claims=review_gate.record(review_gate.read(ROOT/"benchmarks/readiness-development.json"))
    version = tomllib.loads((ROOT / "native/Cargo.toml").read_text(encoding="utf8"))["package"]["version"]
    require(claims.get("version") == version, "Outdated inventory")
    expected={"reproducibility","SAR","BBB","auxiliary","perfusion","assays","worksheet","poses","selection","sampling","release"}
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
    exercise = claims["fictionalControls"]
    expected = {"benchmarks/paired-0991.json","tests/bbb_rehearsal.py","tests/check_bbb_rehearsal.py",
                "benchmarks/bbb_intake.py","benchmarks/bbb_reporting.py","docs/bbb-026-protocol.md"}
    require(exercise["confirmatoryEligible"] is False and set(exercise["files"]) == expected,
            "Unexpected lab exercise scope")
    for path in expected:
        require(sha(review_gate.read(ROOT/path)) == exercise["files"][path], "Stale exercise artifact")
    require(claims.get("transferEvidence")=={
        "exposure-review-0103.json":sha(review_gate.read(ROOT/"benchmarks/exposure-review-0103.json")),
        "exposure-sources-0103.json":sha(review_gate.read(ROOT/"benchmarks/exposure-sources-0103.json"))},
        "Exposure review changed")
    exposure_packet.check(ROOT)
    endpoint_files = ("benchmarks/perfusion.py", "benchmarks/perfusion-0104.json",
                      "benchmarks/bbb-atlas.json", "benchmarks/bbb-atlas-sources.json",
                      "benchmarks/bbb-rat-repeats.json", "tests/check_perfusion.py", "docs/evidence-0104.md")
    content = {name: review_gate.read(ROOT / name) for name in endpoint_files}
    require(claims.get("perfusionEvidence") == {k: sha(v) for k, v in content.items()},
            "Endpoint evidence changed")
    check_perfusion(review_gate.record(content["benchmarks/perfusion-0104.json"]))
    assays = {name: review_gate.read(ROOT / name) for name in ASSAY_FILES}
    require(claims.get("assayEvidence") == {k: sha(v) for k, v in assays.items()},
            "Assay evidence changed")
    check_assays(*(review_gate.record(assays[k]) for k in ASSAY_FILES[:3]))
    return claims


def packet(root, expected, base=BASE):
    require(re.fullmatch("[a-f0-9]{40}",expected) and re.fullmatch("[a-f0-9]{40}",base)
            and base!=expected,"Exact distinct revisions required")
    require(snapshot()==dict(revision=expected,dirty=False),"Unexpected source revision or working changes")
    require(git("merge-base",base,expected).decode().strip()==base,"Unrelated base")
    require(root.parent==ROOT/"build" and re.fullmatch("verify-[a-z0-9_-]+",root.name)
            and not root.parent.is_symlink(),"Use this checkout's build/verify-* directory")
    run,digest=review_gate.software(root,expected)
    require(len(run["commands"])==7 and set(run["outputs"])=={"synthetic1","synthetic2","pair1","pair2"},
            "Expected the base software run")
    roster = corroborate_log(root, run)
    require(sha(review_gate.read(root/"evidence.json")) == digest, "Evidence changed during inspection")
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
