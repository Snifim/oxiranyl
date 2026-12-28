# Workspace reliability · 0.101.0, build 69

Base 1192174425dbc94cf13edde7ab14688fd4496f37. The Workspace review prioritizes four connected tools and the reliability of their handoffs. Only the parent edits. Aim for an end-to-end workflow in which a failed 3D preview cannot be mistaken for spatial evidence and the basis of a value is visible.

## Scope before implementation

- P0 · Molecular Workspace and My Projects. Retain the original record. Use a small deterministic sequence of bounded ETKDGv3 attempts when embedding fails. Preserve all eligibility and stereochemistry checks. Withhold unusable results. Identify successful seed and attempt path. On failure with flat input present the 2D structure and reason, with explicit access to the original. Keep supplied 3D coordinates available. Provide a table for the displayed coordinates. Do not modify docking, model featurization or original inputs.
- P0 · Stoichiometry and SAR. Separate planned mass comparisons from reconciled yield in summary, per-row, table and CSV. Distinguish withheld references from usable matches in Series study. Preserve row evidence and historical formats.
- P0 · Structure Library. Default metadata export to known shareable fields, exclude paths and notes, and clearly disclose any full local export. Keep original downloads unchanged.
- P1 · Properties. Put units, molecular state, method assumptions and reference-only observations together. Expose actionable next steps and reduce misleading precision. Label workspace and project handoffs clearly. Keep the primary 0.24 decision unchanged.

No new dependencies, downloads, input uploads, patient data, private structures, training, model execution, docking or dynamics. Verification may use invented molecules and worksheets offline under the researcher's current approval. No registry migrations. Preserve original bytes, identities and old results. Keep assembly, CP-17, 9SDR and scientific holds. Named target management, new parameter classes and prospective evaluation are deferred.

## Verification and rollback

Use deterministic synthetic success, fallback, total failure, stereochemistry, multiple record and source-preservation controls. Check JS exports with path sentinels, Rust state and presentation tests, controlled worksheet examples and Python phase 1 repeats. Verify the frozen GitHub source, staged application inventory and installed copy on Apple Silicon. Preserve the signed 0.100.0 app and running session. Reverse a failed replacement. No release or independent approval is implied.

## Preimplementation critique

- chemical_scope_audit found a shared atom-edit call. Restrict retries to Workspace and registered preview requests. Keep atom edits on their original single attempt. Bound total time, retry only failed embedding and recheck spatial stereo, order and finite coordinates. Preserve old replies.
- workspace_qa_audit identified the shared yield calculation and source-derived identifying fields on local imports. Keep arithmetic, split the two output meanings throughout the UI and CSV, and use public field allowlists and generic file names for safe metadata.
- visual_build68 identified camera reset and stale-selection risks. Switch flat failures with a drawing to the drawing view and preserve usable supplied coordinates. Keep coordinate provenance beside values and retain explicit inspection options.

Read-only native advisory work on the stated base, no experiments by advisers and no independent decision. Remaining deployment and scientific verification gates apply.

## Implementation and verification record

Before freeze, 0101-verify-chem requested a selected-record cross-check, duplicate-label refusal and a time check immediately before embedding. Applied these checks. Each start can time out sooner than the earlier single start. Preserve that limitation and the option of supplying reviewed coordinates. 0101-verify-qa requested a mixed-mode export with different denominators, theoretical mass guidance and disclosure on identifier-copy actions. Implemented all three. Observation filtering was added after a wide-window capture showed unused horizontal space and lengthy reference listings. Solvent selection preserves source observations and replicate rows. See the [guide](evidence-0101.md).

The parent exercised these controls on Apple Silicon using the existing isolated interpreter and synthetic structures. Commands below identify the source checks and the separate packaged application checks. No new installations of dependencies. Local logs remain under the ignored build/lab0101 directory.

- Source checks used the app interpreter with `-I -B tests/check_workspace_0101.py --source` and the six synthetic tests in test_scheme. All nine Workspace tests passed. A flexible invented 42-carbon alcohol failed the first two starts and passed the third on this runtime. This result is a regression example, with no claim of general success rate. Injected failures and a reflected stereocenter test the refusal paths. No private input was opened.
- `node --check chemflow/web/library.js` and `node tests/check_library_exports.cjs` passed. The latter exercises the detail callbacks with a DOM substitute. Playwright was unavailable. Actual browser downloads remain unverified.
- An early development bundle exercised `--check-workspace-101` on Metal. `cargo test --offline --locked --release` for aarch64-apple-darwin passed 209 tests with three ignored after correcting a missing egui import in the reference panel. The compiler warns about future compatibility of block 0.1.6. No dependency changes.
- For the frozen tree run `python tests/verify_phase1.py` twice from a clean checkout and compare the development packet. Check app assets, signatures and the rollback copy. Repeat the opt-in checks without --source and the Metal display check. Keep release and scientific gates incomplete until an independent controller is available. The advisors reviewed source only and cannot grant an approval.
