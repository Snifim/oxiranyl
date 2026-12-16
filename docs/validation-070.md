# Docking validation and viewer checks · 0.7.0

## What the dashboard measures

The two included public cases were known before development. The app reads the [reproducible snapshot](../benchmarks/pose-audit.json) of the [frozen retrospective audit](../benchmarks/pose-audit.md). Each study retains its original criteria.

| Evidence | Observed | Limits |
|---|---|---|
| 1IEP imatinib | Six top poses passed. All 26 archived ranks checked. | One known pocket with a favorable starting conformation. Two settings and three seeds per setting. |
| 8P0T free CP-17 | All three leaders missed. PyMOL measurements agree. | Different chemical states. Only the leaders were retained. Sampling versus ranking remains unresolved. |
| X5C covalent product | Blocked at the identity gate | [C46 discrepancy](cp17-comparison.md#070-identity-follow-up). No covalent score exists. |
| External validation | No held-out study supplied | A synthetic arithmetic fixture checks reporting only. |
| Independent review | Pending | No controller job or independent pass is claimed. |

Run the following from the repository root to reproduce the built-in measurements and check both synthetic files in fresh folders.

    python benchmarks/pose_audit.py
    python tests/verify_phase1.py

The audit verifies source digests, uses the saved protein coordinate frame, checks symmetry assignments and returns atom displacement magnitudes in prediction order. The translation control must give 3 Å. The original archived contact sets and short-pair counts are inputs. The separate test in tests/test_pose_audit.py recalculates 1IEP geometry from the receptor. Scores do not measure binding free energy, potency or selectivity.

## External panels

Use the [plan](../examples/validation/plan.json), [plan digest](../examples/validation/plan.sha256) and [ranked predictions](../examples/validation/ranked.json) as a format example. They contain artificial points. To reproduce the synthetic example in a terminal on the Mac, run

    python benchmarks/pose_audit.py examples/validation/plan.json "$(cat examples/validation/plan.sha256)" examples/validation/ranked.json

The manifest belongs to the evaluator. Keep it away from prediction generation. Record the original byte digest before unblinding. Keep one protocol, chemistry class, engine version and task per panel. Track alternate preparations separately. Include the development IDs, protein families and scaffold groups to exclude, and every planned independent complex, including failures. Review identity and local experimental quality before scoring. Use reviewed, unique free-atom identifiers in the same order, in Å. The identity permutation must be present. All maps and excluded fixed indices are zero-based. Covalent cases also require topology review and a linkage check. Declared fixed atoms never contribute to RMSD.

The results object is keyed by case ID, then by the string form of the planned seed. Rank starts at one. Missing runs count against recovery. Invalid frames, duplicated keys, unexpected cases and malformed mappings stop scoring. Each case requires at least two thirds of planned leaders to pass. Reported close pairs must exclude intended bonded neighbors. Contact precision is undefined for an empty prediction. The report retains the winning atom assignment, displacement, recall, precision, close pairs, failed checks and best sampled RMSD. A lower-rank recovery may indicate a ranking issue. Absence of a recovered pose cannot isolate a cause.

The audit reads independent chemistry checks, contact IDs, family IDs, clash counts and strain decisions as supplied. It cannot authenticate those assignments, establish that blinding occurred, or replace an independently reviewed measurement protocol. The 95% percentile interval resamples whole protein families 2,000 times with seed 43 and is withheld below ten families. Use matching frozen cohorts for comparisons. No prospective, cross-docking or covalent accuracy estimate has been established.

## Engineering evidence

The local Apple Silicon checks used Rust 1.100.1, the locked native dependencies, the existing Python 3.14.10 interpreter and the packaged Python 3.12 runtime. Reproduction uses the Mac package script and an unused output folder for the executable's `--check-070` flag. Run `python tests/verify_mac_viewer.py FOLDER` on the app-only captures. It compares the same ligand and camera with the surface opaque and clear. This fixture checks the rendering regression. It does not estimate molecular accessibility. The optional labels and measurement glyphs use a screen overlay.

The dashboard, receptor selector, overlay stack, contact cues and ligand edit preview are display and analysis tools. The preview records an isolated MMFF94 minimization in the pose coordinate frame. No protein forces, flexible docking, real-time search trajectory, kinetics or molecular dynamics are calculated. Imported conformations are discrete source models. A receptor from another model must be reviewed separately.

### Local handoff · 16 December 2026

**Completed by the lead.** The Apple Silicon package script ran the 40 ordinary Rust tests. The three opt-in GPU and synthetic transport tests passed separately. Eight packaged worker checks passed, covering model review, conformations, stereo, tutorial restoration, workspace record selection, neutral substitution, the mapped pose trace and the synthetic external audit. The separate BBB evaluation was excluded. The standard Python suite passed 50 checks with 17 optional skips. Both Phase I files matched their original archives, hashes and repeated reports. Two loopback tests initially lacked permission to bind locally and passed during the permitted rerun.

**Viewer evidence.** The packaged app produced nine check views on Apple M5 Metal in a fresh folder. The 1IEP color-count regression measured 4,711 visible gold pixels with the opaque surface and 23,083 with it clear. The standalone Metal compiler was unavailable. Runtime Metal tests passed, including a maximum absolute CPU/GPU density difference of 0.0000023841858. The locally signed arm64 app and disk image passed verification. The installed 0.6.2 app was left in place.

**Artifacts.** The audit JSON and illustrative captures accompany the source. Local logs and app captures are under `build/070`, with the release captures in `build/070/release`. The local image `build/Oxiranyl-Apple-Silicon.dmg` has SHA-256 `2c546d7f6acc154383afa5f72df17d600e97b3ce003f71bfd8acffbd41c633f1`. The instrumented app checks use only saved public data and synthetic fixtures. No new protein coordinates, model training, searches or private files were used.

**Assumptions and pending decisions.** The proposed C45 correspondence remains a hypothesis. The declared identities and quality checks of any external panel require an independent evidence trail. No new biological prediction was made. A frozen held-out cohort, comparison to an independent engine, authoritative X5C reconciliation, controller checks, independent review and researcher approval remain pending.
