# Oxiranyl 0.8.0 • Mac study verification

The [Mac walkthrough](structure-library.md#start-a-local-study) describes the controls. This is an engineering update to the packaged Apple Silicon custom study. The browser, Windows worker and fixed pilot methods keep their existing settings.

## Record and interpretation

- **Review.** The worker resolves the complete ordered set of arguments, engine checksum, model identity, ligand graph, preparation method, prepared ligand hash, atom map, receptor inventory, reference and grouping settings before confirmation. Execution repeats resolution and checks the digest. The command list in an imported JSON file can never start a process.
- **Limits.** One rigid receptor, one defined ligand and a cubic search region per study. The interface offers 1–8 sequential searches, 1–20 modes per search, 1–4 threads and exhaustiveness 1–32. Each search has a five-minute limit. The prior single-run defaults remain available. The preset of three searches is a convenience, not an adequacy criterion.
- **Preparation.** Source hetero components are excluded. PDBQT heavy atoms must agree with the coordinate model by chain, residue, name, type and position within 0.02 Å. Missing model atoms inside the search cube plus 5 Å are blocked. More distant omissions appear in the inventory. Resolve incomplete backbones, unsupported insertion identifiers, alternate locations and partial protein occupancies first. These checks cannot prove chemical completeness, protonation, assembly choice or the biological suitability of a receptor.
- **Results.** Every successfully parsed mode retains its original search and rank. A UUID distinguishes repeated batches with identical plans. Each attempt stores its seed, status, plan digest, time, exit information, byte range and checksum as applicable. Logs are capped at 64 KiB per stream and flag truncation. Failed output is excluded from the pose table. Closing the app or cancelling before the worker starts can prevent creation of a ledger. Save the study before leaving. There is no automatic recovery after a crash.
- **Readback.** The version 2 reader checks archive, plan, view and output digests. It re-parses raw successful output and recreates the poses, families and reference metrics. Digests detect changes but do not authenticate a file author. Studies are limited to 64 MB. Keep the source model, rigid receptor, original ligand and any reference separately. Version 1 files open through the legacy reader and lack a verified run history.
- **Geometry.** Heavy atoms remain in the supplied receptor frame. The comparison takes the smallest RMSD over stereochemistry-preserving graph automorphisms in the prepared atom order. Over 128 mappings or eight million scheduled mapped point comparisons withhold geometry summaries. Complete linkage merges the closest groups by maximum pairwise RMSD up to the selected cutoff. Ties follow the earliest original search and rank. The central member minimizes the sum of distances. Support counts distinct completed searches. A family can contain many poses from one seed.
- **Evaluation.** A user-supplied reference must be a single matching 3D ligand, already in the same frame. Its 2 Å criterion is a geometric diagnostic with no test of independence. Report leader recovery and any-rank recovery over all planned attempts. A visual overlay cannot serve as an independent reference. Repeatability alone cannot establish pose accuracy, binding strength, selectivity or thermodynamic populations.

## Engineering evidence

The pre-test scope and thresholds are recorded in the local build folder. The offline test fixture uses the repository's invented two-residue model and two-heavy-atom ligand. The rank-seven case and the failure and cancellation ledger are constructed test data. The suite exercises changed scores, reordered atoms, missing ranks and components, changed settings, a shifted frame, symmetry, translation, no-reference handling, family chaining and one vote per search.

The lead ran `python tests/verify_phase1.py` on macOS 27.0.1 arm64 with Python 3.14.10. The first attempt could not bind the loopback test server inside the sandbox. Repeating with loopback access passed 60 tests and skipped 17 optional checks. Both synthetic fixtures matched their original bytes, embedded JSON and repeated reports in separate fresh directories. Local evidence is under `build/080/phase-final.log` and `build/verify-js508f0u`.

| Fixture | SHA-256 |
|---|---|
| synthetic.mol and tutorial ligand | `274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f` |
| pair.sdf | `0938ce99b05ff74b53f0dd86d754b7716fa8aa9e2ee73f2dfd265b48f5abad8d` |
| tutorial model | `8d5bcf4d0db2df50837bd51ba181077ab5fdfb9c081ad3171a4abf0c26946293` |
| tutorial receptor | `4378fca4c51924ca19319351f18c4ba9c2b02caf06881e0d3b1442496e729f14` |

The separate opt-in `tests/verify_mac_repeatability.py` requires fresh approval. It compares two synthetic three-search batches, tests altered review inputs and checks every per-seed output digest and complete study readback. Test discovery and app startup never start those searches.

The [independent chemistry, receptor and benchmark gates](validation.md) remain open. No claim of scientific validation or equivalence to GOLD follows from these checks.

## Packaged Mac observations

- The initial Rust UI test closure failed to compile locally and on the first GitHub build. Explicit parameter types fixed it. Rust 1.100.1 passed 47 standard native tests on Apple M5. The two Metal controls passed. The optional process test initially needed a worker path, then passed in a staged application layout with the packaged worker. All three optional checks passed together there.
- The approved offline synthetic comparison ran the same three-seed plan twice on the packaged 0.8.0 worker. Each batch returned 30 poses in 14 families. Both batches had identical output bytes for each corresponding seed, matching ranks, coordinates, family assignments and support. Batch IDs differed. The [first result](../examples/tutorial/07-repeated-study.json) retains the review, logs, hashes and raw output. See `build/080/repeat` for the two local archives. The engine and worker files were identical in the final UI build.
- The example's F1 appeared in all three searches and ranked first twice. No experimental reference was supplied. Separate synthetic controls accepted matching 3D reference chemistry and rejected a changed graph. A simulated ledger preserved a completed search through failure, cancellation and a skipped attempt. An actual interrupted engine was not tested.
- Five packaged integration checks passed, covering the legacy tutorial, model review, selected SDF records, conformation changes and the synthetic external audit. The app-only render checks exercised the results inspector, light dashboard and box view. The standalone Metal compiler was unavailable. Runtime shaders rendered on the M5. The tiny full-assembly example used the CPU surface fallback because its spacing fell below the GPU grid limit. The layer regression showed zero sampled changes after switching representations and returning.
- The arm64 bundle passed strict ad hoc signature checks. The final disk image passed verification with SHA-256 `4182fcf8f4e240b13c764649ee7ec8e75b3608aa4217051cb655c82f4b270014`. The installed executable matched the staged one. Its app-only render check produced the same JSON as the staged build. Both five-pose and 30-pose example archives reopened through the installed worker.
- No new public coordinates, BBB evaluations, private inputs or production studies were used. This record documents lead checks only. Independent Glass review remains pending.
