# Oxiranyl 0.106.0 · Directional assay worksheet · build 74

Base `1a561634ceaa6f57c726971cf8d2b41e240dd18d`. Build an offline review step in BBB → Compare assays → Worksheet. The 17 historical links lack two fully supported directional records each. Help users distinguish what their experiment actually supports before comparing values. Authorized checks use invented CSVs and approved aggregate summaries only. No private inputs, network data, new tools, model evaluation, training, changes to 0.24 or scientific promotion.

## Priorities and design

1. Protect the evidence. Import a bounded UTF-8 CSV with exact headers into session memory. Require positive exact raw apparent permeabilities for human P-gp or BCRP, recognized units, material and protocol identifiers, explicit concentration, experiment origin, experiment and paired replicate identifiers. Reject unsupported or ambiguous records. Key by experiment and replicate, never by row order. Repeated arms, orphan directions and conflicts disqualify the experiment. Block shared origins in cross-experiment comparisons. No automatic independence claim.
2. Explain the measurement. Convert dose and permeability before calculating each B→A / A→B ratio. Show paired observations and descriptive range and sample SD when available. Never count technical replicates as independent studies. Compare two experiments only after all documented conditions match. Defer confidence intervals, arbitrary schema mapping, corrected or inhibited endpoints, censored inference and pooling.
3. Make review practical. Provide example, template, local file selection, clear action, explicit line errors, responsive layout, keyboard navigation and a deterministic report without raw labels, paths or source rows. Cancel preserves the previous preview. Invalid replacement clears it. No migration, state writes or project integration. Keep existing practice and aggregate navigation.

## Verification and rollback

Critique before implementation and inspect again after integration. Test unit equivalence, mismatches, duplicates, unknowns, numerical edge cases, paired arithmetic, missing uncertainty, file boundaries, privacy and narrow layouts on invented controls. Run native offline tests, development evidence pins, source controls, root software checks, clean revision and packaged checks. Push scoped source and verify the exact revision. After Mac checks install a development build only with a byte-checked 0.105.0 backup, preserve the running window and restore on failure. Independent review and scientific release remain separate gates.

## Decisions from the first advisory wave

* Statistics identified a reversal at 2.5 if pooled arm means replace paired ratios. Use the shuffled pairs (1,1), (2,4), (8,24) with mean 2 and sample SD 1 as an arithmetic control. Keep threshold calls at pair level.
* UX identified a fragile fixed tab count and selection reuse on replacement. Use explicit dispatch, focus checks and selectors owned by a single import.
* QA identified late duplicates and stale exports. Stage an entire file, discard all ratios in an invalid experiment and clear the previous preview on read or syntax failure. Preserve on cancellation. Keep worksheet data out of the global evidence packet.

## Integration and checks on Apple Silicon

The second advisory wave identified cancellation of tiny nonzero differences when separately rounded means coincide. Display and report now share the compensated average of cross-experiment ratio differences using integer cross-products. This changes numerical precision only. It adds no independent observations. The near-equal synthetic CSV retains a negative difference around 10⁻¹⁸, reverses on a swap and yields zero for proportional arms. Identical directional multisets prompt a reuse check even under different IDs. The UX review also prompted an expandable list of all affected lines. The duplicate on line 10 excludes lines 2–7 and 10. Keyboard and width controls confirm the group resets on replacement.

Actual development checks before publication used the following commands. The initial Rust build caught an inaccessible worksheet method. Restricting access to the enclosing assay module resolved it. Local logs are retained under the ignored build/lab0106/logs directory.

* `cargo test --locked --offline --manifest-path native/Cargo.toml --jobs 2 --bin oxiranyl assays::` passed 18 tests. Removing the filter passed 237 with 3 ignored hardware and inspector tests. The existing block 0.1.6 dependency still carries a future compiler compatibility warning.
* `python tests/verify_phase1.py` passed 229 software checks with 17 optional skips and matching repeated fixture outputs.
* `python -B -S -m unittest discover -s tests -p test_development_packet.py` passed 5 inventory checks. Separate runs of `python -B -S` on tests/check_assay_arms.py, tests/check_membrane_panels.py and tests/check_coordination.py passed 12, 19 and 12 checks, respectively.
* A strict signature check and recursive byte comparison verified the installed 0.105.0 backup before replacement. Native file sheet cancellation was checked through callback inspection. Automated UI events exercise the worksheet and reader separately. No live panel or private project was opened.

These results apply to the development workspace. Clean revision repeats, hosted checks, package inventories, local installation and rollback verification are separate delivery steps. Automatic independent review remains unavailable. The development build has no release authority.
