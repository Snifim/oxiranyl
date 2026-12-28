# Oxiranyl 0.93.0 · Mac guide for build 58

This development build supports public and synthetic work. See the [scope and critique](roadmap-093-spec.md), [1.0 criteria](roadmap-100.md) and [independent review requirements](validation.md). Keep the original reports, checkpoints and source archives. Reproduce derived views from them. No primary model, physical parameters or docking engine changed.

## Evaluate a series

In **My Projects**, open a project and choose **Compare series**. Choose the primary assay and one countertarget construct. Check the material, scope, units and chemical state. The ledger records the outcome for each observation, including excluded records. The HTML report includes the raw reading, uncertainty type, reported n, state, scope and the reason for withholding a ratio when matched single records identify different states.

A primary IC₅₀ ≤10 nM and counter IC₅₀ of 0.1 µM imply a counter/primary ratio ≥10. Two upper bounds give no such limit. The software rounds limits outward. A bound never supplies a point to the correlation or activity cliff calculation. Summary readings with reported n are still single records. Ranges of comparable readings describe spread without assuming independent samples. The ratio does not propagate measurement uncertainty. An assay concentration ratio cannot establish a binding mechanism.

## Compare rankings using the same poses

**Validation → External panel** accepts a frozen plan, its SHA-256 and a ranked result. The [synthetic plan](../examples/validation/rerank.json), [digest](../examples/validation/rerank.sha256) and [rankings](../examples/validation/rerank-poses.json) exercise arithmetic without running docking. Expect three planned seeds, one missing seed, one case gained under the second ranking and no family interval.

* Freeze the ordered input pool before adding second-method outcomes. The optional `poolSHA256` covers canonical sorted-key, compact JSON of the supplied results, excluding only `alternateScore` and `alternateFailure` on poses. Preserve array order. The raw input digest covers both. Old plans without this field cannot demonstrate a frozen pool. A matching digest cannot verify experiment history.
* Ties retain input order. Missing scores normally invalidate a panel. A plan that predeclares `rescore.onFailure = "fail-seed"` can report unsupported, timeout, calculation or missing-output failures. Any one failure forfeits the alternate seed. Missing seeds stay in both denominators.
* Each recovery requires heavy-atom RMSD ≤2 Å in the reviewed frame, reference contact recall ≥70%, no declared clashes and passing chemistry checks. Two thirds of planned seeds must pass per case. Compare top-ranked recovery, recovery anywhere in the returned poses and alternate top rank. Inspect losses as well as gains.
* At ten or more declared families, a descriptive interval resamples whole families with replacement 2,000 times using seed 43. Each draw computes the difference in recovered case fractions. Family labels and independence still require adjudication. Keep the CP-17 covalent and 9SDR holds. This interface cannot validate topology, experimental correspondence, affinity or added value from MD.

## Review sampling and motion

Open a saved report in **Dynamics → Solvent MD → Sampling**. Compare an observable across runs. For a binary trace, choose a residue and contact type in **Contacts**, then open the sampling view. Each run uses every recorded production point, including the first, even when playback omits frames. The report shows time spacing, seed, sample count, early and late means, change, and switches for contact traces. For an odd length the center contributes to the overall mean only.

The calculation adapts the positive autocorrelation pair idea in the [Stan sampling reference](https://mc-stan.org/docs/2_21/reference-manual/effective-sample-size-section.html) to one stationary trace. It uses centered lag products divided by the full sum of centered squares. Sum successive positive pairs starting at lags 0 and 1 until the first nonpositive pair. Divide the number of samples by the greater of one and twice that sum minus one. This single-trace diagnostic does not implement Stan’s multiple-chain estimator.

The app withholds effective counts for a failed run screen, an incomplete grid, fewer than 32 samples, inconsistent stored means, unresolved variance or correlation tail, fewer than five effective samples or fewer than four binary transitions. These are conservative reporting choices. They do not establish equilibration. A constant trace can still have a meaningful observed occupancy. A large difference between seeds or between halves warrants further investigation.

Contact totals must agree with all four stored class means before absent sparse entries can count as zero. A simultaneous change that preserves the totals may evade this check. The grouped view compares run means, with sample SD when possible, and pairs temperatures by shared seed. **Export report** preserves source fields and adds `samplingReview` with recalculated groups, observable summaries, selected contact and withholding reasons. Use the original batch for restart.

## Audit BBB sources

Open **Validation → Data & evidence → Source audit**. Copy a reference or export the evidence packet. These four documentary checks admitted zero rows. The earlier 114 positive and 18 negative development examples contribute zero new external observations. Keep 0.24 primary.

| Published source | Finding and decision |
|---|---|
| [Standardized CNS panel](https://doi.org/10.1021/acs.jcim.4c02212) | 68 penetration and 42 nonpenetration labels, plus 44 transporter cases. Verify methods, species, source identities, rights and overlap before considering eligibility. |
| [DeepBBB, second campaign](https://www.mdpi.com/1424-8247/19/8/1319) | Of 35 preselected compounds, 5 high and 14 low passive permeability readings, 3 borderline and 13 unquantifiable. Keep the assay separate from brain penetration. |
| [Structural thresholds](https://www.mdpi.com/1999-4923/18/8/967) | 1,058 quantitative B3DB logBB observations. Known compilation and a different endpoint. |
| [Experimental data framework](https://www.mdpi.com/1999-4923/18/6/670) | 7,807 B3DB binary observations. The study reuses an existing source. |

The latter three articles identify CC BY terms. The audit records no clearance for row redistribution. No reserved files or new study records were opened. Do not sum the table. Publications can overlap.

`python -B -m benchmarks.bbb_intake` checks aggregate counts and prints the documentary inventory. Synthetic controls in `tests/test_intake_093.py` exercise linkage, exclusions, disagreements, aliases and clustering with invented opaque identifiers. They cannot validate a chemical key generator or detect omissions from a supplied history. An appointed external custodian must independently establish complete linkage. The [frozen protocol](bbb-026-protocol.md) requires at least 385 effectively independent parents of each class per compatible stratum and a separate paired power calculation. No external label access, training or promotion is implied.

## Reproduce the software checks

Run `python tests/verify_phase1.py` from the root. For the focused controls run `python -B -m unittest tests.test_intake_093 tests.test_product_validation tests.test_recovery_panel tests.test_research tests.test_solvent_controls`. Use the locked native suite on the target Mac. Review diagnostics separately from test counts. Software tests cannot replace independent scientific panels. A release requires a frozen revision, an independent pass and all applicable approvals.
