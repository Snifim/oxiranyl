# Prompt for an offline SAR assessment in Oxiranyl

Implement a **SAR** view beside Docking for retrospective assessment of published small-molecule measurements. Start with an evidence table that remains useful even if no defensible model is possible. Reuse the offline application, identity checks, export conventions and Validation view. Follow the [Apple Human Interface Guidelines](https://developer.apple.com/design/human-interface-guidelines/), with system typography, white panels, restrained blue controls and keyboard access.

## Scope and evidence

Read AGENTS.md, README, the validation gates, the current source and the saved validation summary first. Follow existing approval and independent review rules. Use only public, licensed data and synthetic test fixtures. Keep runtime offline. Do not submit structures to providers. Keep the docking target restricted to Tv20S. Do not run new docking or biological experiments.

1. Inventory comparable published measurements before choosing a model. Record a stable source link, license, retrieval date, dataset version, row or table ID, file hash, structure and stereochemistry, species, subunit, cell line, assay readout, incubation time, units, inequality, replicates and uncertainty. Report missing metadata, exclusions and duplicate conflicts. Never turn an unmeasured endpoint into an inactive label.
2. Separate biochemical inhibition from whole-cell activity and host-cell safety. Keep IC50, Ki, time-dependent inhibition and kinact/KI distinct. Store original values. Use pIC50 only for positive uncensored IC50 values converted to molar units. Preserve bounds with their direction reversed on the negative log scale. Keep mismatched protocols separate.
3. Report proteasome selectivity only for compounds with matched target and countertarget measurements from comparable assays. Name both endpoints and show the denominator. For matched IC50 measurements, use log10(countertarget IC50 / Tv20S IC50) after unit reconciliation. Report an interval or bound when appropriate. Skip comparisons without adequate pairing. Assess published host-cell CC50 as a safety liability by cell line and exposure time. Do not optimize cytotoxicity or generate new structures. Never infer potency, selectivity, safety or BBB penetration from docking scores.

## Model and stop rules

Before fitting, lock a written protocol covering minimum independent series and samples, acceptable label quality, an applicability domain, primary metric, decision threshold, uncertainty limits and a final holdout. Justify those choices against assay repeatability. If evidence, approvals or groups are insufficient, finish the evidence table and show the precise reason predictions are unavailable.

Group chemical series, duplicates, salts and related stereoisomers to avoid leakage. Check scaffold, nearest-neighbor and source overlap. Reserve an independent publication or later time period where feasible. Within the development split, use grouped cross-validation and fit every preprocessing stage only on training folds. Compare a training-median baseline with a simple fingerprint or descriptor model. Use label permutation as a negative control. Keep model selection and calibration away from the final holdout.

For continuous endpoints report sample and group counts, MAE, RMSE, Spearman correlation, group-bootstrap intervals, interval coverage and the abstention rate. Evaluate the holdout once. Include failures and per-series errors. For out-of-domain structures or failed controls, withhold predictions. Describe unresolved training overlap as a limitation. Never state external validation when independence is unknown.

## Deliverables

Show measured values, eligible exploratory predictions and missing evidence separately. Provide per-row citations and a reproducible export of input hashes, environment, split identifiers, seeds, predictions, baselines, metrics and failure reasons. Compare against verified published workflows only where endpoints and splits permit comparison. Document the differences otherwise. Update Validation and its downloadable summary together. Test units, censoring, ratio direction, invalid identities, data leakage, negative controls, abstention and deterministic exports. Run repository software checks and record evidence for independent review without dispatching reviewers. End with a short summary of actual execution, gaps, and any further approvals needed.
