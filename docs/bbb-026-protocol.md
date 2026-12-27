# External BBB evaluation protocol · 0.26.0 · revision 1

**Status** · Frozen design for a future assessment. No dataset access, training, external evaluation or promotion is authorized by this document. The named custodian and cohort manifest are still outstanding.

## Question and eligibility

Can the frozen candidate reduce false positive historical BBB classifications relative to the primary rule while retaining useful sensitivity and coverage? The unit is one unambiguous small molecule parent from a previously unseen study and chemical family. Require a documented binary brain penetration label with the study's definition, species, assay and decision rule. Report each compatible experimental definition and species separately. Exclude pooled labels of unknown origin from confirmatory estimates. Keep tracer kinetics, passive permeability, transporter substrate status, total logBB and rat unbound exposure separate.

Reject mixtures, unresolved stereochemistry, conflicting identities or binary labels, radicals, isotopically labeled inputs and structures with at least two backbone proxy matches before freezing eligibility. Keep every original row with its disposition. Collapse agreeing duplicate identities once and retain their source links. Freeze a deterministic representative for each eligible parent before scoring. Report exclusions by reason and the denominator before and after eligibility. Once frozen, retain scoring failures in the denominator as deferred.

## Custody and contamination

An independent custodian outside development, appointed in writing before access, must hold the external labels, map study identifiers to primary sources and sign the roster, data rights, extraction hashes, parameters and comparison manifest before a single locked evaluation. The analyst receives only eligible IDs and structures until predictions are frozen. The custodian joins the labels and verifies the digests. Keep all secondary matches and unresolved metadata in the audit trail.

Build connected components across inputs using any shared parent, stereochemical family, tautomer family, scaffold or original study. Audit against both models' training, selection, calibration, prior comparisons and inspected examples, including records reused by different compilations. Exclude the entire component on overlap. Unknown study identity or unavailable prior membership prevents a claim of independence. Record contamination discovered after lock and invalidate that assessment. Any replacement requires a new protocol version and untouched cohort.

The [pinned inventory](../benchmarks/bbb-sources.json) remains unchanged. Reserve B3DB additions, PETBD, S-data and the name-only microdialysis source. The recorded S-data count of 131 negatives disagrees with 132 in the paper. Require row-level reconciliation from authoritative source versions before inclusion. Never insert a presumed missing label. Confirm Martins reuse rights before distribution and retain the Daood noncommercial restriction, attribution and NCATS model-only limit.

## Frozen comparators and decisions

| Model | SHA-256 of bundled model | Negative at or below | Positive at or above | Minimum similarity |
|---|---|---|---|---|
| Primary raw score | `459471e03d007af59f6d005457f46987a3dfedaa3d1d1ee1b4e4682a806964ea` | 0.45 | 0.70 | Exact value in the [0.24 rule](../benchmarks/mac-bbb-024.json) |
| Candidate sigmoid score | `f304f8f6c687c2f2364a3c5b533d254f106060310bbc2434dc6e426e9813ab0b` | 0.35 | 0.70 | Exact value in the [0.25 rule](../benchmarks/mac-bbb-025.json) |

Use the models' own fingerprints and similarity banks. Give a feature failure precedence over a low similarity deferral and then an intermediate score. Compare also with an always-negative classifier and a constant development-prevalence predictor frozen from development only. No external threshold selection. For any subsequent model, separate nested grouped selection, disjoint calibration, outer development assessment and final untouched external evaluation. The current 0.25 candidate reused out-of-fold scores for selection and calibration. Retain that limitation.

## Precision and analysis

Require at least 385 effectively independent negative parents per primary stratum after exclusions. The worst-case planning calculation for a 95% proportion interval with five percentage points of half-width is ceil(1.96² × 0.25 / 0.05²). Apply the same minimum to positives for sensitivity. Inflate recruitment for anticipated exclusions and clustering before locking. Require adequate independent components, report their sizes and withhold confirmatory claims if the planned precision is missed. This calculation alone cannot establish power for a paired difference.

The primary contrast is candidate minus primary false positives divided by **all eligible negatives**. For each true class report the complete 3 × 3 table of negative, positive and deferred decisions with both margins. Refuse missing, duplicate or mismatched IDs, truth, groups, reasons or totals. Report all-eligible true negative rate and recall, precision, coverage by class, called-only specificity and sensitivity, and abstention reasons. Report paired ROC AUC and Brier loss on the common scored subset only. Use prespecified tenths for calibration including 1 in the final bin. Flag bins below 30 as sparse.

Resample intact independent components in pairs 10,000 times with seed 260. Report percentile 95% intervals, counts of undefined draws and null for undefined metrics. Withhold an interval if fewer than 95% of draws are defined. Require the primary contrast's upper confidence limit below zero and retain the [0.25 targets](bbb-025-plan.md) of precision ≥85%, false positive rate ≤20%, sensitivity ≥80% and coverage ≥75% before proposing a change. Report every outcome and failed gate. Independent review and researcher approval remain necessary.
