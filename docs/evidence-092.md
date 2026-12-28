# Oxiranyl 0.92.0 · development evidence and Mac guide

Build 57. For public and synthetic work. The [roadmap](roadmap-100.md) identifies the independent checks still needed. The six new BBB rules all failed the development screen. This build does not promote a model, permit confidential use or authorize release.

## Review a prediction

In **BBB**, choose **Review BBB development evidence…** in the inspector, or go directly to **Validation → Data & evidence**. Choosing a method or threshold changes the comparison on that page only. The primary 0.24 score remains an uncalibrated historical class score. A positive call does not quantify human brain exposure. The 0.91 academic model still cannot make a negative call. Training overlap limits how much a match can tell you about generalization.

* **BBB development** shows who received a call. Read both class coverages, then count the false positives among all eligible negatives. A deferred negative is distinct from a correctly classified negative. Open **Calibration and uncertainty** for score quality and limited intervals.
* **Study limits** lists the evidence available for each tool. **Earlier models** retains the previous comparisons. Different samples and endpoints preclude ranking them from these tables.
* **logD controls** compares error with a constant prediction on the same supported records. Predicted logD at pH 7.4 and a one-site ionization scenario answer distinct questions. Neither corrects a BBB score.
* **Export all evidence…** saves the selection, aggregate results, previous comparisons, plan and roadmap as JSON. The packet excludes project data, structures, model weights and individual predictions.

## Disposition of the public evidence

See the [sources and use limits](data-091.md), [locked experiment](bbb-092-plan.md), [audit code](../benchmarks/bbb_audit_092.py) and [results](../benchmarks/mac-bbb-092.json). Data were already available locally. No new external cohort was opened. The previously viewed B3DB comparison was used to exclude linked groups and reconcile historical evidence. It was excluded from fitting, calibration and assessment.

The audit assembled 15,029 usable observations. Original study links were absent on 7,234. There were also 3,921 unsupported or unresolved Atlas rows and 104 parent identities with unresolved tautomer enumeration. Unknown study links limit any inference of independence.

Of 3,292 parents shared by Atlas and earlier sources, 190 had contradictory labels. In 141, a source disagreed internally. In 49, individually unanimous sources disagreed with each other. Separately, 49 of the 190 were represented in the earlier development pool. No affected parent survived the new quarantine. These counts do not resolve which measurement was correct. Source adjudication requires evidence of form, assay, species, threshold, time and original study.

| Disposition in priority order | Earlier development rows |
|---|---:|
| Contradictory chemical family | 69 |
| Linked to the 1,424-record historical comparison | 2,534 |
| Repeated parent | 3 |
| Retained | 132 |
| Total | 2,738 |

Grouping before filtering preserves connections through excluded records. The links include parents, canonical tautomer families, scaffolds, skeletons and individual reported study references. A broad connected component can remove many legitimate cases. Relaxing the rule after viewing results could bias the comparison. The surviving sample comprised 117 Atlas and 15 Martins parents in 108 groups, with 114 positive and 18 negative labels.

## What happened in development

[Training and analysis](../benchmarks/bbb_nested_092.py) used five outer folds, separate calibration groups and four inner folds per fit. Inner selection compared linear, forest and extra-trees models. Each fold learned a similarity floor without its outer cases. Each parent contributed once to assessment. The negative cutoff was 0.35. The higher positive cutoff was a planned sensitivity check.

| Procedure | Positive cutoff | True positives | False positives | True negatives | False negatives | Deferred |
|---|---:|---:|---:|---:|---:|---:|
| Raw | 0.70 | 102 | 9 | 0 | 0 | 21 |
| Sigmoid | 0.70 | 108 | 17 | 0 | 0 | 7 |
| Logit calibration | 0.70 | 99 | 11 | 1 | 1 | 20 |
| Raw | 0.85 | 85 | 7 | 0 | 0 | 40 |
| Sigmoid | 0.85 | 100 | 11 | 0 | 0 | 21 |
| Logit calibration | 0.85 | 85 | 7 | 1 | 1 | 38 |

Even the lowest observed false-positive rate was 7/18 (38.9%). The prespecified ceiling was 20%. At 0.85 the raw rule called seven negatives positive and deferred the other eleven. Logit calibration correctly identified one negative and deferred ten. Both have 85/92 positive precision in this highly imbalanced sample. Precision alone would hide the failure. The sigmoid never reached the negative cutoff in any fold. No 0.92 predictor was exported. The 10,000 paired group resamples describe fixed predictions and omit refitting variability.

The [logD analysis](../benchmarks/logd-092.json) reused the previous grouped held-out split. Of 652 cases, 548 in 322 groups reached similarity 0.35. Mean absolute error on those same 548 cases was 0.695 log units versus 0.916 using the training median. The paired difference was −0.222 with a conditional group bootstrap 95% interval of −0.276 to −0.171. This retrospective result concerns one source and one endpoint.

## Checks for individual studies

* **My Projects** reconstructs the chemical form, parent overlap, fit membership and nearest similarity for saved primary predictions. A contradictory latest report is withheld from form comparisons. A snapshot with inconsistent support is rejected. Imported scores remain historical. These consistency checks do not authenticate a saved score or perform a fresh inference.
* **SAR** retains ambiguous historical labels. Affected groups and target ratios are withheld while independent analyses stay available. Correct the source in a new revision. Review repeated structures on both sides, censored values and mixed replicates before interpreting a ratio.
* **Docking** checks the restored ranks, atom mapping, coordinates and connectivity. Recovery counts must agree with the ranked distances at the 2 Å cutoff. The 1IEP pilot has additional criteria. Recovery of an experimental pose cannot establish affinity. CP-17 and 9SDR holds remain.
* **Solvent MD** checks the planned schedule, complete sample grid, production mean and drift, and the last five distinct pressure-stage readings in a full report. Missing legacy readings remain incomplete. A project index alone cannot reconstruct the underlying trajectory. Preserve the database, preparation, archive and full report. The early and late contact percentages use equal halves including the initial sample and omit an odd middle sample. Late minus early is a difference in percentage points. Neither repeated contacts nor a clean warning screen establishes equilibration, kinetics or binding.

## Verification record

Native advisory reviewers worked read-only in waves. The [original critique](roadmap-100.md) preceded fitting. Follow-up statistics, structure, engineering, QA and interface findings led to split reconciliation, strict rank and mapping controls, consistency checks across run displays, historical label and overlap controls, matched denominators and accessible table descriptions. These are development findings. Independent review remains outstanding.

Commands executed on Apple Silicon from the repository root with the existing isolated launcher and pinned local inputs follow. The launcher selects packaged Python in isolated mode and makes the project and existing local wheels importable. It is local build infrastructure. Row ledgers and binaries stay outside Git. Use fresh output paths for a repeat under authorization.

```sh
bash build/v091/dev benchmarks/bbb_audit_092.py build/v025/public build/v091/public build/v091/fit4/local-only.json build/v092/audit3.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 bash build/v091/dev benchmarks/bbb_nested_092.py build/v092/audit3.json build/v092/fit1
bash build/v091/dev benchmarks/logd_support_092.py build/v091/public/Lipophilicity.csv build/v091/logd1
bash build/v091/dev tests/check_nested_092.py build/v092/audit3.json build/v092/fit1/predictions.json
bash build/v091/dev tests/check_bbb_panel.py
bash build/v091/dev tests/check_solvent_metrics.py
bash build/v091/dev build/v091/mdchecks.py
python tests/verify_phase1.py
bash build/v026/native.sh
PYTHONDONTWRITEBYTECODE=1 bash build/v092/check.sh /Applications/Oxiranyl.app --source
```

A separate full repeat matched the audit ledger, predictions, nested results and logD report byte for byte. The local ledger check reconciled fold membership and all six decision tables. Python 3.12 used RDKit 2026.09.3, NumPy 2.5.5 and scikit-learn 1.10.0 for modeling. The isolated Rust build used locked offline release tests. Both optional Metal controls passed on Apple M5. The development code checks used synthetic controls and saved examples only. No new docking or MD ran.

The initial audit confused raw duplicates with distinct parents and was corrected before fitting. The final grouping splits pipe-delimited study references. An initial optional subprocess could not locate RDKit. Supplying the packaged module path to that process resolved it. Keep the failed logs. The pinned logistic parameter and the transitive Rust crate block 0.1.6 have future compatibility warnings. The local verification record under build/v092 retains the exact frozen revision, checksums, package checks and gate status separately so that recording them does not modify the tested source.

## Remaining release conditions

Follow the [scientific plan](scientific-validation.md) and [independent workflow](workflow.md). The [existing BBB protocol](bbb-026-protocol.md) concerns earlier models. It requires at least 385 effectively independent cases of each class in each primary stratum and separate evidence of paired power. Any future candidate requires a new locked comparison with verified outcome definitions, data rights and an independently held cohort. Keep the primary decision unchanged. Release and scientific promotion require independent checks and the corresponding approvals. The local Mac build is a development installation only. Keep the verified 0.91.0 backup for recovery and preserve existing work before switching versions.
