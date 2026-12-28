# Oxiranyl 0.103.0 · Brain exposure and molecular learning

Build 71 · Apple Silicon · Development evidence · 28 December 2026

## Using the app

Open **BBB**. Choose **ChEMBL exposure** or **ZINC-22 learning** without loading a molecule. Both are in **Validation → Data & evidence**. Find them with **⌘K** and the terms **Kpuu** or **ZINC22**. These panels read fixed, local aggregate results. The primary BBB model remains 0.24.

**Export all evidence** preserves the selected measures, protocol, model comparison, public source digests, methods, exclusions, intervals and application revision. The earlier adjustable positive cutoff applies only to **BBB development**. Neither the export nor the panels provide a new score for the current molecule.

## What was measured?

A total brain-to-plasma ratio uses total drug concentrations in the two compartments. An unbound ratio uses their free concentrations. They answer different questions. A single time point may precede distribution equilibrium. Binding adjustments, tissue preparation, route and sampling time matter. The ratios alone cannot identify a transporter or predict human exposure.

Under **Matched rat observations**, change the protocol and compare medians for the same reported materials. Each column uses the same complete pairs. The separate all-numeric counts include observations without a partner.

| Sprague-Dawley rats | Total numeric / rows | Unbound numeric / rows | Complete pairs | Median total | Median unbound | Unbound lower | Pairs passing structure screen |
|---|---:|---:|---:|---:|---:|---:|---:|
| Four-hour constant IV infusion | 42/43 | 41/42 | 41 | 0.510 | 0.150 | 29/41 | 25 |
| 15 minutes after 0.2 mg/kg IV | 9/9 | 4/9 | 4 | 1.250 | 0.225 | 4/4 | 4 |

- [Infusion study](https://pubmed.ncbi.nlm.nih.gov/19764786/) · CHEMBL1795238, assays CHEMBL1798465 and CHEMBL1798466. All values and the infusion protocol come from ChEMBL. The abstract supports the overall design. Its CSF comparison concerns a different endpoint. One material had explicit missing measurements and one lacked the unbound row. Individual numeric values still require primary table review.
- [Short time point, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11647725/pdf/#page=5) · CHEMBL6074702, assays CHEMBL6077548 and CHEMBL6077549. Source compound keys match the numerical table including the four binding-adjusted unbound ratios. Five undetermined cells lack numeric values. Unbound results may be selectively missing. Keep them out of paired medians and preserve their missingness.

These are two separate descriptions of reported materials. No pooling, binary BBB labels, log transformation, human extrapolation or imputation was applied.

## How much data is available?

The [ChEMBL API](https://www.ebi.ac.uk/chembl/api/data/) snapshot contains every returned activity for two exact standard types in release 37. The 4,685 distinct activity IDs span 2,144 assays, 1,032 documents, 3,218 molecule IDs and 3,201 reported parents. The earlier catalog of 2,759 assay descriptions used different queries. Its overlap with this inventory is unresolved. Do not add the counts.

| Measure across all protocols | Rows | After assay screen | Also pass structure screen | Rat / mouse rows | Molecule IDs | Documents |
|---|---:|---:|---:|---:|---:|---:|
| BPR | 3,491 | 2,735 | 2,212 | 1,218 / 994 | 1,611 | 620 |
| K(p,uu,brain) | 1,194 | 956 | 784 | 504 / 280 | 640 | 184 |

Use **Why records were set aside** for the first reason at each stage. The code retains source relations and units, descriptions, measurement properties, identities and duplicate flags. The screen examines wording and numeric fields. It cannot establish that every database description represents the intended experiment. There were 10 discordant within-assay groups and one matching repeat group. Repeated values do not count as independent replication. Structure screening preserves the reported chemical state. Parent matching ignores stereochemistry and may neutralize charge. The screened endpoints share respectively 5 and 41 parent keys with previous BBB development records. The 191 ChEMBL molecules lacking usable grouping keys limit overlap checks.

**How records were grouped** shows a separate post hoc review inventory. Grouping begins before exclusions. Require matching document, source, compound record, molecule, species and strain. There were 1,422 rows without usable context. The remaining rows formed 2,358 groups. Of 142 with both endpoints, 13 had ambiguous multiplicity, 11 lacked a numeric result, 16 needed assay review, and 26 needed identity review. The remaining 76 groups span 22 documents, 74 molecule IDs and 73 parent keys. One parent occurs in multiple documents. The 76 include 29 from the featured assays and 47 elsewhere. Check the original dose, route, time, matrix, binding methods and chemical form before pairing. No group is admitted to training by this process.

Data and adaptations from [ChEMBL 37, EMBL-EBI](https://www.ebi.ac.uk/chembl/) are attributed under [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). Adaptations consist of screening, linkage and summaries. The code and model development sources have separate terms.

## What did pretraining learn?

[ZINC-22](https://doi.org/10.1021/acs.jcim.2c01253) supplied molecular structures without BBB outcomes. One public CartBlanche22 random request for 10,000 structures returned 7,626. Server sampling has no client seed. Tranche and availability biases are possible. No top-up or raw redistribution. See the [UCSF ZINC terms](https://wiki.docking.org/index.php?title=UCSF_ZINC_License).

The first applicable exclusions were unresolved stereochemistry (1,072), incomplete tautomer search (1), links to BBB development (3), links to ChEMBL (218) and duplicate parents (32). Grouping joined usable parent, tautomer, scaffold and skeleton keys before exclusions. No component connected distinct historical development groups. The 5,050 training parents span 4,366 groups. The 1,250 withheld parents span 1,082 groups. The withheld molecules test reconstruction only.

Each network compressed 512 chiral Morgan bits into 16 features. On five fixed masks, all three initializations lowered masked binary cross-entropy from 0.25992 to 0.23515–0.23542. We froze these features, then fitted identical logistic classifiers using the same historical development partitions. No ChEMBL measurements entered training or calibration.

### Does that help with BBB classification?

Select **Learned** against **Full fingerprints**. Each method sees the same 114 positive and 18 negative development parents in 108 chemical groups. Seven low-similarity cases are deferred before applying thresholds. Among eligible cases, scores at or below 0.35 call negative and scores at or above 0.70 call positive. In between, defer.

| Method | True positives / 114 | False positives / 18 | Deferred / 132 | ROC AUC | Brier |
|---|---:|---:|---:|---:|---:|
| Full fingerprints | 72 | 5 | 34 | 0.736 | 0.154 |
| Untrained encoders | 37 | 2 | 74 | 0.698 | 0.203 |
| PCA | 42 | 2 | 60 | 0.722 | 0.211 |
| Descriptors | 40 | 4 | 64 | 0.693 | 0.219 |
| Historical 0.92 raw | 102 | 9 | 21 | 0.674 | 0.101 |
| Learned encoders | 38 | 4 | 67 | 0.647 | 0.207 |
| Calibrated learned encoders | 106 | 16 | 10 | 0.605 | 0.116 |

**Follow the individual outcomes.** Four of the five fingerprint false positives became deferrals, one stayed positive and three new false positives appeared. Zero became correct negatives. Among the 72 previous true positives, 28 stayed positive, 37 became deferrals and seven became negative. Precision among the 42 positive calls was 90.5%, while recall across all positives was only 33.3%.

**Paired differences and uncertainty** compares the encoder minus the selected reference in percentage points. Against full fingerprints the false-positive rate changed by −5.6 points with a 95% interval from −36.4 to +25.0. Recall changed by −29.8 points with an interval from −41.8 to −17.9. The 10,000 paired group resamples condition on the fitted predictions and omit retraining variability. The cohort was previously inspected. These intervals cannot establish independent performance.

**Initialization and exclusions** shows variability before calibration. Decisions changed across seeds for 96/132 compounds including deferrals. Calibration produced no negative calls, and one fold could not reach the negative threshold. No method met all screening criteria. The comparison leaves 0.24 primary and ships no trained weights. The 0.24 model was outside this comparison.

## Reproduction and limits

The [internal plan](bbb-0103-plan.md) fixes the sample and analysis. Use the [source manifest](../benchmarks/exposure-sources-0103.json) plus the two compound record checks in [curation](../benchmarks/exposure_103.py). The latter used compound_record.json by document_chembl_id for each featured paper. The raw snapshots remain local. Exact replay needs the original bytes, including the server-selected ZINC sample. A fresh sample or changed API response requires a separately versioned analysis. The tool intentionally stops on changed digests.

With authorized local inputs and existing scientific dependencies, use these module arguments from the repository root. Each output directory or file must be unused.

```text
python -B -m benchmarks.exposure_103 RAW_DIR AUDIT_JSON CURATED_DIR
python -B -S benchmarks/exposure_review.py CURATED_DIR/assays-local.json REVIEW_DIR
python -B -m benchmarks.representation_103 CURATED_DIR AUDIT_JSON RESULT_JSON
python -B -S tests/exposure_packet.py
```

The last check requires only committed aggregates and the Python standard library. It checks denominators, direction of paired transitions, historical split evidence and source digests. It cannot verify raw experiments or authorize a model. See the [build record](roadmap-0103-spec.md) for tools, test history and remaining limits.
