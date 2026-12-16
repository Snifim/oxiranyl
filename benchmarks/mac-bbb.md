# Oxiranyl 0.6.0 · Offline BBB classifier on Apple Silicon

The Mac predictor is the random forest specified in the [frozen pilot plan](protocol-v1.md). It estimates a binary blood–brain barrier class. The score is the mean positive fraction at the reached leaves across 300 trees. The fixed positive threshold is 0.50. The score is uncalibrated. There is no estimate of unbound exposure, active transport, clinical efficacy or safety.

## Findings on 16 December 2026

The [complete Mac evaluation](mac-bbb.json) records class counts, calibration bins, source hashes and conditional intervals. Among 747 reference negatives, 574 were classified positive. This limits the usefulness of a positive call. The classifier missed 24 of the 677 reference positives.

| Public reference cohort | Count | Positive | ROC AUC (95% interval) | Average precision | Brier loss | TN / FP / FN / TP |
|---|---:|---:|---:|---:|---:|---|
| Full comparison | 1,424 | 677 | 0.7295 (0.6977–0.7610) | 0.6747 | 0.2661 | 173 / 574 / 24 / 653 |
| Excluding the peptide proxy | 1,356 | 667 | 0.7134 (0.6811–0.7453) | 0.6754 | 0.2701 | 135 / 554 / 21 / 646 |

The second row excludes 68 molecules meeting the project's peptide proxy, including only ten positives. The app withholds a score for structures meeting that criterion. It also rejects unresolved stereochemistry, incompatible valence, unsupported mixtures and other ambiguous inputs. The two rows describe the public benchmark filtering rules. The app's additional single-input checks can reject more cases. Neither row establishes an applicability domain for an individual molecule. The separate historical benchmark view retains its original models and run dates.

## Method and provenance

The [Martins training table](https://dataverse.harvard.edu/api/access/datafile/4259566) supplied 2,039 rows. After conflicts and duplicate parents were excluded, 1,928 remained. The evaluation uses a [pinned B3DB classification table](https://github.com/theochem/B3DB/blob/75dab1cc607bb7a03f3de5c576cffd223e767844/B3DB/B3DB_classification.tsv) with 7,807 source rows. See the [B3DB paper](https://doi.org/10.1038/s41597-021-01069-5) for the heterogeneous label sources. Byte hashes were checked against the project manifest before use. Shared parents and scaffolds were excluded using the existing reference code. The full comparison contains 1,135 scaffolds. Intervals are percentile estimates from 500 scaffold-cluster bootstrap replicates with seed 43.

The forest uses 2,048-bit Morgan fingerprints of radius 2, seed 17 and no tuning on B3DB. The fingerprint ignores stereochemistry. Matching neutralized parent hashes are used for overlap warnings only. A parent match includes any row from the source training table, including those removed during filtering. An absent warning does not prove novelty. No structure is sent to an external service by Predict BBB.

## Reproduction

After approval for model work, use the isolated environment with Python 3.12.16, RDKit 2026.09.3, NumPy 2.5.5, SciPy 1.18.1 and scikit-learn 1.10.0. The builder reads the two verified files locally. From the repository root run `python -m benchmarks.build_local_bbb PUBLIC_DIR NEW_OUTPUT_DIR`. The script checks the fixed counts, removes shared scaffolds, fits the baseline and compares the serialized model to scikit-learn for every evaluation fingerprint. All 1,424 scores matched with zero maximum absolute difference and no threshold changes. The [Mac adapter](../chemflow/local_bbb.py) verifies the model digest and RDKit version before scoring. The compressed model contains numerical trees and source-parent hashes. Training libraries are unnecessary at prediction time.

This is an exploratory software and benchmark result. Independent Glass review and scientific promotion remain pending.
