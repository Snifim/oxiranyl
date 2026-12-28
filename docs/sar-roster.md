# SAR split audit for synthetic metadata

This development control checks whether a proposed split can even be evaluated under the [locked SAR protocol](sar-protocol.md). Base 043ceee204cfff313ec84af2d53449a0badd8802. The statistics adviser identified a gap between the project readiness counts and an independently adjudicated panel.

## Before opening any activities

1. An independent curator freezes the complete roster, a single assay context and stable identifiers for the nonstereo parent, source family, series and nonempty scaffold. Empty scaffold is permissible only for an explicitly identified acyclic structure. Keep assay bounds, missing observations and records withheld by quality review in the audit.
2. For each observation record the study, rights, identity, material and assay adjudication, number of independent replicates, uncertainty evidence and proposed split. A row is a single candidate observation summary. Never count a replicate as a new parent. A repeated parent requires adjudication. Never choose the most favorable row.
3. The [software check](../benchmarks/sar_roster.py) groups the entire roster transitively through parents, series, shared nonempty scaffolds and near-copy fingerprints. Use the declared radius-2 Morgan bit convention with 2048 bits. Compare the integer intersection and union at 0.95 inclusive. Source families must remain on one side of the external split. A linked group spanning several series must be regrouped before analysis. Missing correspondence cannot establish separation.
4. Report eligible counts separately for each partition and explain every exclusion. Compute the development median only on eligible unique observations with documented propagated SD supplied in millionths of a log unit. Withhold unresolved inputs, a median above 0.30, fewer than 60 development structures in six series or fewer than 20 external structures in three additional series.

5. Confirm neutrality, a single component and assigned stereochemistry separately. The fictional fingerprint profile is `morgan-r2-2048-v1`. Equal fingerprints with different claimed parents require review even within a series. Distinct molecules can share a fingerprint.
6. Count eligible development records having a neighbor in another development group with Tanimoto similarity at least 0.40. Fewer than 80% supported means the later grouped check cannot meet its coverage rule. No external observations enter this calculation. External variability remains unassessed.

Only the synthetic interface is implemented. It takes no outcomes or model files. It has no access to a holdout store. The supplied identities, noise estimates, literature families and bit vectors are fictional and cannot establish correspondence to real molecules. Passing these checks cannot establish panel completeness, power, predictive accuracy or custody. Existing project comparisons remain descriptive. No automatic handoff to a fitter is permitted.

Run `python -B -S -m unittest discover -s tests -p test_sar_roster.py -v`. Include a censored bridge, publication aliases, repeat parents, empty scaffolds, exact and near threshold pairs, malformed fields, missing evidence and reordered rows.
