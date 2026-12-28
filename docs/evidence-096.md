# Oxiranyl 0.96.0 · trace a series comparison

Build 61 is a development candidate. Use public or invented data only. The [previous guide](evidence-095.md) covers receptor selection and evidence tracking. The [roadmap](roadmap-100.md) lists outstanding scientific and release decisions.

## My Projects

Open **My Projects → SAR**, select a reference measurement and choose **Compare series**. Match the original target, construct, endpoint, species, material, assay conditions, time and source. Look at the observation number before comparing records with the same name. Numbers describe the current report. Use the full state and observation IDs to trace a saved result.

**Review observations** accounts for every measurement once. Choose **Primary**, **Paired** or **Excluded** to see its role in the point comparison. **Flagged** can include observations from any of those groups. Filter by ID, name, target or construct. **Inspect measurement** shows the original value and context without switching the active state or discarding edits.

For example, an exact primary reading of 10 nM and a counter reading greater than 100 nM give a ratio greater than 10. Only the primary can appear on the point plot. The bound remains in the ratio review. Two lower bounds alone cannot establish a ratio direction. Incompatible states and chemistry warnings withhold the attempted pair. Count ratios once per pair, separately from the observation counts.

**Assay readiness** distinguishes the matching context before exclusions from the graph count for plotted points. A graph is a connectivity identifier. Several measurements of the same graph cannot establish independence. Ranges show reported records. A summary and a constituent reading can overlap. Reported sample sizes are never added together.

**Shared core and pair changes** shows whether each cutoff was reached before display rounding. Tenfold compares exact concentrations expressed in common units. A change just under tenfold can round to 1.000 in pActivity. Similarity of at least 0.80 is required as well. Review assay variability, mapping ambiguity and material identity before interpreting a candidate cliff. The HTML report retains the identifiers, decisions and original data.

## Legacy retrospective panel

The separate browser workflow checks all records, including bounds, before accepting a split. It checks shared sources, series, scaffolds, parent identities and fingerprint overlap. Freeze record IDs before comparison. Five-neighbor ties use ID order. A change of IDs can change a tied selection. Keep the original file and its digest.

Coverage includes every scheduled point and every series. Error refers to predictions actually issued. No error estimate is shown for a series with zero calls. Fewer than three calls suppress overall error. Grouped intervals resample all scheduled series 500 times. A draw with no calls contributes to coverage and has no defined prediction error. The report counts the draws contributing to the error estimate.

This single-file interface reads both partitions. It cannot demonstrate blinding, separate countertarget qualifiers, source-family independence, rights clearance or experimental replication. See the [blind roster design](sar-roster.md) and [frozen criteria](sar-protocol.md). No new independent panel has been evaluated. BBB 0.24 remains primary. Scientific promotion and release are pending.
