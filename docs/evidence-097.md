# Oxiranyl 0.97.0 · checking a solvent batch

This development candidate includes the [SAR observation review](evidence-096.md). Use public or synthetic material only. No new simulation is needed to inspect a stored batch.

## Read the summary

Open **Dynamics → Solvent MD → Local studies** and select the saved batch. Under **Summary**, expand **Between replicates and paired differences**. The table lists the requested temperatures, including a temperature with no completed runs. Each row distinguishes planned, observed and diagnostic-clear runs. Review the listed seed IDs before interpreting a comparison.

The run values are descriptive. Recorded means can include runs flagged for review. The spread uses the sample standard deviation of run means. A single run has no sample standard deviation. Temperature differences subtract the first planned temperature at matching seed labels. A missing or flagged run withholds the aggregate difference. Equal labels cannot establish independence, matched initial states, convergence or a temperature effect.

**Review sampling by run** uses the complete saved grid. A displayed mean can describe a constant trace even when its effective sample count cannot be estimated. The range requires all planned runs at that temperature to pass the relevant checks and at least two seed means. An inconsistent saved RMSD mean blocks the recomputed group comparison. The raw traces stay available for review.

## Inspect a missing reading

**Late NPT** requires the scheduled readings at 60%, 70%, 80%, 90% and 100% of the fixed-pressure preparation stage, rounded up to integration steps. Five earlier readings cannot replace them. A missing late window leaves production observations visible. Neither interpolation nor production data can restore the absent diagnostics. If the window checks fail, the Summary hides the late averages.

In **Contacts**, distinguish an explicit zero timeline from a sparse record. If a residue appears in another completed run but is absent in this one, a zero can be inferred only after checking the contact inventory, masks, geometry indices and class totals. This cannot detect compensating changes that preserve all those checks. An unknown residue or pending run is never counted as zero. The comparison view calls out repeated selection of the same trajectory.

## Resume and export

New batches store a digest of the study key, creation time, original build, protocol and solute identity in each frame record. The local reader checks the sample ordinal and scheduled time. Before restarting it verifies the expected saved prefix against checkpoint progress. These checks detect accidental mixing and corruption. They cannot authenticate a third-party report. Batches started before 0.97 keep their older record format when resumed. Their original frame ownership cannot be reconstructed. If the check fails, preserve the original database and investigate a copy.

The JSON report replaces stale group values with the checked summary. Inspect **samplingReview** for per-observable rows. **pairedSeeds** reports shared labels and **usedForContrast** lists the labels that contributed to a displayed difference. An empty list means no aggregate contrast was reported. Retain the original study and parameters alongside the export. An index alone is insufficient to reconstruct the calculation.

See the [sampling method](evidence-093.md), [remaining evidence requirements](roadmap-100.md) and [scientific validation plan](scientific-validation.md). No validated accuracy, affinity, kinetics or model promotion follows from these software checks.

## Recover an earlier project

In **My Projects → Project & history**, **Recover** checks the selected version against its recorded number, time, change and project ID. It checks the current revision against the project index and verifies historical source bytes before appending a new revision. If verification fails, the failed operation leaves the registry unchanged. Keep the entire original registry and check a separate backup. **Import snapshot** creates a separate project from a verified portable file. The app backup does not contain project data.

An incomplete index can prevent automatic archive lookup. If you know which healthy project contains the study, select that project first. A matching archive there takes precedence. The catalog warning covers malformed or missing entries. Full checks occur when a project is read. These checks cannot recover a missing record or detect consistent changes to all copies.
