# Oxiranyl 0.90.0 · Project research

Build 55 is an offline Apple Silicon development candidate. Use public or synthetic inputs only. Keep confidential laboratory data outside this development system. The model and practical limits are unchanged.

## Start a practice project

In **My Projects**, choose **New SAR practice**. Each click creates a separate project with four artificial assay pairs and a fifth chemical state. The numbers are invented. Choose **Switch project** to return to another project. A number like #2 refers to a position in the current registry. Use **Copy state ID** for durable references, including measurement CSVs.

**SAR → Open project SAR** returns to project analysis. The published reference panel stays separate. Choose an observation for Mock A, set Mock B as countertarget and select **Compare series**. Pick a point or a labeled compound below the plot. **Use this state** changes the active registry entry. Until that action the selected series point and the registry state are separate. The practice values of 12 nM and 120 nM give a countertarget-to-primary ratio of 10. This ratio is a check of the software.

## Register and correct observations

1. Register each record under **Compounds**. Add a reviewed alternative form through **State details and lineage**. This is your grouping decision. Check the structures before using any suggested relationship. A shared formula is insufficient.
2. Under **Measurements**, choose **Specific state** or **Whole compound**. For a compound, explicitly select the representative state for descriptors and specify the actual tested material. One measurement stays one observation across its forms. Unspecified older rows retain state scope.
3. Enter the endpoint, qualifier, value, unit, target, method and source. For series analysis also enter material, species, construct, conditions and time. Use the same spelling for matching protocols. Keep qualifiers, counts and uncertainty. Use replicate IDs to distinguish separate runs. CSVs use full state IDs with optional scope values `state` or `compound`.
4. **Preview observation** shows what will be saved. Use **Correct observation** to replace one row on its original state after reviewing old and new values. **Project & history** can recover an earlier version as a new revision. A portable snapshot contains only the current revision.

## What the SAR calculations mean

All context fields including source and scope must match exactly. The comparison accepts positive, exact IC50, EC50, Ki and Kd in M through fM. For example, 100 nM and 0.1 µM both yield pActivity 7. A bound cannot supply a point estimate. Browse **Excluded observations** for incompatible, censored, duplicate or unresolved rows. Replicates remain separate. The program does not pool them. For selectivity, the countertarget and its construct may differ. Multiple countertarget constructs are ambiguous. The same representative state is required.

The scatter plot uses the chosen descriptor and −log10(molar activity). Spearman ρ is descriptive, uses average ranks for ties and requires three usable points and variation on both axes. A coefficient supplies no causal or statistical significance test. The current implementation has no uncertainty propagation. Examine the original rows and their assay variation before interpreting potency differences.

For 2–32 comparable structures up to 80 heavy atoms each, the [RDKit common substructure search](https://www.rdkit.org/docs/source/rdkit.Chem.rdFMCS.html) uses complete rings, matching bond orders and a two-second limit. A blue highlight marks one embedding. Symmetry may permit others. The separate R-group comparison cuts one non-ring single bond per molecule, requires at least two thirds of each heavy-atom graph in the shared core and shows a substitution only for a unique fragment result. [1*] marks the cut. This cannot cover all substitutions or assign a unique atom mapping. Pairs use chirality-aware 2048-bit Morgan fingerprints of radius two. The candidate-cliff screen requires Tanimoto ≥ 0.80 and |Δp| ≥ 1. Review artifacts before interpreting a candidate. The project analysis limit is 250 states.

## Ionization and BBB

**Ionization** is a user-defined sensitivity calculation. Provide the pH, a monoprotic acid or base pKa, a ± span, neutral logP and your source or scenario label. Confirm the assumptions. Graph cLogP on a charged input cannot stand in for neutral partition data. Use the tool only when one site and negligible ionic partition are appropriate assumptions. It has no model of interacting sites, zwitterions, transporters, solvent binding or local environments.

With ideal aqueous equilibrium, neutral fraction is 1/(1 + 10^x), where x is pH − pKa for an acid and pKa − pH for a base. Under the [neutral partition assumption](https://application.wiley-vch.de/books/sample/3527329544_c01.pdf#page=4), logD equals neutral logP plus log10(neutral fraction). When pH equals pKa, half is neutral and logD is lower by about 0.301. The envelope varies pKa alone. It describes sensitivity without assigning probability. The input assumptions stay in this view until changed or cleared. Export the report to retain them.

**BBB forms** compares the latest saved 0.24 forest predictions. Save each form explicitly, then choose **Compare saved forms**. The forest uses the submitted graph. A source-parent match means the parent was in the source data. A fit-parent match indicates overlap with the model fitting records. The parent key ignores stereochemistry and neutralizes charges where possible. Nearest similarity measures fingerprint proximity. None of these alone establishes predictive accuracy.

The score is uncalibrated. The deployed decision rule applies the low-similarity screen before the 0.45 and 0.70 score cutoffs. Likely BBB−, uncertain and likely BBB+ are separate from calculation withheld and no saved prediction. The comparison uses local scores for the selected state and matching or potentially charge-related graphs in its registered compound. Unrelated children, possible tautomers and imported records stay outside the summary. The range describes sensitivity to the input. An uncertain call is a deferral. Opposing calls require two decisive predictions. No form averaging, training or new validation cohort is involved. See the [evaluation protocol](bbb-026-protocol.md).

## Connect a saved study

Choose **Compounds → Docking**, then **Use Workspace record** at ligand selection. The study captures the chosen state. Under **Studies**, keep an active portable v3 archive or attach an archive file. Confirm the project. If multiple records have the same input, use **Attach to selected state**. A new export of a molecule may have different source bytes. Archive matching never uses a name or formula as a substitute.

Open a saved pose, select **Linked batches** and load its corresponding saved custom batch. Return to **My Projects → Studies** with the original state selected and choose **Link open MD batch**. The project checks the pose, archive and preparation before retaining a historical index. Pending, incomplete diagnostics and review flags remain visible. **Reopen source pose** leads back to the archive. Keep the original local batch for trajectory playback and current diagnostic checks. The index cannot restore trajectories or verify physical validity. A Vina score cannot establish affinity.

## Export and restore

**Export research report** creates a self-contained HTML file with project-wide measurements, identifiers, decisions, selected analysis, figures, methods and a provenance section. Check the scope before sharing. **Export snapshot** creates a separate portable project. It includes original structures, archived results and measurement rows. Imported predictions and indexes remain historical. Recalculate or check the original local batch before reuse.

Before the first successful v2 write, the app saves and checks a v1 database copy named `registry-before-v2-….sqlite3` beside the registry in Application Support. An older app can stay open, but it cannot write v2 data. Save any open work before switching versions. For rollback, close both apps, preserve the entire new registry folder separately and restore a copy of the verified earlier database as `registry.sqlite3` in an otherwise empty Projects folder. Restore the saved 0.28.0 app separately. Changes since the backup stay in v2. Opening an older app alone cannot revert the data.
