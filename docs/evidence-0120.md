# Comparing a chemical series in Oxiranyl 0.120.0

## What did the searches find, and what did they rank first?

**My Projects → Research overview → Inspect this state** opens the selected state in **Series study** and reads its saved evidence. With two states, select B, optionally choose a measurement and use **Compare A and B**. To plan a comparison, choose **Plan a study with A and B**. This copies the state order and measurement into a fresh draft. The selected result never authorizes a search.

* **Compare selected states** reads saved studies, observations, trajectory reports and the latest saved BBB decision for each exact form. **Swap A and B** reverses the contrast. Activity is B minus A on the p scale. Positive means higher pActivity for B. Inspect endpoint, material, units, target, construct, assay, source and exclusions before comparing. The project-wide measurement ledger still applies when filtering to a subset. Compound-level assays cannot distinguish two states of the same compound.
* **Review next** shows specific gaps. An absent assay, rejected link, uncertain prediction and measured negative are different findings. A saved 0.24 BBB category is exploratory. Source-parent presence, fitting overlap and nearest-neighbor similarity answer different questions. The displayed policy threshold is the saved model's support rule. Fit overlap compromises an independent test. Similarity does not establish performance on a new series. No model was changed.
* **Agreement across starting conformations** compares different starts *within* one registered state. Expand the starts to see each paired search seed. Read the rank-one distance first. Then check the closest distance among all pairs of returned ranks, which can improve simply by returning more poses. Open either member of either pair. Confirm state, study, starting seed, run and rank before replacing unsaved docking work. Cancel preserves the active setup.
* **Linked dynamics** groups saved snapshots by their verified batch and source pose. Each temperature and seed contributes at most once to a given alert across revisions. Older summaries, missing diagnostics, pending work, differing snapshots and review flags remain visible. Open the source pose and investigate the affected runs. These reports cannot demonstrate equilibration, convergence or kinetic stability.
* **Save report…** writes a self-contained HTML file. Open locally and print from a browser if desired. **Save JSON…** contains the structured evidence without duplicating the HTML. Keep a copy with the original project and studies. These reports include user-supplied identifiers and structures in text form. Store them with the same care as the project.

## Planning a follow-up

1. In **Series study**, select exact states and one or more verified portable study templates. Check receptor, model assumptions, exclusions, chains and inherited search box. A component-derived site uses prior information. A template does not transfer its experimental ligand as a reference for a new state.
2. Keep consecutive embedding seeds for the previous workflow. For ring-bearing compounds choose **Survey ring conformations** to evaluate seeds 1700–1715 once per state per preparation pass. Review the default, the lowest MMFF94 energy among the other converged starts, then the start maximizing minimum fitted ring separation from those two. Ties favor the lower seed. The selection is blind to the receptor, docking score and reference. ΔE is relative to this state's converged pool. It is neither a binding energy nor comparable across compounds. Ring RMSD uses all ring atoms in fixed order after translation and proper rotation. Different seeds need not give distinct geometries.
3. **Review preparation** checks up to 12 combinations and 36 planned searches. Acyclic structures and failed surveys stay blocked under this policy. Unsupported ring-opening pseudoatoms also block a study. Use a separate consecutive-seed plan only if the chemistry supports it. Check the plan and save it with your methods. Individual blocked slots do not run.
4. After deliberate confirmation, the worker rebuilds the plan. It checks the saved output against each reviewed slot before attaching it. Identical inputs across selected states schedule at most once. Coverage stays with the state that owns the archive. Individual complete results survive a cancellation. Re-review to see saved or still-pending work.
5. **Compare campaign states** includes all their saved studies. The receipt and search ledger identify the specific campaign. Separate completed studies, partial searches, failures, duplicates and unsupported chemistry. Use the JSON for full provenance.

## Reading the evidence

Pose agreement uses direct heavy-atom RMSD in the fixed receptor frame with the minimum over complete stereochemistry-preserving graph symmetries. There is no ligand fit. The prepared index map and independent SMILES-to-serial map must agree with the source. Receptor, coordinate model, ligand graph, engine, platform, software settings, box and ordered seed schedule must match. A repeated input is excluded from pairs. We retain every attempted search, including seeds with no coordinates. More than 24 archives for one state withholds that state's geometry comparison. A 12 million mapped-distance budget per state withholds oversized pairs without approximation.

**Within 2 Å** is a geometric convention. Rank-one and closest counts use all planned seed pairs as the denominator. Paired coverage requires returned coordinates on both sides. When both archives have the same verified reference mapping, read each exact pair's two distances to it. Independent best distances can come from entirely different ranks. Ties in pair distance use rank order. If the reference is absent, different or unverified, there is no joint recovery claim. A supplied reference is only as useful as its identity, frame and independence.

### Stored JQ1 challenge

We replayed all six [0.113.0 studies](evidence-0113.md) offline. The +1 and neutral graphs stayed separate. Each row below uses three matched search seeds. Each graph reuses each of its three starts in two comparisons. The rows are dependent. They do not constitute a new validation cohort.

| State | Starting seeds | Leaders agree | Any ranks agree | Closest pair agrees and both recover | Closest pair agrees and both miss |
|---|---|---:|---:|---:|---:|
| +1 | 1700 / 1705 | 0 | 0 | 0 | 0 |
| +1 | 1700 / 1709 | 0 | 0 | 0 | 0 |
| +1 | 1705 / 1709 | 0 | 3 | 3 | 0 |
| Neutral | 1700 / 1701 | 0 | 0 | 0 | 0 |
| Neutral | 1700 / 1714 | 3 | 3 | 0 | 3 |
| Neutral | 1701 / 1714 | 0 | 0 | 0 | 0 |

The neutral 1700 and 1714 leaders consistently agree and consistently miss the reference. The +1 1705 and 1709 comparison recovers the reference with lower-ranked alternatives. Neither observation selects a solution protonation state, validates a scoring function or estimates affinity. These are retrospective comparisons at a known site using the same modeled receptor.

## Checks and open limits

The [opt-in checks](../tests/check_lab_0120.py) run in an isolated packaged interpreter. The default cases use invented assay, geometry and trajectory records. The public option requires the six existing local archives. The docking option uses the synthetic peptide, a synthetic ring and an acyclic control. An initial seven-membered test ring produced extra Meeko closure sites. It remains a required rejection. The supported six-membered control yields three reviewed searches. Swapping a valid output into the wrong slot must fail before any project revision changes. Two different source records that prepare identical inputs are tested in both orders before and after a completed run.

No new public docking, dynamics, private projects, learning or model evaluation are part of this comparison. The checks cover software behavior and saved evidence. The same 0.24 model and research restrictions apply. A prospective receptor panel, independent reference assessment, external BBB evidence and independent review remain outstanding. No project migration is required. Keep a backup of the earlier app and project before changing versions.
