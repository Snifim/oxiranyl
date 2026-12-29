# Oxiranyl 0.110.0 · Research overview and evidence checks

Apple Silicon development build 75. Use public or invented records. The app works offline. Keep the source experiments, structures and exports separately. A saved report cannot establish that a result is scientifically valid.

## Start with one chemical state

Open **My Projects → Compounds**, select the record, then choose **Research overview**. The command palette also finds Research overview. Check the revision, formula, parent and chemical warnings. Counts include saved revisions. Several saves of the same result can represent one experiment.

* **Measurements** separates observations attached to the selected state from observations about a compound. A compound observation may have a recorded descriptor proxy. Its activity cannot be assigned to an alternate salt, protomer or stereoisomer.
* **Studies** opens the selected state’s archive and evidence tools. Check the source pose and preparation link before interpreting a trajectory. An incomplete diagnostic remains unresolved. Repeated seeds from one complex are not independent validation systems.
* **Set up docking** opens the selected record in Workspace and goes to the study flow. Choose the receptor, then use the Workspace record on the Ligand step. This action does not run a search.
* Back and Forward restore project and nested evidence pages with the current selection. They do not undo edits, reopen files or launch calculations.

### Compare analogues

Choose B, select a measurement context and press **Compare A and B**. With no measurement context, read descriptor differences only. All differences are B minus A. In the invented practice project, choose Parent and 4-Methyl with Mock A. The IC50 values are 120 and 40 nM. The corresponding difference in pIC50 is log10(120/40) = +0.4771. Reversing A and B changes the sign. This threefold difference has no estimated experimental uncertainty in the practice data.

Read the observation ledger before interpreting the change. Both points need a unique eligible primary observation in the same context and scope. Duplicate graphs elsewhere in the project can disqualify a reading even when that duplicate has a censored value. A limit, mismatched protocol or ambiguous replicate cannot supply an exact potency difference. A single-cut change or activity-cliff flag is a descriptive screen. It cannot identify a binding mechanism.

## Choose a docking box without typing coordinates

In **Docking → New study**, review the source model and receptor chains first. On the search region step, use **Suggest pockets**. It uses deposited component coordinates, including possible additives. It cannot find a novel cavity in an unliganded structure. If the list is empty, search the annotated chains and residues or select a residue in the viewer.

1. Check the component name, copy, retained chains and the nearest protein heavy atom to the component center. Check biological assembly and catalytic assignment against the structure record. A β5 name match alone cannot identify the correct copy.
2. Candidates need at least six heavy atoms, usable center and extent, recorded full occupancy, no alternate sites and a fit within the 32 Å maximum side. X5C is excluded. The largest 32 eligible components are examined. Sites with at least one nearby residue are ordered by the number of source protein residues with a heavy atom within 8 Å of the center. This favors local crowding and is not a binding score.
3. **Use … Å box** centers a cube with 6 Å padding around the component’s maximum axial extent. Inspect the edges and the proposed ligand’s size. The Cα count inside the cube answers a different question from the 8 Å neighborhood. The source component supplies the anchor only. Verify the prepared receptor, including exclusions, and confirm the new plan before running.

## Follow an edited atom

Open a compatible saved custom pose with its original ligand. In the atom edit preview, choose a substitution and scrub the recorded minimization frames. Frame 0 uses the substituted atom at the parent pose coordinates. The inspector shows displacement from that frame, distance to the same initial protein atom, the currently nearest protein atom, and counts of residues gained or lost within 4 Å of the edited atom. A nearest-neighbor switch can occur without a jump in the original-pair distance. If chain roles are unavailable, the readout flags the source-only context.

**Save edit record** includes a per-frame distance trace in Å. The ligand alone relaxes under MMFF94. Receptor coordinates stay fixed. The frames carry no physical duration, receptor response or binding-energy estimate. To test a new complex, review the variant as a new ligand, repeat preparation, review the resulting pose and verify a complete, separate parameterization before MD. The parent pose, parameters and conclusions cannot be inherited. CP-17 remains on hold.

## Interpret BBB model errors

In **BBB → Model errors**, choose fingerprints, descriptor features or the historical 0.92 raw scores as reference. Switch between known negatives and positives. Rows are reference calls and columns are calls made by an equal-weight average of two probe scores. A deferral is an unanswered case. Count a correction only when the new call is correct. These are historical development comparisons. The app’s primary 0.24 predictor was outside this experiment.

| Fixed development set | Fingerprints | Equal-weight average |
|---|---:|---:|
| Negative examples called positive | 5/18 | 3/18 |
| Correct positive calls | 72/114 | 53/114 |
| Decisions | 98/132 | 73/132 |
| Deferred | 34 | 59 |
| Brier score, lower is better | 0.1535 | 0.1660 |

Of the five original false positives, two persisted and three were deferred. One previously deferred negative became a false positive. None was corrected. With 108 groups and 10,000 paired resamples, the 95% interval for change in false-positive calls per eligible negative was −35 to +10 percentage points. For correct calls per eligible positive it was −24.6 to −8.9 points. The intervals condition on fixed predictions. They omit retraining uncertainty and do not demonstrate independent generalization. The candidate failed the [prespecified criteria](bbb-0110-plan.md). No predictor was replaced or installed. See the [aggregate tables](../benchmarks/paired-0110.json).

## Recheck a directional worksheet

In **BBB → Assay worksheet**, load the [invented template](../examples/assays/directional.csv) or a compatible CSV. Use [the worksheet guide](evidence-0106.md) for units and exclusions. Choose experiments A and B, export the worksheet, then retain the original CSV and unmodified JSON. On Mac, reopen the CSV, select the same experiments in the same order and use **Check report**.

The version 2 export binds the exact UTF-8 bytes to the results using SHA-256 and a byte count. A byte-order mark, newline conversion or changed protocol label changes the source even if the normalized numeric results agree. A matching CSV with different results or selection is reported separately. Older reports lack the binding and remain unverified. The exporter record must be present but is not authenticated. The check cannot verify laboratory identity, protocol truth, independent replication or transport in vivo. Hashing is available on macOS in this build. Source labels are omitted from the export, but the measurements and digest still require appropriate handling.
