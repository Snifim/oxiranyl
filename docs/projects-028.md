# My Projects · 0.28.0 for Apple Silicon

Use public or synthetic examples. The registry and portable files contain unencrypted structures, assay details and any included study inputs. A checksum detects changes but cannot prove authorship or protect confidentiality.

## Start with a molecule

1. Open **My Projects** in the sidebar. Enter a name and choose **Create project**.
2. Choose **Add structures…** for a UTF-8 MOL, SDF or molecule CDXML file up to 8 MiB and 250 records. Alternatively type one isomeric SMILES, such as `CCO`, and choose **Add SMILES**. The app stores the SMILES and a checked V3000 copy. A .smi file also accepts a single structure without a title.
3. If a molecule is already open, choose **Add Workspace record**. Check the filename and one-based record number next to it. Apply or discard pending edits first.
4. Select the state and expand **State details and lineage**. Add the lab ID, series, tags or notes, then **Save details**. The registry keeps the original bytes, an ordered graph digest and the source record. Two records in a file can have the same canonical SMILES. They stay distinct. Reimporting exactly the same record under the same parent selects the existing entry.
5. For another form of the same compound, first load the alternate record in Workspace. In My Projects select the parent, then **State details and lineage → Register Workspace as child state**. This relationship is your assertion. Use **Add Workspace record** for a different compound. Results never migrate to an edited state.

The search includes names, tags, lab IDs, series, formulas, SMILES and state or compound identifiers. **Compare** shows RDKit properties and B minus A for two states. Missing values appear as a dash. Registry CSV contains the zero-based source record used internally.

## Keep calculations separate from measurements

**Workspace**, **Properties**, **BBB** and **Docking** stage the active record. Inspect the drawing and confirm before replacing the Workspace selection. **Save 3D conformer** records the checked ETKDGv3 result. Reopen it with **View in 3D**. A generated conformer is a candidate geometry. It has no receptor or docking evidence.

**Predict & save BBB** uses the existing primary forest, similarity rule and uncertainty band. A withheld result has no score. An uncertain result has insufficient support for a directional call. A class score does not measure concentration or transport. The full report includes the original model identifiers, overlap and supporting panel where available. A failed calculation leaves previous results in place. Resolve flagged chemistry before computing a project result.

**Measurements** displays observations for the selected state. Enter the endpoint, qualifier, value, unit, target, assay and original source. Expand conditions for species, construct, exposure time, replicate and uncertainty. Choose **Preview observation**, check the molecule and units, then **Save reviewed rows**. Use a separate replicate identifier for each independent observation. No automatic conversion, grouping, ranking or SAR model is applied.

For bulk import use **Project CSV / template…**. This exports all current observations or a blank template. Retain the header, remove existing observations before appending new rows and use **Copy state ID** to fill the state column. Choose **Preview CSV…**, review every row and save. One invalid row blocks the entire import. Maximum 500 rows and 2 MB per preview. The optional oxiranyl_csv marker preserves spreadsheet escaping on reimport. Leave it empty for new raw values.

## Return to a pose

**Docking** stages the selected structure in Workspace and opens Custom study. After choosing a receptor use **Ligand → Use Workspace record**. Review the structure and settings yourself. The project does not start a search. Save a portable v3 archive with exact inputs if you want to reopen the study later.

In **My Projects → Studies**, choose **Add docking archive…** for a saved archive or **Keep active docking study** for a portable study already open. The app verifies and registers its own source ligand. This can create a distinct state if its original format or parent differs. Select the run and pose to reopen the verified study. Use **Linked batches** to find matching solvent work. Scores alone cannot establish binding affinity.

In **Solvent MD → Evidence**, choose **Find starting pose in My Projects…** for a completed custom batch. The current project has priority. Otherwise one active project must match the exact archive. For duplicates select a project first. If missing, add the original portable archive once. Check the confirmation before replacing the docking setup. Pose, run, rank, seed, chemical state and mapping must pass the existing evidence checks. An incomplete diagnostic remains incomplete. Trajectories and checkpoints stay in their original local store.

## Recovery and transfer

- **Project & history** lets you rename, duplicate or archive the project. Restore an archived one before editing. Duplicate keeps the current records under a fresh project ID. Earlier revisions stay with the original.
- Each successful write creates a revision. Recovering one of the 100 most recent entries appends a revision. **Refresh** reloads saved changes after another window writes. Save edits before navigating or refreshing. Text fields in progress are drafts.
- **Export snapshot…** packages the current manifest and referenced bytes up to 76 MB. **Import snapshot…** verifies the schema, checksums, chemical identity and result links, then creates a separate project. It never overwrites an existing one. The reader requires compatible descriptors and model policy. Imported predictions and conformers remain marked as external records. Recompute locally before using them in the live viewer. Large projects can export individual sources, studies, reports and tables instead.
- The Mac store lives in `~/Library/Application Support/Oxiranyl/Projects/registry.sqlite3`. Revisions share immutable content by SHA-256. Export a snapshot before moving Macs. Keep separate backups of the original solvent data. Restoring the app bundle alone does not restore project data.

## Verification scope

The routine suite exercises versioned storage, rollback, stale edits and assay handling. The native suite clicks controls at two widths. The opt-in Mac command below uses the packaged Python and an existing synthetic fixture from the earlier custom handoff checks. It creates temporary stores. No search or simulation is required. Run only with approval for synthetic chemistry and existing BBB reporting.

```sh
/Applications/Oxiranyl.app/Contents/Resources/library/python/bin/python3.12 -I -B tests/check_projects.py build/v019/final/tests/fixture.json
```

These are software checks. Identity assertions, assay comparability, external prediction performance and scientific conclusions require separate evidence and researcher review.
