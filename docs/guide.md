# Oxiranyl guide

**Mac 0.91.0** · [Training data and limitations, logD at pH 7.4, SAR ranges, docking recovery and MD replicate occupancy](data-091.md)

**Mac 0.90.0** · [Project SAR, measurement corrections, pH and BBB forms, archived poses and saved MD evidence](research-090.md)

**Mac 0.23.0** · [Inspect torsions, residue motion, hydrogen geometry, interaction events and displacement vectors](dynamics-0230.md)

**Mac 0.22.0** · [Separate ligand translation, rotation and internal deformation](dynamics-0220.md)

**Mac 0.21.0** · [Inspect residues, compare ligand motion and choose a timestep](dynamics-0210.md)

**Mac 0.20.1** · [Choose a Mac compute device and recover saved results](mac-compute.md)

**Mac 0.19.0** · [Send a custom docking pose to Solvent MD](custom-dynamics.md)

**Mac 0.18.0** · [Compare fragment motion, track hydrogen geometry and inspect equilibration](dynamics-0180.md)

**Mac 0.17.1** · [Arrange the workspace, sort results and compare synchronized traces](desktop-0171.md)

**Mac 0.17.0** · [Run paired explicit-water studies, resume and inspect contacts over time](solvent-md.md)

**Mac 0.16.0** · [Watch imatinib move in ABL, track the same atom pair and compare two short runs](interactive-abl.md)

See the [0.15.0 combined workspace guide](combined-workspace.md) for the new Docking handoff, streamed playback, reviewed systems and updated limits. The 0.11.0 workflow below is historical.

**Mac 0.10.3** · [Read the molecular viewer and pose table](viewer-0103.md) · [Follow a hydrogen bond switch](dynamics.md#follow-a-hydrogen-bond-switch) · [Compare fragments, view flexible modes and play a short synthetic simulation](dynamics.md)

**Mac 0.6.2** · [Illustrated guide to local studies, stereo previews, ChemDraw import, saved pockets, Thermal Cloud, Structure Library and offline files](structure-library.md)

See the [CP-17 PyMOL comparison and covalent status](cp17-comparison.md).

Open **Oxiranyl.cmd** for the [native desktop edition](native.md). In **Docking**, use **Switch study** to choose a study. **CP-17 · Experimental** opens the deposited adduct. Choose **Thr1 close-up** for the active site. In the prediction view, enable **Show comparison** to superimpose the experimental model. **Compute** identifies the renderer and offers synthetic checks.

The detailed browser walkthrough below applies to **Oxiranyl browser.cmd**. Leave that terminal open when using the browser edition. The **Guide** button gives a shorter walkthrough offline.

## Inspect carfilzomib and covalent bonds

1. Choose **Docking → Carfilzomib · Tv20S · 8P0T** from the system menu. Select any pose in the table. The ligand appears in front of the protein cutaway for readability. Drag to rotate, scroll to zoom or choose **Ligand only** to hide the protein.
2. Violet dashes measure distances from carfilzomib to two teal reference positions in the reacted CP-17 structure. **Pose 2** shows a severe overlap. The Vina run omitted catalytic Thr1. A small distance alone cannot establish covalent binding.
3. Switch to **CP-17 adduct** and choose **Thr1 close-up** to see the two solid violet bonds within the deposited X5C component. **Reset view** returns to the pocket. Switching back to **Carfilzomib** preserves the camera and pose selection.
4. **Export results** saves the five poses, atom assignments, distances, experimental site and run metadata. See **Validation** and the [study record](carfilzomib.md) for limitations and the separate inhibition assay.

## Start with CP-17 in Tv20S

1. Open **Docking**. The default **β5 · Prediction** view compares the best-scoring CP-17 search (orange carbons) with the deposited 8P0T component X5C (pink) in the same frame. The default **Ribbons** style draws annotated helices as curls and β-strands as arrows. The ribbon is smoothed for display. Contact distances use the recorded atom coordinates. Switch **Search** to see the other two seed leaders. None met the 2 Å scaffold criterion. The two chemical states differ at the reaction site.
2. Drag to rotate, Shift-drag to pan and scroll to zoom. **Reset** restores the camera. **Full 20S** shows all four rings of the deposited assembly, colored by subunit. **Pocket** returns to the ligand. Use **Expand** for a larger canvas and Escape to close it.
3. Open **Edit molecule** or click the terminal tail atom. Choose **Add C**, **Add O**, **Add F** or **Remove C**. The drawing previews the tail with implicit hydrogen adjustment. Accept the change to load that variant’s saved searches. Each edit starts from CP-17 and replaces the previous edit. This editor is limited to these four prepared changes. It does not submit a new job.
4. Teal shows the parent prediction from the same search seed. **Compare with** switches to the pink bound reference. RMSD always uses 8P0T. The score change compares the current variant with the parent from the same seed. **Restore CP-17** returns to the original result. The score is a search estimate, with no demonstrated relationship to potency in this pilot.
5. Choose **Protein → Surface** for a smooth approximation to the solvent-excluded boundary. This follows the idea behind [PyMOL surface display](https://pymolwiki.org/Displaying_Biochemical_Properties). A 1.4 Å probe rolls around protein heavy atoms. Oxiranyl samples the boundary on a 0.44 Å pocket grid or a 1.22 Å overview grid. Internal cavities may appear. The pocket uses atoms within 22 Å of the reference center. The outer edge of that selection is artificial. Use **Visibility → Surface color** to choose Element, Chain or Neutral. Element colors identify nearby atoms and carry no energy or electrostatic information. Adjust **Pocket cutaway** to move the clipping plane. The pocket cuts away the front of the protein, and the ligand stays visible in the foreground, even when buried. Use **Visibility → Protein opacity** to adjust the context. **Ribbons + sticks** combines the cartoon and nearby residues. **Protein → Pocket sticks** shows residues within 4 Å of the selected pose. Click a row to highlight a residue, then enable **Visibility → Distance**. A line connects the nearest heavy atoms. Proximity alone cannot identify a hydrogen bond. Toggle **Ligand** and **Overlay** independently.
6. The menu over the figure also opens four experimental sites. L / DA and Z / FA are β5, I / CA and W / EA are β2. Labels use mmCIF IDs. L label 1 is author Thr2, adjacent to X5C. The catalytic Thr is incorporated in the bound component. The experimental views carry no predicted score. **Export results** saves the model, search leaders and provenance.

For the prediction in PyMOL, open **Open Tv20S overlay.cmd** in this checkout. The session starts with **Overlay**. Switch to **Pocket** for residue sticks, **Experimental** for X5C alone or **CP17_17001**, **CP17_17002**, **CP17_17003** for each seed over X5C. **Tv20S** shows the overall location. Details are in the [study record](tv-redocking.md).

## Compare the same views in PyMOL

Double-click **Open PyMOL comparison.cmd** in the project folder. Scene buttons are at bottom left. **Overview** shows the Tv20S assembly with all four components. **Beta5** shows L / DA and **Beta2** shows I / CA. CP-17 carbon is orange. Drag the background to rotate the scene. Click its scene button again to return to the stored view. Different camera orientations, atom radii and line styles are expected across programs.

**Imatinib_Rank_1** and **Imatinib_Rank_2** are a separate ABL control. They have the same camera. Thin pink sticks are the crystal reference and thick orange sticks are the Vina pose. These scenes use the first trial from the saved comparison. The session is a snapshot and does not follow future reruns.

## Learn what a docking score misses

Select **Imatinib · ABL · 1IEP**. Select **E8 / 17** and **Rank 1**. Turn **Energy layer** off, then enable **Visibility → Crystal overlay**. Rotate the nearly overlapping poses. Switch to **Rank 2** without moving the camera.

| First trial | Vina score, kcal/mol | Heavy-atom RMSD, Å | Reference contacts recovered |
|---|---:|---:|---:|
| Rank 1 | −13.297 | 0.297 | 21 / 21 |
| Rank 2 | −11.329 | 12.293 | 16 / 21 |

Rank 2 keeps many nearby residues while placing parts of the ligand far from the reference. Inspect the pink overlay and expand **Reference contacts** for missing and additional contacts. All counts use a 4 Å heavy-atom cutoff. Extra contacts do not reduce recall. RMSD compares the pose with the reference in the receptor frame and allows chemically equivalent atom mappings. The program does not refit the ligand onto the reference.

- **Play trials** shows the top pose of each completed search in execution order. **Pause** stops playback. Select a numbered step for a particular trial. **Best so far** selects the lowest top-pose Vina score through the indicated trial. This does not select on reference RMSD. E denotes search effort, followed by the random seed.
- **Run benchmark** requests confirmation before a new fixed public study. During a docking rerun each completed search publishes its poses. Before the first successful report exists, only progress is shown until the structure and maps are ready. Interim frames are excluded from completed exports. The final trial may transition directly to the saved report. Trial duration is unrelated to physical time. No continuous optimizer coordinates are recorded.
- **Full chain** follows the alpha carbons of the 1IEP chain. Choose **All heavy atoms** for more context. **Pocket** restores local sticks. The viewer infers protein connectivity for display.
- **Favorable volume** shows where the rigid receptor favors a selected probe. Cutoff changes which samples are shown and opacity controls visibility. **Gradient slice** moves a YZ plane through the 3D scene. **Affinity field** gives a numerical readout at the nearest grid point. **Bond stretch** isolates a ligand-internal MMFF94 penalty. None measures binding free energy or an enzymatic reaction.

## BBB and files

**BBB** compares three classifiers on a fixed public dataset. In the calibration plot, a point below the diagonal means the predicted positive probability exceeded the observed fraction. Compare sensitivity and specificity at 0.50. Read **Dataset and model methods** before generalizing. The peptide-like subset was too small for a subgroup claim and the labels do not give drug concentrations.

**Workspace** reads supported V2000 MOL/SDF files. Use public or synthetic development inputs only. **Properties** computes descriptors in the separate RDKit environment. The open molecule never becomes the input to the two benchmark studies. Exported files can contain source data and metadata.

See the [evidence and limitations](tv20s-review.md), [frozen protocol](../benchmarks/protocol-v1.md) and [audit prompt](oxiranyl-prompt.md).
## Reaction worksheet

For the **native Mac app**, use the [0.8.4 walkthrough](worksheet-084.md) and [practice files](../examples/worksheet/README.md). Its step worksheets, unknown fields, save format and measured-amount mode differ from the browser edition.

### Browser edition

1. Open **Stoichiometry → Try example**. The preview includes all four participants in an illustrative reaction. Review the structures and select **Add to table**. Existing rows stay in place. Click an image to enlarge it or choose **Save SVG**.
2. To bring in a drawing, export expanded **CDXML** from ChemDraw or one **MDL RXN V2000** reaction. Drop one file on the tab or select **Choose file**. You can also paste a SMILES string, reaction SMILES (`reactants>agents>products`) or the text of a supported file. Image screenshots and binary CDX files cannot supply structures. The importer accepts up to 48 structures and 2 MiB. Use only public or synthetic examples in this development workspace.
3. CDXML roles come from explicit step references. Choose a step for a multi-step drawing. Use a separate worksheet per step when amounts depend on intermediate yields. Drawn arrows alone, text annotations and conditions cannot establish roles or equivalents. Without step metadata, review and assign roles manually. Dots in reaction SMILES split participants. Check that salts have not been separated incorrectly. Reject uncertain forms. The importer requires neutral, connected, expanded structures without isotopes, radical or query atoms. Check stereochemistry against the original.
4. For individual structures use a supported V2000 MOL or SDF, or choose **Properties → Calculate properties → Add to stoichiometry**. That shortcut starts a reactant at one equivalent. Imported structures carry an average molar mass. Manual rows allow an editable mass.
5. The worksheet solves the elemental balance using exact fractions for reactants and products, normalized to the first reactant. It suggests equivalents only for a unique positive solution within its supported range. It excludes agents and leaves unknown ratios blank. A balance does not identify experimental excess, limiting reagent, side reactions or a valid synthesis. Revising roles or adding rows does not rebalance previous suggestions.
6. Set the scale in mmol per equivalent. For **By mass**, the displayed mg equal scale × equivalents × molar mass divided by purity fraction. Purity defaults to 100%. **Neat liquid** additionally requires density in g/mL. **Stock solution** uses actual molarity in mol/L and applies no second purity correction. **Product** uses its ratio to calculate pure theoretical mass. Isolated mg multiplied by purity fraction gives recovered pure mg for percent yield. Check yields above 100%.
7. **Export CSV** retains inputs, units, calculated values and warnings. Imported rows include the parsed SMILES, formula, input digest, RDKit version, group and suggested ratio. A Properties transfer hashes the extracted MOL block. CSV does not embed artwork. Export before reloading or closing the tab.

### Drawing style

The [ACS drawing guidelines](https://researcher-resources.acs.org/publish/author_guidelines?coden=afsthl) and [RDKit ACS 1996 drawing mode](https://rdkit.org/docs/source/rdkit.Chem.Draw.rdMolDraw2D.html) guide monochrome 2D regeneration. SVG export targets a 14.4 pt mean bond, 0.6 pt stroke, 18% multiple-bond offset and 10 pt Arial or Helvetica labels. Ordinary zigzag chains use approximately 120° angles. The preview scales to fit. Mean length does not force every bond in a constrained ring to the same length. Review wedges, hashes, subscript placement and crowded labels before publication. Reorientation and depiction do not alter the source file.

## Laboratory data and validation

In **Properties**, try **Explore benzoic acid**. Select a solvent, temperature and unit. Expand the observation to check the original reference, method and form. Consult the [reference notes](lab-reference.md) for eligibility and unit conventions. The mass conversion in this view uses pure solvent volume.

In **Validation**, expand each result for methods, limits and links. **Save summary** downloads the [same dated assessment](validation-summary.md). It stays fixed when new benchmarks are run. No SAR, selectivity or cytotoxicity model has been validated.
## Custom studies

Choose **New study** from **Docking**, **BBB** or **SAR**. Change the study type using the selector. Use public or synthetic inputs only in this development workspace. Provide one defined organic ligand as a MOL, single-record SDF, SMI file or isomeric SMILES. After calculating Properties, you can also choose the open record. Review stereo and charge before use. Ambiguous stereochemistry, fragments, radicals, isotopes and queries stop the import.

**Docking.** Choose Tv20S (8P0T), human 20S (9RKZ), the ABL control or a PDB/mmCIF atomic coordinate file up to 24 MB. A raw cryo-EM volume requires a separately fitted model. **View protein** shows the deposited model with hetero records excluded from display. Choose Ribbons or Surface, drag to rotate and scroll to zoom. Only one coordinate model with complete standard protein backbones is supported. Resolve alternate positions, insertion codes and zero occupancy first. No assembly expansion is performed. Ribbons depend on annotations.

Running Vina requires a separately reviewed rigid PDBQT up to 12 MB matching the protein frame, chain names, residue identifiers and heavy atoms. This tool does not prepare the receptor or guess a pocket. Enter center X, Y and Z and a cubic side of 8–32 Å. The coordinate check requires matching heavy atoms within 0.02 Å and checks for omitted protein atoms within the box plus a 5 Å margin. It cannot validate protonation, omitted cofactors, missing catalytic atoms or the chemistry of an adduct. Do not use an unreviewed stripped complex. The ligand is rebuilt with ETKDGv3 and MMFF before a single rigid-receptor noncovalent search. Examine poses in the original frame and save the PDBQT. Ligand sticks are drawn in front for visibility. A score cannot establish selectivity or covalent binding.

**BBB.** One ligand is sufficient. The isolated classifier checks the weights against the latest completed public benchmark. Peptide-like inputs are withheld under the existing subgroup rule. Scores are exploratory class outputs, with unknown training overlap and no clinical or brain-concentration interpretation.

**SAR.** Browse the public assay table or switch to Cell viability. Each row links to its source. For custom regression, download the CSV template under New study. Supply one protocol with positive uncensored values and their SD in the same units. Use the source table row as the unique id and an unprefixed publication DOI as source. The license field accepts CC BY 4.0 or CC0. Enter an independent replicate count of at least two. The software checks declared metadata, so verify citations and rights yourself.

| Endpoint | Target field | Other fields | Predicted scale |
| --- | --- | --- | --- |
| IC50 | Species, protein and subunit | Leave counter fields empty | pIC50 |
| SI | Species, protein and subunit | Paired countertarget, unit, IC50 and SD | log10 of countertarget over target |
| CC50 | Host species and cell line | Leave counter fields empty | pCC50 for the stated exposure |

Use M, mM, uM, µM, nM or pM. Use =, < or > in relation. Bounded rows stay out of point fitting. For SI provide only exact countertarget measurements. Specify time_h, protocol and series. Mark each row development or holdout before running. Never use the holdout for repeated model selection. Reusing the same panel recomputes its fixed evaluation and supplies no new independent evidence. See the [protocol and thresholds](sar-protocol.md). The [published observations](../benchmarks/sar-observations.json) are a separate CC BY 4.0 extract from [Miyamoto et al.](https://doi.org/10.1128/aac.00893-25) and [Van Truong et al.](https://doi.org/10.1128/aac.00382-26). Neither paper establishes performance on new compounds here.

**Results.** Export the current study as JSON. Validation retains the latest completed result per study type in memory until reload and lets you save it individually. The fixed validation Markdown is unchanged by user runs. Confirming a job starts it in a separate local process. Leaving the view can discard an in-progress result. Temporary docking files are created in the operating system temporary directory and removed after normal completion.

### Environment

The browser edition uses the Windows Oxiranyl environments. See [Start a local study](structure-library.md#start-a-local-study) for the separate Apple Silicon workflow. The [public setup](../benchmarks/results.md) covers the BBB and Vina resources. The separate tv-prep-313 environment requires [these versions](../environments/tv-prep-win-amd64-py313.txt). The optional [9RKZ archive](https://files.rcsb.org/download/9rkz.cif.gz) belongs in the same public-v1 cache and is checked against the hash in [custom.py](../chemflow/custom.py). No installer, model weights, raw coordinate cache or run directories are bundled. The Windows benchmark and model environments remain separate.
