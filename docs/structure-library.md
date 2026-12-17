# Oxiranyl 0.9.3 · Mac user guide

The [pocket tools guide](pocket-tools.md) covers the development candidate. For 0.9.2 see the [earlier controls](viewer-092.md).

See [build 30 viewer controls, site selection and motion model limits](viewer-092.md).

Open **Applications → Oxiranyl**. Choose **Docking** to explore saved poses or **Structure Library** to find and save public models, density maps and published files. Both work independently of PyMOL and Codex.

Use public or synthetic examples in this edition. The library stores its files locally. Searching sends your query to the selected public providers. Loading a thumbnail or preview requests that public resource. No local structure bytes, notes or tags are sent to those providers.

## See the pocket in 3D

For the atom view, choose **Docking → Switch study → Imatinib → Wireframe**. Thin bonds trace nearby residues and the ligand has green carbons. Use **Layers** to set a 3–10 Å radius (8 Å initially), change bond width or include available water and ion sites. Select a comparison row to see that residue in amber, then choose **Layers → Selected residue only** to isolate it. Choose **Ligand only** to hide the pocket.

![The wireframe and its controls on Mac](figures/mac-091-wire.png)

### Surface, ribbons and clipping

1. Open **Docking** and choose **Imatinib** under **Switch study**. Select **Both → Layers**. In the right inspector, try **Translucent surface · 35%**. Adjust ribbon opacity independently. Enable **Pocket wires** and use **Wire settings → Sticks**. Surface, ribbon and wire carbon colors have separate controls. Switching between **Surface**, **Ribbons** and **Both** keeps both values for this session, including zero. **Done** closes the controls and leaves your view in place.
2. Choose **Cutaway → Cut behind ligand** to expose the selected pose. With the pointer over the model, scroll with two fingers to move the cut. Rotate to change its orientation. Gray fill marks the front plane through the displayed protein envelope. Turn off **Fill cut face** to see the open shell.
3. For a thin section, choose **Slice**. Scroll to change width. Hold **Shift** and scroll to move the entire slice. **Fit slice to ligand** brackets the selected atom centers with 0.5 Å of extra space on each side. The inspector shows their depth range and the back and front limits in Å. Positive depth is toward you. **Center** moves the section to the current view origin.
4. Pinch or **Option-scroll** to zoom in any mode. **Whole** removes the cut and returns scrolling to zoom. **Reset view** keeps opacity. **Restore opaque view** explicitly sets both opacities to 1.00 and clears the section.

Only the protein is sectioned. The ligand stays whole and can still be hidden by opaque protein. The cut face illustrates the same smoothed envelope used for the surface. Its shading has no energy or experimental density scale.

![Slice controls in the right inspector with the protein cut face shaded gray](figures/mac-071-slice.jpg)

## Compare poses and contacts

**Try the saved imatinib example first.** You can compare the two poses without running another search.

1. Choose **Docking → Switch study → Imatinib**, then choose run 1 and pose 1. Start with no pinned overlays.
2. Click **Compare contacts** above the viewer. A is the pose you pinned. Use the right inspector’s **›** arrow to advance B to pose 2. Both remain in their original protein frame.
3. Choose **Shifted → A ASP 381 · Polar pair**. Rose bonds identify A and cyan bonds identify B. Atom spheres retain element colors. The two poses approach different atoms on the same residue. Each distance in the list is the nearest qualifying pair in that pose. Select a row and use its arrows to inspect other pairs or choose **Draw all pairs** when available. Click it again to clear it.
4. Choose **H geometry** and select ASP 381 again. Read the donor direction, hydrogen source, hydrogen-to-acceptor distance and angle. White spheres mark H positions. The two positions in this example are modeled. **Meets limits** is a geometric screen. A missing hydrogen leaves the direction unassessed.
5. **Changes** includes **Shifted**, **Gained** and **Lost**. **Protein** also includes **Conserved** and **Unassessed**. **Short pairs** flags distances below 2 Å. **Water / ion** keeps deposited sites separate from the protein totals. Some sites may have been excluded during docking.
6. Choose **Interaction filters** for specific candidates and **By residue** to group the visible pairs. **Show lines** toggles guides. See the [geometry rules and caveats](pocket-tools.md#screen-definitions).
7. **Export contacts…** saves all rows, coordinates, atom numbers and geometry rules, regardless of filter. **Done** removes an automatic pin and restores manual overlays. With several visible pins, use the inspector to choose A. You can compare different ligands in the same pocket. A different custom model, prepared receptor or box prevents overlay. Contact identity stays unassessed when no reliable atom correspondence exists.

![ASP 381 in the saved imatinib example with the two donor directions](figures/mac-092-contacts.png)

See the [classification rules, worked example and limits](contacts-091.md).

### Labels and manual overlays

1. Turn on **Pocket labels → Contact types**. Dashes connect the nearest visible heavy-atom pairs within 4 Å and the selected radius. Polar and carbon labels are distance cues. They cannot establish a hydrogen bond, its direction, or a binding energy. Labels and measuring markers are screen annotations. Hide them for an unobstructed depth check.
2. Choose **Overlays → Pin current ligand** and then change poses. For different saved ligands, pin a CP-17 pose and switch to carfilzomib in the same 8P0T pocket. Use the colored checkboxes or **Remove** for each layer. Up to four pins stay available during the session. Pinned poses retain their original coordinates. For custom studies the model, prepared receptor and box must match. Measurements refer to the current ligand.

![Combined surface and ribbons with a cutaway and nearest-pair descriptions](figures/mac-070-contacts.jpg)

## Keep and recheck a study

1. In **New study → Box**, select **Include exact inputs in study** if you need to reopen the preparation. This optional setting includes entire input files, even unselected records, and both prepared PDBQT files. Save only public or synthetic examples. Local recovery and study files are unencrypted.
2. Choose **Check inputs and review → Source vs prepared**. Inspect omitted atoms and excluded components, charge, stereochemistry, model, site, seed schedule and any reference. The search starts from regenerated 3D coordinates. Repeating Vina does not vary the initial ligand embedding. Confirm the displayed searches only after checking these decisions.
3. In **Results**, use **Save study…** for the complete record. The manifest is a summary. A portable record lets you save the exact prepared receptor and ligand independently.
4. **Regroup saved poses** recalculates pose families from saved ranks. Change the cutoff, choose **Regroup**, then **Save report…** or **Restore original**. The study, manifest and Validation page keep the original analysis. The reference comparison remains fixed at 2 Å. The family cutoff affects clustering only.
5. To revisit a portable plan, first save your work. Choose **Study record → Verify inputs and reopen review**. The worker checks the archived bytes, prepares again and compares the search identity. No search starts automatically. Review and approve separately. Legacy and results-only studies need the original inputs to stage a new search.

## Read the validation dashboard

Open **Validation → Public pilots**. Choose a study, select a run, hover over an atom bar and choose **Open 3D comparison**. RMSD measures displacement in the original protein frame. The **Best** column uses the closest saved pose, including lower ranks when available. Precision measures the share of predicted contacts that match the reference. Recall measures the share of reference contacts recovered. **Save audit JSON** exports both studies and input digests.

![Saved imatinib results with each seed and the selected leader’s atom errors](figures/mac-070-dashboard.jpg)

In **External panel**, choose **Try synthetic panel**. One run passes, one has a match only at rank two, and one is missing. That case should fail. The example checks the software only. For a reviewed public panel choose **Open plan**, **Open ranked results**, paste the plan SHA-256 recorded before unblinding, then choose **Evaluate panel**. Save the report before opening another plan. The file examples are in the repository under `examples/validation`.

![Synthetic panel with a lower-rank match and a missing run](figures/mac-070-panel.jpg)

## Preview a local ligand edit

1. To practice without a search, open **03-ligand.mol** from the synthetic tutorial in **Molecular Workspace**, then **Docking → New study → Open saved study** and select **04-saved-study.json**.
2. In **Results → Preview an atom change**, use **Pick in ligand view** and click the oxygen, or select pose atom 2. Choose N and **Preview in pocket**. The app checks the original file digest, atom mapping, connectivity and stereochemistry before displaying the edit.
3. Scrub the frame slider, pause or replay. The protein is visible as context while the isolated ligand relaxes. Changes in displayed contacts describe those frames only. The calculation has no protein forces, physical clock or new docking score.
4. **Save variant MOL** exports a separate structure. **Return to saved pose** restores the untouched result. When the original inputs are available, **Review variant as new ligand** takes you back to ligand review with the protein and box retained. Save the parent first. The variant carries no inherited pose score or experimental reference. A new predicted binding pose needs its own reviewed study. The built-in CP-17 terminal edits still show archived searches.

## Choose a theme

On Mac, press **⌘,** or choose **Oxiranyl → Settings… → Appearance** from the menu bar. **Light** uses charcoal controls on white. **Dark** uses a charcoal workspace, graphite selections and soft white text. **System** follows the Mac appearance by default. In the Structure Library window, press **⌘,** to find appearance and storage settings. In a browser, click **Settings…**. The desktop app and Structure Library share this choice. Switch back to the other window to refresh it. The main window uses flat charcoal side panels in Dark and a subtle gradient in Light. Molecules and density maps keep a flat background, and the pose score scale keeps its scientific colors.

## Adjust the workspace

Choose **Switch study** beside the title or, in a narrow window, below it. The heading distinguishes the deposited structure from a search result. Empty text fields show grey examples. When you type, your entry appears in the regular text color. Numeric zeroes are actual values.

![The CP-17 title appears once. The subtitle warns that all three parent searches failed pose recovery.](figures/mac-docking-title.jpg)

In a narrow window, move the pointer to the **left edge** just below the toolbar. Pause briefly to reveal navigation. Move away to dismiss it or click **Pin** to keep it open. The **right edge** works the same way on pages with a hidden inspector. Dragging the molecule past an edge does not trigger a panel. Drag the pinned inspector’s inner edge to resize it. A faint line appears when you reach the edge. You can grab it from either side.

When a panel has more content, move the pointer into it and scroll with two fingers. The rounded scrollbar widens when you point to it. Drag it to move farther, then move the pointer out of the panel to hide it.

![The sidebar temporarily covers the left edge of a narrow window without resizing the model](figures/mac-083-peek.jpg)

| Mac shortcut | Action |
| --- | --- |
| ⌘1 / ⌘2 | Pin or hide the sidebar / inspector |
| ⌘K | Find a page or command. Use arrows and Return to select it. |
| ⌘J | Open Saved Studies and recovery copies |
| ⇧⌘P | Present the docking model. Press Esc to return. |
| ⇧⌘E | Save the current 3D docking view as a PNG |
| ⌘, | Choose appearance, edge reveal and Reduce Motion |

The **View** menu includes the panel, command search, presentation, export and Saved Studies shortcuts. Click the information icon for gesture hints, renderer and version. Zoom controls below **Guide** adjust text size. Wide tables scroll horizontally. Hover over a row to see its values with units.

In **Layers → Lighting and shadows**, turn the light or adjust ambient occlusion on the surface. Stronger shadows darken recesses. These are visual cues only. For a larger PNG, enter presentation first. The PNG uses the actual viewer pixels and a 300 pixels-per-inch print hint. It preserves visible model annotations. Save the study JSON separately for reproducibility.

Choose **Stoichiometry → Try practice worksheet** to open the built-in example. **Undo** restores your previous worksheet. To load an existing worksheet, drop one JSON file directly onto Stoichiometry or choose **Open worksheet…** (⌘O). To import a reaction instead, choose **Open reaction…** for expanded CDXML or RXN, or paste Reaction SMILES and select **Read reaction**. Inspect the preview and choose **Append reviewed step**.

Use **Plan** to choose a reference and enter its mmol, then **Fill blank equivalents** to copy reviewed input ratios. Select the desired product, confirm identities and check each material. **Reconcile** uses measured amounts with explicit units. For a positive isolated mass, enter **Isolated mg** and **Assay %** on the desired product row. Leave an unknown assay blank. The app will ask for it before showing a yield. **Save worksheet…** retains all steps and history. **Export CSV** gives a report. See the [worked example](../examples/worksheet/README.md) and [calculation details](worksheet-084.md).

![Stoichiometry showing a reference and a different limiting reactant](figures/mac-084-worksheet.jpg)

## Resume a local copy

1. Open **Saved Studies** with **⌘J**. With **Autosave** on, the app checks for changes about every three seconds while idle. Choose **Save copy** to keep a separate checkpoint before editing. Use **Save study…** to keep permanent results.
2. Select a recent copy, then **Resume**. This replaces the current view, Workspace record and worksheet. Return to **Docking** to see the selected pose. Docking and Molecular Workspace have independent cameras. A reopened study uses the existing archive reader.
3. A draft that had reached review returns to the box step. Review it again. Recovery never resumes a running search or restores confirmation. Work since the last successful save can be lost.
4. To stop retaining copies, switch off **Autosave** and choose **Clear copies… → Delete recovery copies**. This leaves exported files alone.

The six most recent recovery copies are local JSON under `~/Library/Application Support/Oxiranyl/Recovery`. They can include input text, coordinates, worksheet rows and saved results. They are unencrypted. Use only public or synthetic examples. Retain original files separately. Generated conformers, uncommitted atom previews, undo history, reference overlays, temporary ligand pins, generated worksheet drawings and unfinished worker output are outside recovery.

## Open a ChemDraw file

1. In **Molecular Workspace** or **Properties**, click **Open structure…**, press **⌘O** or drop one file. Finder also offers **Open With → Oxiranyl**. To keep a catalog copy, use **Structure Library → Import Files…**. A single supported structure opens its preview automatically.
2. Choose UTF-8 **MOL** or **SDF** with V2000 or V3000 records, or expanded **CDXML**. Keep the original. Blank titles are allowed. For binary CDX, export a separate MOL or expanded CDXML. Use Stoichiometry for reaction steps. The Mac reader accepts up to 8 MiB, 256 MDL records, 4,096 atoms per MDL record and 32,000 atoms per document. CDXML supports 48 expanded fragments with up to 300 atoms each.
3. Verify the **filename**, **record**, atom count, charges, isotopes and stereochemistry against the source. The selector changes the displayed record. Workspace can show a separate 2D depiction alongside the rotatable coordinates. The source coordinates stay as supplied. The drawing uses a sanitized copy and is limited to 500 atoms. Check **Source** before relying on a simplified drawing or the atom and bond list. **Save inspection ZIP** preserves the original bytes.
4. Open **Properties → Calculate properties** to calculate local RDKit descriptors for the file. Check each record’s status. Multiple components, radicals and sanitization failures require review. Synthetic checks do not establish identity or scientific validity.

Failed imports leave the previous structure visible with an error. Check the filename before continuing. Expand abbreviations or query groups at the source. Avoid converting to V2000 if that loses information. The command-line inspector and standalone viewer retain narrower format support.

![An untitled V3000 file with a 2D drawing and the supplied coordinates](figures/mac-v3000.jpg)

## Compare a drawing with generated 3D

In **Molecular Workspace**, choose **Generate 3D**. Select **Both** to compare the drawing with the rotatable model. Toggle **Generated 3D** to return to the supplied coordinates. The inspector table always shows the original file coordinates.

The app builds one possible conformer using RDKit ETKDGv3. It checks the configuration recovered from its coordinates against the input. **Stereo labels** shows available R/S and E/Z assignments. If a center or double bond is unresolved, review the source drawing. The app leaves the original intact. A generated conformer does not establish the bound shape or an energy minimum.

![Synthetic V3000 drawing and checked 3D preview with a stereocenter label](figures/mac-stereo.jpg)

## Change an atom and inspect the 3D shape

1. In **Molecular Workspace**, open a public or synthetic molecule. For a short example use **03-ligand.mol** from Tutorial Study.
2. Click the oxygen in the coordinate view or its row under **Original atom coordinates**. In **Change atom**, choose **N** and click **Preview**. Check that the formula changes from CH4O to CH5N. Implicit hydrogen counts may change.
3. Use **Replay** or drag **Frame** to inspect the calculated geometry changes. The energy is the MMFF94 force-field energy of the isolated edited molecule. Frames show minimization steps without a physical time scale. Convergence only means the local optimizer stopped. This preview cannot tell you which pose a protein favors.
4. Choose **Discard**, **Save MOL…** or **Apply as copy**. Applying opens the final frame, even if you paused on an earlier one. **Undo edit** returns to the previous structure while the copy is still open. Save a copy before switching files. The original document stays untouched.

The editor supports one connected molecule of 2–200 atoms and substitutions among C, N, O, F, Cl and Br at eligible neutral sites with single bonds. It rejects unresolved stereo, changes to the set of stereo centers, unsupported groups, invalid valence, fixed hydrogens at the edit site and failed convergence. Review the resulting drawing and hydrogen counts independently.

![A synthetic substitution with the recorded MMFF94 relaxation and its final frame](figures/mac-minimized.jpg)

## Predict the blood–brain barrier class

1. Open **BBB**. Check the displayed filename and record number. Use **Open structure…**, the Workspace record selector or **Load study ligand** when the current study retains its MOL, SDF or CDXML input. A saved-results JSON alone cannot reconstruct the original drawing.
2. Click **Predict BBB**. This runs the bundled 300-tree Martins random forest on your Mac. The score ranges from zero to one. Scores at or above 0.50 receive BBB+. Lower scores receive BBB−. A score is not a calibrated probability or a brain concentration.
3. Check the profile and source-table overlap. A match alone does not establish inclusion in fitting. **Export JSON** preserves the decision, reason, policy, model and input hashes and archived counts. Changing file or record clears the prediction. The fingerprint ignores stereo. **Withheld** means no score or label was assigned.
4. Expand **Compare cohorts and calibration** for the frozen Mac comparison. **Earlier model comparison** shows separate historical results. On the full Mac reference set, the forest called 574 of 747 negatives positive and missed 24 of 677 positives. Of 1,227 positive calls, 574 were incorrect on this particular benchmark. See the [review of error rates and scope](scientific-review-083.md#bbb-prediction). These results cannot establish transport mechanism, efficacy or safety.

![The local classifier showing the raw score and archived error counts for a synthetic record](figures/mac-084-bbb.jpg)

## Start a local study

Choose **Docking → New study** or **Switch study → Custom study**. The packaged Apple Silicon app works offline with local files. Use public or synthetic examples only. Show the inspector to see the current step. To inspect a completed batch, choose **Open saved study…** and select **07-repeated-study.json** from the tutorial folder. **04-saved-study.json** is the older single-search example.

![New study on Apple Silicon with local file and Structure Library choices](figures/mac-study.jpg)

1. **Protein** — Choose **Open protein file…** for PDB or mmCIF. For a file already saved in Structure Library, choose **Choose from Structure Library** and select its name in the inspector. **Refresh local files** reloads the list. Preview the model and note any excluded records. For files with multiple models, select a conformation in file order with **Previous** or **Next**. Changing models clears the reviewed receptor and resets the box. The viewer does not generate an ensemble. To continue, use **Open reviewed PDBQT…** for a separately prepared rigid receptor matching that model. The app checks atom correspondence and coordinates. You must review the chemistry separately.
2. **Ligand** — Open your file in **Molecular Workspace**, select the intended record, return to **Docking** and click **Use Workspace record**. This takes a snapshot. Later edits require a new selection. The study uses the molecular graph independently of the 3D preview. You can also import a single MOL, SDF or SMI file directly.
3. **Box** — Filter **All chains**, preview a chain in 3D, then choose **Residues** or **Ligands & extras**. A residue uses its Cα and a component uses its heavy-atom center. Both restore the whole receptor. Confirm the chosen identity, coordinates, side length and amber outline. Choose from the list when a projected click is ambiguous. Choose **Center on an atom** for an individual atom. Adjust **Padding** or drag an amber corner for manual sizing. **Save box** and **Load box** reuse a box on that file and model. [Check the site](pocket-tools.md#set-a-box-in-the-guided-mac-study) before review.
4. **Search settings** — New studies request three sequential searches, starting at seed 1701, with up to ten poses each. This is an example preset. **0.7 defaults** restores one search with a five-pose cap. Changing the family cutoff changes how poses are grouped. It does not change Vina’s energy function.
5. **Reference** — Optionally open a single matching 3D MOL or SDF and confirm that its coordinates are already in the receptor frame. This is for evaluation. Selecting a ligand to position the search box can introduce prior knowledge. Record that choice when interpreting results.
6. **Review** — Click **Check inputs and review**. Open **Inspect preparation** to check the ligand graph, receptor inventory, model, omitted atoms and plan digest. Verify the ligand record, charge, protonation, stereochemistry, site and seeds. The app cannot detect every missing atom in the original model. Stop if the chemical state or frame is uncertain. **Save study plan…** records your decisions. Return to an earlier step to change them. Confirm the site and authorize the searches separately before **Run docking** can start them.
7. **Results** — A row like **2.7** means the seventh returned pose from search two. Click a family to filter its members and select the central pose. **All poses** restores the full list. **Thermal cloud** uses all returned poses. Labels use author residue IDs. The pose preview leaves the original score and coordinates unchanged.

![The 30-pose synthetic example in 0.8.0 with the family picker and original ranks](figures/mac-080-results.jpg)

Use **Save study…** before leaving. It saves model and pose data, raw output, attempt logs, reference coordinates if present and analysis. Keep original inputs separately. **Save manifest…** omits coordinates and logs but still identifies the ligand. **Save all raw poses…** concatenates successful outputs in search order, so model numbers restart. Use the study JSON to preserve run boundaries. On an empty screen choose **Open saved study…** or **Saved Studies → Open local study JSON…**. Older studies remain viewable with their original ranks. The reader does not execute saved commands.

## Interpret repeatability

Choose **Validation → Current study**. The public pilots and independent panel continue to use their own evidence. Each row in the current study corresponds to one planned seed. **Cancel run** stops an active search and skips the remaining seeds. Keep the history even if every search fails. Cancellation during input review can stop before a search record exists.

**Try the saved example.** In an empty study choose **Open saved study… → 07-repeated-study.json**, then **Validation → Current study**. The example contains 30 returned poses from three searches and 14 families. F1 appeared in all three searches and led two of them. Return to **Docking**, open **All poses** and choose **F1**. The viewer selects **2.1**, its central member. The ligand and model are artificial.

![The current study dashboard with three successful attempts and family counts for the tutorial](figures/mac-080-dashboard.jpg)

A family groups poses by heavy-atom RMSD in the original receptor frame. Complete linkage keeps the largest pairwise distance within the selected cutoff. Each search contributes one vote per family, even if it produced several members. Multiple families can occur in one search. A family supported by three of three searches shows recurring geometry. Its frequency cannot establish occupancy, binding affinity or accuracy.

With a matching reference, compare **Top Å** against **Best Å** and **Best rank**. A leader outside the 2 Å threshold and a later rank inside it indicate a ranking miss for that example. If all retained poses miss, the cause remains unresolved. Missing or failed runs stay in the planned denominator. Without a reference, accuracy is unknown. When the symmetry budget is exceeded, the viewer retains raw ranks and explains why comparisons are withheld.

**Check a second file.** In **Results → Run details and comparison**, check the engine, search settings and recorded hashes. Choose **Compare Vina output…** and open a separate run’s raw PDBQT. To practice without running a search, open **04-saved-study.json** and compare **05-poses.pdbqt**. These are two views of the same saved example. Expect an exact match or a line-ending difference. The check reports the first different line, without fitting structures or executing commands.

**Read the controls.** The Mac worker matched a direct Vina call for one synthetic software test. In earlier public controls, imatinib passed all six pose recovery checks and CP-17 failed all three. PyMOL verified the saved imatinib geometry. It did not run a second docking calculation. See **Validation** for limitations and references. An unfamiliar target needs its own evidence.

**Compare actual poses.** In custom results, select a pose and choose **Set reference pose**. Select another pose and toggle **Overlay reference**. The thinner drawing stays in the original coordinate frame. To compare a change after a live study, save the results first, then **Edit ligand in Workspace** and apply a copy. Return to results, choose **Compare another ligand…** and review the replacement before continuing. The model, prepared receptor and box carry over. Use **Use Workspace record** to select the copy. A new run requires separate review and confirmation. Matching model and receptor hashes are required for the overlay. The app does not infer an atom mapping or animate a path between docking results.

## Compare CP-17 with PyMOL

Choose **Docking → Switch study → CP-17 · Tv20S · 8P0T**. If an analogue is selected, choose **Edit molecule → Restore CP-17**. Open **PyMOL check** in the inspector. Click a seed to switch the orange pose and toggle **Overlay deposited X5C** to show the experimental reference. **Save comparison…** exports the measurements and input hashes.

![The Mac comparison shows 44 shared atoms, the three RMSD values and the chemical identity warning](figures/mac-cp17-check.jpg)

In **Tutorial Study**, open **CP-17 comparison.pse** in PyMOL and select any of its three scenes. Orange is the saved prediction. Magenta is the deposited X5C reference. The scenes are for viewing only.

All three saved noncovalent poses miss the 2 Å criterion. PyMOL measured those same poses without fitting. It did not perform a second search. No covalent search ran because the deposited element count differs from that expected for CP-17 plus the threonine residue. See **Validation** for details.

## Inspect a saved pocket

1. Choose a saved study and pose, then **Binding Analysis** or **Pocket labels**. The displayed distance is the minimum heavy-atom separation from that pose. 1IEP uses author numbering. 8P0T uses PDB label chains and sequence numbers, which can differ from author numbering.
2. Set a **3–10 Å radius**. **Nearby** prioritizes up to eight labels. **Interacting** is a geometric filter within 4 Å and the chosen radius. It cannot establish a bond, binding energy, affinity or mechanism. **Hover** labels the residue under the pointer. **Off** hides label text while keeping atom markers. **Pinned** limits labels and markers to pinned residues. **All** requests every label in range. Crowded labels are skipped. Rotate, zoom or use the inspector to see more.
3. Click a residue name to center and highlight it. Selecting an unpinned residue in **Pinned** switches to **Nearby** without changing your pins. Choose **Pin mode** and click an atom marker, or click **Pin** on a residue row. **Hide** hides a single residue. **Show hidden** brings back individually hidden residues. **Unpin all** clears the pins. **Backbone** and **Side chains** control atom markers. **Isolate pocket** hides the bulk protein. **Water / metal** appears only when the verified source includes supported sites. Marker overlays can show atoms behind the cutaway. Use **Recenter** to return to the pocket center while retaining rotation. **Reset view** restores the default framing.
4. Choose **Hide all residues** at the top of the inspector to clear labels, atom markers and measurements from the viewer. **Show residues** restores pins and individual exclusions. Both this toggle and **Pocket labels** keep the current orientation, pan, zoom, section and residue center. To hide the protein too, choose **Ligand only** above the viewer. Use **Fit ligand** to reframe a single ligand. Choose **Surface** or **Ribbons** to bring the protein back.
5. Select **Distance** and pick two atom markers, or **Angle** and pick three with the vertex second. Check the atom names in the inspector. Changing poses clears measurements. Distances are in Å and angles in degrees.
6. Pin residues, enter a name and **Save** a JSON selection. **Restore** checks the public coordinate archive hash and residue IDs. It restores pins and radius on the current pose. Record the study and pose separately. Pins outside the radius are retained.

![The selected imatinib pose with a rotated cutaway, residue labels and the Hide all residues control](figures/mac-083-rotated.jpg)

## 1. See the thermal cloud

1. In **Docking**, open **Switch study** and select **Imatinib · ABL · 1IEP**.
2. In the right inspector choose **Pose heatmap → Density cloud → All poses**. Leave **Selected pose** checked. The sticks identify one pose and the translucent field summarizes all 26 saved poses.
3. Select **Run leaders** and then click row 1, column 2. The selected sticks move. The cloud still summarizes only the six top-ranked poses, one per run.
4. Select **Selection only** to isolate the chosen pose. Switch to **Pose sticks → All poses** to inspect the underlying orientations.
5. Drag to rotate, scroll to zoom and right-drag to pan. Use **Reset view** to return to the pocket. Try **Ribbons** or **Ligand only** if the surface obscures a feature.

**If the cloud is hard to see**, raise **Cloud opacity**. At 1.00, faint regions become more visible and dense regions may saturate. Choose **Focus cloud** to temporarily limit surface opacity to 12% and ribbon opacity to 25%. Click it again to restore the layer settings. Clear **Selected pose** to see the field without sticks. In a custom study, these controls appear under **Results → Thermal cloud**. For an unobstructed view, use **Ligand only**.

![Focus cloud with the selected pose visible and the protein temporarily dimmed](figures/mac-083-cloud-focus.jpg)

**Read the colors.** Cyan marks lower local mean Vina scores and gold marks higher ones. The scale stays fixed across the filters for a study. Each pose contributes at most once at a point, using its nearest atom. Overlap and depth affect opacity. The field does not represent temperature, electron density, equilibrium occupancy or binding free energy.

**Check a suspected clash.** Show the selected pose and open **Steric overlap · 1IEP**. Move the minimum slider, compare the two counts, then click a pair to see its separation. Pink marks both atoms. Save the report with the threshold and coordinates' source identifier. Polar contacts can have positive overlap. These measurements use heavy atoms only.

## 2. Find and preview a structure

Choose **Structure Library** in the sidebar. Use the panel buttons at the top to hide or reveal navigation and record details. **Recently saved** opens a record in **My Library**. Search in **My Library** or **Favorites** to filter locally. **Offline** restricts new searches to the cache and saved files.

![Structure Library in dark mode with synthetic recent records](figures/mac-discover.jpg)

1. Open **Discover**. Choose **4HHB** under RCSB for a public hemoglobin structure.
2. Select the row to see the accession, source, method, available files, authors and publication details. Click **Preview** next to **4HHB.cif**. The viewer uses a temporary copy.
3. Try **Cartoon**, **Ball and stick** and **Surface**. Choose chain, secondary structure or element coloring. Clear a chain checkbox to hide that chain. Drag to rotate, scroll to zoom and Control-drag to pan.
4. Use **Expand** to fill the library window. **Reset** restores the starting camera. **PNG** exports the rendered view. **Results** returns to the table.

![4HHB shown in the native Mac Structure Library window with four chain controls](figures/structure-library.jpg)

**Search shortcuts.** Press Command-K to focus search in the current section. Open Discover to search public records. Use a source filter before pressing Search. Choose **Cards** for available thumbnails or click a column heading in **Table** to sort. Right-click a record for favorite, copy and JSON actions. Drag a divider to resize a panel. Escape returns from preview.

- **RCSB** accepts a PDB accession, a name, an organism or a publication keyword. Prefix an ambiguous ID with PDB followed by a colon. Prefer mmCIF. Some entries have no legacy PDB file.
- **EMDB** accepts an EMD accession or search terms. The **Cryo-EM Maps** tab searches EMDB, which also contains other electron microscopy methods. Check the record before identifying its origin.
- **Zenodo** supports titles, keywords and DOIs in **Published Datasets**. Only supported standalone files appear. Use **Original entry** to inspect other attachments and the license. A published PDBQT is a prepared file.
- **PubChem** accepts compound names such as aspirin or a numeric CID with PubChem selected. Its supplied SDF here has 2D coordinates.
- **AlphaFold** accepts a UniProt accession such as P69905. The provider supplies predicted models. They have no experimental resolution.

Method, resolution, mass, organism, date and format filters refine the current result page. Unknown fields drop out when that filter is active. Dates may refer to a publication, model creation or archive release. Look through additional pages before concluding that there are no matches.

## 3. Inspect an experimental map

1. Choose **Cryo-EM Maps** and select **EMDB · EMD-1003**. Open the record and preview the compressed map.
2. Adjust **Density level** slowly. Raising the threshold retains regions above a higher value. This display level is a visual choice. Check the deposit for any author recommendation.
3. Read the stride beside the slider. A stride of 2 means the preview samples every second grid point on each axis. Fine details may disappear. Use **Download** for the unmodified original.

![EMD-1003 showing the adjustable density level and display stride](figures/emdb-map.jpg)

The viewer shows the map by itself in a local frame. It does not fit a model into the density. A map from EMDB represents experimental data. The Thermal Cloud in Docking is computed from saved ligand poses. Keep those two layers separate when interpreting a figure.

## 4. Save, organize and reopen offline

1. Choose **Save record** to keep metadata. Choose **Download** beside a file to keep the original bytes as well. Wait for **Complete** in **Downloads** before closing the library.
2. Open **My Library**. Select a record, enter a collection name, tags and notes, then choose **Save changes**. Use the star for **Favorites**. **Archive** hides the record and retains its bytes. A subsequent search for the accession can bring the record back.
3. Switch on **Offline**. Open a saved record and select **View**. Existing transfers continue. Offline searches require a previously cached query and page. Saved files can be found directly through My Library.
4. Choose **Reveal** to see the stored file in Finder, **Export** for a byte-preserving copy, or **JSON** or **CSV** to export metadata. Metadata can contain notes and local paths. Review it before sharing.
5. Use **Import Files…** for public or synthetic PDB, CIF, mmCIF, PDBQT, MAP, MRC, MOL, SDF, CDXML, MOL2, XYZ or GZIP files. Imports keep the user-imported origin. A filename alone cannot establish a method or experimental identity.

**Storage.** By default the catalog is under `~/Library/Application Support/Oxiranyl/Structure Library`. Back up this folder while the window is closed. If you changed the storage folder in **Settings…**, back up each original file directory as well. Changing storage affects new files only. Renaming or editing a managed original can prevent integrity checks from passing.

## 5. Troubleshooting and limits

- **No results.** Clear filters, confirm the source and re-run the search. Check provider messages and the Offline switch. Search results can be cached for 30 minutes.
- **Transfer interrupted.** Open Downloads and choose **Retry**. A valid remote version identifier and HTTP range support permit resume. Otherwise the transfer restarts. Partial files can occupy disk space. Transfer percentage and ETA need a known size.
- **Large map.** The preview streams the file and limits each displayed axis to 112 samples. It supports real-valued MRC modes 0, 1, 2 and 6. Coordinate previews are limited to 32 MiB after decompression. Only GZIP decompression is supported. General ZIP and TAR extraction is outside this release.
- **Viewer unavailable.** Use the packaged Mac app for the bundled viewer. For the browser edition, follow the source installation notes. Use the original file if the viewer does not recognize a representation.
- **New docking unavailable.** Use the packaged 0.8.3 Apple Silicon app. Structure Library stores the model. A matching reviewed rigid PDBQT is still required in Docking. DFT and predictive thermodynamics remain future work.

## 6. Reproducible figures

Record the app version, repository, accession, source revision, checksum, pose rank, run or map stride, and display settings. Keep the original file alongside exported metadata. For maps, record the contour value. For thermal views, record the pose scope and opacity. A screenshot alone cannot reproduce a calculation.

The project includes a numerical verification record and test protocol. Scientific promotion still requires an independent review. Keep confidential laboratory data outside this development workflow.
