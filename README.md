# Oxiranyl

**[Development roadmap and current context](docs/ROADMAP.md)** · Start here to resume work, understand decisions or check what remains before 1.0. Earlier version notes and plans below describe the history of the project.

Oxiranyl opens as a native Rust desktop application. The Windows build renders in Vulkan and uses the NVIDIA CUDA driver for molecular surface density and synthetic numerical controls. The [Apple Silicon installer](docs/native.md#apple-silicon) uses Metal for rendering and compute. The original ChemFlow command line and browser edition remain available separately.

For the Mac, start with the [illustrated Structure Library and Thermal Cloud guide](docs/structure-library.md). The [verification record](docs/validation-library.md) separates display checks from scientific claims.

**0.211.0 Mac development build 89** · [Find a named region](docs/evidence-0211.md). Search deposited site names, inspect the evidence and choose a retained residue. Local UniProtKB features require direct SIFTS mappings. The finder never infers missing annotations.

**0.210.0 Mac development build 88** · [Find a site and return to the right pose](docs/evidence-0210.md). Search chain annotations, residues, ranges or components in one field. Inspect the proposed box before applying it. Verified Dynamics links return to a visible pose. Docking → Switch study holds the examples. The docking engine and scoring method are unchanged.

**0.202.0 Mac development build 87** · [Selection, docking and comparison controls](docs/evidence-0202.md). Check which chemical state an action uses, choose a reference observation in project SAR, and inspect contacts alongside a compact score picker. Use **Help** or **F1** for the active task.

**0.201.0 Mac development build 86** · [Navigation and viewer colors](docs/evidence-0201.md). Related views share one switch that becomes a menu on narrow screens. In Docking open **Layers**, in Molecules expand **3D colors**, or in Structure Library choose **Custom**. Use the swatch or a six-digit RGB code. Ribbons and tubes share a backbone color. **Reset colors** preserves opacity. Heteroatoms, comparison marks and quantitative overlays retain their colors.

**0.200.0 Mac development build 85** · [Research workspace guide](docs/evidence-0200.md). Projects opens existing records. Docking keeps one study through contact comparison. Dynamics separates preparation, execution and interpretation. A checked summary explains whether a descriptive comparison is supported. ADME keeps the 0.24 BBB classifier primary and makes supplementary calculations explicit. No new model or scientific validation claim.

**0.160.0 Mac lab build · build 84** adds [evidence and recovery controls](docs/evidence-0160.md) for saved studies, assay series, form comparisons, exports and interrupted project operations. See the [audit and acceptance criteria](docs/roadmap-0160-spec.md).

**0.153.0 Mac lab build · build 83** brings [reviewed site choices, archive checks and paired site comparisons](docs/evidence-0153.md). Use the searchable Guide for method details. The saved geometry methods both recovered 0/4 comparable sites. The development build retains all scientific holds.

**0.152.0 Mac lab build · build 82** adds [nearby-point inspection and saved comparison checks](docs/evidence-0152.md). The 12-pair development replay showed no site recovery gain. Shifted points remain read-only.

**0.151.0 Mac lab build · build 81** adds [linked alternate choices and early pocket inspection](docs/evidence-0151.md). Apply chain roles, then locate and export a region before preparing the receptor. Water and occupancy holds remain enforced. Review only, with no change to site ranking.

**Alternate positions and water review** · [Same-panel sensitivity analysis](docs/unbound-state-results-0150.md). Four more structures opened using explicit reversible copies. All three nearby regions remained blocked.

**Unbound site comparison** · [All 12 attempted pairs and limitations](docs/unbound-results-0150.md). Four unedited imports, four assessable references and only three overlapping cases. Both nearby proposals were blocked by the water rule. Automatic preparation remains unresolved. The source now distinguishes alternate backbone positions from missing atoms.

**0.150.0 Mac lab build · build 80** adds [site inspection, exploratory voids and recovery by seed](docs/evidence-0150.md). Check original chain and component obstructions before applying a center. Compare each leader with the nearest returned pose and see which prior results count after retrying a campaign. Includes the 12-case retrospective check and all 18 saved JQ1 searches. Scientific promotion remains on hold.

**0.120.0 Mac lab build · build 79** connects [series planning, pose agreement and evidence review](docs/evidence-0120.md). Start in **My Projects → Research overview**. Inspect one state or compare A and B, survey three starting shapes for each eligible ligand and open the exact saved poses. The stored JQ1 example shows how repeatable poses can miss a reference. Lab development only.

**0.113.0 Mac lab build · build 78** adds [reviewable charged fragments and ligand starting conformers](docs/evidence-0113.md). Choose **Compare ring starts** in Docking → Ligand. Inspect [all 18 JQ1 searches](benchmarks/jq1-results-0113.json) and the [12-structure preparation retest](benchmarks/fragment-results-0113.json). The known pocket shows both sampling and ranking failures.

**0.112.0 Mac lab build · build 77** adds [protein inspection, reversible state selection and reference recovery](docs/evidence-0112.md). Find a bound component and nearby chains even before strict import. The [12-case comparison](benchmarks/receptor-results-0112.json) includes withheld cases and the failed secondary pose challenge.

[Public receptor audit](docs/receptor-coverage-0111.md) · 12 unedited entries, five assessable for site placement and one complete software path. Review the failure modes before using local preparation.

**0.111.0 Mac lab build · build 76** adds [local rigid receptor preparation](docs/evidence-0111.md) for complete standard chains. Start in Docking → New study → Try synthetic peptide. Review histidine states, charges and excluded components before accepting a proposal. The external PDBQT route remains available. Verification is limited to synthetic controls.

**0.110.0 Mac lab build · build 75** adds a [research overview, analogue comparisons, guided pocket selection, edited-atom distances, BBB error tables and CSV verification](docs/evidence-0110.md). The development comparison failed its acceptance criteria. The primary 0.24 predictor is unchanged.

**0.106.0 Mac lab build · build 74** adds [BBB → Assay worksheet](docs/evidence-0106.md). Trace paired directions to CSV lines, review unit conversions and exclusions, and compare declared matched assays with within-experiment uncertainty. [Try the invented example](examples/assays/directional.csv). Predictor 0.24 remains primary.

**0.105.0 Mac lab build · build 73** adds [BBB → Compare assays](docs/evidence-0105.md). Use invented pairs to check exact values, limits, species, cell background, concentration and experimental origin. Public evidence separates structures, historical links and retests. The export includes the decision and its limitations. Zero admissions to training or independent validation. Predictor 0.24 remains primary.

**0.104.0 Mac lab build · build 72** adds [BBB → Endpoint guide](docs/evidence-0104.md) before prediction. Compare eight questions, trace the perfusion calculations and export the selected interpretation. Of 78 perfusion rows, 67 are complete and compatible across seven arithmetic checks. Independent matched replication remains unverified. The primary 0.24 predictor and training set are unchanged. A [follow-up source audit](docs/perfusion-transfer.md) traces the original experiments behind an 85-row published comparison. The [membrane audit](docs/membrane-panels.md) separates transporter retests from reused values and checks brain-lipid control measurements.

The [transporter source audit](docs/assay-arms.md) traces the 17 screened structure and paper-pair comparisons behind this build. None has verified directional measurements on both sides. The research report is separate from the installed app.

The [BBB endpoint audit](docs/bbb-atlas.md) separates gastrointestinal permeability from brain-lipid assays. **BBB → ChEMBL exposure** now flags repeated sources and a conflict between wild-type and knockout rat data. No new labels entered training.

**0.103.0 Mac lab build · build 71** adds [ChEMBL exposure and ZINC-22 learning](docs/evidence-0103.md) under **BBB** and **Validation → Data & evidence**. Inspect paired rat observations, assay exclusions, coverage and false-positive transitions. The encoder improved reconstruction but missed BBB criteria. The primary 0.24 predictor is unchanged. The [completed source review](docs/exposure-followup.md) covers all 47 follow-up pairs in 20 publications. All remain outside training.

**0.102.0 Mac lab build · build 70** adds [backbone tubes, traceable ligand edits and a neural comparison](docs/evidence-0102.md). The preview uses isolated MMFF94 relaxation. A changed molecule needs a new docking review and separate parameter checks for MD. The neural candidate missed its development criteria. The 0.24 predictor remains primary.

**0.101.0 Mac lab build · build 69** improves [Workspace geometry and lab records](docs/evidence-0101.md). Preview recovery checks stereochemistry, preserves original coordinates and names ambiguous sites. Compare calculated descriptors with reference observations, check whether percentages use planned or measured reactants and export a library summary without local file details.

**0.100.0 Mac lab build · build 68** adds [saved-pocket docking, annotated subunit search, series evidence and periodic trajectories](docs/evidence-0100.md). Use Find (⌘K) for task shortcuts. The four new BBB alternatives remain offline development comparisons. None passed all criteria. The installed 0.24 predictor stays primary.

**0.99.2 Mac lab build · build 67** strengthens [project recovery, CSV exports and cancellation](docs/evidence-0992.md). Registry exports preserve signed numbers and give the display record number along with the existing zero-based index.

**0.99.1 Mac lab build · build 66** adds a [BBB lab exercise](docs/evidence-0991.md). Inspect each changed decision, compare class coverage and copy an invented matrix for a colleague. See the [PI discussion brief](docs/lab-pilot.html). Keep unpublished compounds out of this development environment. The exercise runs no predictors. 0.24 remains primary.

**0.99.0 Mac development candidate · build 65** adds [checked study reports](docs/evidence-099.md). In My Projects → Studies, check one ligand state and follow every search, pose and saved solvent batch. Repeated links to one batch stay together. Export the checked history as offline HTML.

**0.98.0 Mac development candidate · build 64** adds [local backups of all saved project revisions](docs/evidence-098.md#back-up-the-project-registry) and keeps [diagnostic readings with linked projects](docs/evidence-098.md). Review the temperature, seed, late NPT count and warnings for each planned run. Earlier records remain historical summaries.

**0.97.0 Mac development candidate · build 62** adds [scheduled diagnostics and solvent record checks](docs/evidence-097.md). Partial and flagged batches retain observations and withhold the aggregate temperature difference.

**0.96.0 Mac development candidate · build 61** adds [observation review, exact concentration comparisons and panel coverage](docs/evidence-096.md). The assay record, plotted points and selectivity bounds have separate counts. Independent experimental validation remains open.

**0.95.0 Mac development candidate · build 60** adds [explicit receptor chain selection, saved site checks and preparation evidence](docs/evidence-095.md). The readiness view illustrates why reducing false positives through deferral can leave a screening tool unusable.

**0.94.0 Mac development candidate · build 59** adds [three-way ranking comparisons, assay readiness and independent cohort planning](docs/evidence-094.md). Open **Validation → Data & evidence → 1.0 readiness** to see the unresolved evidence for each claim.

**0.93.0 Mac development candidate · build 58** adds [paired docking recovery, sampling diagnostics, assay limits and BBB source screening](docs/evidence-093.md). The source audit admits zero new external cases. No primary prediction changes.

**0.92.0 Mac development candidate · build 57** adds [evidence checks for BBB, SAR, docking and dynamics](docs/evidence-092.md). All six BBB development rules missed the false-positive target. The 0.24 primary decision stays unchanged. See the [historical 0.92 plan](docs/roadmap-100.md).

**0.91.0 Mac development candidate · build 56** adds [Research & logD and the evidence dashboard](docs/data-091.md), replicate comparisons in SAR and solvent MD, reference recovery by rank and inward aromatic dashes. The retrained BBB candidate cannot make negative calls. Keep 0.24 primary. Model files for the new academic experiments stay local. Independent review remains pending.

**0.90.0 Mac development candidate · build 55** adds [Project research](docs/research-090.md). Try **My Projects → New SAR practice** for a fictional matched series. Compare chemical forms and saved BBB decisions, explore a one-site ionization scenario and link saved batch evidence to its docking pose. See the [design and limits](docs/research-090-spec.md) before upgrading a registry.

**0.28.0 Mac development candidate · build 54** adds [My Projects](docs/projects-028.md). Keep structures, observations, local predictions and archived docking poses together. Start with **My Projects → Create project**. See the [build cycle](docs/build-cycle.md) for the standing development workflow. Independent review remains pending.

**0.27.0 Mac development candidate · build 53** connects a selected custom docking pose with its [saved Solvent MD batches and evidence index](docs/study-evidence-027.md). Start in **Solvent MD → New batch → Choose saved study…**. Read the [scientific validation protocol](docs/scientific-validation.md) before interpreting results. Independent review remains pending.

**0.26.0 Mac development candidate · build 52** checks the active structure before displaying 3D results, stages recovery before switching sessions and previews the export source. The [guide](docs/integrity-026.md) explains the new BBB calibration view, coverage and deferrals. Model weights and thresholds are unchanged. Independent review remains pending.

**0.25.0 Mac development candidate · build 51** adds a [stereochemistry-aware BBB candidate, five auxiliary estimates and measured neighbors](docs/bbb-025.md). Compare both models from **BBB → Predict BBB → Performance**. The current call stays on 0.24. The candidate missed its precision target. See [noncommercial data terms](docs/bbb-025-credits.md). Independent review remains pending.

**0.24.0 Mac development candidate · build 50** adds [ligand strain, Freeze partners and three BBB categories](docs/interaction-0240.md). The guide includes the benchmark trade-offs, architecture review and remaining validation work. Independent review remains pending.

**0.23.0 Mac development candidate · build 49** adds [atom analysis for saved Solvent MD runs](docs/dynamics-0230.md). Jump to a contact change, compare dihedrals and residue motion, and follow explicit hydrogens and displacement arrows in 3D. Independent review remains pending. See the [docking and BBB proposal](docs/docking-bbb-next.md).

**0.22.0 Mac development candidate · build 48** adds [ligand translation, rotation and internal deformation](docs/dynamics-0220.md) to saved Solvent MD studies. Pin a reference sample, compare seeds and inspect the residual atom shifts in 3D. Independent review remains pending.

**0.21.0 Mac development candidate · build 47** adds the [interactive residue inspector, ligand overlays and integration controls](docs/dynamics-0210.md). Inspect saved samples and compare seeds. The 1 fs default is unchanged. The 4 fs option requires experimental mass repartitioning. Independent review remains pending.

**0.20.1 Mac development candidate · build 46** fixes equilibration logging in long Solvent MD batches. [Reopen saved runs](docs/mac-compute.md#reopen-a-batch-with-missing-npt-readings) with incomplete diagnostics without repeating the simulation. Independent scientific and release review remain pending.

**0.20.0 Mac development candidate · build 45** adds [Apple GPU acceleration and the local CPU comparison](docs/mac-compute.md) to Solvent MD. Compare a synthetic system on your Mac, select a passing device for a new batch and track speed, load and thermal pressure. OpenCL uses single precision. Independent scientific and release review remain pending.

**0.19.0 Mac development candidate · build 44** adds [custom molecular dynamics from docking](docs/custom-dynamics.md). Pick a supported pose in Docking, choose **Send to Dynamics**, review the generated parameters and run a local explicit-solvent batch. Custom preparation requires the optional local AmberTools build. Public or synthetic inputs only. Independent review remains pending.

**0.18.0 Mac development candidate · build 43** adds [motion and contact analysis](docs/dynamics-0180.md), atom-level RMSF, fragment RMSD, selected hydrogen geometry traces and per-run equilibration checks. Reopen saved 0.17 solvent batches without restarting dynamics. Scientific and release review remain pending.

**0.17.1 Mac development candidate · build 42** adds [the redesigned desktop](docs/desktop-0171.md), compact navigation, resizable analysis panels, sortable results and sample-level comparisons. The 0.17.0 solvent study format remains compatible.

**0.17.0 Mac development candidate · build 41** adds [Solvent MD](docs/solvent-md.md). In Dynamics, prepare an explicit periodic water box, run paired temperatures and replicates, resume local studies and compare contact fingerprints in synchronized 3D views. Short checks are exploratory. Scientific and release review remain pending.

**0.16.0 Mac development candidate · build 40** adds [interactive imatinib–ABL dynamics](docs/interactive-abl.md) for 26 saved 1IEP poses. Start in **Dynamics → Refine → 1IEP dynamics…**. Track one atom pair as its neighbors change, replay a short OpenMM trajectory and compare runs from the same released frame. This restrained vacuum example is exploratory. Independent scientific and release review are pending.

**0.15.0 Mac development candidate · build 39** combines [whole-complex refinement, live contacts, branch replay and receptor ensembles](docs/combined-workspace.md). Try Dynamics → Refine → Helix + ligand. A docking pose opens in geometry mode until matched to a reviewed AMBER system. CP-17 remains blocked. Scientific and release review are pending.

**0.11.0 Mac development candidate · build 38** adds an opaque desktop interface, [synthetic interactive refinement and a preformed disulfide torsion scan](docs/refinement.md), alternate-score comparisons in Validation and the [four-copy X5C check](docs/cp17-comparison.md). CP-17 covalent docking remains blocked. Independent review and scientific promotion are pending.

**0.10.3 Mac development candidate · build 37** adds [bond orders, persistent contact labels and a clearer pose table](docs/viewer-0103.md). A new layout starts with ribbons and ligand sticks. Saved choices take precedence. Independent review and scientific promotion remain pending.

**0.10.2 Mac development candidate · build 36** adds a [guided 350 K water replay](docs/dynamics.md#follow-a-hydrogen-bond-switch) to Dynamics. Follow individual hydrogens, inspect candidate geometry and export contact histories. The saved example opens offline without running a new simulation. Independent review and scientific promotion remain pending.

**0.9.3 development candidate · build 31** adds [interaction filters, mixed representations and reusable docking boxes](docs/pocket-tools.md). Read the [dynamics feasibility assessment](docs/dynamics-feasibility.md) for the proposed research sequence and limits. Independent review is pending.

**0.9.2 for Mac · build 30** adds [element colors, adjustable surface and wire layers, and chain selection](docs/viewer-092.md). In **New study → Box**, select a chain, then choose a residue or deposited component to fill the center coordinates.

**0.9.1 for Mac** adds [Wireframe](docs/structure-library.md#see-the-pocket-in-3d) and atom-level comparisons. In Docking, select **Imatinib → Run 1 → Pose 1**, click **Compare contacts**, then advance B to pose 2. Choose **H geometry → A ASP 381** to see why the polar contact shifted. [See the recorded example and limits](docs/contacts-091.md).

**0.9.0 for Mac** combines the 0.8.7 study record changes with [A/B contact comparison](docs/structure-library.md#compare-poses-and-contacts). Choose **Docking → Compare contacts**, then use the arrows to change pose B. New studies can include exact inputs for a fresh review. [Regroup saved poses](docs/structure-library.md#keep-and-recheck-a-study) without a new search. See the [Mac checks and scientific limits](docs/study-090.md).

**0.8.6 for Mac** keeps worksheet fields focused as results update. For a positive isolated mass, the worksheet asks for the product assay before reporting a yield. See the [worked example](examples/worksheet/README.md) for the 85 mg calculation.

The [docking comparison and architecture roadmap](docs/docking-roadmap-086.md) reviews 0.8.6 against established docking tools and benchmarks. It includes longer-term proposals for resumable studies and alternative engines.

**0.8.5 for Mac** fixes a crash while using the file picker. Choose **Stoichiometry → Try practice worksheet** to load the [worked example](examples/worksheet/README.md) without finding a file. **Undo** brings back your previous worksheet. You can also drop one worksheet JSON or reaction file onto Stoichiometry.

**0.8.4 for Mac** adds reviewed reaction autofill, independent step worksheets and separate **Plan** and **Reconcile** modes. Open [practice.json](examples/worksheet/practice.json) with **Stoichiometry → Open worksheet…** or [try importing a reaction](examples/worksheet/README.md). The [worksheet and BBB guide](docs/worksheet-084.md) covers limiting inputs, yields, export and the revised exploratory classification report. The model and cutoff are unchanged.

The [0.8.3 review](docs/scientific-review-083.md) compares current Mac docking with five established tools, explains the [BBB false positives](docs/scientific-review-083.md#bbb-prediction) and outlines proposed checks. Try [one complete reaction in two formats](examples/worksheet/README.md) or read the [worksheet test findings](docs/worksheet-083.md).

The [GOLD feature comparison and implementation plan](docs/gold-gap-analysis.md) maps the 0.7.1 Mac study workflow to the CCDC guide, including proposed acceptance tests for all eight tutorials. Open the [offline reader](docs/gold-review-071.html) in a browser from your checkout to filter by status or implementation phase.

**0.8.3 for Mac** combines the navigation, viewer and recovery updates. Hover at a hidden window edge to reveal a panel or use **⌘1** and **⌘2**. Press **⌘K** to find a command. Use **Focus cloud** for faint overlap, **⇧⌘P** to present a model and **⌘J** to resume a local copy. See the [illustrated controls](docs/structure-library.md#adjust-the-workspace), [recovery limits](docs/structure-library.md#resume-a-local-copy) and [Mac test record](docs/viewer-083.md).

In **0.8.0**, open **Docking → New study** to select a site, inspect preparation and review a seeded batch before starting. **Validation → Current study** shows family support, failed searches and optional reference ranks. Read the [walkthrough](docs/structure-library.md#start-a-local-study) and [engineering checks and limits](docs/repeatability-080.md).

In **0.7.1**, open **Docking → Layers** to adjust the protein in the right inspector. Surface and ribbon opacities stay set when you switch representations. [Cutaway and Slice](docs/structure-library.md#see-the-pocket-in-3d) follow trackpad scrolling and can fit the selected ligand. See the [Mac viewer checks](docs/viewer-071.md).

The [0.7.0 dashboard and validation record](docs/validation-070.md) cover pose recovery and the offline external panel. Start with **Validation → External panel → Try synthetic panel** on a packaged Mac. In Docking, use **Both → Layers** for independent opacity controls and slices, **Overlays** for matching ligand poses and **Pocket labels → Contact types** for distance cues. The [illustrated guide](docs/structure-library.md#preview-a-local-ligand-edit) shows isolated ligand relaxation in the pocket frame.

The [CP-17 comparison](docs/cp17-comparison.md) reproduces three saved RMSD measurements in PyMOL and documents the unresolved chemical identity that blocks the covalent study.

Start with the [workflow and controls](docs/guide.md), [Tv20S and PyMOL evidence](docs/tv20s-review.md) and [scientific audit prompt](docs/oxiranyl-prompt.md). Docking opens by default. Select **Workspace** for the file inspector.

## Open the workspace

On Windows, double-click **Oxiranyl.cmd**. This starts `build/native-target/release/oxiranyl.exe` without an HTTP listener, browser or terminal session. A fresh checkout requires Rust and a Windows linker for the first build. Use **Build Oxiranyl.cmd** after source changes. See [desktop setup and GPU verification](docs/native.md) for prerequisites, native controls and remaining differences.

The executable embeds the viewer, saved public results, worksheet calculations and validation summary. Optional chemistry actions use the existing isolated tools over standard input and output. Use only public or synthetic inputs in this tree.

## Browser edition

For **Docking → Imatinib → Pose heatmap**, choose a cell to change the 3D pose. Cyan marks the lowest AutoDock Vina score in the displayed runs and gold the highest. The gap is relative to the minimum. Rows represent runs and columns represent ranks, so adjacent cells need not be similar orientations. Check crystal RMSD and contact recall alongside the score. Without a local run, the browser uses the bundled public snapshot with the bundled receptor cutaway and optional pink crystal ligand. The snapshot has no probe grid. The native Docking inspector also offers **Pose heatmap** for saved searches.

**Density cloud** shows overlap without realigning the poses. Cyan marks lower local mean Vina scores and gold marks higher scores. Opacity increases with overlap and depth along the viewing ray. **Run leaders** includes only the top pose in each run, even when the selected stick overlay shows another pose. Choose **Selection only** for a single pose. See the [native controls and method](docs/native.md) for details.

In **Pose sticks**, thick sticks identify your selection. **Run leaders + selection** shows the top rank from each imatinib run and keeps a selected lower rank visible for comparison. **Selection only** isolates one pose. The score range stays fixed across filters. Toggle **Crystal ligand** to add the pink reference. Overlap shows spatial agreement among saved poses and does not measure binding probability.

The separate [binding equilibrium example](https://en.wikibooks.org/wiki/Structural_Biochemistry/Molecular_Moldeling/Molecular_Docking) calculates ΔG° = RT ln(Kd / 1 M) in kcal/mol with Kd entered in nM and T in kelvin. The initial 100 nM and 298.15 K are illustrative. No pose-specific Kd is available. A minimum among sampled scores cannot establish a unique ideal orientation.

The controls and Python setup below describe the retained browser edition. **Oxiranyl browser.cmd** prefers the separate RDKit environment in LocalAppData, then the existing `.venv`, then Python on PATH. For the basic browser inspector you can also run either command below from the project root.

    .\.venv\Scripts\python.exe -m oxiranyl gui
    python -m oxiranyl gui

The GUI opens in your browser. For Structure Library preview support, follow the [library installation instructions](docs/native.md#structure-library-runtime). It uses an automatically selected port on 127.0.0.1 and needs no internet connection. If your browser does not open, follow the printed local URL. Use `--no-browser` to print the address without opening a tab. Keep the terminal open while working and press Ctrl+C there to stop the server.

- Try the illustrative Aster-01 sample or select **Open file** for a two-record synthetic SDF. You can also drop a supported file up to 8 MiB onto the page. Keep confidential research outside this development workspace.
- Drag or use the arrow keys to rotate. Use the wheel or + and − to zoom. Click an atom or a table row to highlight it. For SDF, choose a record in **Inspection**. The source view contains the whole file.
- **Layout passed** opens the checks and unassessed endpoints. The view plots supplied coordinates. It does not generate conformers, interpret stereo flags, validate units or assess chemistry. Display radii are illustrative.
- **Export report** downloads JSON, Markdown or a ZIP containing both reports and the original bytes. Reports include all records and metadata. Check your browser's download destination before saving.

The browser sends the selected bytes to the local Python process for inspection. The app keeps up to ten files in tab memory, clears that session on reload and writes no inspection files server-side. Browser downloads persist separately.

## Molecular properties • experimental

Choose **Properties → Calculate properties** to process all records in the current synthetic file. Switch SDF records using the selector. **Save properties** downloads a separate JSON file with the input digest, record IDs, versions, methods, values and rejection reasons. The standard inspection ZIP is unchanged.

PowerShell in this project, with the approved synthetic test environment

    $python = "$env:LOCALAPPDATA\Oxiranyl\rdkit-313\Scripts\python.exe"
    & $python -m oxiranyl gui
    & $python -m oxiranyl properties examples/pair.sdf --output build/descriptor-example

Use a fresh output directory. A rejected record has no values. The command exits 1 if any record was rejected and saves successful records alongside rejection reasons. An invalid file layout fails before processing. Without RDKit the inspector still works and the properties command explains the missing dependency.

This module reports formula, average molar mass, exact mass, Wildman–Crippen cLogP, N/O polar surface area, hydrogen-bond donor and acceptor counts, strict rotatable bonds and formal charge. Results describe RDKit's interpretation of the input graph. Hydrogen counts can include implicit atoms absent from the viewer. See [method and environment](docs/adr/0002-properties.md).

Use **Explore benzoic acid** to try the [offline solubility and thermal reference](docs/lab-reference.md). Reference matches require an eligible structure. Missing observations stay blank.

## Reaction worksheet

**Stoichiometry** reads expanded ChemDraw CDXML structures and steps, V2000 RXN, supported MOL/SDF files and reaction SMILES. Review the preview, then choose **Add to table**. Click a drawing to save an ACS-style SVG. Set the reference scale, confirm equivalents and material forms, then export CSV before reloading. Read the [workflow and assumptions](docs/guide.md#reaction-worksheet).

**Validation** presents the [dated evidence snapshot](docs/validation-summary.md) and a Markdown download. The [SAR protocol](docs/sar-protocol.md) describes the assay audit, model controls and withholding rules.

## New study

Choose **New study** in Docking, BBB or SAR. Use only public or synthetic inputs. The [study guide](docs/guide.md#custom-studies) covers coordinate files, reviewed receptor requirements and the panel CSV template. The last result of each type appears in Validation until reload. The confirmed benchmarks and their stored reports remain separate.

The published SAR panel contains measured inhibition, derived selectivity and separately sourced host-cell viability data. It has insufficient verified training structures for a built-in predictor. A new eligible public assay panel is required for exploratory regression. Chemical similarity and cross-validation do not establish experimental efficacy or safety.

## Public benchmarks • experimental

Open **Docking** or **BBB** from the top navigation. The 1IEP and BBB pilots load their latest successful local reports. The default [Tv20S study](docs/tv-redocking.md) compares independent noncovalent CP-17 searches with 8P0T. **Edit molecule** previews four terminal atom changes and loads precomputed searches on acceptance. **Export results** downloads its JSON, including versions and input hashes. **Run benchmark** asks before rerunning the fixed public study. Neither tab takes the open file as input. Local benchmark runs persist across restarts.

- **Docking → 3D pocket** opens the saved imatinib pose with the heavy atoms of nearby 1IEP chain A residues. Drag or use arrow keys to rotate, Shift-drag to pan, scroll to zoom and press Home to reset. **Full chain** shows a ribbon cartoon. **Protein** offers an approximate solvent-excluded surface, ribbons with sticks, all heavy atoms or a hidden receptor. Selecting a residue shows its nearest heavy-atom distance to the ligand. The 4 Å cutoff indicates proximity only. Receptor sticks use inferred connectivity for display.
- **Energy layer** switches between a translucent Vina probe volume, a movable YZ slice, MMFF94 bond stretch and no overlay. Change the probe, cutoff or opacity to inspect the field. All layers rotate together in the saved coordinate frame. No pose is edited or rescored.
- **Docking → Affinity field** shows a slice of an AutoDock Vina probe grid for 1IEP. Pick a probe, move the X slider and use the pointer or arrow keys to read Y and Z samples. The white marker on the legend tracks the selected sample. Toggle **Contours**, **Pose** and **Reference** separately. The brightest contour marks zero. The full ligand is projected onto the plane. Change trial and pose to compare overlays against the same receptor field.
- **Docking → Bond stretch** colors each ligand bond by its MMFF94 stretch penalty. **Separate atoms** rotates the view for each pose to reduce overlap. Choose **Original YZ plane** to match the field orientation. Select a bond and use **Explore length** to move the ring along the energy curve. The slider, curve and bonds share one color scale. The white dot marks the unchanged pose. Expand the explanation for the equation. Neither display measures bond dissociation or experimental binding free energy.
- **BBB** compares ADMET-AI with two baselines. Switch classifiers to inspect calibration, sensitivity and specificity at 0.50. Expand **Dataset and model methods** for cohort exclusions and peptide-like subset counts.

See [public results, limits and setup](benchmarks/results.md) and the [analysis plan](benchmarks/protocol-v1.md). The Tv20S pilot has a [separate protocol](benchmarks/tv-protocol.md). Scientific release, private inputs and general prediction remain outside that scope.

## Phase I research resources

- [Desktop inventory](docs/desktop.md) and [platform review](docs/tool-audit.md)
- [Role assignments and handoff](agents/README.md) and [evidence register](references.md)
- [Data boundaries and validation](docs/validation.md) and [prioritized benchmark plans](benchmarks/README.md)
- [Software checks and review status](docs/review.md)

## Phase I command line

Inspect synthetic ChemDraw exports offline with Python 3.11+. Acceptance requires repeatable local inspection, matching archive hashes and reports, explicit unassessed endpoints and passing tests. No AI, network, GPU or scientific packages are needed to run from this directory.

## Setup

Use a fresh environment on a machine where you have permission. Activation is optional if you use the environment's full Python path.

Windows PowerShell

    python -m venv .venv
    .\.venv\Scripts\Activate.ps1

WSL2 with Python 3.11+ and venv installed

    python3 -m venv .venv
    source .venv/bin/activate

Keep environments separate across platforms. For the optional console command install from a trusted local wheel directory containing setuptools>=77 and any build requirements. Otherwise skip installation and use the module.

    python -m pip install --no-index --find-links ./wheels .
    oxiranyl inspect examples/pair.sdf --output build/pair

## Development checks

The [development roadmap](docs/ROADMAP.md) is the sole active plan. The [three-chat workflow](agents/COORDINATION.md) routes short requests from Main to Science and Graphics as needed. One writer coordinates at most three concurrent read-only advisers across chats and native tasks. The [handoff](agents/HANDOFF.md) records delivered builds and outstanding verification.

Run `python tests/verify_phase1.py` from a trusted Git checkout using base Python 3.11 or newer. This runs the offline software suite and checks both synthetic fixtures twice in unused directories. Add `--native` for existing, cached Rust tools. See [workflow and approval boundaries](docs/workflow.md), [repository map](agents/MAP.md) and [current handoff](agents/HANDOFF.md). Independent review remains mandatory.

## Run from the project root

    python -m chemflow --help
    python -m oxiranyl --help
    python -m chemflow inspect examples/synthetic.mol --output build/phase1-next

Use a new directory such as build/repeat on every rerun. Exit 0 means success, 1 means input or filesystem failure and 2 means invalid command syntax. Existing paths are refused. After disk errors treat partial output as incomplete. For import errors check your working directory and Python version.

Native Windows CPU inspection is the measured path. WSL2 and macOS need separate verification. Keep scientific packages in separate approved environments. If PowerShell blocks activation, invoke .\.venv\Scripts\python.exe directly. If local wheels are missing, use the module without installation.

## Mac document support

Read [the Mac comparison, evidence limits and roadmap](docs/mac-docking-check.md) for the exact scope of the synthetic Vina check.

The Apple Silicon app includes a guided offline **Docking → New study** flow for public or synthetic inputs. It needs a local model and a separately reviewed rigid PDBQT. Try the [synthetic tutorial](examples/tutorial/README.md) or see [the Mac study guide](docs/structure-library.md#start-a-local-study). In Molecular Workspace, **Generate 3D** creates a separate conformer and checks specified stereochemistry.

The [0.8.0 Mac user guide](docs/structure-library.md) covers V2000 and V3000 MOL/SDF, expanded CDXML, local descriptors and display-only pocket labels. In the packaged Mac app, use **Molecular Workspace → Open structure…** or **⌘O**.

In **Molecular Workspace**, click a coordinate atom to preview a neutral substitution. Replay shows an isolated MMFF94 minimization. **Apply as copy** opens a separate variant. In **BBB**, select the record and choose **Predict BBB** for a local, experimental blood–brain barrier class. The [Mac model report](benchmarks/mac-bbb.md) describes the high false-positive rate. In custom study results, **Set reference pose** stores a visual comparison in the original coordinate frame.

## Command-line inputs and reports

In ChemDraw use Save As or Export on a copy, choose MDL Molfile V2000 for one structure or SDfile V2000 for multiple records when supported. Preserve originals. Use UTF-8 text, three header lines, fixed-width counts, coordinates and bonds (types 1–4), then M  END. End each SDF record with $$$$ on its own line. Separate named >  <ID> fields with blank lines. Re-export unsupported V3000 or property blocks only if a chemist verifies information preservation.

Use ASCII unsigned three-column counts and bond fields, three ten-column decimal coordinates with leading spaces as needed (no exponents), a space and a one- or two-letter symbol. Optional trailing flags are opaque. UTF-8 BOM and CR/LF variants are accepted. Use nonblank field names. Values may span lines, with no lines starting with >. Repeated fields retain order. For decoding errors export a fresh UTF-8 copy. The pair spans lines 1-11 and 13-23.

Read report.json or the same data in report.md. Compare sha256 with Get-FileHash examples/synthetic.mol on Windows or sha256sum examples/synthetic.mol on Linux and with the archived source.mol. Expect Synthetic, lines 1–8, two atoms, one bond and all five endpoints unassessed. The pair has Demo 1 and Demo 2. Line ranges exclude delimiters. Original bytes retain all header and metadata details. Python version, filename and line endings affect reproducibility. Compare identical input bytes under the same interpreter.

The inspect command covers layout only. Uninterpreted atom flags, symbols, valence, stereochemistry and chemical identity require specialist validation. No inhibition, cellular, ADMET, CNS or therapeutic conclusions follow. See [evidence and backlog](references.md), [decisions](docs/adr/README.md) and [verification](docs/review.md).

## macOS runtime status

The [native Mac build](docs/native.md) includes saved studies. The [0.2 overlap inspector](docs/native.md#inspect-saved-overlaps-in-02) compares saved 1IEP poses with crystal geometry. Compute lists optional interpreter files. Benchmark interpreters now use platform-specific paths. The pinned Windows Vina executable still requires a Mac alternative. Test the viewer, packaging and separate research environments on the target Mac before publishing a supported release. Keep generated study directories, local environments and private data out of the GitHub release.
