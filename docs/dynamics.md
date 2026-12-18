# Dynamics on Apple Silicon

Oxiranyl 0.11.0 · Build 38 · Development candidate

For the separate synthetic editor and disulfide example, see [Refine](refinement.md#using-the-development-build).

Open **Research → Dynamics**. Data stay in the app's local worker. Use only public or synthetic inputs. Save the current result before loading another one. Loading a study for comparison leaves its poses and original docking coordinates unchanged.

## Follow a hydrogen bond switch

1. Choose **350 K replay** in Dynamics. This opens the [saved three-water example](../examples/tutorial/Water-350K.json) at frame 32. It contains 101 frames over 0.5 ps in vacuum. Opening it rechecks the record and analyzes its coordinates without starting a simulation.
2. Watch teal **H1** at frame **32**. Its distance to the acceptor oxygen is 2.475 Å. Press **→** once to reach **33**. The distance grows to 2.556 Å, beyond the 2.5 Å cutoff, and the violet dashes disappear.
3. Click **40** to see the water turn. At **47**, amber **H2** is still just outside the cutoff at 2.503 Å. At **48** it reaches 2.450 Å and passes the other geometry checks too. The dashes return on H2. Both hydrogens remain attached to the same oxygen throughout. The change reflects water orientation.
4. Step with **←** and **→** or jump between milestones. Toggle **Label atoms** to clear the view. Use **Export pair CSV** for atom IDs, distances, angles and the two contact flags. Select **Back to analysis** for the other traces.

A violet line means the explicit donor, hydrogen and acceptor meet the [geometric criteria](#metrics-and-limits) in that frame. The worker uses the coordinates before rounding the displayed distances. H1 qualifies in 32 frames and H2 in 54. Neither qualifies in frames 33–47. The pair counts each qualifying frame once, even if two hydrogens qualify together. Here that gives **86/101 frames (85.1%)**. This describes the saved clip only. A single short vacuum recording cannot establish a temperature effect or an equilibrium population.

For another loaded trajectory or simulation with qualifying explicit hydrogens, choose **H bonds** and select a donor–acceptor pair. The milestones follow that recording. The CSV has one row per hydrogen per frame, numbered from one. `qualifies` describes that hydrogen and `pair_occupied` covers any qualifying hydrogen for that pair. Physical time stays blank when unavailable. The [replay checks](../tests/check_replay.py) use the saved coordinates and require no new dynamics.

## Compare two tryptophans

1. Choose **Fragments → CP-17 · 8P0T**. The three frames are the saved leading poses, in stored order. Read the seed beside the slider. No search runs here.
2. Turn on **Reference · teal**. Use the **Mapped scaffold** menu to select **Trp 1**, then **Trp 2**. Dim atoms provide context. Clear **Pocket** for an unobstructed ligand.
3. Go to frame 2, seed 17001. Click **Use current as baseline**, enable **Overlay · violet**, then select frame 3. Violet shows the saved baseline ligand. Teal shows only mapped experimental atoms. Drag to rotate, scroll to zoom and click **Reset view** to return.
4. Read the two RMSD traces. The baseline trace answers how far the selected atoms moved between poses. The reference trace answers how far those same atoms are from the mapped observation. Both use equal atom weights in the original receptor coordinates. No ligand fit is applied.
5. Open **Ligand contacts · 4 Å**. A nearby residue contributes once per frame even when several heavy atoms are close. Choosing a named ligand fragment changes the counts where available. The panel identifies the scope, including the whole-ligand fallback for manual selections. Click a residue to emphasize its atoms.
6. In **Element** view, select two atoms for a distance or three for an angle with the second atom as vertex. A second click on the same atom removes it. Select **Define fragment by clicking atoms** for a custom group. Export **Trace CSV** to keep the selection and baseline.

### Reading the saved example

RMSD to the mapped experimental reference in Å, rounded to two decimals.

| Seed | Trp 1 | Trp 2 | Phe | 44 mapped atoms |
|---|---:|---:|---:|---:|
| 17003 | 3.96 | 2.85 | 1.01 | 4.22 |
| 17001 | 1.38 | 7.17 | 7.79 | 4.91 |
| 17002 | 1.14 | 7.33 | 9.99 | 5.66 |

For seeds 17001 and 17002 the first tryptophan sits near its reference while the second is displaced by over 7 Å. Similar RMSDs to a reference can also arise in different directions. Use the baseline overlay to check agreement directly.

The [CP-17 audit](cp17-comparison.md) remains unresolved. The saved search omitted Thr1. The 44-atom correspondence allows the two phenyl labelings and omits six warhead atoms. No experimental RMSD is displayed for an incompletely mapped group. Agreement between searches uses fixed IDs and can be affected by equivalent atoms. These comparisons do not establish covalent pose recovery or binding strength.

**Imatinib · 1IEP** compares six saved leaders with fixed atom order, including repeats of the same seeds at different search efforts. **Current study · all** appears enabled for a loaded study with multiple poses. **Current study · N leaders** restricts repeated studies to rank 1 from each represented run. The tutorial has 30 ranks but only three leaders. A shared run, ligand preparation or seed can correlate results. Check missing or unsuccessful runs in the original study. The pocket depicts available residues within 6 Å of at least one included pose. Lines within a static residue are distance estimates for display.

## Explore possible protein motions

Choose **Flexibility → Build 1IEP mode → Play**. The default network has 274 Cα nodes. Select the pocket group to emphasize nodes within 8 Å of the saved ligand reference. **Single PDB** accepts one model containing 6–600 resolved protein Cα atoms. Check the assembly, missing residues and chains yourself. Rebuild after changing mode, cutoff or amplitude.

The anisotropic network (ANM) uses equal masses and unit harmonic springs between nodes within the selected cutoff. The lowest six rigid motions are excluded. The calculation checks connectivity, null modes and eigenvector residuals. A 48-frame sinusoid gives an imposed excursion in Å. Changing playback speed only changes display speed. A close Cα approach below 3 Å produces a warning. No all-atom collision calculation is implied. The Gaussian network (GNM) uses the square root of the diagonal of the graph Laplacian pseudoinverse, normalized to mean one. Its colors estimate relative mobility. Test sensitivity to cutoff and inspect neighboring modes, especially where eigenvalues are nearly equal. The [model notes and primary references](dynamics-feasibility.md) describe the assumptions. No solvent, ligand coupling or physical clock is present.

## Play coordinates from another program

Use **Trajectory → Open trajectory** for an ordered multi-model PDB. Each model must have identical atom order, serials, names, residues, elements and chains. Resolve alternate positions and insertion codes, use full occupancy and explicit element columns, and make molecules whole before importing. Only CONECT supplies bonds. The reader uses Å and assigns no elapsed time. Periodic imaging and trajectory conversion happen outside Oxiranyl.

To remove global translation and rotation, check **Align protein Cα to frame 1** before loading. This uses a proper least-squares rotation with at least three noncollinear Cα sites. Check the selection before interpreting a mobile domain. An optional unique ligand residue code enables contacts. Imported and simulated frames retain original coordinates separately from any aligned copies.

## Run a short local experiment

1. Choose **Simulate → Water demo**. This synthetic trimer uses rigid TIP3P waters in vacuum. Review the settings, confirm, then choose **Run short simulation**. No run starts from an edit, a file open or a replay.
2. The default 100 intervals of five 1 fs steps give 0.5 ps and 101 stored frames including time zero. Click **Play**. The ps value is simulation time. The fps control sets only playback speed.
3. Scroll to **Potential** and **Hydrogen bond candidates**. Select a candidate to mark the donor, H and acceptor. Click the plot to scrub. Select **Save JSON** to keep the result, then **Reopen JSON** to reload it without rerunning OpenMM.

**Prepared AMBER** requires an externally prepared nonperiodic ASCII prmtop with atomic numbers and a matching coordinates-only ASCII inpcrd. Verify identities, atom order, protonation, charges, force-field coverage and parameter provenance before running. Matching lengths cannot prove a match. Require explicit H. No periodic boxes, restart velocities, virtual sites, covalent ligand modeling or automatic PDBQT parameterization are supported. Specify one unique noncovalent ligand residue for cross-interface contacts. Keep the input pair separately.

The [OpenMM worker](../chemflow/dynamics/simulate.py) uses CPU, one thread, deterministic force accumulation, NoCutoff and rigid waters, with H-bond-length constraints for the AMBER system. Minimization stops at 100 iterations or the 10 kJ/mol/nm tolerance. The first saved frame follows this step. Seeded [LangevinMiddle](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LangevinMiddleIntegrator.html) uses friction 1/ps and a 1 fs step. Velocity initialization uses the requested seed plus one. See the [OpenMM guide](https://docs.openmm.org/latest/userguide/application/02_running_sims.html). Seeds do not guarantee cross-platform bitwise identity.

The short runs have no equilibration or production phase. Vacuum electrostatics and limited sampling can dominate behavior. Energy is an instantaneous system quantity. A contact fraction, stable RMSD or potential energy cannot establish affinity, equilibrium, residence time or selectivity. Large solvated complexes, CP-17 dynamics, checkpoint restart and scientific qualification remain outside this build.

## Metrics and limits

- RMSF is the square root of the mean squared displacement from each atom's mean position. A residue value pools its atoms' squared displacements. A group spread uses the same pooling. For poses this is dispersion across searches or ranks. For modes it depends on the imposed amplitude. The color scale runs from zero to the displayed maximum in that result.
- A hydrogen bond candidate requires an explicit N–H or O–H bond of 0.7–1.25 Å, H…O up to 2.5 Å, donor…O 2–3.5 Å and angle at H of at least 120°. Acceptors are limited to oxygen with one carbon neighbor or two H neighbors. The screen excludes same-residue and directly bonded donor–acceptor pairs and uses opposite sides when a ligand is specified. Incomplete connectivity can cause errors. Counts use all stored frames as denominator without decorrelation.
- The reader accepts up to 4,096 atoms, 1,201 frames and 360,000 atom positions. PDB text is limited to 24 MB. Prepared dynamics permits up to 2,048 atoms, 10–10,000 steps and at most 8 billion steps times squared atom count. A three-minute worker limit and **Cancel** protect the UI. A failed run leaves the previous result visible. No partial trajectory is saved.
- JSON includes atom and bond maps, named groups, coordinates, available reference and timing data, method settings, versions, checksums and analysis. Record and topology SHA-256 checks detect accidental alteration. Replay recalculates analysis and never executes saved settings. Hashes do not authenticate the author. JSON metrics use frame 1. CSV uses the chosen baseline, selected atom IDs and measurement picks, numbered from one. Unavailable values stay blank. A JSON file contains coordinates and should be handled accordingly.

## Verification scope

The bundled Apple Silicon worker pins OpenMM 8.6.1. Its wheel reports full version 8.6.1.dev-b399af4. The embedded revision matches the [8.6.1 source tag](https://github.com/openmm/openmm/tree/8.6.1). The [packaging script](../native/macos/library.sh) contains the wheel and license hashes. System Python is unchanged.

The explicit [local checks](../tests/check_motion.py) exercise synthetic systems, the two saved pose sets and the 1IEP Cα network. They include a closed-form harmonic energy and force, a 0.1% maximum relative drift threshold in a separate unthermostatted Verlet control, repeated CPU seeds, identity failures, disconnected and underconstrained networks, alignment, geometry thresholds and replay integrity. These controls test software. Parameter quality, biological predictions, convergence and independent validation remain open under the [validation gates](validation.md).
