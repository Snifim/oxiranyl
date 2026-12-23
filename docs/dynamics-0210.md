# Inspect a residue and follow ligand motion

Oxiranyl 0.21.0 · Mac build 47 · development candidate

## Start with a saved study

1. Open **Dynamics → Solvent MD → Local studies**. Open the batch, then check **Summary** for each run. Earlier studies with missing late NPT readings still carry that warning. Opening them leaves the saved coordinates intact.
2. In **Contacts**, choose **Any ≤4 Å**, **Polar**, **Packing** or **H geometry**. An outline marks the highest positive occupancy in each run, including ties. Click a temperature and seed heading to sort. **Top five** keeps residues in the top five of at least one run, including ties at the cutoff. A dash in this grid means zero hits.
3. Select a percentage for the run of interest, then **Inspect residue**. Clicking a residue name opens the inspector directly. You can switch residues using the menu above the inspector table. In **Compare in 3D**, hover over a heavy atom of a residue that contacted the ligand in this batch, then click to inspect that run.
4. Select a run in the table. The range below the table shows how much occupancy differed between seeds at the same temperature. A spread of 20 percentage points means, for example, 30% in one run and 50% in another. The observations within a trajectory can be correlated. Treat each run separately.
5. Click or drag the colored strip, pick a continuous stretch, or click a trace. **View sample in 3D** opens that saved sample even if normal playback skips it. **Focus contact in 3D** centers the closest recorded heavy pair when it is in the displayed periodic image. Both panes keep the same time. If the selected run was absent, it replaces A.
6. **Export report** includes the last loaded inspector, identified by its residue key. Samples in the app start at 1. Array and event indices in JSON start at 0.

## Read the evidence

- Each class counts a residue at most once per saved sample. Classes can overlap. Polar and packing filters show proximity. The hydrogen test uses an explicit donor, hydrogen and acceptor with donor–acceptor distance 2–3.5 Å, hydrogen–acceptor distance at most 2.5 Å and angle at least 120°. The strip counts any qualifying triple for that residue. The geometry plots follow the selected triple only.
- A switch is a change between consecutive recorded samples. A continuous stretch runs from its first to last observed hit. A single hit has zero observed span. A recording boundary can truncate an event. These spans cannot determine residence time.
- The nearest heavy pair can differ from the qualifying hydrogen pair. Backbone and side-chain counts classify the closest pair once per contact sample. The energy split uses all atoms including attached hydrogens. Direct Coulomb and Lennard-Jones terms in kJ/mol omit solvent, other periodic images, long-range PME corrections and entropy. They cannot establish binding free energy.
- χ1 uses the bonded N–Cα–Cβ–γ atoms named on the plot. For serine the fourth atom is OG. Alanine has no χ1. The signed angle wraps at ±180°. A jump across that boundary can represent a small rotation.

## Compare in 3D

**Fit both** frames the entire solute across the two runs in the input protein Cα frame. **Docking site** returns to the original ligand location. **Follow ligand** centers each moving ligand independently, which can hide displacement. Use **Fit both** and **Analysis → Migration** to assess displacement. **Independent cameras** separates rotation, zoom and pan. Turn it off to reuse A’s camera in both panes.

**Overlay A/B** draws the other run’s ligand with teal carbons at the same time. **Input pose** draws the starting ligand with violet carbons. **Centroid trail** shows one point per recorded heavy-atom center through the cursor. Migration measures displacement from the input heavy-atom center after fitting the protein. Ligand RMSD also reflects rotation and internal motion. A change of periodic image can cause a jump. These traces alone cannot establish escape, binding or a temperature effect.

## Choose an integration step

In **New batch**, select a duration preset. Changing the step preserves stage durations and sample times when that is possible. An incompatible custom schedule disables that choice. Existing studies retain their protocol on resume.

| Step | Use | Steps per 100 ps of sampling | Interval between pressure attempts |
|---|---|---:|---:|
| 1 fs | Default reference | 100,000 | 25 fs |
| 2 fs | Faster option with constrained X–H lengths | 50,000 | 24 fs |
| 4 fs | Experimental, requires explicit consent | 25,000 | 24 fs |

The experimental option transfers mass from bonded heavy atoms to give each solute hydrogen 3 Da. Rigid water stays unchanged. See [OpenMM’s discussion of heavy hydrogens](https://docs.openmm.org/latest/userguide/application/02_running_sims.html#heavy-hydrogens). Compare observables with the 1 fs reference before drawing conclusions. Altered masses can change kinetic behavior.

Progress, sampling and restart saves have separate schedules. The worker saves restart state at stage boundaries, at most every 5 ps during integration, and on timer or thermal pause. **Stop and keep checkpoint** can discard progress since the last commit. The display reports that interval. The [Mac compute comparison](mac-compute.md) still selects the backend using a 1 fs calibration.

## Evidence and limits

The [synthetic controls](../benchmarks/mac-021/controls.json) used a 15,085-particle helix and peptide system on an Apple M5 with the existing OpenMM runtime. The [device calibration](../benchmarks/mac-021/calibration.json) records the input hashes, runtime, device and force checks. The first sandbox attempt could not read Apple chip identification. The local rerun with hardware access completed on four CPU threads and single-precision OpenCL.

| Step | CPU ns/day | GPU ns/day | GPU energy range per particle, kJ/mol |
|---|---:|---:|---:|
| 1 fs | 12.50 | 101.91 | 0.000685 |
| 2 fs | 22.59 | 191.72 | 0.001203 |
| 4 fs | 38.54 | 350.84 | 0.002248 |

Timing used the median of three warmed 0.8 ps integration windows at a 350 K target. This excludes preparation, trajectory analysis and storage. A separate short constant-energy test measured the peak-to-peak range over 0.8 ps. Each device and timestep also underwent a checkpoint restart at the pressure-stage boundary, with 0.4 ps per preparation stage and 0.8 ps sampling at each target of 298 and 350 K. The temperatures were under-equilibrated. These checks cover execution, saved grids, mass conservation and gross numerical errors. They do not validate long-term stability, kinetics or accuracy on other systems.

The opt-in [benchmark script](../tests/check_solvent_021.py) accepts the app bundle, a fresh output directory and the explicit synthetic authorization flag. Run only with current project approval using the bundled Python in isolated mode. Independent review and scientific promotion remain pending.
