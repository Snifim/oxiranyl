# Docking, interactions and refinement

**0.15.0 · build 39 · Apple Silicon development build**

For 0.16.0, use the [prepared 1IEP model](interactive-abl.md) to run short imatinib–ABL demonstrations directly from a saved pose. The instructions below describe 0.15.0.

## Watch a ligand move

1. In **Dynamics → Refine**, choose **Helix + ligand**. The full 24-residue synthetic helix and a Gly–Cys–Gly peptide appear together. Gold carbons identify the peptide. Turn off **Fit assembly** for a closer view. Drag empty space to orbit.
2. Leave **Grab ligand** enabled. Choose **Ligand** to move the entire peptide or **Atom** for one handle. Use **Side chains** or **Pocket** for a local response. Expand **Flexible residues** to limit movement to specific initial neighbors. The protein stays visible.
3. Check **Authorize next drag to minimize on release** and drag a gold-chain atom a short distance. Release the pointer. This authorizes one calculation. Alternatively, preview a displacement, adjust depth or turn a group in 2° increments, check **Authorize one calculation** and click **Minimize to target**. Each selected atom must stay within 2 Å of its previous position.
4. The worker reports provisional positions as it optimizes. A successful calculation starts playback automatically. **Pause**, **‹**, **›**, the slider and the speed button control the recorded samples. The marker in the energy trace follows the displayed sample. Choose **End** to return to the accepted coordinates. A target preview can stretch bonds and carries no energy prediction.
5. Select a residue in **Contacts** to isolate its nearest pair. Its identity can change when another atom becomes closer. The violet overlay tracks the immutable original. The camera and representation controls do not change the calculation. A surface is a snapshot of a stationary receptor frame and clears on receptor motion.
6. Authorize **Release & relax**. The cursor pull is removed. Boundary tethers depend on the selected mode. Confirm that the result converged, then choose **End**. In **Short MD**, set temperature, steps and seed. Keep the same flexibility, authorize once and choose **Run MD**. The display switches from iteration numbers to picoseconds. To run a replicate, select the same released parent and change the seed.
7. **Undo** visits the parent. **Redo** selects the latest child. Use the result menu to switch between sibling branches. Save before changing systems. **Save checkpoint** stores one endpoint, its replay samples and its history of interventions. **Save all branches** retains the tree if it fits in 15.5 MB. Reopen either read-only with **Open checkpoint**. Cancellation closes the calculation session and retains accepted results.

## Use a docking study

Select **Docking → Switch study → Imatinib · ABL · 1IEP** or open a completed custom study. Select a pose and choose **Refine pose**. This works from the shared Docking and Binding Analysis scene. The original study and score stay untouched. The new view takes the ligand, receptor, atom labels and available reference geometry from that pose. The saved ABL example represents chain A. The full setting fits the loaded model and does not reconstruct omitted chains.

Drag the ligand to review geometric changes, pin a contact or export a target. **Back to docking** returns to the study. Reopening Refine pose replaces the previous refinement session. The original Vina score always belongs to the original pose. A moved preview has no calculated energy.

### Physical calculations require a checked system

**Match AMBER** accepts an independently reviewed, noncovalent ASCII prmtop and coordinates-only inpcrd, with explicit H, unique atom names and the ligand occupying one uniquely named final residue. Enter that residue code. Check identity, protonation, stereochemistry, termini, retained components, order, charge, force field and nonbonded conventions before confirming. **AMBER pair** can also open a separate system without a docking comparison. Keep inputs public or synthetic.

The matched path requires a unique prepared heavy atom within 0.025 Å of each saved heavy position in the same coordinates. Protein atom names, residue names, element, ligand assignment and heavy count must match. Display-only extra sites are excluded. Prepared atoms preserve source indices and the matched atoms retain their original labels. A match alone cannot validate bond orders, parameters or protonation. A shifted or mismatched system stops. There is no built-in imatinib force field, automatic PDBQT conversion, parameter fitting or simulation of bond formation. The [CP-17 chemical hold](cp17-comparison.md) remains in force. Identifier checks cannot authenticate renamed files.

## Dock multiple receptor states

In **New study → Review**, verify each model and its corresponding rigid receptor. After both confirmations choose **Add reviewed state to ensemble**. Return to Protein, open another receptor state, keep the same ligand, preparation, Vina version, search settings and box, then repeat the review. The in-memory queue accepts two to four distinct receptor files. Verify a common coordinate frame before choosing **Dock ensemble**. Searches run sequentially. Every job rechecks its review hash. Cancellation, failure or an incomplete batch stops the remaining queue. Open and save each study separately. Double-click **Clear ensemble** only after saving.

The queue does not generate receptor conformations, align unrelated models or calculate a population-weighted affinity. Each result remains associated with its receptor. Source scores and saved attempts stay separate.

## Reading the numbers

- **Rigid** fixes the receptor at its parent coordinates. **Restrained** uses strong positional tethers. **Side chains** and **Pocket** weaken tethers for the selected side chains or whole residues within 5 Å of the original ligand. **All tethered** weakens them throughout. **Free** removes them. Strong and weak constants are 15,000 and 150 kJ/mol/nm² against the original positions.
- **Minimization** uses the [OpenMM reporter](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.MinimizationReporter.html). The graph shows the system potential including active external terms. Iterations may be unevenly sampled. Minimized endpoints must pass the finite, energy, bond geometry and supported stereochemical checks. The RMS force threshold is 5 kJ/mol/nm on mobile components. A convergence flag says nothing about global pose accuracy.
- **Dynamics** uses independent LangevinMiddle starts with a 0.5 fs step, 1/ps friction, 50–400 K and 20–2,000 steps, at most 1 ps. Seed + 1 initializes velocities. This nonperiodic CPU model uses vacuum electrostatics without a cutoff. It is a short demonstration. No equilibrium, stability, residence-time or affinity claim is supported. MD settings, actual step indices, sampled contact counts and explicit-H geometry are stored with the result.
- **Contacts** use the nearest heavy pair per residue within 4 Å. Kept, shifted, gained and lost compare this pair against the original. The Docking A/B tool separately compares complete sets of pairs by class. The H geometry screen requires explicit N/O donors and terminal carbon-bound or water O acceptors, D–A 2–3.5 Å, H–A ≤2.5 Å and D–H–A ≥120°. The MD report examines eligible triples across samples. Pinning reports proximity for the displayed heavy pair. Radius overlaps and polar proximity alone do not establish clashes or bonds.
- **Coulomb and Lennard-Jones terms** sum direct ligand–residue particle pairs for supported additive NoCutoff systems, using arithmetic σ and geometric ε mixing. They omit solvation, entropy, receptor deformation and ligand strain. Do not compare total energies across different restraints, atom counts or chemical states as affinity measurements.
- **Reference RMSD** uses saved heavy-atom correspondence and symmetry permutations when supplied, in the original protein frame without fitting. The geometric comparison uses fixed order when maps are absent. A manually displaced or reference-guided model is excluded from independent recovery claims.

## Architecture and verification

The Rust editor stores a source configuration, accepted branch nodes and a separate display cursor. The isolated worker owns the force field, double-precision positions and active restraints. Frames carry session, sequence, revision and base identifiers. The UI draws bounded float32 positions in Å, reuses GPU storage and builds the selected surface in the background. Calculations use nm. The pose snapshot and display wires cannot become a force field. Only pinned synthetic systems and reviewed AMBER pairs enter calculation mode.

The transport accepts one command at a time with a 120 s deadline, a 16 MiB message limit, up to 32 operations and a 100,000 atom-operation budget. Prepared inputs are limited to 8,192 atoms, 8 MB topology and 1 MB coordinates. The MD work bound is steps × atom count² ≤ 8 × 10⁹. The screen archive retains at most 121 samples and 360,000 atom positions per result. Preview traffic can be downsampled. Reopening never launches a calculation. Checksums detect accidental changes and do not authenticate submitters.

Use the [software gates](validation.md). With explicit scientific approval, the app's packaged Python can run tests/check_refinement.py and tests/check_complex.py with Resources/properties on its import path. The latter uses a synthetic file pair with arbitrary parameters strictly for the reader test. tests/check_ensemble.py takes an app bundle and a fresh output directory and runs two synthetic Vina searches. The packaged app flag --check-complex records 16 app-only Metal views in a fresh working directory.

Independent parameter qualification, explicit solvent and periodic boundaries, long trajectories, real-complex reference tests, further live interaction classes and held-out experimental benchmarking remain open. This build has no independent scientific approval.
