# Watch imatinib move in ABL

**Oxiranyl 0.16.0 · Mac build 40 · exploratory**

## First run

1. Save any open refinement. In **Dynamics → Refine → 1IEP dynamics…**, read the preparation details and choose **Open prepared complex**. This opens saved run 1, pose 1. The orange carbons belong to imatinib. The view starts close to the ligand and shows complete neighboring residues. Use **Fit assembly** for the whole chain, **All atoms** for more detail and **Hydrogens** to show the modeled H atoms.
2. Leave **Ligand** and **Pocket** selected. Check **Authorize one calculation** and press **Release & relax**. Wait for convergence and choose **End**. During relaxation the horizontal axis counts optimizer iterations. Rapid early changes do not represent a molecular speed.
3. Open **Short MD · after release**. Try **298 K**, **100 steps** and seed **42**. Authorize one calculation again and click **Run MD**. If disabled, return to the converged release endpoint with the same flexible residues and no manual preview. Check the status before trying another calculation.
4. Use **Pause**, the arrows or the slider to examine recorded positions. A 100-step example spans **0.050 ps** and stores 26 samples including the start. Changing playback speed only changes how quickly you see those samples. Choose **End** to edit the accepted result again.

To choose another starting pose, go to **Docking → Switch study → Imatinib · ABL · 1IEP**. Select the run and pose, then **Refine pose → 1IEP dynamics… → Open prepared complex**. Preparation starts from the original saved geometry. Save any manual changes first. Neither path runs a docking search or rescores a moved ligand.

## Follow one interaction

Open **Contacts** and choose **MET A:318**. Expand **atom pairs** and select **N ↔ N35** when available. N is the protein backbone nitrogen and N35 uses the saved ligand's atom numbering. The gold line and distance trace follow those same atoms. The nearest contact can switch to **O ↔ C34** in cyan. That switch changes which pair is closest. It does not mean the original atoms disappeared or a bond broke.

With **Grab ligand** on, drag an orange atom a small distance. The graph plots the fixed distance against the displacement of its ligand atom. This is a geometric preview. To see the protein respond, authorize **Minimize to target**, or enable **Authorize next drag to minimize on release** before dragging. Each move is limited to 2 Å. Use **End**, then **Release & relax** with fresh authorization to remove the pull before starting another trajectory. The pocket boundary restraints remain.

| Inspector readout | Interpretation |
| --- | --- |
| Fixed pair and any heavy pair | The first count requires those exact atoms to be within 4 Å. The second counts each sample once if any heavy pair for the residue qualifies. A change of nearest atoms between consecutive contacts counts as a switch. |
| MD occupancy · explicit H | A donor–hydrogen–acceptor triple can enter or leave the geometry window between recorded samples. Counts exclude transitions before the first sample and after the last. The current frame shows present or absent. |
| Residue energies | Direct Coulomb and Lennard-Jones sums include all atoms of the contacted residue against all ligand atoms in every sample, even when the residue moves away. Values are in kJ/mol. |
| Trajectory · sampled frames | Hover over the potential-energy histogram to read a bin. The potential includes boundary restraints. Means and population SDs weight each stored sample equally. |
| Ligand RMSD and atomic RMSF | RMSD compares ligand heavy atoms to the first MD sample. RMSF measures each atom about its own mean position. Both use the original coordinate frame in Å, so overall motion contributes. |

Select the **same released parent** in the result menu, keep the same settings and change the seed to **43**. Authorize and run MD again. Expand **Compare runs from this starting frame** to compare runs of equal length and flexibility. Keep temperatures equal for a seed comparison. **Save checkpoint…** retains one result, its history and the selected atom pair. **Save all branches** keeps sibling trajectories when the file fits the 15.5 MB limit. **Open checkpoint…** replays saved samples read-only.

## What the calculation supports

This is a short, nonperiodic, unsolvated model of one chain. It is useful for exploring local response, checking atom identities and inspecting sensitivity to a perturbation. A contact count measures sampled geometry. It cannot give an equilibrium population, binding affinity, residence time or evidence of a stable pose. The samples are correlated. No production benchmark or independent sign-off has been completed.

- The saved [1IEP structure](https://www.rcsb.org/structure/1IEP) supplies ABL chain A, residues 225–498, and the [STI](https://www.rcsb.org/ligand/STI) reference. The model preserves 2,229 deposited protein heavy atoms, adds terminal OXT and hydrogens, and omits waters, ions and other chains. Charged termini, reduced cysteines and neutral epsilon-protonated histidines (HIE) are assumptions. The protein has 4,411 atoms and the ligand has 69. The combined charge is −8 e.
- The [pinned tutorial SDF](https://raw.githubusercontent.com/forlilab/AutoDock-Vina/8eb40404f4f45608acb3b01427587ac049f27c1f/example/basic_docking/solution/1iep_ligand.sdf) supplies one protonated imatinib graph (+1 e). The preparation matches all 37 heavy atoms by element and position within 0.01 Å at the reference, checks connectivity and adds hydrogens to each saved pose. This choice does not establish the dominant protonation state. See the [Vina example](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html).
- [AmberTools](https://ambermd.org/tutorials/basic/tutorial4b/index.php) 24.8 supplies ff14SB for protein and GAFF2 with AM1-BCC charges for imatinib. The converged +1 calculation exported a total of +0.999002 e. [Equal-offset normalization](https://docs.openforcefield.org/projects/toolkit/en/stable/_modules/openff/toolkit/topology/molecule.html) added about 0.000014464 e per atom. GAFF2 includes estimated terms, including torsions assigned by analogy. LEaP reported the net charge and 13 close contacts involving hydrogens in the starting template. Check the relaxed geometry. A converged minimization cannot establish that the parameters are accurate.
- In **Pocket**, residues originally within 5 Å receive weaker positional tethers (150 vs 15,000 kJ/mol/nm²). The ligand is free of cursor forces after release. [OpenMM LangevinMiddle](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LangevinMiddleIntegrator.html) uses 0.5 fs steps, friction 1/ps, fresh velocities from seed + 1, CPU and no nonbonded cutoff. The work limit permits at most 398 steps for 4,480 particles. Vacuum electrostatics are particularly sensitive to charge.
- The hydrogen geometry screen requires explicit N–H or O–H, D–H 0.7–1.25 Å, D–A 2–3.5 Å, H–A ≤2.5 Å and D–H–A ≥120°. Supported acceptors are terminal carbon-bound O, water O and selected neutral STI nitrogen atoms. This limited screen can miss interactions.

## Reproduction record

The optional offline preparation script is [tests/build_abl.py](../tests/build_abl.py). With authorization, use a Python environment containing the project worker, RDKit, Gemmi and OpenMM, with isolated AmberTools on PATH. Supply the two files pinned in [public-inputs.json](../chemflow/public-inputs.json) and an unused output directory. The app only reads the packaged result. It stops if the hash changes or a saved pose fails the atom and coordinate checks.

```sh
PYTHONPATH=. python tests/build_abl.py 1iep.cif.gz 1iep_ligand.sdf build/abl-preparation
PYTHONPATH=. python tests/check_abl.py
```

Two local preparations produced the same SHA-256 for `abl16.json`, `59299f7688e4a124eee3b00ed26902d0605f22a38e5736102e76ab344442ad94`. The opt-in checks cover all 26 saved mappings, rejected mismatches, synthetic hydrogen geometry, release and two short trajectories from the same first pose, statistics and checkpoint integrity. Only a subset of poses underwent dynamics. The [CP-17 hold](cp17-comparison.md) remains in effect.
