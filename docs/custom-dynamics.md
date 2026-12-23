# From a docking pose to solvent dynamics

Mac 0.19.0, build 44. Use public examples or synthetic inputs. This development workflow still needs independent review.

## Start with a pose

1. In **Docking**, complete or reopen a Mac study. Select a pose in Results and note its original run and rank. Close any atom-edit preview. A changed ligand needs its own docking study.
2. Choose **Send to Dynamics** above the viewer. Check the run, pose, molecular formula, formal charge and SMILES. Rotate the preview to check orientation. In narrow windows expand **Docked ligand in 3D**. The original docking record stays unchanged. Earlier solvent results remain in **Local studies**.
3. Review the protein and ligand states. Histidines default to HIE (ε protonated). Select HID (δ protonated) or HIP (both, +1) individually if justified. Other assumptions include charged termini, negative Asp and Glu, positive Arg and Lys, and reduced cysteine. The app uses your drawn ligand state and makes no pH or tautomer prediction. Stop if those choices are inappropriate.
4. Choose **Prepare complex**. This runs local parameter assignment. Check the closest heavy-atom distance, net charges, **Parameters and warnings**, and **Ligand atom types and partial charges**. An estimated or default force term deserves review even with zero LEaP warnings. **Edit chemistry** discards preparation. **Remove pose** returns to the two example systems.
5. Confirm chemistry review. Set salt concentration, temperatures, seeds, replicate count and duration. The solvent model is fixed to periodic TIP3P water with NaCl. The default pairs two temperatures at two seeds. Use **Quick check** to test the workflow. Explicitly authorize the batch and click **Start batch**.
6. Inspect **Summary** and the equilibration warnings first. Open **Prepared complex and docking source** for the retained identifiers. Use **Motion** for fragment displacement and atomic fluctuation, **Contacts** for residue and hydrogen geometry, and **Compare in 3D** for linked playback. See [analysis conventions](dynamics-0180.md) and the [solvent protocol](solvent-md.md).
7. **Stop and keep checkpoint** retains committed progress. In **Local studies**, open the run and authorize remaining work before resuming. A fresh minimization may be necessary if interrupted during setup. Keep the local study and the original docking archive. An exported JSON report contains the analysis and preparation summary. It cannot resume a run.

The development source also offers [Mac CPU and pause controls](solvent-md.md#mac-cpu-and-pause-controls-development-source) for custom and example batches.

**Imatinib · ABL** uses the previously prepared 1IEP model and matching run and pose. **Send to Dynamics** from a custom result uses its selected original docking pose, even when a different reference overlay is visible. Sending a new pose replaces any unsaved preparation choices.

## Accepted inputs

- A current Mac docking record (schema 3) with checked atom mapping. Both results-only archives and archives containing exact inputs work. Model rows represent coordinates in the original docking frame at 0.001 Å precision. Every receptor heavy atom must have been included in the PDBQT.
- One continuous, complete standard protein chain, 3–500 residues with a single alphanumeric chain identifier, consecutive numbers 1–9999 and up to 4,200 protein heavy atoms. The prepared solute must fit within 8,192 atoms and a 10 nm initial cube. This is a CPU workflow.
- One noncovalent organic ligand with 2–80 heavy atoms comprising C, N, O, F, S, Cl or Br, at most 220 atoms including H, absolute charge at most 2 and defined stereochemistry. The nearest protein–ligand heavy pair must be farther than 1.4 Å and within 6 Å. These cutoffs only screen gross input errors.
- No unresolved alternate locations, partial occupancies, broken chains, disulfides, metals, cofactors, covalent complexes or nonwater hetero components. The CP-17 adduct remains unsupported. Missing heavy atoms block preparation except terminal OXT, which is explicitly reported. The original waters and docking hydrogens are replaced. If the system depends on other components or states, stop. Do not strip essential chemistry to pass a check.

## What to verify

The worker rechecks the archive and raw Vina pose, canonical graph, atom types, charge, bonds and stereochemistry. RDKit adds ligand H. AmberTools 24.8 supplies GAFF2 typing, AM1-BCC charges, parmchk2 terms and an ff14SB protein topology. The worker checks convergence, the formal charge and both per-atom rounding budgets before applying a uniform ligand charge correction. It reports the original sum and offset. The prepared structure must match every original heavy atom within 0.001 Å. The saved parameter record and initial system are checked again on restart. Hashes detect changes but cannot authenticate an untrusted archive.

Custom fragment groups are connected sets of heavy atoms after cutting RDKit rotatable-bond matches. They can include single atoms or amide cuts. They describe motion in the protein frame. They have no assigned pharmacological role. Ligand N and O acceptors come from the mapped RDKit graph. Protein acceptors use the existing limited oxygen screen. Hydrogen geometry is a sampled geometric observation. Short runs, occupancy and pair energies cannot establish binding, affinity, equilibrium or a temperature effect.

## Local development checks

For an authorized local Mac development build, set `OXIRANYL_AMBER_PREFIX` to the existing isolated arm64 AmberTools 24.8 prefix before running the Mac packager. The local staging script checks the build identifier, copies the required tools, libraries and data, and writes a manifest for runtime verification. Without that prefix new custom preparations are unavailable. No AmberTools binaries are stored in Git. Distribution of third-party components needs separate review.

With approval, run `tests/check_custom_md.py` using the isolated packaged Python with the app's properties directory first on its import path. Supply a fresh output directory. Add `--public` to include bundled 1IEP with a synthetic ligand. The test PDBQT is a simplified software control with zero charges. It must never be used to interpret docking accuracy. The Mac app flag pair `--check-solvent --synthetic-dock-md` exercises the generated synthetic fixture in a fresh working directory containing only its `fixture.json`. Never use personal study directories for these checks.
