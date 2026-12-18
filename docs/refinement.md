# Interactive refinement and fixed products

See the [0.15.0 combined workspace guide](combined-workspace.md) for the new Docking handoff, streamed playback, reviewed systems and updated limits. The 0.11.0 workflow below is historical.

## Starting architecture

Audit base `5becf0bc579c18bc0e058206c0b5efb6286d5f14`, Apple Silicon. The previous handoff describes an older branch. There is no connected Glass assignment or review on this work.

```mermaid
flowchart LR
  App[main.rs and navigation] --> Jobs[jobs.rs one-shot JSON]
  Jobs --> Study[mac_study and study_record]
  Jobs --> Motion[chemflow/dynamics]
  App --> Viewer[view and chemistry]
  App --> Movie[dynamics and movie]
  App --> Editor[variant and document]
  Viewer --> GPU[render and mesh]
  Movie --> GPU
```

The app coordinates selection, camera and asynchronous job dispatch. Document edits already make copies, but their undo record is one source and the force-field preview concerns an isolated ligand. Study files retain original coordinates and maps. Movie constructs another array of f32 positions while retaining JSON for export. Display graphs may lack stereo and orders. Rebuilding triangulated spheres and uploading vertex buffers each frame scales with atom count. The existing one-shot process uses bounded jobs and has no persistent context. Rebuilding Python and OpenMM for each pointer movement would put startup cost on the interaction path.

## New boundaries

```mermaid
flowchart LR
  UI[Dynamics and Validation] --> Editor[Refinement editor and history]
  Editor --> Core[Immutable graph and reference frame]
  Editor --> Render[Camera and cached GPU draw]
  Editor --> Manager[Session transport]
  Manager -->|bounded requests| Worker[Isolated local worker]
  Worker --> Relax[OpenMM minimization]
  Worker --> Scan[Fixed-product torsions]
  Editor --> Archive[Checkpoint and provenance]
  UI --> Analysis[Pose and contact analysis]
  Analysis --> Validation[Identity and recovery gates]
```

Keep the docking job path and trajectory formats intact. A dedicated session owns its selected system, original and derived frames, history and command state. Rendering consumes a disposable copy. The compute manager owns the child process. The simulation engine owns parameters, coordinate units and context lifetime. The validation layer reports availability of evidence independently of interactive geometry. Study export owns the portable record. Do not promote a display graph into a force field.

## Using the development build

The window, sidebar and toolbar are opaque in both appearances. Protein surface, ribbon and thermal cloud opacity remain independent.

1. Choose **Dynamics → Refine → Unlinked peptides**. Two synthetic Gly–Cys–Gly peptides load without a calculation. Chain A represents the surroundings. Chain B has gold carbons. The outlined sulfur is the initial handle.
2. Leave **Grab B** on and drag a visible B atom. **Atom**, **Residue** and **Ligand** change which targets move together. Drag empty space to orbit. Use the depth buttons for 0.1 Å steps along the camera axis. **Clear** drops the preview. A geometric edit may stretch a bond. Only the target changes during dragging.
3. Choose how chain A responds. **Restrained** uses strong tethers throughout. **Cys side chain** weakens the tethers for the central cysteine side chain. **All** weakens them throughout A. No atoms are removed. Hidden hydrogens still participate.
4. Review the displacement, stiffness and region. Check **Authorize this synthetic calculation**, then click **Minimize to target**. The optimizer starts from the last accepted coordinates. Review the residual force, objective trace, molecular and restraint terms, distances, displacement and explicit hydrogen geometry. A finite result may still miss tolerance. The trace represents iterations, with no physical time axis.
5. Authorize **Release & relax** for a new minimization with the cursor force fully removed. Environmental tethers remain. Compare the final geometry with the violet original. **Undo**, **Redo** and **Restore original** select states without running the worker again. Editing from an earlier result replaces its redo path. Save a checkpoint first if retaining both branches matters.
6. **Save checkpoint** keeps the current accepted result and intervention history. **Open checkpoint** displays the result read-only. A new example, a cancelled calculation or a worker failure requires a fresh session before further calculation. Save before switching. The refinement example is separate from Docking, the opened ligand, saved studies and trajectory playback.

**Fixed product** is a second synthetic system. Authorize **Scan torsions** to rank a grid of 72 arrangements of two peptides with one pre-existing disulfide. Browse the ten lowest total potentials. The two offsets rotate B around the S–S bond in 30° steps and around its S–Cβ bond in 60° steps. A and both sulfurs keep their positions. The displayed B displacement excludes its sulfur and adjacent Cβ. No experimental reference enters the search. The starting model, restrained coordinates and geometric proximity cannot establish pose recovery. The search has no reaction step, affinity estimate, receptor sampling or automatic product preparation. It accepts no imported targets.

### Interpreting validation

**Validation → Public pilots → CP-17 → Inspect the X5C discrepancy** records a chemical hold. Export its evidence separately from the three saved noncovalent comparisons. The [comparison record](cp17-comparison.md) explains why those misses cannot establish how a covalent protocol would perform.

In **Validation → External panel → Try reranking**, one of three planned synthetic trials passes at rank one. A second has a pass at rank two. The third is missing. The supplied alternate scores choose both valid poses, reaching the two-of-three ceiling for these returned candidates. The original method’s case verdict remains separate. This arithmetic exercise uses invented scores. It does not demonstrate an independent scoring model.

Use the [frozen manifest](../examples/validation/rerank.json), [SHA-256](../examples/validation/rerank.sha256) and [ranked records](../examples/validation/rerank-poses.json) as a schema example. Freeze method, version, units and direction before evaluating alternateScore on each unchanged pose. Exact ties retain input rank. A geometric miss among returned poses cannot distinguish a search failure from later filtering. The external criteria include the original identity, geometry, recall, strain, clash and stereochemistry checks. In **Current study** the ceiling applies only to reference RMSD when available. A recurring family by itself supplies no reference accuracy.

For covalent panels, supply the complete imposed index list in fixed. The evaluator checks anchor coordinates within 0.001 Å and excludes them from all permutation RMSDs. The case product object declares state fixed-product, anchors in the same order as fixed, and lowercase SHA-256 fields topology, atomMap, parameters, density and independentReview. Each pose repeats productTopology and passes a separate linkage check. Fingerprints are declarations, never proof of authorization. Legacy panels without a product object remain numeric comparisons only. Names identifying CP-17, X5C or 8P0T block the product panel. This check cannot authenticate renamed data. No panel enables simulation or releases a chemical hold.

## Method and data contracts

The [synthetic graph generator](../tests/make_refinement_fixture.py) records a deterministic embedding seed, explicit hydrogens and zwitterionic termini. Each system is constructed separately from the pinned synthetic source. There is no comparison of energies between graphs. The product graph lacks both thiol hydrogens, has a disulfide edge and an initial S–S separation of 2.038 Å. This is a software fixture without independent parameter qualification. The [GOLD guide, section 5.6](https://www.ccdc.cam.ac.uk/media/Documentation/GOLD_User_Guide_2020_1.pdf#page=52) motivates explicit linkage bookkeeping. This implementation does not reproduce GOLD scoring.

The [ISOLDE study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6096486/) and [ChimeraX tool documentation](https://tristanic.github.io/isolde/static/isolde/doc/api/restraints.html) inform the separation of cursor targets, restraints and the displayed model. The current implementation uses [OpenMM custom forces](https://docs.openmm.org/latest/userguide/theory/03_custom_forces.html) and [L-BFGS minimization](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LocalEnergyMinimizer.html) with the bundled CPU platform, one thread, deterministic forces, explicit hydrogens, ff14SB, no cutoff and no solvent or periodic box. No integration steps run. Electrostatics in vacuum can dominate.

For distance r in nm to a target and a = 0.1 nm, the per-atom energy is

    U = k/2 min(r,a)² + k a max(r−a,0)
    F = −k min(r,a) (x−target)/r

The force is zero at the target. A tiny squared-distance regularizer avoids a singular derivative. The supported k is 100–4000 kJ/mol/nm², or zero on release, with maximum force 400 kJ/mol/nm per atom. Chain A harmonic supports use 150 or 15000 kJ/mol/nm² against initial positions. ΔE comparisons require the same topology, target and restraint definitions. Divide kJ by 4.184 for kcal. The objective sums physical, boundary and cursor force groups. Stop after at most 1500 iterations or engine termination. Report convergence only at a final RMS Cartesian force ≤5 kJ/mol/nm. Reject nonfinite coordinates, implausible bond changes, inversion at either Cys α center, excessive displacement, energy increase or force-cap failure. The limited geometry screens do not establish valence or stereochemistry for other systems. [Hydrogen bond criteria](dynamics.md#metrics-and-limits) apply only to accepted frames.

### Graph, frames and transport

- A topology revision is the SHA-256 of the canonical graph, including assembly, role, chemical state, input hash, stable chain, residue and atom labels, source indices, formal charges, source stereo tags and ordered bond endpoints. A bond is identified by its two atom IDs within the revision. Frame hashes cover canonical Å positions. The synthetic graph has no aromatic rings. Docking and document records retain their own validated graphs and authoritative orders. There is no automatic transfer from display wires, PDBQT or an editor preview to OpenMM.
- Rust owns a separate editor, camera, disposable f32 display copy and bounded history. Python owns the f64 coordinates, partial charges, context and force parameters. Convert Å to nm once at the OpenMM interface. Screen deltas are inverse rotated, divided by screen scale and limited to 2 Å. Changing topology starts a new worker, removes prior forces and invalidates calculations. The topology layer here is local to this workflow. Migration of all legacy data models is future work.
- Isolated packaged Python runs with -I -B. A version-1 envelope carries sid, strictly increasing seq, op and topology revision after open. Open selects one of two closed fixtures. Minimize names a base frame hash, indices, displacement, stiffness and region. Scan accepts only the fixed product. Both require an explicit confirmation. Replies echo identity and contain a checked frame or terminate with an error. No file paths, dynamic imports from requests, arbitrary force expressions, server or network transport.
- One outstanding command, 256 KiB per line, 25 s client deadline, up to 32 calculations, 54 or 56 atoms. Cancellation drops the child and response channel. The app retains accepted geometry. Reopen starts a separate session without replaying commands. Saved results carry software revision, input, parameter and output hashes, event lineage and step-free iteration counts. Checksums detect accidental changes. They cannot authenticate a provider. No production restart or velocity state.
- Small frames use newline-delimited JSON. A 56-atom binary f64 frame would occupy 1344 bytes before headers. For larger systems evaluate a bounded ring of little-endian positions with explicit dtype, atom count, revision and sequence. Reject malformed lengths before allocation. Keep existing trajectory limits of 4096 atoms, 1201 frames and 360000 atom positions until stress-tested. No silent truncation.

## Verification and next work

Run the routine software command from the root. The additional synthetic OpenMM checks and app regression require specific authorization. The latter covers real egui pointer input, minimization, release, checkpoint readback, torsion search, restoration, cancellation and the two validation views. Use a new directory for captures.

    python tests/verify_phase1.py
    cargo test --offline --locked --release --target aarch64-apple-darwin --manifest-path native/Cargo.toml -- --skip all_saved_poses_draw_with_valid_indices

With explicit approval, use the app's Python with -IB, add only its Resources/properties directory to sys.path and execute tests/check_refinement.py via runpy. The application regression switch is --check-refinement. The tests cover signed force gradients, saturation, energy accounting, finite geometry, restoration, fixed topology, rejection of stale requests and the restricted input set. The skipped native check exercises real saved MMFF terms outside this test scope.

1. Resolve X5C with the depositors and independent chemistry and map review. Predeclare a blinded, separate covalent panel with atom maps, stereochemistry, negative controls, alternative receptor states, free-atom RMSDs, rank and contact recovery. Require controller review. No scientific promotion from the synthetic pair.
2. Migrate verified topology adapters incrementally. Before accepting real systems, compare against independent reference energies and gradients for matched states, terminal patches, protonation, waters, metals and neighboring subunits. Evaluate compatible protein and ligand parameter families (AMBER ff19SB with a qualified GAFF2 or OpenFF workflow, CHARMM36m with CGenFF) with explicit parameter and mixing-rule checks. Test solvent, periodic electrostatics, constraint residuals and sensitivity to mobile boundaries separately.
3. Add torsion handles, true fixed atoms, staged release and explicitly authorized continuous relaxation. Later add steered dynamics with physical-step events, initialized velocities, checkpoints and a distinct equilibration and unrestrained phase. Measure energy drift, temperature distribution, occupancy autocorrelation and replicate uncertainty against independent controls.
4. Measure p50/p95 input-to-display latency, frame time, mesh upload, worker transfer, iteration throughput and peak resident memory separately. Vary scene size from the small fixture to whole public assemblies after approval. Test long runs, worker interruption, memory ceilings and cancellation. Treat 60 FPS and 50 ms as targets. Compare Apple Metal rendering and OpenMM CPU separately, then evaluate available OpenMM devices and NVIDIA CUDA on supported hardware. Evaluate instanced geometry, spatial picking and independently refreshed surfaces before raising budgets.
