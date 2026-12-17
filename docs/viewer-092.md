# Oxiranyl 0.9.2 · Viewer and site selection

Build 30 appears below the sidebar zoom controls, in View information and in Guide. The build checks the version against the Mac bundle manifest.

## Seeing a contact

In **Docking → Imatinib**, choose run 1, pose 1. Select **Compare contacts**, advance B to pose 2, then choose **Wireframe → H geometry → A ASP 381**. Rose and mint identify A and B on the bonds and dashed guides. Oxygen stays red, nitrogen blue and sulfur yellow. Labels distinguish protein atom names from one-based ligand indices. Turn off **Atom labels in Wireframe** to inspect the geometry without text.

![Saved poses with atom labels](figures/mac-092-contacts.png)

Each row groups a residue and contact class. Each pose starts with its closest qualifying pair. Use the pair arrows to inspect other distances. **Draw all pairs** appears for groups with multiple pairs and up to 64 per pose. A contact export retains every qualifying pair regardless of these display choices.

One atom close to several neighbors can produce several dashes for one packing arrangement. They help locate alternate approaches or a potential clash. Counting dashes overweights larger groups and depends on the cutoff. They cannot establish distinct bonds, energies or affinity. [PLIP documents a related redundancy filter for hydrophobic contacts](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md). Oxiranyl preserves the raw pairs and simplifies the display. Check donor and acceptor assignments, hydrogen source, distance and angle separately. [The ASP 381 example](contacts-091.md) illustrates two poses with different partners. It does not establish simultaneous bonds.

## Surface and wires

Choose **Layers → Surface + wire** for a 30% surface. Or enable **Pocket wires** with Surface, Ribbons or Both. Each layer has its own opacity. **Wire settings** controls radius, width and optional sites. An opaque surface hides buried atoms. A wire represents a display connection based on atom names and geometry. The smoothed surface is a display envelope.

![Surface and pocket wires on Mac](figures/mac-092-layers.png)

## Locating a site

In **New study → Box**, filter the chain list and choose **View chain … in 3D** for an isolated preview. Chain names are case sensitive. Use **Residues** and search by name, number or a combined identifier such as `A:381`. Click a result or the model to use its residue’s Cα. Verify the label after a projected click. **Ligands & extras** lists excluded components with multiple heavy atoms and a usable center, largest first. Check identity and relevance before choosing a component. Additives and cofactors can appear too.

Selection restores the full receptor and fills X, Y and Z. Inspect the amber box, side length and counts of Cα atoms by chain. The counts flag possible neighboring subunits and can miss side chains. Filtering never changes the docking input. **Manual coordinates** remains available. Check the assembly and review the prepared receptor separately. This locates known sites and makes no prediction about an unknown pocket.

## Motion models under consideration

No dynamics engine or new scientific result ships in this change. The current isolated relaxation replay shows optimization iterations. They have no physical time axis. A sequence of docked poses is also unsuitable as a trajectory.

| Proposed level | What it could show | Assumptions and checks |
|---|---|---|
| Harmonic springs | A reversible displacement preview using U = ½ k (r − r₀)² | Choose a reference and display arbitrary amplitude. Test equilibrium, restoring force against energy differences and rigid translations. Cannot describe bond breaking or rates. |
| Elastic network | Connect nearby Cα nodes in a reference assembly and animate low-frequency modes of the Hessian | Small displacements near one structure. Audit disconnected components, rigid-body modes and sensitivity to cutoff and missing residues. No atomistic contacts or time interpretation. See [Atilgan et al.](https://pubmed.ncbi.nlm.nih.gov/11159421/). |
| Classical molecular mechanics | Minimize an explicitly parameterized system using bonds, angles, torsions, electrostatics and dispersion/repulsion | Check protonation, atom mapping, charges, parameter coverage, units, exclusions and energy/force agreement on references. A minimum describes one local configuration. See [OpenMM force terms](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html). |
| Atomistic molecular dynamics | Integrate forces with masses, velocities and defined boundary and temperature conditions. Analyze trajectory distributions | Record topology, compatible protein, ligand, solvent and ion parameters, integrator, step size, constraints, seeds and equilibration. Check numerical drift in an appropriate control, independent replicas, sampling uncertainty and held-out experimental observables. A fixed topology cannot model a new covalent bond. See [OpenMM setup](https://docs.openmm.org/latest/userguide/application/02_running_sims.html), [integrators](https://docs.openmm.org/latest/userguide/theory/04_integrators.html) and the [reproducibility checklist](https://www.nature.com/articles/s42003-023-04653-0). |

Start with read-only playback of verified trajectories, preserving atom IDs, periodic imaging, alignment, units, time metadata and input hashes. Label spring and network previews as illustrative. Keep any future simulation worker separate from the render thread and gate execution on explicit approval. Validation must target a defined observable for a specified system. No scientific promotion follows from passing rendering tests.

Sources consulted 2026-12-17. Software checks used the saved public display and synthetic fixtures only.
