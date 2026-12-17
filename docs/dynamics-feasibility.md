# Motion and molecular dynamics in Oxiranyl

**Decision for 0.9.3.** Keep this work at the feasibility stage. There is no dynamics engine, new runtime or trajectory calculation in this update. Start with playback of existing, reviewed trajectories. Consider an elastic network for a separate flexibility view. Evaluate a local OpenMM worker only after method, data and environment approval.

## What a moving picture could mean

| Model | Quantity displayed | Appropriate question | Limit |
|---|---|---|---|
| Illustrative spring | Displacement under a chosen restraint | Where did an edit move an atom? | The amplitude, time and damping are arbitrary. |
| Gaussian network (GNM) | Relative isotropic fluctuations and correlations | Which parts of an assembly are mechanically coupled? | Does not identify displacement directions. |
| Anisotropic network (ANM) and normal modes | Directions near one reference structure | Does a low-frequency direction open the pocket or alter a subunit interface? | Linear, local and sensitive to contacts, missing coordinates and boundaries. |
| Classical all-atom molecular dynamics | A time series under a specified potential and integration method | How variable is pocket geometry, water occupancy or a pose across independently initialized trajectories? | Limited by the potential, preparation and sampled time. Residence in a pocket cannot establish affinity. |

Never label interpolation between docked poses or a minimizer's iterations as elapsed molecular time. Use a persistent source label in the viewer, screenshots and exports. Keep original poses immutable. Display arbitrary amplitude as a scale factor, modes by index and trajectory time only when the file supplies a verified interval.

### Elastic models

For a spring with rest length d₀ and stiffness k, use U = ½k(d − d₀)². Forces follow −∇U. An illustrative damped oscillator m x″ + c x′ + kx = 0 is easy to draw but its fitted animation rate has no observed kinetics. See [Tirion's single-parameter analysis](https://pubmed.ncbi.nlm.nih.gov/10063201/).

For N residue nodes, initially one per resolved Cα, construct an undirected graph using a declared cutoff in the supplied assembly. Record atom IDs and edges and test sensitivity to the cutoff. In a GNM the graph Laplacian Γ has −1 for connected off-diagonals and node degree on the diagonal. Relative covariance scales with the pseudoinverse Γ⁺. [Bahar et al.](https://pubmed.ncbi.nlm.nih.gov/9218955/) describe this approximation.

For an ANM, use U = ½ Σᵢⱼ kᵢⱼ (|rᵢ − rⱼ| − dᵢⱼ⁰)², counting each edge once. Construct the Hessian H at the reference, with off-diagonal blocks −kᵢⱼ uᵢⱼ uᵢⱼᵀ for unit edge vectors u, and diagonal blocks equal to the negative row sum. Solve M⁻¹ᐟ² H M⁻¹ᐟ² v = λv. Equal masses are a simplifying assumption. Remove rigid translations and rotations and flag disconnected or underconstrained assemblies. A rigid, connected nonlinear network should have six such zero modes. Additional near-zero modes require investigation. Animate ±a M⁻¹ᐟ²v about the reference, with a visual amplitude limit and explicit collision warnings. Uncalibrated eigenvalues rank modes without giving experimental rates. See [Atilgan et al.](https://pubmed.ncbi.nlm.nih.gov/11159421/).

Full dense diagonalization scales cubically with matrix dimension. For 10,000 nodes a 30,000² double-precision Hessian alone needs 7.2 GB. Prefer CPU spatial indexing, sparse edges, matrix-vector products and a few low modes. Keep eigenvectors off the GPU until drawing. Test numerical residuals, invariant subspaces for degenerate modes, disconnected inputs, translations and rotations. Never silently remove neighboring chains to fit memory. Cα networks have no side-chain rotamers, solvent, ligand chemistry or calibrated ligand restraints.

### Classical dynamics

A common fixed-charge model is

    U = Σb ½kb(b−b₀)² + Σθ ½kθ(θ−θ₀)²
      + Σφ,n Kn[1+cos(nφ−δn)] + Uimproper + Ucorrection
      + Σi<j [4εij((σij/rij)^12 − (σij/rij)^6) + ke qi qj/rij]
    mi r″i = −∇i U

This is a schematic. Each parameter set specifies its conventions, combining rules, 1–4 scaling, exclusions and corrections. Solvation, long-range electrostatics, periodic boundaries, constraints, integration, timestep, thermostat and barostat change the model or ensemble. Require a reviewed protonation and tautomer assignment, termini, stereochemistry, charge, bond topology, missing residues and atoms, waters, ions, metals and any covalent links. A docking PDBQT alone is insufficient to reconstruct these inputs. Stop on any unresolved identity or missing parameter. Ordinary fixed topology cannot describe bond formation or cleavage. Keep CP-17 covalent chemistry on its existing hold.

| Candidate | Parameters and portability | Hardware and cost |
|---|---|---|
| Amber family and Amber engines | [ff19SB](https://pubmed.ncbi.nlm.nih.gov/31714766/) for protein and a compatible small-molecule treatment such as [GAFF](https://pubmed.ncbi.nlm.nih.gov/15116359/). Review charges, torsions, water and ion pairing. | CPU implementations exist. [Amber GPU PME](https://pubmed.ncbi.nlm.nih.gov/26592383/) establishes a CUDA path. An Apple GPU cannot run CUDA. Check distribution terms separately. |
| CHARMM family and CHARMM engines | [CHARMM36m](https://pubmed.ncbi.nlm.nih.gov/27819658/) and [CGenFF](https://pubmed.ncbi.nlm.nih.gov/19575467/) form a second candidate family. Review penalties and validate missing or highly uncertain ligand terms. | CPU and accelerator implementations depend on the build and supported terms. See [CHARMM at 45](https://pmc.ncbi.nlm.nih.gov/articles/PMC11492285/) and [BLaDE](https://pmc.ncbi.nlm.nih.gov/articles/PMC8626863/). No local Mac timing claim. |
| OpenMM as an engine | [OpenMM 8](https://pubmed.ncbi.nlm.nih.gov/37986730/) can run compatible parameterized systems. Choose and verify one force-field family at a time. Cross-check per-term energies and forces against the source engine before production use. | Enumerate installed [platforms and precision options](https://docs.openmm.org/latest/userguide/library/04_platform_specifics.html). Start with CPU/reference controls. CUDA, OpenCL and HIP availability is build and hardware specific. [Metal development documentation](https://docs.openmm.org/development/developerguide/08_metal_platform.html) describes Apple Silicon support and precision constraints. Verify the actual distribution before promising acceleration. |

For scale, 100 ns with a hypothetical 2 fs step requires 50 million steps per replica. Saving 100,000 atoms every 10 ps for 10,000 frames uses about 12 GB for raw float32 coordinates alone. Water and ions can dominate an assembly. Neighbor lists reduce short-range cost and PME typically scales as N log N at fixed density. Benchmark on approved systems before quoting speed. Do not compete with interactive Metal rendering for unbounded GPU memory.

## Implementation order and gates

1. **Read-only trajectory playback.** Define a versioned local manifest with topology and trajectory hashes, stable atom map, frame/time units, cell, periodic imaging, alignment selection and provenance. Check synthetic rotations, unit conversions, frame counts and corrupt maps. Stream a bounded buffer, cache selections, support cancellation and reject topology changes. Apply display transformations only to copies.
2. **Exploratory flexibility.** Compare a two-node analytic spring and small rigid controls before considering sparse ANM. Keep an entire assembly for intersubunit modes. Report sensitivity to graph cutoffs and missing nodes. A pocket-distance trace along a mode is a hypothesis for inspection. Hide ligand motion unless its coupling model is specified.
3. **Approved offline worker pilot.** Run outside the UI in a separately pinned environment with explicit resource limits, cancellation, restart checkpoints and immutable inputs. Define energy and force tolerances before evaluation. Check finite differences, conserved-energy drift in an appropriate unthermostatted control and ensemble behavior. Record engine, device, precision, parameter files, seeds, initial states and failures. Require independent review for each supported combination. Never start a simulation on a drawing edit.
4. **Research qualification.** Predefine independent replicas, controls, burn-in, convergence and stopping rules. Analyze pocket distances, water residence definitions, backbone-aligned ligand displacement and interaction occupancy with explicit denominators, autocorrelation and uncertainty across replicas. Separate drift of the protein from displacement of the ligand. Compare against held-out relevant measurements. Stable RMSD, contact frequency or a single trajectory cannot establish binding free energy, residence time or selectivity. Follow the [MD reproducibility checklist](https://pubmed.ncbi.nlm.nih.gov/36918708/) and [project gates](validation.md).

Every step after this assessment requires a new scope decision. No simulation, parameter download, model installation or performance measurement was performed.
