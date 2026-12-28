# Research controls and release gates

The [0.90.0 controls and boundaries](research-090-spec.md) cover synthetic data handling and reporting. Form sensitivity, SAR screens and archived batch links cannot establish prospective accuracy, thermodynamic affinity or simulation convergence.

## Information boundary

Only public material, synthetic fixtures, software and approved public reports belong in this development tree. The path sits inside OneDrive. Do not use it for compounds under investigation, private raw data, methods, outputs, credentials, or links into confidential storage. The ignore rules only reduce accidental tracking. They cannot prevent cloud synchronization or access.

For later authorized private execution, a researcher should transfer only a reviewed, versioned software build and verified dependencies to institution-approved storage outside any sync root, agent workspace or accessible mount. Use a separate account or machine without agent access, external network access, synced browser profiles or shared logs. Set temporary files, output and backups to approved storage. Prefer the CLI there. Verify offline operation first with synthetic data. Never send structures, metadata, screenshots, filenames, crash reports or predictions back to this project. The local web server accepts file bytes over loopback and a browser may retain downloads. This development GUI has no institutional approval for private inputs.

## Release and promotion

Apply the [review and evidence contract](workflow.md#evidence-contract) to the exact candidate revision and scope. Retain independent controller checks and automatic independent review during transition. A release requires independent PASS. Scientific promotion also needs researcher approval, primary evidence, controls and uncertainty analysis. Changes invalidate affected approvals. No software check overrides a scientific stop condition.

## Evidence and execution records

For every approved study retain input source, access date, rights, byte hash, immutable raw copy, revision, platform, package and model versions, configuration, seed list, command, stdout, stderr, exit status and output hashes in its own permitted storage. Record failed attempts. Distinguish observations, literature measurements, modeling assumptions, working hypotheses, proposed calculations and executed predictions. Preserve sample identity, species, construct, assay conditions, units, uncertainty and censoring. Missing evidence remains unassessed.

## Acceptance sequence

| Gate | Required evidence | Stop conditions |
|---|---|---|
| Software | Repeat both synthetic formats in new directories. Compare original bytes, digests, ordered fields and both reports. Run negative controls. | Unexpected acceptance, overwrite, silent record loss, missing version or irreproducible output |
| Chemical identity | Independent chemistry review of reference graphs and a public round-trip panel. Check element identity, explicit/implicit H, formal charges, isotopes, aromaticity, bond orders, stereochemistry, protonation and mapping. | Any unexplained graph change or unresolved absolute configuration. RDKit sanitization alone is insufficient. |
| Receptor | Compare expected and actual assemblies, mature termini, chain namespaces, catalytic residue, modified residues, retained components, metals, water, missing atoms, alternate locations and frame before/after conversion. | Any residual reference inhibitor in a receptor-only export, missing essential component, ambiguous identity or frame shift |
| Covalent model | Verify product connectivity and stereochemistry against the experimental record, local density and literature. Document every imposed bond, cap, constraint and parameter. Verify topology, valence, charges and bonded terms independently. | Unsupported chemistry, uncertain ring identity, missing parameters or an imposed anchor counted as recovery |
| Benchmark | Define success criteria before testing. Keep development and held-out complexes separate. Report symmetry-aware heavy-atom RMSD on free atoms, interaction recovery, strain, clashes, seed variability and receptor sensitivity with failures. | Leakage, circular validation, inadequate sampling or missed negative control |
| Promotion | Frozen revision, controller evidence, independent PASS and researcher approval for the proposed scope | Missing records, outstanding dissent or any BLOCK or INCOMPLETE |

**Retained peptide regression.** Before future receptor preparation can enter production, require an automated component inventory keyed by assembly, chain, residue, atom and graph correspondence. Compare against approved retained and excluded component lists independently of PyMOL's protein classification. Include a retained peptide labeled as protein, an intentionally mismapped chain, a dropped modified residue and a shifted frame as failing fixtures. A clean export must pass. The [synthetic component checker](component-audit.md) tests these failure modes using supplied graphs. Independent source and export parsers, approval of the inventory, and a receptor exporter remain outstanding.

## Interpretation

A constrained reference pose can test local geometric compatibility. Fixed geometry, manual caps and steric penalties limit its scope. A clash from a retained ligand invalidates that preparation. Intramolecular MMFF energy can describe strain under a stated convention. It omits many receptor, solvent and entropy effects. Keep docking scores, interaction energies, force-field energies, binding free energies and chemical reaction energetics separate. Do not infer irreversible inhibition from a pose or quantitative selectivity from raw cross-receptor scores.

For published irreversible inhibitor data, record Kᵢ or K_I as actually defined by the authors, k_inact, k_inact/K_I, substrate and time dependence when available. Keep time-specific IC50, biochemical inhibition, cellular effects, exposure and therapeutic efficacy separate. Only measured outcomes support experimental claims. Neither a favorable prediction nor exposure alone establishes glioblastoma efficacy.
