# Oxiranyl 0.100.0 · Lab guide

Build 68 keeps the 0.24 predictor active. Use public or synthetic inputs only. The research comparisons in this version do not change a compound’s prediction.

## Reuse a pocket without entering coordinates

Start with **My Projects → Compounds**. Choose a chemical state and select **Dock in saved pocket…**. The button appears when the project has a saved docking study. If necessary, attach an archive saved with **Include exact inputs in study** under **Studies**. The archive contains unencrypted inputs. A project with one template selects it for you. With multiple templates, choose the intended receptor and box. In **Series study**, check each chemical state and then **Review preparation**. Nothing is launched until you review and authorize the listed searches. If the template is misplaced, stop and review the original box.

A single comparison can also start in a saved portable study. Choose **Use this pocket again…**. Save the displayed study first. This keeps the receptor and box and clears prior ligand input and authorization. A pinned visual overlay is separate from the recovery reference.

For a first study, press **⌘K**, search **Custom docking** and open a local PDB or mmCIF. A matching, reviewed rigid PDBQT remains necessary. The file model may differ from the biological assembly. Review partner chains, cofactors, protonation, missing residues and the prepared receptor before continuing. Every retained heavy atom must correspond to the source.

- **Protein** offers a subunit search based on mmCIF entity descriptions or PDB COMPND fields. Search by name, β5, b5, beta5 or an exact author ID such as `chain:L`. A missing or ambiguous mapping stays unnamed. Keep or exclude each chain. Filtering the list leaves the receptor unchanged.
- **Site** lets you choose a copy, browse the residues or anchor on a component or individual atom. A first observed threonine with an OG1 atom can be used as a geometric center. Verify the mature terminus, catalytic role and ligand coverage. A ligand in a different chain may define the site. The component stays excluded. Adjust the side or padding if needed. Centering a box cannot identify a binding site by itself.
- **⌘K → Inspect β5 copies** opens the deposited 8P0T example. Author L and Z map to label DA and FA. The deposited connection is at author Thr 2, label 1. These are related copies. The unresolved X5C adduct is for inspection only. See [the original evidence](tv20s-review.md). Do not substitute an isolated subunit for a verified receptor assembly.

## Follow evidence across a series

In **Series study**, pick states and optionally choose a measured observation as context. **Compare selected states** keeps the material, qualifiers, scope and assay identity visible. Missing values remain absent. A saved primary BBB result stays attached to the exact input state. Imported or unverifiable decisions cannot stand in for a local result. Expand a study to see individual attempts, family, score and linked dynamics. Choose a run and pose to return to the original coordinates. The context ledger checks the whole project before filtering selected states. Save the JSON for the displayed revision.

**Review preparation** allows up to 12 state × receptor × starting seed combinations, four templates and 36 searches. Embedding seeds 1700–1702 may generate equivalent coordinates. A search seed tests sampling. Neither changes the chemical state. Review the prepared identities, assembly, exclusions and box. Every launch rechecks the selection and project revision. The campaign does not inherit a reference ligand. A component-derived site still uses prior knowledge. Completed archives commit separately. After cancellation or interruption, refresh and review again. Exact complete matches are skipped. A receipt records attempted and pending combinations.

Scores are engine outputs in kcal/mol. Reference recovery at rank one versus any rank distinguishes ranking from sampling only within the specified protocol. Independent evidence is needed for affinity, prospective recovery and added MD value.

## Find a result

Use **Find ⌘K** for task names such as **saved poses**, **MD history**, **linked batches**, **BBB comparison** or **compare in 3D**. Contextual destinations appear when their inputs are available. Back and Forward revisit main pages while retaining current selections. They never restore an earlier project revision. Narrow panels use a labeled section menu.

**Dynamics → Solvent MD** offers optional full-system storage for new batches. Export all atoms creates a verified ZIP in the local SolventMD folder. Existing compact studies cannot reconstruct missing coordinates. The manifest records the build, plan, run order, complete runs, elapsed production time and source hashes. Check the incomplete flag and run/sample coverage before comparing. A complete run can still lack equilibration evidence.

The ZIP uses zero-based manifest indices and one-based filenames. Each sample includes raw unaligned particle positions in Å, little-endian float32 xyz triples in topology order, and three row-major periodic box vectors in Å, little-endian float64. Reimage whole molecules before analyzing displacement across boundaries. The archive lacks velocities and integrator state. Use original device-bound checkpoints for restart.

## BBB research comparison

Open **Validation → Data & evidence → BBB comparison**. Compare the same 132 development molecules in 108 groups, with 114 positive and only 18 negative historical labels. A deferral remains in the denominator for eligible recall and false positives. Scores on this previously examined set cannot establish independent performance or human exposure.

| Method | False positives / 18 | True positives / 114 | Deferred negative / positive | AUC | Brier |
|---|---:|---:|---:|---:|---:|
| 0.92 development comparator | 9 | 102 | 9 / 12 | 0.674 | 0.101 |
| Balanced logistic | 4 | 40 | 3 / 61 | 0.693 | 0.219 |
| Extra trees | 6 | 88 | 4 / 21 | 0.695 | 0.118 |
| Equal blend | 4 | 60 | 6 / 45 | 0.723 | 0.153 |
| Calibrated blend | 10 | 100 | 8 / 14 | 0.715 | 0.101 |

The blend ranked examples best by AUC. Its threshold decisions still missed 54 positive labels through deferral or a negative call. No candidate met the [development plan](bbb-0100-plan.md). See the [aggregate results](../benchmarks/bbb-balance-0100.json). Intervals use 10,000 paired group resamples of fixed predictions. The threshold for the 0.92 experiment differs from the installed 0.24 rule. A score band shown alongside an individual prediction summarizes previously examined B3DB labels. It cannot establish a calibrated probability for that molecule.

The [local metadata audit](../benchmarks/endpoint-0100.json) covers 2,759 assays and 1,331 publications. The 391 publications of interest for total ratios and 153 with unbound wording overlap by 15. These are source leads, with zero admitted observations. The next priority is adjudicated negatives with source linkage and comparable endpoints. Keep transport, passive permeability, total brain ratios, unbound exposure and pH-specific distribution separate.

## Verification scope

See [scope and advisory record](roadmap-0100-spec.md). Standard software tests include synthetic endpoint identity, leakage and arithmetic checks. The opt-in Mac check in `tests/check_series_0100.py` exercises the synthetic archive, preparation, eight short searches, cancellation, source annotations, stereochemical consistency, trajectory export and rejection of corruption. Only run with the authorized synthetic fixture and isolated interpreter. The standalone `benchmarks/cuda_qualification.py` checks a 216-particle synthetic system with OpenMM 8.6.1 when explicitly invoked with `--run-synthetic`. Its CPU and CUDA comparison includes fixed coordinates and same-device checkpoint restoration. Mac verification covers the CPU and unavailable-device paths only. No production speed or GPU equivalence claim follows.

Installation is for local development. Keep the verified 0.99.2 app backup. A failed installation check restores the previous bundle. Project records and running sessions are separate. The older app cannot read newly recorded full-trajectory batches. Keep both the new build and the study files. No formal release, external validation, model promotion or confidential use has been approved.
