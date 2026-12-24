# Next work after the atom inspector

Proposal only. The 0.23.0 update preserves the docking protocol and offline BBB classifier. No docking or BBB evaluation was run for this update.

## Docking first

The current [docking protocol](../native/src/study/protocol.rs) groups poses and preserves original ranks. The [Dynamics handoff](../native/src/dynamics/solvent/handoff.rs) already identifies the source run, pose, score, docking archive and prepared system. Connect these views with a link from a dynamics result back to its exact starting pose.

- Use archive and preparation digests, receptor identity, ligand stereochemistry, protonation and atom mapping as match conditions. Show missing or changed inputs before enabling comparisons.
- Keep docking search seed and rank separate from dynamics seed and temperature. Show the family cutoff used when grouping poses. A regrouping should leave the source pose and original rank unchanged.
- Compare like-for-like starting poses across independent runs. Show contact partners, exact hydrogen geometry, torsions, translation and deformation beside equilibration and image warnings. Keep every completed replicate visible, including trajectories that leave the site.
- Evaluate pose recovery and ranking separately against a held-out experimental reference where chemistry and atom correspondence are verified. Report top-ranked and best-sampled recovery under a fixed protocol. Treat short dynamics as a separate observation. Keep unresolved covalent cases out of the comparison.

## BBB as a separate compound-level question

The [Mac classifier](../chemflow/local_bbb.py) uses a 300-tree Morgan fingerprint model with a fixed 0.50 cutoff. It reports an uncalibrated score, source-parent overlap and archived errors. Applicability remains unassessed. Repeated poses of one compound should share one chemical identity and one prediction record. A stable protein contact is insufficient evidence of brain penetration.

- Show the exact input structure, model digest, eligibility and overlap status alongside the score. Distinguish a withheld result from a negative call.
- Predefine a precision target and minimum coverage. Group related parents and scaffolds before splitting data. Choose any calibration, similarity limit and abstention band on development folds only. Keep the archived comparison frozen.
- Use a separate untouched evaluation set for the locked decision rule. Compare with the current rule using false-positive counts and rate, precision, sensitivity, coverage, calibration and uncertainty. Include withheld cases in coverage accounting and show subgroup sample sizes. Retain the existing rule if the improvement is unsupported.

New workloads, model changes and scientific claims remain subject to the [validation gates](validation.md).
