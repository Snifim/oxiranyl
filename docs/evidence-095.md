# Oxiranyl 0.95.0 · receptor selection and evidence

Build 60 is a Mac development build. Use public or synthetic material only. The [prior guide](evidence-094.md) covers comparison design and assay readiness.

## Check the receptor before setting the box

1. Open **Docking → New study → Protein** and choose a local PDB or mmCIF. Confirm the file model. **Receptor chains** lists author chain IDs, residue ranges and counts.
2. Choose **Keep** or **Exclude** for every listed protein chain. Look up the original assembly and bound components. A reference peptide may be recorded as protein. Exclude it when it occupies the site being studied. If a chain contains both receptor and reference, stop and resolve that ambiguity in the source.
3. Select **Apply chain selection**. Check the retained structure in the viewer before choosing the site. Reapplying a different selection clears the previous prepared receptor, box and review. The original file stays unchanged.
4. Load the reviewed rigid PDBQT in the original coordinate frame. Every retained heavy atom must match by chain, residue, name, element and position within 0.02 Å, even outside the box. An excluded chain cannot contribute hydrogen atoms. Use a single character for each retained chain in PDBQT.
5. Save a study with inputs if you need source reconciliation on reopen. These files contain unencrypted coordinates. A portable record rebuilds the selected model from its original input and compares the inventory and receptor. A results-only record can check internal consistency only. The chain inventory is under **Study record**. To reuse an older portable study, review the original chains again.

The author chain is the unit of selection. File labels alone cannot establish receptor purity. This does not generate biological assemblies, validate bonds, infer protonation, reconstruct missing atoms or classify cofactors. Ambiguous polymer segments sharing an author ID may need upstream separation. Nonprotein components remain outside the protein representation. Do not infer that a receptor with missing essential components is suitable. Existing restrictions on covalent chemistry remain in force.

## Trace the original pose

A project evidence link records the archived pose and reported preparation ID. Recent exports must report the force-field description, histidine assignments, parameter terms, warnings, runtime digest and software versions. The index cannot reconstruct the full parameter package. Check the original system in **Linked batches**. Older partial metadata remains historical. A matched link alone cannot establish equilibration, affinity, kinetics or improved pose recovery.

## Interpret deferrals

Open **Validation → Data & evidence → 1.0 readiness → How deferrals can hide errors**. This compares two invented examples with eight eligible cases each, including four negatives. In the mixed example one former false positive became negative, one became uncertain and a new false positive appeared. Four cases received calls. Abstaining on all eight produces zero false positives, zero coverage and undefined precision. Both fail the coverage and recall rules.

These examples exercise reporting arithmetic. The primary BBB predictor remains 0.24. No independent data were scored. See the [custody requirements](bbb-rehearsal.md) and [1.0 evidence requirements](roadmap-100.md).

## Reproduction

Run `python tests/verify_phase1.py` from the repository root. The separate Mac parser test uses the packaged interpreter with `-I -B tests/check_mac_receptor.py`. It constructs a synthetic two-chain file and reuses archived tutorial output. It never invokes the search engine or prepares a new ligand. The optional invented comparison uses `python -B -S -m tests.check_bbb_rehearsal -v`. Scientific workloads require separate authorization. Software checks do not replace independent validation.
