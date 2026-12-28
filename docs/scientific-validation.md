# Oxiranyl scientific validation protocol

Revision 2 · 0.28 development · Public or synthetic material only. This document defines checks. Its presence confers no approval or scientific result.

Revision 2 updates independent review routing only. Scientific criteria remain unchanged.

## 1 · Define the question before opening outcomes

For each proposed study, freeze the question, population, exclusions, unit of analysis, independent groups, endpoints, reference method, controls, sample size rationale, tolerance, missing-data policy and decision rule. Record who holds the external outcomes. Reserve them until the code, inputs, predictions and protocol hashes are locked. Amendments need a new revision, a reason and a fresh assessment when outcomes have informed choices.

Keep software correctness, chemical correspondence, numerical reproducibility, experimental agreement and prospective performance separate. Record a status, evidence and reason for each. Missing evidence remains unassessed. A failed check blocks its dependent conclusion. No average score can cancel a failure.

## 2 · Preserve identity

Keep immutable source bytes and record number, versioned molecular state, ordered atom map, stereochemistry, charge, bond orders and explicit changes to hydrogens. Link each receptor to its assembly, retained components, chain identifiers, atom inventory and coordinate frame. Never match by filename, formula, rank or compound number alone.

For a custom docking batch require agreement on the archive, output, receptor, model and ligand digests, state and atom correspondence. Require one exact original pose with its run, rank and score. Require a separate preparation digest and agreement with the batch plan. A matched record establishes provenance only. It cannot verify that a starting chemical state is appropriate. Keep an independent chemistry review for any experimental claim.

## 3 · Check software and numerics

Repeat both public software fixtures in fresh directories. Check byte hashes, indexed records, units, reports and exports. Exercise wrong structures, swapped mappings, duplicated pose IDs, missing records, stale selections and cancellation. Require explicit failure with no unintended overwrite. For saved batches verify the run schedule, completed prefix, temperature and seed pairs, sample counts, diagnostics and retained warnings. Opening a record must never authorize computation.

Before a numerical comparison specify the observable, units, analytical or independent implementation, precision, tolerances and restart expectations. Distinguish exact serialization checks from stochastic agreement. Report failures and device differences. Matching the same engine tests the interface. It supplies no independent experimental evidence.

## 4 · Docking and dynamics

Evaluate sampling and ranking separately. Predefine the symmetry-aware heavy-atom RMSD convention in the receptor frame, recovered-pose cutoff, number of poses, physical plausibility checks and test structures. Report top-ranked recovery and best-sampled recovery over the same eligible complexes. Keep chemically unresolved cases outside the assessment and list their reasons.

For any claim that dynamics improves pose selection, freeze docking alone, minimization and an independently specified trajectory-based rule before revealing experimental coordinates. Use the same pose pool, comparable systems and fixed compute budgets. Prespecify treatment of missing or failed trajectories. Report paired differences with uncertainty over independent complexes or families. Never select the best seed after seeing the reference. No combined score is approved here.

Distinguish preparation, equilibration and production. Preserve one row per scheduled temperature and seed, including incomplete runs. Report all warnings. Review equilibration, autocorrelation, effective sample size, uncertainty across independent replicates and sensitivity to the analysis interval per observable. A count of saved frames is not an independent sample size. An empty warning list cannot establish convergence. Neither a stable trajectory nor an isolated pair energy establishes affinity.

## 5 · Assays and prediction

Use the separate SAR and BBB protocols for endpoint-specific targets. Preserve original units, bounds, time, species, assay, replicates and sources. Keep measured values, calculated descriptors and model predictions distinct. Separate training, selection, calibration and independent evaluation by study and chemical family. Keep every failure or deferral in its declared denominator.

SAR requires verified identities, assay comparability, negative controls, independent series and performance beyond the declared baseline. BBB requires paired decisions, calibration, coverage and a comparison at matched sensitivity and coverage. No model change follows from a retrospective score alone. Human brain exposure, efficacy and safety remain unassessed.

## 6 · Release and prospective verification

Archive input and output hashes, revision, environment, protocol, hardware, seeds, run settings, failures, uncertainty, denominators and reproducible commands. An evidence record is an index. Retain the original archive and local trajectory store. Hashes detect changes but cannot authenticate untrusted inputs.

Freeze the revision for independent controller checks and automatic independent review. Release requires independent PASS. Scientific promotion additionally requires researcher approval. Prospective claims require a blinded assessment on previously unseen measurements. Confidential work requires a separate institutionally reviewed environment outside this development tree.

## References and companion protocols

- [Project validation gates](validation.md) and [review workflow](workflow.md)
- [SAR assessment](sar-protocol.md) and [locked BBB protocol](bbb-026-protocol.md)
- [MD reproducibility checklist](https://www.nature.com/articles/s42003-023-04653-0)
- [PoseBusters](https://pubmed.ncbi.nlm.nih.gov/38425520/)
- [OECD QSAR assessment framework](https://doi.org/10.1787/bbdac345-en)
