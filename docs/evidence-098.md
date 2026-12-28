# Oxiranyl 0.98.0 · Reading a saved diagnostic record

On Apple Silicon, choose the original docking pose and its saved batch under **Dynamics → Solvent MD**. Review **Evidence** and link the batch to the matching state in My Projects. In **My Projects → Studies**, each new link lists the planned temperature, seed, production sample count, late NPT count and saved warnings. The batch still owns the coordinates and playback. **Reopen source pose** returns to the docking pose.

| Status | What the record supports |
|---|---|
| Pending | That scheduled run has no completed record here. It contributes no observations. |
| Incomplete diagnostics | The run has a production trace but lacks a usable diagnostic summary or all five scheduled late readings. A stored summary cannot fill a gap. |
| Review flags | The trace and summary passed consistency checks. Review the listed warnings before interpreting the run. |
| Recorded | The saved fields passed consistency checks and the record contains no flags. This cannot establish equilibration or convergence. |
| Inconsistent diagnostics or a run or sample mismatch | Resolve the disagreement using a copy of the original study. The project rejects an inconsistent link. |

**Historical summary** identifies an earlier index with no retained scalar traces. Its statuses come from the existing report. Opening it never adds measurements or upgrades the record. The project will reject an attempt to link the same batch revision twice. Keep the old link and the original database.

## What is checked

The Mac exporter writes `oxiranyl-study-evidence/2`. Each completed leg has a UTF-8 JSON string in `screenRecord` and a SHA-256 digest over its exact bytes. The reader matches the study key, view revision, plan, ordinal, temperature, seed and diagnostic fields. It validates all seven scheduled production traces including time, temperature, pressure, volume, density, potential and RMSD. It recomputes the temperature mean, offset, change between equal halves and scheduled late NPT statistics. For odd sample counts the central reading contributes to the mean and is left out of the half comparison.

NPT readings must be ordered and belong to the same run. Only the scheduled 60%, 70%, 80%, 90% and 100% readings contribute to the late summary. An absent late window stays incomplete. The observed count is shown even if a retained summary reports five. Warnings are checked against the stored numbers and the recomputed temperature and density changes. The reader allows an absolute numerical difference of 0.000001 for summary comparison and a roundoff allowance of 0.0000000001 at the recomputed warning cutoffs. A phase shorter than 50 ps, a mean offset beyond ±5 K or a late density change over 2% in magnitude requires review. These are software screening rules.

The reader checks again during portable snapshot import. New project links have a limit of 1,200,000 UTF-8 bytes. Earlier links keep their 256,000 byte limit. Retain separate backups of the project registry, portable snapshots, original docking archive, local batch and parameter package. Versions before 0.98 cannot verify the new format.

Local consistency cannot verify who produced a record or detect coordinated replacement of all copies. It cannot establish matched starting states, independent sampling, affinity, kinetics or better pose selection. See the [protocol](scientific-validation.md), [sampling limits](evidence-097.md) and [1.0 requirements](roadmap-100.md). The 0.24 BBB predictor stays primary. No new training, independent outcomes or simulation results accompany this update.
