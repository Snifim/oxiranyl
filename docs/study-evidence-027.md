# Following a docking pose into Solvent MD

Oxiranyl 0.27.0 · Mac development candidate · build 53

## Find the source

1. In **Dynamics → Solvent MD → New batch**, use **Choose saved study…** and then **Open local study JSON…**. If a custom study is already loaded, choose **Return to open study**. To switch archives, save the existing results before using **Start another study…** in Docking. If a transfer is already in progress, finish it or use **Remove pose** to discard that setup first.
2. Select an original pose in a compatible Mac docking study. **Send to Dynamics** opens a copy for review. Alternatively, go back to **New batch** and use **Use selected pose**. Check the formula, run, pose and archive identifier. Replacing the setup clears unsaved settings and preparation. Cancel preserves them.
3. To find previous work instead, choose **Linked batches**. The match uses the full archive digest, pose ID, run, rank and formula. Only the first ten digest characters appear in the list. **Show all batches** brings back other studies, including entries retained for recovery. Opening the list never starts a run.
4. Open a batch. Under **Summary**, **Show starting pose in Docking** is available when the original archive is loaded and the source checks agree. The docking seed is the seed of the completed search attempt. The seeds in the run schedule belong to dynamics. If a link is missing, reopen the original archive. A different file with an identical formula or rank cannot substitute for it.

The two built-in examples remain available. Custom preparation still requires a mapped Mac study (schema 3), a supported complete single chain, and one supported noncovalent ligand. Review chemistry, histidines, parameters and warnings separately. An edit preview is a different state. The app does not turn a preview into a new docked pose. Use only public or synthetic material in this development environment.

## Read the Evidence page

Open **Solvent MD → Evidence** after loading a batch. The source and preparation check is separate from the run schedule. A saved batch may have complete traces even when its original archive is closed. A batch paused before its first completed run can still show planned rows, with starting pose verification pending.

| Display | Meaning |
|---|---|
| Recorded | The expected temperature, seed, time grid, core trace lengths and diagnostic fields are present and no screening flags were reported. |
| Pending | This planned run has no completed record yet. It can include work in progress. |
| Review flags | The recorded diagnostics include one or more screening flags. Read each reason. |
| Incomplete diagnostics | Required fields are unavailable, including older records missing late NPT readings. Missing readings stay missing. |
| Missing run, Run mismatch or Sample mismatch | The report conflicts with its declared completion count, ordered schedule or sample series. Preserve the source for investigation. |

**Export evidence JSON…** saves an index with the batch plan, source information, preparation warnings, scheduled and observed run details, diagnostic flags, available revisions and the exporting build. The original build can differ from the exporter. Keep the original study, local database and complete solvent report separately. The index cannot restore a trajectory. Hash matches detect changes and do not authenticate the author. The index contains identifiers and preparation information. Handle it with the same care as the study.

The [validation protocol](scientific-validation.md) is also available in **Validation** alongside the retrospective examples. A matching record makes a result traceable. It does not demonstrate convergence, binding, experimental pose recovery or predictive accuracy.

## Next decisions

1. Add a project record spanning imported molecule, chemical state, receptor, docking archive, pose, preparation and run. Preserve distinct stereoisomers and alternative states, original identifiers, edits and failures. Test recovery across save, restart, relocation and interrupted writes.
2. Link measured SAR results to those chemical identities. Preserve assay conditions, endpoints, qualifiers, replicate groups and provenance. Keep incomparable experiments separate.
3. Assess BBB changes using the [locked comparison plan](bbb-026-protocol.md) and unseen series. Report false positives alongside sensitivity, calibration and the fraction of cases that receive a prediction. Keep the current model until a candidate satisfies the agreed criteria.
4. Evaluate the contribution of MD separately using a blinded, paired comparison defined before outcomes are examined. Keep failed preparations and incomplete batches visible. Independent review and researcher authorization remain required for scientific claims.
