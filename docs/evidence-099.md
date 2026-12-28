# From a ligand to its saved docking and solvent records

Open **My Projects → Studies**, select one chemical state and choose **Check study links**. The check runs locally. It reads saved sources without starting a docking search or simulation. Selecting a different state, refreshing or changing the project invalidates the checked view.

The headline counts every pose and the subset with a saved MD link. Two links to the same batch count as two saved revisions of one batch. Link numbers follow registry order, which can differ from chronological order after import. A newer analysis can change a summary without adding a trajectory. Open the exact **Run · Pose · Archive** button and use **Linked batches** for current progress.

| Display | Interpretation |
|---|---|
| Docking seed | The search recorded in the archive. Failed, cancelled and skipped searches stay visible even when no pose was returned. |
| No saved MD link | No index for that exact pose is attached to this state. A batch might exist elsewhere. |
| MD seed | A scheduled solvent run at the indicated target temperature. Only completed rows have observations. |
| Pending | The saved snapshot has no completed record for this row. Its subsequent outcome is unknown. |
| Historical summary | The older format lacks the readings needed to repeat diagnostic checks. Treat its statuses as reported. |
| Incomplete diagnostics or review flags | Check the missing readings and listed warnings before drawing conclusions. See [the diagnostic guide](evidence-098.md). |

**Export checked report…** writes the same snapshot as a standalone HTML file with full archive, source, preparation and revision identifiers. The report excludes molecular files and trajectories. Keep the [portable project and registry backups](evidence-098.md#back-up-the-project-registry) separately. The general research report includes an inventory of saved result identifiers. Use Studies for rechecked pose and MD details.

If verification fails, the checked report is unavailable. Preserve the original files and compare with a verified project backup. Refresh to check a newer project revision. For very large histories use individual JSON exports. No link or checksum can authenticate imported scientific observations. Vina scores cannot establish affinity. Diagnostic checks cannot establish equilibration, convergence or predictive benefit from MD.
