# Oxiranyl 0.160.0 · Following a result back to its source

Apple Silicon development build 84. [Scope](roadmap-0160-spec.md) · [Site selection](evidence-0153.md) · [Validation limits](validation.md)

## Choosing evidence

* **Saved studies.** Earlier docking files open for inspection. Reusing a pose for an edit requires the verified ligand from a portable v3 study. Opening a similar ligand in Workspace cannot establish that link. If a file claims inputs that its format cannot verify, reopen the original archive. Retain the originals when reviewing alternate coordinates.
* **Dynamics.** Inspect the observed, missing and flagged seeds before reading a difference. Descriptive values can remain visible for incomplete batches. The paired temperature comparison requires the full schedule and clear diagnostics, including agreement at the late NPT boundary. A missing or inconsistent saved mean invalidates grouped reconstruction. The JSON export records the review in `groupReview` version 2. Check the retained per-run evidence if a summary is withheld. The display may thin snapshots to fit the response. The stored analysis grid is unchanged. Matched seeds alone cannot prove independence or convergence.
* **SAR.** Development checks require predictions for at least 80% of each of three or more scheduled series. The report distinguishes called series, adequately covered series and resamples without any calls. Macro MAE weights represented series equally. An omitted series supplies no error estimate. The remaining checks on prediction error and ranking still apply. Meeting a coverage threshold cannot establish prospective validity.
* **BBB.** The form comparison identifies the local scores used and the reasons for exclusion. A newer import cannot displace a local result. A missing or unverified result is not a negative. A width requires at least two eligible scores. These are correlated raw scores with no weighting by pH. The 0.24 predictor remains primary. Check identity, similarity and fit overlap separately.
* **Worksheet.** Keep the denominator with every percentage. Check identity flags before using mass-based quantities. Native CSV exports retain the existing fields and add the review columns. A measured result and a percentage of plan answer different questions. In tables with inequalities, sorting uses reported bounds. Bounds alone cannot order the underlying measurements.

## Working locally

**My Projects** remembers pending create, duplicate, practice and import requests. If the reply was lost, retry the same operation with the same inputs. An already committed request reopens the current revision. Acknowledged requests can be repeated deliberately to create separate copies. If receipt cleanup fails, check the catalog first.

**Structure Library** holds an unsaved draft per record until the window closes. Save before closing. Going offline pauses queued downloads. An active transfer may finish. Retry paused transfers individually when back online. Exports describe saved metadata.

**Recovery** allows one background write at a time. A failed write can leave only an older copy available. Export important work independently. Large studies still require serialization in the interface process. An application backup does not contain a backup of your projects.

These controls improve software checks. No new docking, dynamics, BBB evaluation or training supports this build. The existing scientific holds and independent review requirements still apply.
