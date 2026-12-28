# 0.99.2 · Project recovery and exports

Base 80d30fc7ccaccac6cf746779602f6ac26ba35f76, tree 02ead2cb9e1d545a3649948826c7521bcd13d0c9. The user approved Mac installation after software checks with a verified 0.99.1 backup and the current session open. This update uses temporary software fixtures only. No private registry, chemistry jobs, model runs, new datasets or schema migration.

## Decisions before implementation

QA advisor labrecovery found that a matching checksum could hide an invalid collection on recovery and a confirmation could survive a revision change. Reject invalid history before promoting it. Apply common collection, state, identifier, observation and source checks on recovery and backup. Preserve legacy rows on disk and the existing upgrade backup. Tie confirmation to the project, displayed head and target. Test rollback on an invalid collection, a broken link, an observation conflict, a missing blob and a changed head.

Engineering advisor labexports found signed descriptors exported as text, zero-based record numbers without their display equivalent and cancellation ignored for queued responses. Keep signed numeric fields machine-readable. Preserve formula protection on text, existing column meanings and the original record index. Add a one-based column. Discard cancelled success before any preview, analysis or save action. Check late cancellation for each supported operation.

Both advisors used pinned source 5159e322. The only intervening change centered the fictional decision matrix. The parent integrates the fixes and tests on Mac, verifies a clean source repeat and the packaged workers, and retains local rollback. The 0.24 predictor and release and research holds are unchanged.

## Recheck and acceptance

The signed cLogP text defect and invalid history promotion reproduced in temporary fixtures before the changes. QA labrecovery-b and engineering labexports-b reviewed the working diff. They found missing filename, suffix, descriptor and result metadata checks that could leave recovered rows unusable. Require those types and links, reject unknown result kinds and non-Boolean import flags, and preserve compatible v1 rows. Recheck with the actual packaged worker modules on temporary registries. The expanded 25 storage checks pass locally. Native tests cover version-bound confirmation and queued cancellation. The two new Python tests are required in the explicit software roster. Independent review remains outstanding.

The prior 0.99.1 development bundle was checked against its frozen revision and byte-compared to the signed backup. No change to its predictor, clinical or research scope. Use the previous bundle for application rollback. Keep project data backups separate from application rollback.
