# 0.98.0 · Keep diagnostic evidence with the project

Base bea10d965844c488e2277984f4ed09bce165c23a, tree d06f744690cd39dacd268612ec52a68f839ff285. Apple Silicon development build 63. This advances the [1.0 requirements](roadmap-100.md) for saved observations and reproducibility.

## Priority and scope

1. The original batch viewer screens phase readings and production traces. A project with the old index stores only the reported diagnostics. Give the worker enough information to check new links again without running a simulation. Preserve every scheduled run, missing reading, warning and failed status. Refuse inconsistent links before writing. Verify again on portable import.
2. In My Projects → Studies, show target, seed, completed sample count, late reading count, warnings and status for each scheduled leg. Show pending runs separately. Identify old summaries as historical. Keep source pose navigation and the retained original batch.
3. Bind each record to its plan, study and revision. Preserve the old schema and original bytes. No in-place upgrades, private inputs, coordinate or model downloads, new simulations, docking or scoring. This does not authenticate a producer or verify the underlying parameter package, positions, equilibration or binding. Preserve the 0.24 predictor and all scientific holds.

## Critique before implementation

* QA link098 identified a difference between the native checks and the Python index. A stale five-reading summary can outlive the records that support it. Include the exact phase schedule, observed readings and the seven production traces for each completed row. Reject malformed data before classifying missing readings. Label absent readings explicitly. Check identity even when values have the same average. Make the new summary format explicit. Preserve old summary equality in mixed snapshots and reject duplicate revisions.
* ML and statistics link-stats098 identified a threshold problem. Derive required flags from the production readings and density endpoints as well as the saved summaries. Test equality, small changes across a limit, non-divisible step schedules and equal half-window drift. A complete diagnostic record alone cannot support an inference about temperature or binding.
* Both read-only assessments are advisory and incomplete. The lead owns the edits. Use the existing Mac digest implementation for exact record bytes. Project workflows remain Mac-only. Preserve the lightweight project list and avoid serialization of full traces on each redraw.

## Acceptance and rollback

Test input schema, altered records, missing legs, duplicate steps, invalid values, stale mean, partial and pending status, bounded size and programmatic UI layout with invented data. Run the required software suite and locked native Mac tests. Freeze and repeat on the published source. Keep separately authorized scientific controls, reviewer checks and release authorization distinct. Retain the installed 0.95.0 app and verified backup until a replacement passes the authorized checks. The project database schema stays at 2. Older app versions cannot check new evidence. Preserve original snapshots and the registry separately before rolling back.

## Rechecks and software evidence

* QA link098-recheck found that the analysis worker appends a migration trace. Export exactly the seven required channels while retaining additional traces in the original batch. Exercise the actual Rust projection through the Python reader. Keep a separate, opt-in synthetic chemistry round trip for the packaged runtime.
* Statistics link-stats098-recheck and QA identified a mismatch for absent or null fields. Require the full field set for an existing diagnostic object. Late nulls can only give an incomplete result. Display unavailable warnings explicitly. Preserve the observed count separately from the original summary and check equality boundaries with a small guard against binary roundoff.
* These advisory reviews confer no authorization. Initial Mac native controls passed. After adding warning boundary checks, the native suite passed 191 with three ignored. Six Python module controls passed. The draft native-to-Python software fixture produced Recorded, Review flags, Incomplete diagnostics and Pending in that order. These checks run in memory with no user files, trajectory playback or science engine.

To repeat the software exchange on macOS, use the locked release test binary reported by Cargo. With OXIRANYL_DIAGNOSTIC_FIXTURE=1 run its diagnostic_evidence_bridge test with --nocapture and pipe its standard output to `python -B -S -m tests.check_diagnostic_bridge`. Retain both exit codes. Verify again on the exact published revision. A project archive and chemistry check requires separate scope.

## Hosted software check

Observed on bd10331fbaeb897f146360925889efb5d3f6a40f. The development branch had no push or pull request workflow runs on that revision. The validation workflow watched only main and codex/native-workflows. Extend this one existing software trigger to codex/integrated-research-0900. Preserve the current permission set, pull request coverage, existing Ubuntu runner, local interpreter and independent checks. Leave the Mac installer unchanged.

Engineering CI098 noted that the verifier also uses its output directory as a temporary home. Limit retained artifacts to the log, evidence record and twelve expected synthetic files. Check that the listed paths cover the normal outputs, exclude unrelated files and retain the core logs on failure. Verify the published push run and record any runner-specific failure. A hosted run provides a separate software environment only. It cannot grant independent review or scientific authority.

## Full registry recovery · 0.98.0 build 64

Base 23ce1f1d93f73fdf8809a5a9836c14f57d1b347a, tree 25f553276ad82fdd15abefe0843436e60ff00855. Build 63 passed local software checks twice and hosted run 52241451125 with the same two normalized report digests. Application backups omit the project database and a portable snapshot omits earlier revisions. Add an explicit local backup and separate recheck in My Projects. Preserve build 63 and the verified 0.95.0 rollback bundle.

* QA backup098 identified that an intact SQLite structure can contain a swapped revision, a stale project header or a missing historical source. Check schema 1 and 2 without migration, every consecutive revision including those beyond the recent 100, collection and reference structure, heads and all blob digests. No chemistry processing.
* Engineering recovery098 identified that catalog and dispatch can create missing databases and normal replies can discard UI drafts. Route registry actions separately, avoid initializing absent stores on catalog reads, and keep the backup controls available even without a selected project. Test preservation of selection and drafts. Both native assessments are read-only and incomplete.
* Use a bounded SQLite online copy of committed data under a read transaction, worker-owned filenames and private temporary files. Verify the closed copy before publication, refuse replacement, ignore partial copies and allow checking an earlier copy without touching the live registry. Exercise unavailable stores, incomplete history, archived projects, concurrent activity, corruption, publication failure and isolated manual recovery. Check real packaged operations with empty or invented data in temporary homes and retain all test outcomes.
* This is a same-disk recovery aid. Exclude external trajectories, model runs, personal files, cloud storage, automatic deletion and in-place restore. No schema migration, scientific evaluation, model promotion, private data access or installation is authorized by this specification. Keep the original folder separate during rollback. Consult the guide for version compatibility. Release remains subject to independent review.

### Recovery recheck

Advisory QA backup098-recheck found that a rehashed old revision with an empty project name could damage the project index on recovery. Both recovery and backup now require a usable header. Check distinct compound IDs and validate historical measurement fields in memory. The original table definitions and legacy field names were checked against e5fbe926612897ae0b1f65847d8a7f1c89cca951. The controls use invented records in these shapes. Compatibility with every real historical database remains unverified.

Engineering recovery098-recheck and QA identified the short interval when a published name and a temporary name can refer to the same file. Keep linked files ineligible and warn in Find copies. A user with a healthy live registry can create a separate copy. Verification checks the file identity across hashing and inspection. The UI points to Find copies after a timeout. Storage controls cover interrupted publication, concurrent copies, a write-ahead log with an uncommitted writer, an unavailable original, rechecking after a file change, timed-out copying and recovering the earliest of more than 100 revisions. An initial Rust compile failed on a missing egui import. Using the existing eframe import resolved it. The draft passed 29 project tests and 192 native tests with three ignored. Recheck the exact published source and the packaged worker in temporary homes before use.
