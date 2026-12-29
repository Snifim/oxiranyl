# 0.160.0 · Evidence continuity and performance

Base 94d4fdc0e14fdc1bc4a549a6008133d84f16a2b7, build 84. Follow one result from saved input through selection, comparison, report, retry and recovery. Preserve immutable studies. Keep older displays readable and require verified portable data to reuse. Additive local schema changes must tolerate prior databases. Keep original files and the 0.153 app available for rollback.

## Audit scope

01. Archives · Restore older studies as view-only
02. Dynamics · Give every run one eligibility decision
03. Library · Keep a preview, its details and edits on the same record
04. Worksheet · Label the yield denominator in each edition
05. Worksheet · Carry unresolved identity warnings into exported rows
06. Projects · Make retry safe after an uncertain write
07. SAR · Count series that actually received predictions
08. Dynamics · Make the exported summary contract explicit
09. Structures · Apply equivalent checks when replaying a coordinate choice
10. Archives · Reject lossy numeric tokens at file boundaries
11. Validation · Protect entered results and avoid rescoring every repaint
12. BBB · Show exactly which forms contributed to the range
13. BBB · Verify neighbor identity separately from similarity
14. Viewer · Use one depth range for rendering and picking
15. Navigation · Use one study-switch rule across all entry points
16. Library · Define what Offline does to pending transfers
17. Build · Use one resource list for staging and verification
18. Build · Align source provenance with every packaged input
19. CI · Exercise the native interface on integration changes
20. Recovery · Move slow checkpoint writes off the UI thread
21. Projects · Bound manifest retention during archive lookup
22. Viewer · Reuse the pose cloud when only display style changes
23. Dynamics · Share one byte budget across playback requests
24. Tables · Avoid measuring unchanged cells on every redraw
25. Tables · Name the sort rule for censored values
26. Navigation · Keep unavailable commands discoverable and history reversible
27. Architecture · Separate file formats from application workflows
28. Architecture · Split transaction orchestration from project actions
29. Architecture · Break large Rust screens at decision boundaries
30. Maintenance · Remove ambiguity without a repository-wide rewrite
31. Viewer · Tie field geometry to the complete input
32. BBB · Reuse fixed reference fingerprints only if process lifetime allows it

## Acceptance and boundaries

Prioritize 01–07, then reader, interface and packaging parity. Use a stable request identity for writes and fail closed on conflicting input. Keep previous summaries inspectable, distinguish raw values from eligible comparisons and retain warning reasons in exports. Test loss of response, stale selection, malformed numbers, partial schedules, underrepresented groups, clipping and invalidation. Exercise hot paths with offline invented records and the existing bundled public examples. Retain only optimizations that preserve outputs. Do not weaken independent file checks or rewrite unrelated files for style.

Use existing tools only. Run Python gates, Rust software checks, browser controls, Mac fixture and package checks and compare the verified backup before one development install preserving the current session. Use exact revision for publication and controller submission. No new docking, dynamics, model evaluation, training, downloads or private inputs. The primary 0.24 predictor, scientific holds and independent release gate stay unchanged.

## Critique decisions

The QA review found legacy Workspace fallback and races between delayed saves, clear and restore. Require portable v3 for reuse and drain writes before transitions. Keep receipt storage compatible with historical backups. Test retry with a changed payload. The graphics review identified stale Library callbacks, waiting transfers and mismatched marker clipping. Guard selection generations, pause waiting jobs and share display limits. Science flagged zero-call series, incomplete grouped exports and imported forms shadowing local evidence. Report coverage by series, exclude flagged contrasts and state which local record contributes. These are engineering controls. No promotion or independent performance claim.

## Integration decisions

* Second advisory wave on the working implementation. QA identified a race between receipt cleanup and reuse. Serialize both under one file lock, publish fully written receipts with atomic rename and surface cleanup and rotation failures. Only verified portable ligand data can start editing.
* The scientific adviser identified missing means, unrepresented series and historical form reports. Require the saved means as well as matching traces, reject pooled-only gates and render missing historical inclusion fields as unavailable. No model selection or performance inference.
* The interface adviser identified return-to-record races and unreachable width reset. Guard delayed imports by selection and navigation, retain newer drafts, refresh saved metadata and expose the width reset in compact mode.
* Keep requests immutable across the worker boundary. Dispatch controls the SQLite transaction. Archive resolution, measurement preview, attachment, state changes and revision publication have separate checks. Receipt identifiers use the existing first revision so earlier backups remain readable.
* The Rust checkpoint writer owns bounded serialized bytes and publishes only completed writes. Fingerprinting, encoding and small layout updates still run on the interface thread. Manual and shutdown transitions drain the writer.
* A desktop prediction launches a fresh worker. Defer persistent reference caching. Use deterministic top-three selection with reference order breaking ties. No inference timing was authorized. No private query cache.
* Three ambiguous negating assignments are corrected and checked in native CI. Limit formatting changes to touched code. Review existing lint debt and the future compatibility of the locked block crate separately.

## Repeatable checks

Run `python tests/verify_phase1.py`, the locked native binary tests and the Node checks listed in the validation workflow. `python -I -B -S tests/check_performance_0160.py` compares retained Python allocations with an intentionally materialized control. The table test counts text measurement calls across unchanged draws. Neither control measures overall UI frame rate.

The Mac packaging path records the target, compiler, SDK, lockfile, input manifest and source epoch. Run the resource inventory against the clean Git revision. Keep the manually staged development app separate from any distributable disk image. Preserve the exact source, controller status, failures and backup comparison in the development delivery record. Windows, public distribution and independent scientific replication are outside this check.

## Frozen pocket replay

The 0.152 protocol stopped on the first changed file in 0.160. The six pinned chemistry modules have changed, including shared validation and the additional review checks. Preserve the original lock and predictions. The 0.153 backup at the base revision reproduced the historical run. The separate [compatibility manifest](../benchmarks/nearby-replay-0160.json) retains all reference, algorithm and runtime pins and identifies the new worker sources. The [comparison](../tests/check_wire_0160.py) requires all 12 cases and every saved prediction field to match, with each source lock verified separately. It also requires the eight complete display responses to match the original replay byte for byte. Six primary searches and two repeat searches supplied these responses. This measures compatibility on existing examples and supplies no new accuracy evidence.
