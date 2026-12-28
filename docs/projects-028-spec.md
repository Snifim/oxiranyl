# 0.28.0 · Unified molecular projects

Base 52cf29e13e5397e6624056cabd48bfefe5b3f3c9 · tree b23b6701da7a0beabc605afd831eea5482d44833 · 0.27.0 build 53. Supersedes the timing of the 0.28 entry in the [earlier roadmap](roadmap-025.md). Keep the responsive dynamics and platform tasks in the backlog.

## Goal and acceptance

A researcher can close the application and return to the exact molecule, measurement and docking pose without sorting through files named fixture.json. Keep original data, separate chemical states and distinguish measured values, model outputs and exploratory studies. Mac first, existing Rust UI and isolated Python, no new runtime dependencies or models.

- P0. Local project creation, editing, duplication, search, archive and recovery. Immutable source bytes shared by digest. Separate stable identifiers for projects, compounds, states and derived artifacts. Preserve record order, explicit edits, alternate imports and history. Reject stale and partially valid writes. Never overwrite a project on portable import.
- P1. Search and compare compounds. Move selected states between the registry, Workspace, properties, existing BBB and docking workflows. Preserve the raw source of every supported format. Keep versioned coordinates and explicit parent relationships. Store verified custom docking archives and resolve exact archive and pose from a saved solvent batch. Keep large trajectories in their original checkpoint store, and explain missing dependencies.
- P2. Capture measured endpoints with assay context, qualifiers and original units. Validate and preview CSV before committing. Preserve the existing primary BBB decision with all withholding and uncertainty fields. No automatic conclusions about potency, permeability, binding or exposure.
- P3. Provide narrow and wide layouts, interaction tests, offline Mac checks, instructions, a verified backup and rollback. Keep existing files and recovery copies readable. Defer unsupported chemical interpretation, unsupervised compound merging, biological inference, new engines, SAR fitting and confidential use.

## Critique and decisions

The user supplied the scope before implementation. Two waves used native profiles with read access limited to public tracked source at the base above. The lead checked the findings. The common acceptance rule is zero silent record substitutions, unauthorized computations or destructive imports. No advisor acted as reviewer.

| Assignment | Finding and disposition |
|---|---|
| architecture028 · engineering | Unknown Jobs replies fall into custom docking. Use an isolated channel, bounded payloads, SQLite transactions, content addresses and optimistic revisions. Keep executable checkout selection separate. |
| identity028 · chemistry | File digest alone aliases SDF records. Bind suffix, record, graph and state. Treat canonical equivalence as a suggestion only. Withhold uncertain identities. Preserve unaltered source. |
| workflow028 · UX | An existing archive can obstruct replacement. Stage restoration with full checks and explicit consent. Keep sidebar IDs and separate project selection from active scientific inputs. |
| qa028 · QA | Exercise rollback, stale windows, corrupt portable bundles, duplicate records, source swaps, incomplete diagnostics and missing dependencies. Verify packaged modules, version and installed identity independently. |
| assay028 · evidence | Preserve assay, conditions, endpoint, qualifier and provenance in individual rows. Allow no implicit pooling. Test quoted CSV, conflicts, unknown IDs and malformed units. |
| bbb028 · ML statistics | Keep 0.24 primary. Verify one-based result index against zero-based input and full digest. Keep withheld, uncertain and failed outcomes distinct and persist the complete model report. |

## Execution and holds

Test with synthetic inputs only. Existing Mac tools authorized for synthetic identity, properties, conformers and existing BBB reporting. No private work, new docking, MD, data downloads or training. Rehearse metadata joins with synthetic fixtures. Record limits per path. Use python tests/verify_phase1.py and locked offline native tests. Keep independent review separate. No release or scientific promotion without required decisions. Preserve the installed 0.26.0, separate 0.27.0 and active sessions, and restore the verified backup if local replacement fails.

## Implementation follow-up

The native QA and UX advisors inspected the draft after integration. The lead tightened collection schemas and parent matching, made assay previews specific to a project and revision, rejected conflicting replicate IDs and made spreadsheet escaping reversible. Replacement previews clear the previous token, labels remain visible, comparison search is bounded and the Workspace shortcut selects Compounds. See the [Mac guide](projects-028.md). The next priorities are larger snapshot handling, richer project-level SAR comparisons, cross-platform support and separate qualification for confidential workflows. No new scientific method was approved.
