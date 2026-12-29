# Oxiranyl 0.152.0 · Compare a water obstruction with a nearby clear grid point

Base e82dc2b37c2a0332301043835b5f965b93bf3c14 · development build 82.

## Aim and decision

Make a defensible comparison possible in Docking → Protein and Site. Preserve the original peak, atom evidence, exclusions, grid method, numbering and portable archive. Show a distinct read-only comparison marker and relative dimensions. Save a local comparison and verify it against freshly computed proposals for the same file, model and roles. No automatic use, water removal, added search authority, receptor edits or inference that a water is dispensable. Withhold even a promising result from operational promotion pending independent evidence. Accept a negative result without retuning.

## Fixed exploratory comparison

Use the exact 12 pairs and the prior original and alternate copies. Rules will be locked with the scoring code before evaluation. No bound ligand or paired coordinates enter point selection. Keep the original peak for every case. Test only original proposals that qualified for water review. Among other 2 Å grid points in that same six-connected component, consider points up to 4 Å from the peak. Require at least three retained lining residues within 8 Å, every original heavy atom at least 3.25 Å away, and recomputed side at most 32 Å using the original extent rule. Order by smaller squared shift, more opposing pairs, larger rounded retained clearance, then ascending coordinates. Report the first passing point and terminal exclusion counts. Available comparators never clear the original obstruction.

Primary development endpoint per pair is the first usable-by-geometry proposal in original rank order, before vs after including these comparison points, within 6 Å of the transferred ligand centroid AND enclosing every transferred ligand heavy atom with 2 Å margin. Use prior reference eligibility and transforms, original or first shared-label copy, 12 attempts, one vote each. Report unassessable, withheld, empty and failed outcomes separately. Also report any-rank, peak vs shifted distance and coverage at each original rank, and second copies separately. No independent test claim. Same-site component membership alone cannot establish biological equivalence.

## Verification and handoff

Test missing, ambiguous, mixed, truncated and stale data, exclusion boundaries, deterministic ties, nearest-point ordering, changed scope, export integrity, narrow controls and read-only interaction. Preserve /1 archives and inspection notes. Root suite, Rust tests and isolated packaged checks, then one Mac development installation with a verified 0.151.0 backup, leaving current sessions open. Roll back by restoring that bundle. User approved offline comparison, the same public records and invented controls only. No new coordinate downloads, training, model evaluation, docking, MD or private inputs. Keep 0.24 primary and existing release and scientific holds.
## Pre-lock decisions

All three critiques accepted. Separate center and size effects by checking both centers with both side lengths for every available shift. Report whether a changed first rank replaced a previously eligible rank and count paired gains and losses. Freeze the method and produce a separate unbound prediction artifact before scoring, including every failure. This is a development replay on familiar cases. No optimality claim or threshold change. The original peak may be geometrically accurate while held.

Use a hollow diamond for the alternative, original cross and water glyphs, projected overlap disclosure, true 3D distance and dashed connector. Keep editing disabled during preview. Save a separate self-contained comparison receipt alongside the existing /1 export. Verify canonical bytes after a new worker search only. Reject oversized input, duplicated or unknown fields, omissions or changed evidence. Never import or execute an inspection note.
