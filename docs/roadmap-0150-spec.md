# 0.150.0 · From site choice to interpretable evidence

Development build 80, based on b9ecfae1538ce4a0669e433615f10dcbd4ed1536. A single reviewed development installation after Mac checks. Preserve the open process, original coordinates, immutable results and a verified 0.120.0 backup. Revert the bundle on any failed installation check. No change to registry schema.

## Decisions and paths

1. P0 · Bring the selected binding site into protein inspection. Filter by chain, residue or component. For each site report measured neighbors, local preparation issues, nearby waters and excluded components and histidine context. Preserve remote flags and ambiguous alternates. Use the selected model only. Never assign an assembly, protonation or link automatically. No relaxation of the eligibility rules. Keep CP-17 blocked.
2. P1 · Offer a coordinate-free starting box when a bound component is absent. In Docking → Search region, explicitly request a bounded, deterministic three-dimensional geometric search on retained protein heavy atoms. Show measured lining residues, chain context, radius, extent and geometric assumptions. This is an exploratory void finder. It cannot identify a biological site or predict binding. No fallback on unsupported input. A chosen center needs review and provenance, deterministic reconstruction on restore, matched model and chain selection, and invalidation on changes. No automatic docking.
3. P0 · Retain cancelled campaigns without counting a retry twice. Only a unique complete continuation with identical earlier completed seed outputs and compatible inputs can represent a history. Withhold discordant or ambiguous repeats. Expose the reason in project and printable evidence and keep every original observation.
4. P1 · Connect evidence to decisions. Report pose-level physical proximity checks and linked trajectory diagnostic limitations. Improve interpretation of measurement eligibility and saved BBB support without evaluating a model or pooling incomparable endpoints. Give a clear route from a selected state to receptor and pose review.
5. Verify both old and new paths. Adversarial controls for coordinates, chains, malformed inputs, stale requests, sites, cancellation, duplicate results, misleading agreement, diagnostics, paired measurement and print output. Compare the unchanged 12 public receptor cases and stored JQ1 searches. Retain every failed control. Two independent clean software passes on the published revision, Mac UI and package verification, installed inventory and rollback checks.

## Boundaries

Existing tools only. Approved invented compounds, assays, trajectories and short synthetic docking with the approved saved public receptor panel and JQ1 archives. No new public searches, downloads, model runs, training, MD or private records. Keep the 0.24 model primary. Broader receptor repair, production MD, new experimental datasets, prospective blinded evaluation and scientific superiority require separate evidence. Independent controller review and researcher approval remain prerequisites to promotion.

### Fixed diagnostic before first panel run

Reuse the 12 pinned sources and the existing highest-usable-occupancy rule, model zero, all protein chains retained, no tail reconstruction. Use protein positions only for ranking. At the first ranked region and anywhere among the first 12, count proposed centers within 6 Å of any target-component heavy-atom centroid. Count missing cases in the denominator. Separately record whether the original source blocks the proposal. This retrospective localization check uses bound coordinates and cannot assess performance on unseen unbound structures. Do not tune to these cases.

## Implementation and decisions

The first critique identified excluded-chain artifacts, silent manual fallback and duplicate history credit. The second identified a combined obstruction and size flag, conflicting storage instructions and retries that could never qualify. The [guide](evidence-0150.md) records the implemented controls. The geometric screen checks every source atom with the same declared distance rule. A radius-based molecular surface would answer a different question and remains outside this method. Conservative holds apply when identity or chemistry cannot be reconstructed.

The first panel test stopped on the ambiguous 3TCT centroid. This is a retained failure in the denominator. A second test separated oversized boxes from original obstructions. The first strict review test exposed the difference between original SMILES and the converted MOL representation. Replaying the original after a conversion check restored eligible continuations. The tests also exercise changed lower-rank output, incomplete histories, exact pose routing, saved report eligibility, storage consent and archive reconstruction. An invented fixed peak isolates portable archive reconstruction from the separate hollow geometry test. The small synthetic searches test integration only.

### Verification and delivery

Use the isolated Mac interpreter with tests/check_lab_0150.py --public --dock and tests/check_lab_0120.py --public --dock only within the approved scope. The first script uses the existing panel, synthetic controls and saved JQ1 archives. Keep every failed attempt and the final totals. Tests are offline. Rebuild the pinned readiness inventory after any change. Run python tests/verify_phase1.py and the locked offline Rust suite. Repeat root verification twice on a clean copy of the published revision. Development evidence, stages, receipts and old bundle stay under ignored build/lab0150. Verify the signed backup before replacement, compare installed assets to staging and swap back on failure. Do not close the active session.

### Next comparisons

Freeze target families, reference states, acceptance criteria and a matched comparator before obtaining new results. Report preparation yield, time to a confirmed box, center localization, first-ranked and any-rank recovery, physical plausibility, failed cases and compute cost separately. Use independent systems as the unit of inference. Group related targets and compare identical tasks and search budgets. No head-to-head superiority claim is supported by the current checks. No external controller result is available. Formal release, independent validation, new model evaluation and scientific promotion remain on hold.

### Secondary check

After the first results, predefine one descriptive baseline for the same six assessable cases. Compare only the first grid center against a single arithmetic centroid of retained protein heavy atoms. Use the same 6 Å target-centroid rule, no fit, weights or model changes. Record cases by name, including tied failures and withheld entries. This post hoc baseline cannot support superiority over another product.

### Working-tree record

On Apple Silicon the root software check passed 229 tests with 17 optional skips. The locked Rust suite passed 265 tests with four opt-in checks reserved for the staged bundle. Coordination, assay arms, membrane checks and packet checks passed 12, 12, 19 and 5 tests respectively. The signed 0.120.0 backup matched the installed source byte for byte. Secondary centroid results were zero of six assessable, compared with three of six for the first candidate. Freeze these retrospective outcomes for regression only. Recheck the final source, package and all optional hardware and signed-worker controls before installation.
