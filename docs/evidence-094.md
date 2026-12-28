# Oxiranyl 0.94.0 · reviewing a study before drawing conclusions

Mac build 59. This is software for synthetic and public research development. There is no new model, docking calculation, minimization or simulation. The [implementation plan](roadmap-094-spec.md) records scope and advisory critiques. The [1.0 criteria](roadmap-100.md) remain in force.

## Start with Validation → Data & evidence → 1.0 readiness

Each entry reports the available evidence, its denominator, the limitation and the person responsible for the next check. Expand **What is missing?** for the source and its checksum. **Export all evidence…** includes this snapshot and the planning assumptions. A snapshot does not inspect project files or attest that a reviewer approved anything.

## Compare three rankings

Choose **Validation → External panel → Try synthetic three-way comparison**. This replaces the in-memory input selection with an invented example. Source files remain unchanged. There are three planned seeds. The first recovers the reference, the second returns the matching pose at rank 2 and the third returns nothing. Minimization scores tie in the second seed, retaining rank 1. The trajectory score selects rank 2. Only the trajectory rule recovers two of the three. No inference about real MD or docking follows from this arithmetic.

A comparison evaluates **the original pose chosen by each method**. Evaluating displacement after coordinate refinement requires a separate design. The selected original pose must meet the same identity, stereo, strain, contact, clash and receptor-frame RMSD criteria as in the [paired audit](evidence-093.md). Only noncovalent inputs are supported in this workflow. The CP-17 and 9SDR holds remain.

The app displays all three recovery fractions and the paired contrasts. One contrast is declared primary. Gains and losses count cases. Any missing seed fails all three methods. Any failed score forfeits its method for that seed, including when another rank succeeded. Ties retain docking order. At least two thirds of planned seeds must pass. At ten or more declared families, descriptive 95% intervals use identical whole-family resampling indices across contrasts. Fewer groups withhold intervals. These exploratory comparisons do not correct for multiple testing.

### Work before disclosure

The [example results](../examples/validation/trio-results.json) illustrate the fields. Real references and labels must remain in independent custody. Never use the public example for validation. Never transfer private material to this checkout.

An independent custodian must freeze the eligible roster, exclusions, original evidence, related families, chemistry, reference maps, receptor frame and contact definitions. Before any results, also fix the study question, power calculation, comparators, exact software, settings, budgets, timeouts, stopping policy, endpoints, decision thresholds and primary contrast. Preserve those documents and record their digests. The software checks consistency only. It cannot inspect missing documents or determine when a record was received.

Run `python -B -m benchmarks.ranking_study FILE.json` on a document with the following top-level keys. It prints receipts without reading any separate reference.

| Stage | Keys | Custodian record |
|---|---|---|
| Design | `design` | Commit the design digest, including the hidden reference digest. Opaque cases bind prepared input, frame, ordered atom map, residue-ordinal dictionary, Å units and atom count. |
| Original pose pool | `design`, `designReceipt`, `pool` | Supply the previous design digest. Give every case and seed an ordered pose array, empty on missing output. Independently retain the pool digest and method-specific bindings. |
| Completed rankings | Previous keys plus `poolReceipt`, `scores` | Include every bound score or explicit failure for both alternate methods. Retain all three digests before opening outcomes. |

Case IDs use `case-` followed by 4–8 digits. Use numeric residue ordinals in poses and their decimal strings in the custodian reference. Slots use method/case/seed/rank. The digest convention is SHA-256 of the Python workflow's sorted compact JSON, including array order. Preserve raw bytes as well. Changes to a bound method, frame, mapping, case, seed, pose or score require rechecking prior commitments. A party able to regenerate every record can also regenerate every checksum. Independent witnessed receipts and a trusted chronology remain essential.

### After authorized disclosure

Only after the lock, the evaluator assembles the [post-disclosure manifest](../examples/validation/trio-plan.json) containing the hidden reference and independently retained final receipt. **Open plan…**, **Open ranked results…** and enter the SHA-256 of the exact manifest bytes. The [fixture digest](../examples/validation/trio.sha256) applies only to the bundled example. **Save panel report…** exports the design, paired changes, failures, ranks and checksums. The historical single-alternate fields refer to minimization. Use `study.contrasts` for all three comparisons. Custody and independent validation remain false. No score establishes affinity.

## Review assays before interpreting a series

In **My Projects → Compare series**, expand **Assay readiness**. Compare the primary context with the number of exact readings, measured states and distinct nonstereo graphs. The count spans the full matched context, including records later excluded from point analysis. The 32-state drawing limit does not truncate it. The same graph can appear repeatedly. Removing stereochemistry retains charge, isotopes and tautomer differences, so graph counts cannot verify the number of independent chemical parents.

Flagged observations appear first with their source readings and identifiers. Check unresolved conditions, ambiguous replication, summary overlap and uncertainty recorded with inadequate n. Whole-compound scope checks overlapping summaries across representative states. The original rows remain unchanged. Raw records and summaries never establish independent sample counts by themselves. The HTML and JSON reports preserve the review.

The [SAR protocol](sar-protocol.md) requires 60 independent development structures across six series and 20 across three additional external series. These counts are screening requirements. A single project cannot verify untouched external data. Experimental variation, duplicate chemistry and study and series independence still need adjudication.

## Plan BBB evidence

In **Validation → Data & evidence → Source audit**, set hypothetical losses and clustering inflation. For each class and compatible stratum the planning number is the ceiling of 385 × design effect ÷ retained fraction. With 20% exclusions and 50% inflation the result is 722 per class. Reset restores 385. These are scenarios. Effective sample size, the actual design effect and paired power remain unknown. The [frozen protocol](bbb-026-protocol.md) has separate criteria. No external records were accessed. All research models retain their prior status and 0.24 remains primary.

## Reproduce the development inventory

On a clean checkout of this revision run `python tests/verify_phase1.py`. Then run `python -B tests/development_packet.py build/verify-… COMMIT` using the printed directory and full published revision. The inventory checks the exact source, full-index binary patch against the preceding milestone, claim sources, logged commands, named controls, dependency declarations and repeated artifacts. It accepts only the standard seven-command run. Run the native tests separately. Do not modify an older inventory to match newer files.

This local check cannot issue a signed result. An independent controller must use its own trusted verifier and separate reproduction. The [review contract](workflow.md) also requires independent review and researcher authorization for scientific promotion.
