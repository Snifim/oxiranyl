# Oxiranyl 0.104.0 · Build 72 · BBB evidence

Base 4b33ce779b0954ef5be237faa2172a954901db8a. Goal for 1.0 is to show a researcher what an endpoint actually supports before a score is used. This development update is limited to public source quality, offline interpretation, navigation and reproducible reporting. Preserve model 0.24, eligibility, scores, existing exports, held records, sealed cohorts, application runtime and project formats. No new model work, scientific promotion, private records or unrelated application changes.

## Proposed scope before implementation

1. Audit the public Smith et al. perfusion paper (10.1186/s12987-024-00584-y) against XML and PDF. Keep the abstract, displayed series and additional arms separate. Check table labels, missingness, units, pH and numerical consistency within displayed precision. Record assumptions, unavailable uncertainties and the difference between a repeated calculation and a replicated experiment. Look for independent studies and document the limits of the comparisons. Keep all rows out of training. Fail closed on source, identity or schema drift.
2. Connect the question a researcher wants answered to the right BBB evidence. In BBB and Validation offer an interactive guide to historical classification, passive membranes, transporter evidence, perfusion rate, total distribution and unbound exposure. Display measurement definitions, units, what is held and what would resolve it. Show the delivery rate separately from steady-state partition. Tie the selected view to the offline evidence export. Preserve the existing app navigation and saved record behavior. No network or new inference in the app.
3. Exercise arithmetic with synthetic controls, reproduce from pinned public sources and test native navigation, compact and large layouts, both palettes, selections and exported denominators. Run the repository verifier and a clean Mac build. Check provenance, resources, signatures and an isolated software smoke test before an atomic replacement with the verified 0.103.0 backup. Keep the open app session intact. Roll back on failure.
4. Freeze and recheck the published revision, preserve logs and existing controller requirements. Report open scientific questions. Broader experiments, training, release and independent approval remain separate decisions.

## Decisions after the first advisory wave

Science (ml_statistics) flagged the risk of treating a recalculable subset as validation. Keep absent and incompatible comparisons in the denominator. Use conservative rounding intervals, no repair. Graphics (ux) flagged stale selections when overloading the two-way ChEMBL selector. Append a dedicated page, available before prediction, with its own selection state, direct route and explicit export. Require distinct source and unit text on both themes, threshold widths and keyboard access. Shared team limit and isolated controller path remain unchanged.

## Follow-up on denominators

Before counting distinct affected records, freeze the rule. Link by case-folded name within Tables 2 and 3. For each Table 3 row combine the seven log and conversion checks. Count missing inputs and non-overlap independently and report their intersection. Keep the two hypothetical dispersion checks out of that union. A complete compatible row means arithmetic consistency only. Do not derive training labels. Include an explicit cross-study disposition for each comparator and its evidence level. Keep this guide additive in the existing aggregate export and preserve the last endpoint when returning to it. No migration is needed.

## Decisions and failure checks

The second wave used Science (evidence), Graphics (ux) and a direct native QA adviser. Science identified a potential inference of low efflux from the authors’ selection criterion. The guide and the aggregate leave transporter activity unresolved. Graphics pointed out that a hypothetical CV calculation could appear to invalidate an entire study. The selected table and scope now appear with the result and travel in the export. Main reproduced QA's unmatched invalid percentage case with three malformed controls and moved validation before linkage. Printed-source counts did not change.

The new page is appended at index 10. Shortcut 54 opens it directly. The packet adds endpointGuide and perfusionAudit and preserves the original ChEMBL controls and the historical readiness snapshot. The first compile exposed a private display helper. The replacement reads the DOI from the aggregate. A compact keyboard test exposed a popup that stayed open after Return. Compact section pickers now explicitly dismiss on activation. Standalone and compact keyboard checks, simulated pointer changes, dark and light palettes at six widths and two scales, export controls, offline arithmetic tests and a byte-identical PDF text regeneration are part of verification. Keep failure logs under the ignored build/lab0104 directory. Do not promote research models or use the historical readiness page as a certification.

### Pre-commit checks on Apple Silicon

* `python tests/verify_phase1.py` passed 229 software checks with 17 optional skips in the working tree.
* `cargo test --offline --locked --manifest-path native/Cargo.toml` passed 219 with three ignored device or environment tests. Cargo reported a future compatibility warning in block 0.1.6.
* `python -B -S tests/check_coordination.py` passed 12 controls. `python -B -S tests/check_perfusion.py` passed eight. Running `python -B -S -m benchmarks.perfusion build/lab0104/inputs` twice produced identical aggregate JSON. The 0.103.0 backup passed strict signature and file comparisons.
* The separate clean source runs, installation checks and hosted status belong to the delivery record. Release and scientific promotion require independent decisions.

### Packaging correction

On the first published candidate, both clean verifier runs passed but development packet creation rejected the historical 0.103.0 inventory. The first isolated bundle also failed the credits-file comparison. Neither was installed. Native QA isolated the missing version regression. A control reproduced it before the fix. Preserve the original snapshot and add [0.104.0 readiness](../benchmarks/readiness-0104.json), retaining all existing claims, source pins, exercise checks and authorization holds. Check the manifest version during the ordinary test run as well as packet generation. Bind the new perfusion evidence, reject altered counts or admissions, and test the version of the bundled snapshot. Stage current credits with the app and rerun clean verification and inventory checks on the new revision before installing.
