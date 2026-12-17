# Reaction autofill review for Oxiranyl 0.8.3

**A complete structured reaction can already prefill part of a Mac worksheet.** Try the [two synthetic files](../examples/worksheet/README.md). The most useful next change is to keep each imported value tied to its source and preserve unknowns until review.

## What the installed reader proved

On 16 December 2026 the lead tested the installed Apple Silicon app, build 24, using only synthetic local files. Eight [Mac worksheet tests](../tests/verify_mac_properties.py) passed. The test invokes the packaged worker using the same isolated interpreter and input format as the desktop app. The native UI was tested separately with simulated clicks and a constructed worker response. There was no automated end-to-end click through a real file picker.

| Case | Observed result |
| --- | --- |
| One complete CDXML step and the equivalent Reaction SMILES | Both returned the same ordered structures, roles, canonical SMILES, formulas, molecular weights and 1:1:1:1 balance. Each retained the digest of its own source file. |
| Two reactants, one middle-field agent, two products | All five rows appeared. The middle-field participant retained its role and had no suggested equivalents. The worker returned a drawing and identifiers for each row. |
| Unique non-unit ratio | The worker returned 1, 0.5, 0.5 relative to the first input. |
| Incomplete equation or duplicate participants with an underdetermined balance | Both gave an unbalanced status and missing equivalents throughout. |
| Two encoded CDXML steps, annotation above the arrow and a drawing without steps | The two steps stayed separate. Text saying “4 eq” was ignored with a warning. Plain structures were unassigned. A broken reference failed. |
| RXN V2000 | A synthetic identity control preserved reactant, product and agent ordering. A concatenated pair failed. Identical inputs and outputs demonstrate why balance cannot establish a real reaction. |
| MOL and SDF | The reader recognized the synthetic MOL and kept the two SDF records unassigned. |
| Invalid or unsupported structures | Malformed input, missing products, empty components, a charged salt and a query atom were rejected. |

The [reader](../chemflow/scheme.py) solves an elemental balance with exact rational arithmetic, normalizes to the first reactant and exports floating-point suggestions when a unique positive solution meets its limits. It excludes agents. Dots in SMILES separate participants. A disconnected salt could therefore be split or rejected. Atom-map identifiers are cleared during description. The result does not prove atom correspondence, reaction feasibility or actual equivalents used.

## Where information is lost

| Priority | Finding in Mac 0.8.3 | Change and acceptance check |
| --- | --- | --- |
| First | The [native append action](../native/src/lab.rs#L293-L312) drops most identity and role information, maps every non-product to Solid, assigns 100% purity and converts an unknown ratio to 0. | Preserve original role, structure, source hash, step, record ID and ratio. Represent missing values explicitly. Append, save, reopen and export an agent with a missing quantity and verify that it remains missing. |
| First | A balanced coefficient becomes the editable equivalents value. Both products in the example get a product form. | Show **Balanced ratio** and **Planned equivalents** separately. Ask which product is the desired product and which reactant sets the scale. Identify byproducts separately. Never infer limiting reagent from file order. |
| First | A single global scale applies to every row. Appending multiple steps mixes their calculations. The extra numeric field changes meaning with the form. | Give each step its own scale and quantity history. Carry forward an intermediate only when its available amount and source are confirmed. Changing a step must flag dependent rows for review. |
| First | A product with isolated mass 0 shows no yield. There is no native warning for yield above 100%. | Treat blank as unknown and measured zero as 0%. Show an explicit check above 100% without clipping. Include assay basis and units in the exported result. Test both zero and missing inputs. |
| Next | Native CSV combines density, molarity or isolated mass in one column. The [browser worksheet](../chemflow/web/stoichiometry.js) already exports separate fields, roles, identifiers and suggestions. | Align the formats and retain each user override with its previous value. Run the same numeric fixtures through both implementations and compare output before rounding. |
| Next | CDXML supports explicit step references, while drawing text and unlinked structures need review. | Show source text alongside candidate assignments with unit, participant, step and provenance. Require confirmation for ambiguous text or conflicting quantities. Keep original files unchanged. |

The [Open Reaction Database format guide](https://docs.open-reaction-database.org/en/latest/guides/reaction_formats.html) explains why reaction strings alone leave amounts and specific agent roles unresolved. Its [schema](https://docs.open-reaction-database.org/en/latest/schema.html) provides separate records for amounts, roles, limiting inputs and measured outcomes. Use it as a reference for richer import. Both sources were checked on 16 December 2026.

## Proposed calculation contract

Start with two independent modes. In **Plan**, the user chooses a reference and amount. In **Reconcile**, the user enters recorded input amounts and the software checks them against the reviewed equation. Do not silently overwrite either mode with the other.

- For a complete reviewed equation with positive coefficients, calculate the available reaction extent from the minimum of available moles divided by coefficient across all required reactants. If any required amount is unknown, withhold a definitive limiting reagent. Represent ties explicitly. A chosen planning reference can differ from the actual limit.
- The theoretical amount of the selected product is its coefficient times the limiting extent. Keep theoretical and measured amounts separate. Do not apply a purity correction twice to a stock already expressed as active concentration.
- Keep measured density, stock concentration, purity, solvate or salt form, and mass basis with the material. Require explicit units. Show a review warning on missing or inconsistent fields. Never infer a yield, amount of catalyst, excess, or solvent quantity from arrow placement.
- Before release, change the reference reactant and reorder input rows while keeping physical amounts fixed. The limiting result and theoretical yield should agree. Test unequal ratios, exact ties, unknowns, cancellations, duplicates, undo, unit conversions, multistep carryover and export/reload.

## Verification record

Mac M5, macOS 27.0.1, packaged RDKit 2026.09.3, host Python 3.14.10 and Node 24.24.0. The installed and checked-out scheme reader matched SHA-256 `6a9706ade466cc07d172b086773712d5271430aa6190256529ff15f3e26143f8`. The complete CDXML and Reaction SMILES hashes were `0e255498e84f0510ff3209cd3d4b6026da798c6afa66546d539396f7d4974e84` and `f7cd49a639a99687c4d77731464d90d43c24d550885c9fe4018489dddaf81ab5`.

```sh
python tests/verify_mac_properties.py /Applications/Oxiranyl.app -k worksheet -v
node --test --test-name-pattern='purity|product mass|worksheet' tests/stoichiometry.test.mjs
python tests/verify_phase1.py
```

The first two commands passed eight importer tests and three browser worksheet tests. The existing build 24 Rust harness also passed `lab::units` and `lab::worksheet_clicks_and_layout`. The latter exercises adding, removing and appending rows, form changes and compact layout. These checks do not establish full parity between platforms.

The sandbox blocked two local HTTP tests in the first general run. With localhost access, 60 tests passed and 17 optional tests were skipped. The runner verified both synthetic files twice in separate fresh directories. The source archives, embedded JSON and reports matched. Logs are under `build/review083/` and `build/verify-o_xz8ds3/` locally. These are software checks. No reaction was performed or experimentally validated.
