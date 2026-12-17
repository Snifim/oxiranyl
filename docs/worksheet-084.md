# Reaction worksheets and BBB reports in Oxiranyl 0.8.4

**Mac build 25** · [Practice worksheet](../examples/worksheet/practice.json) · [Worked example](../examples/worksheet/README.md) · [Release source](https://github.com/Snifim/oxiranyl/tree/93fc92cf5b7c0256cfa77fcdf4703cedfe082fe4)

Use public or synthetic examples in this workspace. The native Mac app runs these tools locally. The [browser worksheet](guide.md#browser-edition) has a different workflow.

## Bring in a reaction

Open **Stoichiometry** and choose **Open reaction…** for expanded CDXML, one RXN V2000, supported MOL/SDF or SMILES files up to 2 MiB. You can also paste one Reaction SMILES into the text field and click **Read reaction**. Choose a group in the preview. Check the formulas, roles and balance before choosing **Append reviewed step** or **Append all as separate steps**. **Cancel import** discards the preview. A matching file and group, or matching roles and canonical structures from another file, prompts for a separate copy.

The reader accepts up to 48 structures and 16 encoded CDXML steps. CDXML roles require explicit references. Unlinked structures may appear in a separate group. MOL and SDF records start unassigned. In Reaction SMILES the middle field contains agents, and dots separate participants. Check for fragmented salts, missing counterions, stereo ambiguity or changes in material form. Stop if identity is unresolved. Use expanded, neutral, connected structures. The importer does not infer atom mapping, chemical feasibility or omitted products.

Expand **Source and annotations** to inspect the source digest, group information and linked arrow text. Select a participant to see applicable suggestions. Check the source, unit, previous value and proposed assignment before pressing **Confirm assignment**. A percentage may describe a yield or a condition. Assign it to assay only if that meaning is known. Recognized suggestions include eq, mol, mmol, µmol, g, mg, mL, µL, M, g/mL and %. Unlinked text and drawing positions never fill a field. Expansion of abbreviations, image recognition and a ChemDraw round trip remain outside this workflow.

## Plan and reconcile

![The first reactant sets the scale and the second limits the synthetic example](figures/mac-084-worksheet.jpg)

- **Plan** uses the selected reference reactant as one equivalent. Enter its amount in mmol. **Fill blank equivalents** divides each reactant coefficient by the reference coefficient and leaves existing entries alone. Enter experimental excess, agent, solvent and catalyst quantities separately. Selecting a new reference with known equivalents rescales the plan to preserve amounts.
- **Reconcile** uses the measured quantity and unit for each input. Enter active amounts for mol, mmol or µmol. For gross mass use g or mg with Solid or Liquid. For volume use mL or µL with Liquid or Stock. Planned equivalents remain separate. Isolated mass and material details are shared by the two modes.
- **Coefficient** is the equation ratio. The importer suggests a ratio only when the elemental balance has a unique positive solution within its limits. Agents are excluded. The original role, ratio and structure remain under each participant. Edited roles or coefficients require manual review. The app does not rebalance edits or verify that a material basis matches a particular salt or solvate.
- Choose the **desired product** and set other roles, including byproducts. Review identities, coefficients and the complete equation before checking the review box. Changing participants, roles, material form, identity, coefficient or desired product clears that confirmation. Missing required amounts withhold the limiting result. **Review all amounts** summarizes the active step.

| Quantity | Calculation |
| --- | --- |
| Planned active mmol | Reference mmol × planned equivalents |
| Gross mg to weigh | Active mmol × g/mol ÷ purity fraction |
| Neat liquid mL | Gross mg ÷ (1,000 × density in g/mL) |
| Stock mL | Active mmol ÷ active concentration in mol/L. No further purity correction applies. |
| Measured active mmol | Gross mg × purity fraction ÷ g/mol, or stock mL × active molarity |
| Available extent | Minimum active mmol ÷ coefficient across all required reactants. Ties within a relative tolerance of 10⁻⁹ appear together. |
| Theoretical product mg | Extent × product coefficient × product g/mol |
| Yield % | 100 × isolated mg × assay fraction ÷ theoretical mg |

A blank isolated mass leaves yield unavailable. With a positive theoretical mass, a measured zero gives 0%. With zero theoretical mass, yield is undefined. Results above 100% remain visible with a warning. Review mass basis, units, purity and measurements. Purity and assay inputs use percent above 0 through 100. Enter a decimal point. Nonzero numeric inputs must fall within 10⁻⁹ to 10⁹ in the displayed units.

## Multiple steps and records

Every step has its own scale, participants, review status, history and measured inputs. Carryover is optional. In **Reconcile**, a downstream reactant can accept the full available amount of an earlier reviewed desired product after its isolated mass, assay and molar mass are recorded. The app checks matching imported canonical structures, material basis and mass, with no unresolved identity flags. Confirm the source step and amount. A changed source flags dependent rows. Reconfirm or use **Unlink and clear** before entering a replacement. Partial transfers, splitting one batch between steps and automatic theoretical carryover are unsupported.

**Save worksheet…** writes editable JSON with sources, inputs and changes. **Open worksheet…** checks its structure and replaces the current worksheet. **Undo** keeps up to 24 recent changes in memory. The format supports up to 64 steps, 1,000 total rows and 16 MiB. A 0.8.3 recovery copy keeps legacy numbers in history and requires review of placeholder zeros and uncertain roles. The previous product form becomes a product role.

**Export CSV** reports every step and its active mode. It includes measured inputs, basis, separate density, molarity, isolated mass and yield columns, participant identity, source hash, original role and ratio, warnings and step history on the first row of each step. CSV is a report. Use JSON to reopen. Neither format embeds the original drawing. Save SVG from the expanded original participant during the import session and retain the original source file. The JSON is editable and its provenance is not authenticated.

## Read a BBB result

![The exploratory score and archived counts on a synthetic example](figures/mac-084-bbb.jpg)

Choose a public or synthetic record in **BBB** and press **Predict BBB**. The unchanged 300-tree Martins forest assigns BBB+ at a raw score of 0.50 or higher. This is a historical binary class. Its fingerprint ignores stereochemistry. Descriptors are displayed for context. The score is uncalibrated and cannot establish brain exposure, transport, efficacy or safety.

**Withheld** gives a reason and omits the score and label. The peptide proxy withholds at two backbone matches. An input rejection is separate from a class decision. A matching parent in the source table does not establish inclusion in model fitting. Training similarity, a validated uncertainty band and individual applicability remain unassessed.

**Compare cohorts and calibration** shows the [archived Mac data](../benchmarks/mac-bbb.json). Among 747 negatives, 574 were called positive (76.8%). Among 1,227 positive calls, 653 were correct (53.2%). The model missed 24 of 677 positives. Excluding the peptide proxy leaves 1,356 compounds and 554 false positives among 689 negatives (80.4%). Neither comparison measures the full current import and withholding policy. The separate **Earlier model comparison** shows historical models. **Export JSON** includes the raw decision or withholding reason, policy, source overlap, archived counts, calibration bins, input and model identifiers.

## Mac verification record

On December 16, 2026 the lead used Apple M5, macOS 27.0.1, temporary Rust 1.100.1, host Python 3.14.10, Node 24.24.0 and packaged RDKit 2026.09.3. [Source checks](../native/src/worksheet/tests.rs) cover simulated clicks, widths 450–1,310 points, ratio changes, reordering, ties, missing inputs, assay handling, stale carryover, duplicate detection, undo, old snapshots and export. Seven [numeric fixtures](../examples/worksheet/units.json) exercise shared native and browser formulas before display rounding.

| Check | Observation |
| --- | --- |
| Local arm64 package | 64 native tests passed. The three opt-in hardware and worker tests also passed separately. Adding the practice-file test brought the ordinary suite to 65 passing. |
| Installed app and candidate | Eight packaged worksheet tests and one synthetic BBB test passed on each. Both rendered five app-only frames in two appearances. The worksheet CSV and JSON matched byte for byte. |
| Browser and project regression | Six Node tests passed. Python discovery passed 60 tests and skipped 17 optional tests. Both synthetic inputs reproduced identical archived bytes, JSON and Markdown in fresh directories. |
| Installation | The staged and installed bundles matched. The previous 0.8.3 build 24 bundle was verified before and after installation. Signatures are ad hoc. |

The initial worker staging used a symlink that resolved back to 0.8.3. The new metadata assertions caught it. They passed with a separate worker copy and again in both 0.8.4 bundles. Two Rust borrow errors during development were fixed before packaging. This Mac lacked the standalone Metal compiler. Runtime Metal rendering and compute checks passed. Cargo reported a future compatibility warning for the existing block 0.1.6 dependency.

### Reproduce the software checks

With the corresponding local project approvals for the synthetic checks, run the following from the repository root. The app capture must run in a new empty directory with an isolated home. It reads the shipped reaction, tests the synthetic BBB paths and writes only its own frames and worksheet examples.

```sh
python tests/verify_phase1.py
node --test tests/stoichiometry.test.mjs
python tests/verify_mac_properties.py /Applications/Oxiranyl.app -k worksheet -v
python tests/verify_mac_study.py /Applications/Oxiranyl.app -k offline_bbb -v
out=$(mktemp -d "$PWD/build/check-084.XXXXXXXX")
mkdir "$out/home"
(
    cd "$out" || exit 1
    HOME="$out/home" CFFIXED_USER_HOME="$out/home" /Applications/Oxiranyl.app/Contents/MacOS/Oxiranyl --check-084
)
python tests/verify_mac_084.py "$out"
```

Local verification outputs are under `build/084/` and `build/verify-7jmpgz39/`. The [GitHub build](https://github.com/Snifim/oxiranyl/actions/runs/49943137595) produces a separate image. The following SHA-256 digests identify local artifacts.

| Artifact | SHA-256 |
| --- | --- |
| Synthetic CDXML | `0e255498e84f0510ff3209cd3d4b6026da798c6afa66546d539396f7d4974e84` |
| Reaction SMILES | `f7cd49a639a99687c4d77731464d90d43c24d550885c9fe4018489dddaf81ab5` |
| Existing forest | `459471e03d007af59f6d005457f46987a3dfedaa3d1d1ee1b4e4682a806964ea` |
| BBB comparison | `943ad247b37e4a256762b8c57d77c56e4cff54f5751cdc97de093e19c89b063b` |
| Installed executable | `c91d503ba5deb275f51ea886c9dafe70b952cb567a990fc16eb128ea308e0ed0` |
| Local DMG | `584080083a9153136b494579ed0d110d5a83d655d4af5f2f4177cecf02c37393` |
| App test worksheet JSON | `c9595652bc9189396a981516a941055c5bee5817d5b28573d3fa0a3daa2bf21d` |
| App test worksheet CSV | `2b349c55f943a0b4e0e329a8879c3b78865e13e948335cac6cd251aa426de9bd` |

The file picker itself was not automated. These are engineering checks with synthetic inputs. No private files, new docking, training, clinical interpretation, experimental validation or fresh evaluation on a molecular dataset were involved. The [independent scientific release gates](validation.md) remain open.
