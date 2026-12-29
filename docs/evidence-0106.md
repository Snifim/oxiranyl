# 0.106.0 · Directional permeability worksheet

Choose **BBB → Assay worksheet** or **Compare assays → Worksheet**. The worksheet works before a structure is loaded. Use public or invented records only. Review takes place in memory. Nothing is added to projects, predictions, model training or validation cohorts.

## Read the example

Choose **Load example**. The [11 invented observations](../examples/assays/directional.csv) make four experiments. The program pairs directions within each declared replicate, even when rows arrive out of order.

| Experiment | What to look for |
| --- | --- |
| RunA | The A→B, B→A pairs in 10⁻⁶ cm/s are (1, 1), (2, 4) and (8, 24). Their raw efflux ratios are 1, 2 and 3. The arithmetic mean is 2 and sample SD is 1. Dividing pooled arms would yield 29/11, a different estimand. |
| RunB | 50 nm/s converts to 5 in the displayed units. Its ratio is 5/2. The mean difference B − A is +0.5. One pair provides no sample SD. |
| RunC | Change the second selection to RunC. Its dose is 2 µM instead of 1 µM. The raw measurements remain visible. The difference is withheld. |
| RunD | Line 12 lacks the reverse direction. The whole experiment is excluded. |

The displayed split at 2.5 applies only to individual ratios in this exercise. Exactly 2.5 belongs to the upper band. The app checks unrounded values. This threshold has no universal drug classification meaning. Descriptive spread across pairs within an experiment cannot establish independent replication, statistical significance or in vivo exposure.

## Prepare a CSV

**Save template…** writes the populated example. Replace every observation. Keep the 17 header names and order unchanged. Use an ordinary local UTF-8 CSV of at most 128 KiB with 1–512 observations. UTF-8 BOM, LF, CRLF and simple double-quoted fields are accepted. Embedded commas, quotes, whitespace padding, blank rows and multiline cells are unsupported. Use positive decimals with up to nine digits before the decimal and six after it. No scientific notation, bounds or ratios as inputs.

| Columns | Meaning |
| --- | --- |
| origin, experiment | A source experiment identifier shared by reused observations, and a unique worksheet experiment identifier. Use the same origin for repeated versions of the same source. |
| material, form | IDs identifying the chemical material and exact tested form. Resolve salts and stereochemistry outside this tool. |
| target, cell | Use `human-Pgp` or `human-BCRP` and the specific cell background identifier. |
| protocol, apical_ph, basal_ph | Use the same protocol ID only after checking preparation, timing, conditions and controls. Enter each chamber pH above 0 and at most 14. |
| arm, qc | Only `raw` uninhibited directional measurements and `pass` for documented recovery and QC. These are user declarations. |
| dose, dose_unit | Final concentration in `nM`, `uM`, `µM` or `μM`. |
| replicate, direction | A physically justified pairing identifier with one `AB` (apical to basolateral) and one `BA` (reverse). Do not pair unrelated wells by order. |
| papp, unit | Positive apparent permeability in `nm/s` or `10^-6 cm/s`. |

Use short ASCII identifiers starting with a letter or digit, with only letters, digits, dots, underscores and hyphens, at most 20 characters. Supply actual identifiers. Keep spelling and case consistent. Never use placeholders to force a match.

## What a comparison supports

A bad file or invalid experiment key clears the previous preview. A rejected observation, conflicting metadata, missing direction or duplicate arm excludes its entire experiment. Other complete experiments remain inspectable. Choose two complete experiments to compare the mean paired ratios. Material, form, transporter, cells, protocol, pH and final concentration must match. Shared origins block comparison. Identical paired values in two otherwise matched experiments also prompt a source check because reuse and coincidental rounding can look alike. Different labels and differing measurements cannot prove independence. Check source records manually.

**Export worksheet…** saves a separate JSON report with normalized directions, line numbers, ratios, descriptive summaries, exclusions and the selected comparison. Identifiers and file paths are omitted. Retain the original CSV separately for traceability. The report still contains measurements. The general evidence export excludes worksheet measurements. Cancel preserves the preview. **Clear** drops the worksheet from the session.

The [source audit](assay-arms.md) found no fully supported comparison among 17 historical links. The worksheet does not supply missing evidence. Predictor 0.24 remains primary.
