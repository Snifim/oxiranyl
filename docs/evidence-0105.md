# Can these assays be compared?

In **BBB → Compare assays**, open **Practice pair** or **Public evidence**. The command palette can find “efflux retests”. No molecule, prediction or saved study is required. The app uses the existing 0.24 predictor for BBB. This view does not modify its outputs.

## Test a comparison

1. Start with the invented raw P-gp efflux ratios of 2.4 and 2.5. Each is a B→A permeability divided by A→B from the same assay arm. B minus A is 0.1. The paper's threshold places them in different groups. That small difference has no estimate of experimental uncertainty.
2. Change the relation for B to ≤. Either group is possible. Change it to < and both measurements fall below 2.5. Neither bound supplies an exact difference.
3. Change the origin to the same experiment, or the protocol to different agitation. The assessment lists the checks needed. Swapping the rows reverses any signed difference. Restore example resets both rows and assumptions.
4. Try **Brain lipid at 10**. A point value of 10 in units of 10⁻⁶ cm/s remains unclassified. Only values strictly below or above 10 get a group. The efflux convention instead includes equality in the upper group. These are descriptive source cutoffs.

Enter positive decimal values using a period, up to nine digits before and six after it. Use the relation menu for limits. Enter final concentrations in µM. Missing or invalid fields withhold comparison. A method change clears the affected measurement, relation and concentration. A displayed difference requires two exact values, a shared supported endpoint, the same tested form, matching concentration and protocol, and distinct experiments. Cutoff agreement additionally requires two determinate groups. Practice settings stipulate the experimental facts. Verify actual sources before interpreting any agreement.

Raw human P-gp and BCRP in matched conventional cells are separate endpoints. Mouse Bcrp, edited or unknown cell backgrounds, parental-normalized and log ratios, and GI PAMPA fall outside this exercise. Brain-lipid PAMPA measures passive permeability. An efflux ratio describes directional asymmetry. Neither establishes free brain exposure or clinical effects.

## Check the evidence

* **P-gp** and **BCRP** count distinct structures. Follow the number with at least two papers, matching explicit concentrations and finally a single component without a detected stereo flag. Each numerator counts a qualifying pair spanning the cutoff once per structure. No stereo flag does not establish identical test materials.
* **Retests** keeps the number of historical links separate from the number of new measurements. Change the filter to require a documented nonexcluded result or also omit the single replicate. This was an outlier investigation. The historical arithmetic check stays fixed across filters. The loratadine example identifies a protocol difference and cannot explain its cause.
* **Brain PAMPA** separates overlap within the NCATS program from controls in two other studies. Similar ordering alone cannot establish interchangeable scales.

**Export all evidence…** includes the selected view, labeled invented rows, assumptions, issues and public aggregate summaries under `assayComparison`. Positive decimals are normalized strings. Missing or unusable numbers, unresolved agreement and withheld differences are null. The preset name identifies the starting example. Edited values determine the result. The separate BBB development thresholds have no effect here. Practice entries stay in memory unless you export.

See the [source audit and papers](membrane-panels.md) for denominators, protocol details and unresolved discrepancies. No model was evaluated, no new observations entered training or validation, and independent replication remains unverified.
