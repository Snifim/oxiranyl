# Try a complete reaction in Stoichiometry

For Oxiranyl 0.8.6 on Mac. These synthetic files exercise the software. They contain no measured results or experimental conditions.

## Start with a saved worksheet

Choose **Stoichiometry → Try practice worksheet**. The example opens in **Plan** with **Reference mmol** set to **1.5**. **Undo** takes you back to the previous worksheet.

To open the same example from Finder, drag [practice.json](practice.json) directly onto Stoichiometry with the file picker closed. You can also click **Open worksheet…** or press **⌘O** in Stoichiometry and select the file. The **Reaction SMILES** field takes reaction text, so leave it empty for a worksheet.

The planned quantities are invented for arithmetic practice. You can inspect the roles, coefficients and original structures before confirming the equation. The file opens with review unchecked.

1. Compare **#1** and **#2** in **Plan**. The first reactant sets the scale at 1.5 mmol. The second has 0.8 planned equivalents. Both equation coefficients are 1.
2. Check that **#3** is the desired product and **#4** is a byproduct. Verify the example equation and check the review box. Expand **Review all amounts**. Expect **#2** to limit the result at 1.2 mmol, with **105.7272 mg** theoretical for #3. Purity, isolated mass and yield are unknown.
3. Switch to **Reconcile**. With no measured amounts entered, the limiting result disappears. To reproduce the example using synthetic values, enter 1.5 mmol for #1 and 1200 µmol for #2 in their **Measured** and **Unit** fields. The same limit returns.
4. In **#3 Ethyl acetate**, enter **85** in **Isolated mg**. With **Assay %** blank, the app asks for the assay. For this synthetic example, enter **100** in **Assay %**. Expect **80.40% yield**. The calculation uses the isolated mass multiplied by the assay fraction, divided by the theoretical mass. Only use 100% here as a practice assumption. Leave unknown assays blank in other worksheets.
5. Change **Assay %** to **95**. The corrected mass is 80.75 mg, giving **76.38% yield**. Now change **Isolated mg** to **0** for **0.00% yield**. Clear the mass to restore the unknown. Switch to **Plan** to see that the original equivalents stayed separate.
6. Choose **Save worksheet…** to create an editable copy or **Export CSV** for all steps. Keep the source drawing separately.

## Start from a reaction file

1. Choose **Stoichiometry → Open reaction…** and open [complete.cdxml](complete.cdxml). Alternatively paste the contents of [complete.rsmi](complete.rsmi) into **Reaction SMILES** and click **Read reaction**.
2. Check **Group 1** against the table. Choose **Append reviewed step**. Both formats describe the same participants, so importing both prompts you to confirm a duplicate.
3. Select **#1** as the reference and enter 1.5 in **Reference mmol**. Use **Fill blank equivalents**. Change the planned equivalents for #2 to 0.8, set #4 to **Byproduct** and choose #3 as the desired product. Review the equation and compare with the saved example.

| Record order | Original role | Formula | Imported coefficient |
| --- | --- | --- | ---: |
| 1 | Reactant | C₂H₄O₂ | 1 |
| 2 | Reactant | C₂H₆O | 1 |
| 3 | Product | C₄H₈O₂ | 1 |
| 4 | Product | H₂O | 1 |

The file reader preserves the original ratio separately from planned equivalents. A unique elemental balance alone cannot establish a feasible reaction. The CDXML fixture was written for software testing. A round trip through ChemDraw remains untested. See the [worksheet and reporting guide](../../docs/worksheet-084.md) for multistep use, units and limits.
