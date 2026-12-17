# Try a complete reaction in Stoichiometry

These two synthetic files describe the same four structures in one step. They exercise file import and elemental accounting only. They contain no experimental conditions or quantities.

1. Open **Stoichiometry → Reaction scheme → Open CDXML / RXN / MOL / SDF** and select [complete.cdxml](complete.cdxml). Alternatively, paste the contents of [complete.rsmi](complete.rsmi) into **Reaction SMILES** and click **Read reaction**.
2. Review **Step 1**. Expect the following four entries. Names can come from the local reference library or fall back to the formula.
3. Select **Append reviewed step** once. It adds rows to the existing sheet. Importing both copies and appending each would duplicate the same step.

| Order | Role | Formula | Suggested ratio relative to the first reactant |
| --- | --- | --- | ---: |
| 1 | Reactant | C₂H₄O₂ | 1 |
| 2 | Reactant | C₂H₆O | 1 |
| 3 | Product | C₄H₈O₂ | 1 |
| 4 | Product | H₂O | 1 |

**Before using any quantities**, review the material form, assay or purity, scale and actual equivalents. In Mac 0.8.3 an imported non-product starts as a solid and purity starts at 100%. Those are software defaults. A zero under equivalents can mean the importer had no unique answer. An equation can balance even if it represents no chemical change.

The synthetic CDXML was written for this importer. Compatibility with a particular ChemDraw export or round trip through ChemDraw remains untested. The [engineering review](../../docs/worksheet-083.md) lists the verified cases and the remaining gaps.
