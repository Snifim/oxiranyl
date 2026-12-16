# Oxiranyl validation summary

16 December 2026 · Independent review pending. The biological controls below are saved results from 15 December.

## Mac · same-engine comparison

**Synthetic check** · 5 matching poses

A synthetic software check matched all five ranked scores and heavy-atom coordinates. Oxiranyl’s packaged worker and a separate invocation of the same AutoDock Vina 1.2.7 binary produced identical PDBQT bytes. Altering a reported score failed the check. This single artificial case tests reproducibility and parsing only.

PyMOL independently read the 26 saved 1IEP poses. Its coordinate and contact checks did not involve a second search. A PyMOL plugin may use a different engine or preparation method.

In custom Results, open Run details and comparison. A file comparison can show whether two outputs are identical. Formatting alone can change the bytes. Neither an exact match nor a favorable score establishes binding.

[PyMOL](https://pymol.org/) · [Vina FAQ](https://autodock-vina.readthedocs.io/en/latest/faq.html)

## CP-17 · PyMOL comparison

**Reference identity unresolved** · 0 of 3 saved poses recovered

PyMOL 3.1.9 measured 4.22, 4.91 and 5.66 Å on the same saved noncovalent poses. The 44 shared atoms were compared without fitting. A 3 Å translation returned 3 Å. No independent docking was performed.

Free CP-17 has 40 carbons. The threonine residue contributes four. Both the 8P0T model and the X5C dictionary contain 45 carbons. The deposited component also contains one fewer oxygen than the combined inventory under the assumed addition model.

This discrepancy blocks covalent pose validation. It does not identify the cause of the earlier noncovalent misses. No structure was repaired and no new covalent pose was calculated.

[8P0T](https://www.rcsb.org/structure/8P0T) · [X5C dictionary](https://files.rcsb.org/ligands/download/X5C.cif) · [Free CP-17](https://pubchem.ncbi.nlm.nih.gov/compound/135382622) · [Threonine](https://pubchem.ncbi.nlm.nih.gov/compound/6288)

## Tv20S · CP-17

**Pose recovery failed** · 0 of 3 search leaders passed

The best-scoring pose missed the 8P0T scaffold by 4.22 Å. The other leaders were 4.91 and 5.66 Å away. The preset criterion required ≤2 Å and no heavy-atom pair below 2 Å in at least two runs.

Free CP-17 was generated independently. The known β5 pocket came from the bound structure. The receptor omitted the catalytic Thr incorporated in X5C. We compared 44 shared atoms without a ligand fit, allowing a phenyl flip. The four edits lack experimental analogue poses. Their scores cannot establish potency or selectivity.

Miyamoto et al. used AutoDock-GPU with a modified receptor and visual pose selection. We ranked by Vina score. Their qualitative comparison provides no numerical RMSD target. PyMOL independently read the coordinates with less than 0.000013 Å discrepancy. This checks file handling only.

[8P0T](https://www.rcsb.org/structure/8P0T) · [Miyamoto et al.](https://doi.org/10.1128/aac.00893-25) · [Silhan et al.](https://doi.org/10.1038/s41467-024-53022-w)

## Tv20S · carfilzomib

**Covalent pose unverified** · 11.96 Å top pose · ketone C to O47

The five poses came from one noncovalent Vina search. The top score was −9.182 kcal/mol. Pose 2 places the epoxide β carbon just 0.26 Å from the reference nitrogen, a severe overlap.

8P0T contains reacted CP-17. Removing X5C removed catalytic Thr1. We measured distances to its deposited O47 and N53 after ranking. The CP-17 six-membered ring and a seven-membered ring reported for other epoxyketones are distinct models. No carfilzomib product, reaction energy or binding affinity was computed.

Figure 7b reports Tv20S β5 inhibition by carfilzomib with IC₅₀ of 78.4 ± 17.3 nM. This assay cannot validate a pose. The separate CP-17 control failed pose recovery.

[PubChem](https://pubchem.ncbi.nlm.nih.gov/compound/11556711) · [8P0T](https://www.rcsb.org/structure/8P0T) · [Tv20S assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/) · [Schrader et al.](https://doi.org/10.1126/science.aaf8993)

## ABL · imatinib

**Control passed** · 6 of 6 top poses recovered

All leaders were within 0.297–0.371 Å of the reference and recovered all 21 contact residues. The thresholds were ≤2 Å RMSD and ≥70% contact recall. No heavy-atom pair fell below 2 Å.

This is a favorable 1IEP self-redocking control with a known site, bound starting conformation and rigid receptor. It cannot establish transfer to covalent proteasome inhibitors. The tutorial’s zero distance for its best mode is relative to itself. Oxiranyl used the deposited ligand and four symmetry mappings.

At exhaustiveness 32 the AutoDock Vina tutorial reports −13.23 kcal/mol. The three saved Vina scores were −13.269, −13.256 and −13.216. The largest absolute difference was 0.039 kcal/mol. These stochastic runs used different seeds. This same-engine comparison checks workflow consistency.

[Vina tutorial, section 5.b](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html) · [1IEP](https://www.rcsb.org/structure/1IEP)

## Blood–brain barrier

**Exploratory** · 0.724 ADMET-AI AUROC

On 1,424 filtered B3DB observations, the random forest reached 0.730 and the prevalence baseline 0.500. The 95% scaffold bootstrap intervals overlap for ADMET-AI (0.689–0.756) and the forest (0.698–0.761).

We recalculated AUROC, average precision and Brier loss from the saved predictions using separate ranking arithmetic. ADMET-AI gave 0.724, 0.661 and 0.252. The forest gave 0.730, 0.675 and 0.266. The prevalence baseline gave 0.500, 0.475 and 0.333. No model was refit for this check.

We used ADMET-AI 2.0.1 BBB_Martins on a filtered B3DB cohort, with a 300-tree Morgan fingerprint forest and a constant baseline. Exact training exposure remains uncertain. The peptide-like subset had only 10 positives and 58 negatives against a minimum of 20 per class. No CP-17 exposure claim is supported.

[ADMET-AI workflow](https://github.com/swansonk14/admet_ai/blob/main/docs/reproduce.md) · [B3DB](https://github.com/theochem/B3DB)

## Solubility and phase changes

**Reference checks** · 87,944 solubility rows checked

All retained solubility rows matched BigSolDB 2.2 on solvent, temperature, source DOI, mole fraction and converted concentration. This verifies data transfer. The library provides no solubility prediction for an unseen structure.

The index covers 4,970 distinct structure keys. It includes 3,992 boiling entries and 983 thermal records. Neutral structures with fully specified stereochemistry are eligible. Boiling entries also require a matching supplied InChIKey. Form, purity and pressure still require verification. Converted concentrations use pure solvent volume.

For methanol, ethanol, toluene and acetonitrile, Enalos values of 64.7, 78.2, 110.6 and 81.6 °C differed from NIST averages by 0.05, 0.15, 0.05 and 0.05 °C. This was a four-solvent spot check subject to rounding, unspecified Enalos pressure and possible shared sources. It does not measure prediction error.

[BigSolDB 2.2](https://doi.org/10.5281/zenodo.22648301) · [Dataset paper](https://doi.org/10.1038/s41597-025-05559-8) · [Enalos BP](https://doi.org/10.5281/zenodo.14392754) · [NIST methanol](https://webbook.nist.gov/cgi/cbook.cgi?ID=C67561&Mask=4) · [NIST ethanol](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64175&Mask=4) · [NIST toluene](https://webbook.nist.gov/cgi/cbook.cgi?ID=C108883&Mask=4) · [NIST acetonitrile](https://webbook.nist.gov/cgi/cbook.cgi?ID=C75058&Mask=4)

## SAR and proteasome selectivity

**Assay audit** · 18 / 18 numeric ratios reproduced

Of 20 rows in Miyamoto et al. Table 1, 19 report Tv20S β5 IC50 values. All 18 numeric human c20S / Tv20S β5 ratios agree within 0.01 using the displayed means. Compound 75 has a published lower bound. Compound 104 has no calculable ratio.

The table header and footnote specify human over Tv. The Figure 5 caption reverses that direction. The table arithmetic supports the former. Different substrates and activation conditions limit these comparisons. The 373-compound cellular screen measures growth inhibition and cannot replace enzyme measurements.

Model withheld. The extraction has no verified stereochemical series or independent holdout and falls below the required 60 development and 20 test structures. No model was fitted to these data. CP-17 appears in a separate experiment and the docking edits have no assay labels here.

[Miyamoto et al. · Table 1](https://doi.org/10.1128/aac.00893-25) · [Separate CP-17 assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/)

## Host-cell cytotoxicity

**Model withheld** · 4 inhibitors with measured CC50

Van Truong et al. Table 1 reports HEK293T viability after 48 h. Four inhibitors have numerical CC50 values. Two assay controls are displayed separately, one as a lower bound. This panel does not measure CP-17.

One cell line, one publication and no independent test series. No CC50 fit, uncertainty calibration or accuracy estimate was possible. Neither GI50 nor a protein docking score substitutes for host-cell viability.

Custom public panels undergo separate structure, protocol, series and source checks. Model estimates are withheld if evidence, negative controls, error, interval or domain checks fail. Session outputs never change this fixed assessment.

[Van Truong et al. · Table 1](https://doi.org/10.1128/aac.00382-26) · [Separate HeLa context](https://pmc.ncbi.nlm.nih.gov/articles/PMC6811414/)

## SAR validation protocol

**Software checks only** · 0 qualified published panels

The custom evaluator separates IC50, log selectivity and cell-specific CC50. It compares a five-neighbor fingerprint model with the training median using grouped development folds and a separate publication holdout.

MoleculeNet uses scaffold splits on selected tasks. Oxiranyl also checks parent structures, series, independent publications and fingerprint overlap. Its endpoint and domain checks follow OECD principles. The studies do not share test sets or labels, so their numerical performance cannot be compared.

A synthetic feature test passed the signal control and withheld predictions for shuffled labels. No real-world accuracy follows from this. Custom JSON reports include group errors, bootstrap MAE intervals and coverage when those stages run.

[MoleculeNet](https://doi.org/10.1039/C7SC02664A) · [OECD assessment framework](https://doi.org/10.1787/bbdac345-en)

## Custom study paths

**Software checks** · 2 protein models read

8P0T and 9RKZ each contained 28 chains. The viewer retained 47,550 and 48,726 protein heavy atoms respectively. No new human docking was performed.

One external-input workflow check used the fixed public 1IEP coordinate model, prepared receptor and imatinib ligand. It returned four poses. One caffeine input returned a BBB_Martins score of 0.982. Neither single example tests prediction accuracy.

For a custom study, verify the fitted coordinates, omitted components, receptor preparation and box. Study results are exploratory and have no independent sign-off.

[8P0T](https://www.rcsb.org/structure/8P0T) · [9RKZ](https://www.rcsb.org/structure/9RKZ) · [1IEP](https://www.rcsb.org/structure/1IEP)

## Evidence record

SAR input 49e87293f3ec · Protocol 0bb2ab041ca4 · 1IEP run 20261215T223350066469Z · BBB run 20261215T211200621528Z · Tv20S runs tv-run-3 and cfz-1 · Library dc5a47f97150. Recheck with python -m benchmarks.check_evidence and node --test tests/*.test.mjs using the pinned public inputs.
