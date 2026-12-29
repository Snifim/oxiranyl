# 0.111.0 public receptor compatibility audit

Freeze the installed build at 8ec723010a8a6047f772f722acc114a79af2fadd. Use the existing isolated Mac runtime only. No replacement, real-protein search, dynamics, chemistry repair, transfer to user projects or scientific promotion. This is a descriptive software audit of a deliberately varied convenience panel. Do not infer population frequencies, biological assemblies, correct protonation, affinity or pose recovery.

## Frozen panel

The following pairs of accession and bound component come from the linked RCSB PDB entry descriptions and ligand pages. Include every row once even if it cannot be retrieved or parsed. No substitutions or format shopping. Use original asymmetric-unit mmCIF from files.rcsb.org, first coordinate model, with dates and SHA-256. Preserve source bytes outside version control. Reject covalently attached target ligands from preparation and retain the refusal in the denominator.

* [1IEP](https://www.rcsb.org/structure/1IEP) · STI
* [3ERT](https://www.rcsb.org/structure/3ERT) · OHT
* [3PTB](https://www.rcsb.org/structure/3PTB) · BEN
* [3TCT](https://www.rcsb.org/structure/3TCT) · 3MI
* [1FKJ](https://www.rcsb.org/structure/1FKJ) · FK5
* [1RBP](https://www.rcsb.org/structure/1RBP) · RTL
* [2PRG](https://www.rcsb.org/structure/2PRG) · BRL
* [1YET](https://www.rcsb.org/structure/1YET) · GDM
* [2W26](https://www.rcsb.org/structure/2W26) · RIV
* [1DRF](https://www.rcsb.org/structure/1DRF) · FOL
* [3MXF](https://www.rcsb.org/structure/3MXF) · JQ1
* [1X70](https://www.rcsb.org/structure/1X70) · 715

## Endpoints before inspecting coordinates

1. Inventory the original records independently of the app. Identify target copies by author chain, residue, insertion and component. Report alternate sites, incomplete or ambiguous atoms, chain breaks, nonstandard residues, links, metals and missing terminal oxygens as overlapping flags. A flag indicates a review burden. Avoid assigning causality from a flag alone.
2. Call the shipped local structure reader. Apply explicit retain roles to all recognized protein chains as a fixed stress test of unchanged inputs. Compare retained chain IDs and heavy-atom counts with the source. All-chain selection can retain peptide ligands or unnecessary copies. Do not infer that any selected complex is the biological receptor.
3. Test placement of the named component independently after chain selection, even if preparation fails. Match author identifiers and heavy-atom centroid within 0.001 Å. Require full recorded occupancy, no alternate site, at least six heavy atoms and a fit within the 32 Å maximum at 6 Å padding. Check the suggestion cap of 32 candidates by descending heavy-atom count and protein neighbors within 8 Å. Confirm the chosen box contains every observed target heavy atom with the requested padding within 0.001 Å. Count a structure once if any target copy qualifies. Keep per-copy results. Distinguish a reconstruction of suggestion rules from a rendered UI test. A site match is a geometric control only.
4. Test the installed preparation worker with the retained chains. Use HIE at all retained histidines as an explicit fixed software challenge only. Do not export a usable receptor. Record the first actual error by stage separately from the inventory. If a proposal is returned, independently check heavy atom identity, count, charges, positions and proximity to the intended component. Stop downstream work on disagreement. Count a usable software path only if selection, placement and preparation checks all pass for the same input.
5. Present totals over all 12, the first failing stage and the most frequent overlapping issues. Rank follow-up work by potential coverage without suppressing chemistry checks. Repeat offline using frozen digests. No coordinates or executable models in the report.
