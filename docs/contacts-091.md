# Oxiranyl 0.9.1 · Reading pocket contacts on Mac

**Build 29 · 17 December 2026 · Exploratory geometry.** [Try it in the viewer](structure-library.md#compare-poses-and-contacts) with the saved public imatinib example. The measurements below describe the coordinates stored in the app. Opening the example requires no docking run.

## Why ASP 381 is Shifted

In 1IEP, chain A, run 1, both poses approach the backbone of Asp 381. The closest polar pair changes, and the estimated donor direction reverses.

| Pose | Protein atom | Imatinib atom | Donor | Heavy distance | H···acceptor | D–H···A |
|---|---|---|---|---:|---:|---:|
| A · pose 1 | N | O 8 | Backbone N | 2.92 Å | 2.00 Å | 150.2° |
| B · pose 2 | O | N 6 | Ligand amide N | 3.02 Å | 2.09 Å | 152.1° |

The heavy atoms come from the saved poses. **Both H positions are modeled.** Both geometries meet the display limits. Neither result establishes a hydrogen bond, its persistence, or an affinity difference. The two poses are alternatives in one receptor frame. There is no time axis.

## How to read a comparison

One row represents a residue and contact class. Counts refer to rows. The list shows the shortest distance on each side. Expand the row for all contributing atom pairs. Classification uses the entire set of protein atom names and ligand atom indices, independent of which pair happens to be closest. Ring atom indices are compared as a set.

| Status | Meaning relative to pose A |
|---|---|
| Conserved | Exactly the same atom pairs qualify in B. The distances can change. |
| Shifted | Both poses have this contact class at this residue, with at least one pair added, removed or replaced. |
| Gained | Only B has the row. |
| Lost | Only A has the row. |

Unassessed flags insufficient evidence. The app requires matching ligand identity, atom order and connectivity to decide between Conserved and Shifted. Built-in examples have fixed identities. Custom studies use the prepared ligand digest. Indices are one-based and local to each pose. Different ligands may reuse the same number. There is no symmetry remapping. Distinct contact classes are evaluated separately, so crossing a cutoff can change more than one row.

The version 2 contact JSON preserves the receptor frame, atom identities, all rows including filtered ones, number of shared pairs where comparable, individual distances, supported hydrogen coordinates and angle results. [Original study records](study-090.md#what-can-you-reproduce) are unchanged.

## Hydrogen geometry

The [geometry code](../native/src/pocket/compare/geometry.rs) checks N/O pairs. A candidate must have a donor–acceptor distance from 2.0 to 3.5 Å, an H–acceptor distance at most 2.5 Å and a donor–H–acceptor angle of at least 120°. These are display conventions inherited from the earlier comparison. The hydrogen is the angle vertex. The row classification remains separate from the angle result.

- **Prepared H** uses mapped ligand donor coordinates from a supported saved study. For several attached H atoms, the display prefers a passing geometry, then the largest angle.
- **Modeled backbone H** uses the preceding carbonyl carbon and current alpha carbon of a connected, non-proline standard residue. The acceptor must be supported by ligand typing or the saved imatinib carbonyl.
- **Modeled amide H** covers the secondary amide in the bundled imatinib example. Both modeled cases place H 1.01 Å from N on the exterior bisector of the two bonds, independently of the acceptor. This is an idealized planar approximation. For background on placement uncertainty see [Brünger and Karplus, Polar hydrogen positions in proteins](https://pubmed.ncbi.nlm.nih.gov/3227015/).
- Protein acceptors are restricted to supported backbone and side-chain oxygens. Missing or unsupported geometry stays unassessed. There is no automatic assignment of side-chain protonation, solvent bridges or metal coordination. The app never inserts the displayed H into a study or changes a score.

## Wireframe

The [wireframe](../native/src/pocket/wire.rs) draws whole residues with a heavy atom inside the selected radius of the active ligand or its comparison partner. A selected residue can remain visible outside the radius. The display is limited to the nearest 240 sites, with selection priority. The **Layers** radius controls display only. The contact calculation still uses 4 Å for heavy pairs, less than 2 Å for short pairs, and 5.5 Å for supported aromatic centers.

Thin lines use standard residue templates and distance checks. Peptide connections require consecutive residues in a single chain and compatible positions. Missing atoms leave gaps. Unknown residues display as points. Deposited water and ion sites are optional and separate from protein contacts. The view preserves the original coordinates and cannot reconstruct omitted molecules.

## Local engineering checks

On Apple M5 with macOS 27.0.1 and Rust 1.100.1, 81 native tests passed. Two additional hardware controls passed separately. The remaining opt-in inspector test requires a separate project environment. The host Python suite passed 66 tests with 17 optional skips. Both synthetic fixture archives and reports matched across two fresh inspections apiece.

Checks covered the four classes, a change in nearest-pair order, partial overlap, incompatible ligand identities, missing hydrogen data, angle and distance limits, proline, chain breaks, the ASP 381 display and export, and hidden residues. The Mac render check used the saved 1IEP example in both themes. Across five frames, the installed and packaged views matched throughout the viewport and inspector. Two frames differed only within one sidebar row. These checks support the software behavior only. No new docking, coordinate downloads or biological validation were performed. [Independent review gates](validation.md) remain in effect.
