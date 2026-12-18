# CP-17 pose recovery in PyMOL and Oxiranyl

**16 December 2026 · Mac readback complete · Covalent study blocked**

PyMOL 3.1.9 measured the three saved noncovalent Vina leaders against the experimental 8P0T model. Each misses the prespecified 2 Å geometric cutoff. The two programs agree on the miss. PyMOL did not run a second search.

| Saved seed | Oxiranyl RMSD (Å) | PyMOL RMSD (Å) |
|---|---:|---:|
| 17003 | 4.2217 | 4.221662 |
| 17001 | 4.9091 | 4.909055 |
| 17002 | 5.6648 | 5.664762 |

## How to inspect it

In Oxiranyl, choose **Docking → Switch study → CP-17 · Tv20S · 8P0T → PyMOL check**. Restore the parent if a saved analogue is selected. Select a seed, toggle **Overlay deposited X5C**, or choose **Save comparison…** to keep the JSON summary. The overlay uses the original protein coordinates. The parent can no longer be overlaid on an identical copy of itself.

![CP-17 check on Apple Silicon](figures/mac-cp17-check.jpg)

The local **CP-17 comparison.pse** opens in PyMOL. Select any of its three named scenes. Orange sticks show one saved leader and magenta sticks show X5C. The grey cartoon provides local protein context. The saved poses contain display connectivity only. This session is unsuitable for chemical preparation. The Mac app displays the verified snapshot without requiring a PyMOL installation.

## Which question did the check answer?

The [comparison protocol](../benchmarks/cp17-check.md) uses the [original scaffold](tv-redocking.md). PyMOL loaded the public [8P0T model](https://www.rcsb.org/structure/8P0T) independently, and all 57 X5C heavy-atom positions agreed with the app snapshot within 0.000012 Å. The chain was DA in label notation and L in author notation. Each pose was compared on 44 unchanged heavy atoms, in the protein frame, with the two allowed phenyl assignments. A translation control measured 3.000000 Å. The extra digits describe numerical agreement only.

The predictions and correspondence are shared inputs. This checks the viewer and the distance calculation. The results cannot distinguish a sampling error from a scoring error, a preparation problem or the effects of different chemical states. No PyMOL docking plugin was tested.

## Why the covalent pilot stopped

The [free CP-17 record](https://pubchem.ncbi.nlm.nih.gov/compound/135382622) and the [threonine record](https://pubchem.ncbi.nlm.nih.gov/compound/6288) supply 44 carbon atoms in total. For the proposed addition model the in-chain threonine contributes four carbons, one nitrogen and two oxygens, including the backbone carbonyl. Hydrogens and the terminal leaving group of free threonine are excluded from this heavy-atom check.

| Inventory | C | N | O |
|---|---:|---:|---:|
| Free CP-17 | 40 | 5 | 5 |
| In-chain threonine | 4 | 1 | 2 |
| Expected sum under that assumption | 44 | 6 | 7 |
| Deposited X5C and its dictionary | 45 | 6 | 6 |

The total heavy-atom count matches. The elements do not. The [X5C dictionary](https://files.rcsb.org/ligands/download/X5C.cif) and the coordinate file agree, so switching viewers cannot resolve this discrepancy. The [8P0T validation report](https://files.rcsb.org/pub/pdb/validation_reports/p0/8p0t/8p0t_validation.xml.gz) lists residue inclusion 0.7193 and Q-score 0.533 for this component. Those summaries do not identify the disputed element. We read the [EMD-17337 metadata](https://www.ebi.ac.uk/emdb/EMD-17337) and the archive validation summary. We did not reinterpret local density or assign a corrected structure. The [original paper](https://doi.org/10.1038/s41467-024-53022-w) describes the complex. No authoritative reconciliation was found in the material reviewed.

The discrepancy is a stop condition under the [project's chemical identity and covalent model criteria](validation.md). It does not prove the deposit is wrong or establish why earlier noncovalent runs missed. No new covalent engine was enabled and no new search ran. The next decision needs an authoritative reconciliation of the linked component, independent product and density review, and a signed-off atom correspondence. The deposited geometry must stay separate from any future prediction and any imposed anchor must be excluded from pose-recovery claims.

## Reproducibility

The [read-only script](../benchmarks/cp17_check.py) takes the pinned 8p0t.cif.gz, a directory containing X5C.cif and report.xml.gz, and a new output directory. It uses the PyMOL Python environment, never submits structures and produces a new comparison.json and scene file. The [result record](../benchmarks/cp17-pymol.json) lists source hashes and controls. Only the report and code are versioned. The binary session stays local. Public records were checked on 16 December 2026. Independent review remains pending.

## 0.7.0 identity follow-up

On 16 December 2026 the offline audit narrowed the discrepancy to one substituent under the proposed correspondence. The [paper](https://doi.org/10.1038/s41467-024-53022-w) describes a morpholino adduct. Starting at shared scaffold atom C37, the next carbon in the saved parent graph has a terminal oxygen. In the [deposited X5C dictionary](https://files.rcsb.org/ligands/download/X5C.cif), the corresponding C45 neighbors are C37, O47, C54 and C46. The dictionary explicitly labels C46 as carbon, bonded to C45 and three hydrogens. Both the atom and the bonds support the deposited methyl assignment. The proposed correspondence would require oxygen at that position. This accounts for the elemental difference under that hypothesis. It does not establish a corrected structure.

The four archived C45–C46 distances span 1.469–1.472 Å. These are model distances in copies of the same deposition. They cannot independently identify the element. No local map was interpreted, coordinates changed, chemical graph repaired or covalent search run. The [audit](../benchmarks/pose_audit.py) checks the archived parent graph, shared scaffold and X5C neighborhood. The pinned dictionary hash is in the [input record](../benchmarks/cp17-pymol.json).

**Question for the depositors or wwPDB, pending researcher follow-up**

> Could you confirm the element, connectivity and atom correspondence intended at X5C C46 adjacent to C45 in 8P0T, and provide the refinement restraint dictionary or an authoritative revision? The archived dictionary encodes a methyl group at that site, while the proposed correspondence to the free inhibitor accounts for an oxygen there.

Keep the reference unassessed for covalent recovery until independent chemistry and local density review agree. This discrepancy does not explain the noncovalent misses by itself.

## 18 December 2026 · Public file reconciliation

The [8P0T model](https://www.rcsb.org/structure/8P0T) and [X5C dictionary](https://files.rcsb.org/ligands/download/X5C.cif) were retrieved again. Both hashes match the archived inputs. The [read-only check](../benchmarks/cp17_identity.py) compares all heavy-atom names and elements across the four X5C copies with the CCD, reads the explicit protein links and checks the proposed mapping against the saved parent. Run it on a directory containing the two pinned public files named 8p0t.cif.gz and X5C.cif. Its [machine-readable result](../benchmarks/cp17-identity.json) is also available in Validation.

The four copies agree on C46. The deposited inter-residue connection is X5C C51 to the backbone N of author Thr 2 (label residue 1). This is distinct from the disputed substituent at C45. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11452676/) describes the Thr1 adduct. Treating the composite component as a free ligand and adding another complete Thr1 would require an independently justified mapping. The archive establishes the recorded carbon assignment, while the intended product remains unresolved. No graph was edited, no local density interpreted and no CP-17 search performed. The request for a restraint dictionary above remains open.
