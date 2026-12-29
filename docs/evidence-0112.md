# Oxiranyl 0.112.0 · Inspect a protein before docking

Mac development build 77. Work offline with public or synthetic inputs. A coordinate file can now show what needs attention even when rigid preparation is unavailable.

## Choose the site and review a copy

1. In Docking → New study, open a PDB or mmCIF file or select a saved library entry. Open the inspector if hidden. The current study remains active during inspection. Save work you intend to keep before switching models.
2. Under **Bound components**, expand a component by its author chain and number. The list gives minimum measured heavy-atom distances up to 5 Å. It includes alternate positions across chains in this file. Check the biological assembly, copy and component identity. A buffer molecule can also appear. Missing neighbors can reflect missing coordinates. This step does not generate crystal mates or infer a new pocket.
3. Select **Remember for Site** to carry one component forward. Search for residue numbers, atom names and issue types. Check connections, occupancy, sequence breaks and missing ends. **Save inspection** exports local JSON with source hashes, model index, issue list, neighbors and proposed choices. The report excludes the coordinate files and grants no authorization.
4. For an alternate, choose one complete set plus shared atoms. **Suggest by occupancy** proposes the greatest average occupancy, with alphabetical ties. Check atom compatibility and neighboring groups. This deterministic rule cannot resolve coupled disorder. A lone partial observation, inconsistent occupancy or mixed labels cannot establish a complete state. Selected positions are treated as fully occupied in the modeled copy.
5. The optional **Exploratory lysine model** fits one otherwise complete lysine missing exactly CD, CE and NZ beyond CG. It evaluates 27 staggered combinations of χ2–χ4 at 180° or ±60°, using C–C 1.52 Å, C–N 1.49 Å and 111° angles. It screens against other heavy atoms including source ligand and water at 3.1 Å plus nonlocal same-residue atoms at 2.85 Å. Selection prefers more trans bonds, then greatest clearance, then trial order. It assumes protonated lysine in local preparation. No density, rotamer frequency, relaxation or energy fit is used. Do not infer that the modeled atoms were observed. Keep incomplete backbones, other side chains, links, metals and unverified termini for expert review.
6. **Check candidate** previews the import inventory. **Use checked model** reruns the worker and compares the entire result before clearing the old setup. Discarding a proposal leaves the earlier setup intact. **Inspect original** returns to the original coordinates for another choice. To keep exact input files and the reconstruction recipe in the study, enable **Include exact inputs in study**. A results-only archive cannot reconstruct inputs.
7. Review the retained chains and histidines. Follow the [rigid receptor guide](evidence-0111.md). At Site, confirm the remembered component and click its box button. It requires a unique matching component and the contacting chains retained. Check the final position visually. The 6 Å padding and 32 Å maximum are starting constraints. Choose another site manually where appropriate.
8. For a known pose, supply a mapped, same-frame 3D MOL or SDF reference with the same identity and stereochemistry. Review the copy disclosure before confirming. In Results expand **Reference recovery**. Compare rank one with the best rank per seed. The 2 Å rule is independent of the family cutoff. A lower-rank hit separates a recovered alternative from a top-rank hit. A miss across all returned poses cannot isolate a scoring failure.
9. Select a pose to compare the centroid shift and the remaining RMSD after subtracting translation. Their squares sum to the squared symmetry-corrected heavy-atom RMSD, with no ligand rotation fitted. Rotation and deformation both contribute to the remaining term. Kept, lost and gained refer to residues with any heavy pair within 4 Å. Atom identity may change. Neither contact counts nor docking scores measure affinity.

## Retest of the same 12 public structures

[Predeclared rules and secondary amendment](roadmap-0112-spec.md) · [Previous audit](receptor-coverage-0111.md) · [Aggregate observations](../benchmarks/receptor-results-0112.json) · [Coordinate pins](../benchmarks/receptor-panel-0111.json) · [Component pins](../benchmarks/component-pins-0112.json)

All twelve original files were inspected. All twelve target component dictionaries agreed with the corresponding public CCD atom and bond records. Eleven files had at least one traceable target neighborhood before import, covering 14 copies. Two 3TCT ligand copies were alternate or partial. The post-import site test uses the previous native ligand centroid, 8 Å neighborhood and box algorithm, distinct from the new 5 Å contact list.

| Endpoint, counting each structure once | 0.111.0 | 0.112.0 primary |
|---|---:|---:|
| Strict import without changes | 5/12 | 5/12 |
| Import including explicit alternate choices | 5/12 | 7/12 |
| Target passes native site check | 5/12 | 6/12 |
| Rigid proposal and target site | 1/12 | 1/12 |

| PDB | Flagged residues | First remaining limit |
|---|---:|---|
| 1IEP | 4 | Observed segments end inside the sequence. Missing terminal oxygen. |
| 3ERT | 16 | Incomplete backbone after resolving alternates. |
| 3PTB | 54 | Zero occupancy, insertions and links. |
| 3TCT | 27 | Imports with 23 choices. Terminal chemistry and disordered ligand unresolved. |
| 1FKJ | 0 | Proposal only. His A 87 NE2 is 3.65 Å from FK5. No established tautomer. |
| 1RBP | 1 | Terminal backbone missing. |
| 2PRG | 5 | Break before B 248. |
| 1YET | 2 | Unobserved terminal sequence. |
| 2W26 | 22 | Insertion, metal and connection review. |
| 1DRF | 1 | Missing Gln A 12 side chain. |
| 3MXF | 5 | Imports with four choices. Lys A 141 incomplete. |
| 1X70 | 9 | A close cysteine pair needs link review. |

No primary case advanced to searches. The single complete mechanical proposal uses HIE as an implementation test. A zero residue flag count does not resolve protonation. The small, deliberately varied panel cannot estimate performance on future structures.

## Secondary challenge and failure analysis

Only [3MXF](https://www.rcsb.org/structure/3MXF) was additionally evaluated with the exploratory lysine method. Ten trials passed. The all-trans choice had 3.23 Å nearest external clearance and 9.0554 Å minimum added-atom distance to JQ1. The PDBQT matched all 1,059 retained measured atoms and three modeled atoms, plus 233 polar hydrogens. The model used the deposited environment including the reference ligand during steric screening. This is a reference-informed development test.

The entry dictionary and [JQ1 CCD](https://www.rcsb.org/ligand/JQ1) both specify HNAP on NAP and the +1 component. The explicit CCD graph, mapped 3D stereo and both canonical isomeric descriptors agreed. The defined ion is a modeling assumption. Its predominant solution or bound protonation state is unverified. No other ion or tautomer was tried. Only the CCD text graph was embedded with ETKDGv3 seed 1700 and MMFF. The 21.5 Å box came from the deposited ligand. The search used Vina 1.2.7, effort 4, CPU 2 and five modes per seed. Waters were excluded from docking.

| Seed | First and best RMSD (Å) | Best rank | Centroid shift (Å) | Centered RMSD (Å) |
|---|---:|---:|---:|---:|
| 1701 | 5.008 | 1 | 0.988 | 4.909 |
| 1702 | 4.972 | 1 | 0.982 | 4.874 |
| 1703 | 4.981 | 1 | 0.984 | 4.882 |

**Zero of 15 poses passed.** All three leaders retained eight of ten reference neighbors, lost two and gained three. The large centered residual shows the mismatch remains after removing translation. It does not establish a unique mechanism. All 15 symmetry-aware distances were independently recomputed with RDKit CalcRMS without fitting. Those two calculations use the same source graph. This is an arithmetic cross-check only. There was one batch and no result-driven retry.

## Verification and limits

Tests use the installed, isolated interpreter and existing tools. With authorized local pins under the ignored build folders, the audit driver supports collect, sites, verify and replay. Replay needs the original local archive. The separate dock operation starts a new workload and requires explicit authorization. Only the aggregates, code and hashes ship. The raw source, detailed pilot archive, credentials and user files are excluded. The native development build carries no scientific promotion. Keep the BBB primary and all existing holds in force.
