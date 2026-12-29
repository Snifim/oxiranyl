# Where public structures stop in Oxiranyl 0.111.0

**Prioritize import and chemistry review.** Of 12 public complexes, seven stopped at import. All five assessable entries reached the intended bound component, covering seven copies. Four of those five then stopped at preparation. Only 1FKJ produced a rigid receptor proposal and a qualifying site. These are outcomes of this particular software challenge. The panel is small and deliberately varied. It gives no estimate of performance on future structures.

[Predeclared plan](roadmap-0111-coverage.md) · [Source hashes](../benchmarks/receptor-panel-0111.json) · [Per-entry evidence](../benchmarks/receptor-coverage-0111.json) · [Mac implementation](https://github.com/Snifim/oxiranyl/commit/8ec723010a8a6047f772f722acc114a79af2fadd)

## Entry outcomes

All 12 original mmCIF files were retrieved from RCSB PDB on 29 December 2026 UTC. Entries link to the public source and its ligand and publication metadata. The site column shows box sides in Å for eligible target copies. A dash means import stopped before site selection. Each entry counts once.

| Entry | Target | Site | First outcome and follow-up |
|---|---|---|---|
| [1IEP](https://www.rcsb.org/structure/1IEP) | STI | 29.8, 30.0 | Refused at Gln A 498. The observed segment ends inside the deposited sequence. |
| [3ERT](https://www.rcsb.org/structure/3ERT) | OHT | — | Backbone check. Cys A 381 has alternate backbone positions. Pro A 552 separately lacks backbone atoms. |
| [3PTB](https://www.rcsb.org/structure/3PTB) | BEN | — | Zero occupancy at Lys A 60 CG. Insertion codes and explicit connections also occur. |
| [3TCT](https://www.rcsb.org/structure/3TCT) | 3MI | — | Backbone check. Met A 13 has multiple Cα positions. |
| [1FKJ](https://www.rcsb.org/structure/1FKJ) | FK5 | 29.6 | Proposal returned. All 832 heavy atoms matched, with 188 polar hydrogens and summed partial charge +1 e. |
| [1RBP](https://www.rcsb.org/structure/1RBP) | RTL | — | Asp A 175 lacks Cα, C and O. Explicit disulfides also occur. |
| [2PRG](https://www.rcsb.org/structure/2PRG) | BRL | 23.5, 25.5 | Continuity check failed before B 248. Recheck chain roles and construct gaps. |
| [1YET](https://www.rcsb.org/structure/1YET) | GDM | 21.5 | Refused at Glu A 223. The observed segment ends inside the deposited sequence. |
| [2W26](https://www.rcsb.org/structure/2W26) | RIV | — | Insertion at Ala A 61A. Incomplete Thr A 244, metals and connections also occur. |
| [1DRF](https://www.rcsb.org/structure/1DRF) | FOL | 24.3 | Gln A 12 lacks five side-chain heavy atoms. |
| [3MXF](https://www.rcsb.org/structure/3MXF) | JQ1 | — | Alternate position with occupancy 0.5 at Ser A 51 CB. |
| [1X70](https://www.rcsb.org/structure/1X70) | 715 | — | Backbone check. Ser A 323 has alternate backbone positions. |

## What to fix first

1. **Show every issue before asking for a repair.** Four imports returned the same backbone message. In three, the first offending residue had duplicate backbone positions from alternate conformations. In one, expected atoms were genuinely absent. The current reader sorts N, Cα, C and O and compares the first four names. Two N entries can therefore mask the rest. Inventory each required name, its alternates and occupancy before reducing coordinates to one position. Display the chain, insertion, residue, distance to the chosen component and every unresolved issue. Keep the source immutable.
2. **Separate viewing from preparing.** Allow a read-only view of partial structures, alternate locations and insertion identifiers. Select coherent conformers across affected residues, retain the selection as a derivative and block preparation when identity or occupancy is unresolved. A proximity flag should prioritize inspection. It cannot authorize deletion. In 3TCT, a residue with alternate positions has an observed atom 3.229 Å from an observed target atom. This is the minimum across recorded positions, including alternates. It does not establish a simultaneous contact.
3. **Determine boundaries from sequence and chemistry.** Seven entries lack OXT on at least one last observed ATOM residue. Both 1IEP chains have 17 subsequent declared polymer sequence positions outside the ATOM span. The corresponding count for 1YET is 13. These two cases failed the free-terminus template. Automatically appending an oxygen could introduce a charged end at a sequence break. Cross-check constructs, modified residues, missing segments and caps. Sequence coverage alone cannot establish terminal chemistry. Distinguish proposed corrections from measured coordinates.
4. **Classify links by both partners.** Four entries have explicit connection records. None names the selected ligand as a partner. This does not establish the absence of chemical links. Investigate disulfides, metals, covalent connections and excluded cofactors separately. Preserve conservative refusals until the chemistry has independent support.

These flags overlap. There is no measured gain from removing any one guard. The next comparison should freeze these files, preserve refusals, and require the app to explain each barrier without changing evidence. Measure actual improvement on an additional untouched panel before claiming generalization.

## Scope and reproducibility

The audit exercised the installed Mac worker and the original Rust suggestion function in a test-only copy of the pinned revision. It did not exercise pointer interaction on these structures. All recognized protein chains of model 1 in the deposited asymmetric unit were retained for this test. Author IDs and heavy-atom counts agreed in all five imported models. The assembly, relevance of every retained chain and exclusions still require review. All retained histidines were deliberately set to HIE to test compatibility, including three in 1FKJ. No chemical validity is inferred from these settings. No real-protein docking or dynamics ran.

The site test is conditional on a known bound component. It cannot show that Oxiranyl would identify a new pocket without a ligand. The exact Rust code ranked all eligible components, applied its cap and checked nearby residues. Independent reads of the source atom table checked the original heavy positions against the proposed box. Of 16 target copies, seven were assessable across five structures. All seven passed. Maximum centroid discrepancy was 0.000070 Å and smallest observed padding was 6.0081 Å. These numbers measure arithmetic consistency, far finer than the structural evidence.

Structural and QA advisers requested separate accounting for connections, precise ordering of the native site filters and correct treatment of observed termini. The predeclared endpoints were unchanged. Residue-level explanations, alternate-position distances and sequence coverage are exploratory follow-up. Modified positions can be represented outside ATOM records. Neither a missing ATOM position nor a missing OXT proves a particular repair is needed.

With fresh approval and the exact installed runtime, place the 12 pinned original files in the ignored build/lab0111/public directory as ACCESSION.cif. The wrapper reads only these records. It refuses mismatched file hashes or an existing run directory. It uses the existing offline Cargo cache and writes to ignored build folders. Two runs on this Mac produced identical summaries. This is local repeatability only.

```sh
bash benchmarks/receptor_coverage_0111.sh first
bash benchmarks/receptor_coverage_0111.sh repeat
cmp build/lab0111/coverage-first/coverage.json build/lab0111/coverage-repeat/coverage.json
cmp build/lab0111/coverage-first/coverage.json benchmarks/receptor-coverage-0111.json
```

The recorded final runs used the separate review-a and review-b directories to preserve earlier evidence. Check the published aggregate alone with `python -B -S tests/check_receptor_coverage.py`. No original coordinate files or prepared receptors ship with this audit.
