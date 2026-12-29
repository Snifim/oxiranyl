# Unbound comparison · Oxiranyl 0.150.0 build 80

## Evidence and scope

The strict worker accepted 4 of 12 unedited inputs. Four references were assessable. One first-rank hit and one centroid hit occurred on different cases. Two structures had at least one nearby region. Neither allowed a nearby box. Zero automatic receptor proposals. Keep missing outputs separate from geometric misses. These development pairs are spent.

## Source follow-up on 0.150.0

The original worker checks the first four sorted atom names. A second alternate Cα can trigger a misleading incomplete-backbone error even when all four names are present. The installed app also has a separate inspection path. The patch changes strict import diagnostics only. It reports the residue, missing backbone names, alternate labels, duplicate identities or invalid occupancy. It preserves the refusal criteria, avoids automatic choices and leaves the input file intact. A mixed-failure control checks multiple issues within the same residue. No changes to locks, results, geometry, preparation, schemas, app build number, verification gates or chemical assumptions. Roll back this source-only patch by reverting the diagnostic change and associated tests.

## What happened between opening a protein and preparing it

[The protocol and 12 pairs](https://github.com/Snifim/oxiranyl/commit/b51b9e072ea1774a95152591f7f5b80ac6ef149d) were committed before retrieving any coordinates. [The complete predictions](https://github.com/Snifim/oxiranyl/commit/37c1e2a5143ac8930ae5a2e7c052c243e36fa21e) were committed before retrieval of the bound structures and component records. All 24 structures and 12 CCD files were obtained on December 29, 2026 UTC. No replacements. See the [frozen definitions](unbound-0150.md), [selection ledger](../benchmarks/unbound-screen-0150.csv), [predictions](../benchmarks/unbound-predictions-0150.json), [scores](../benchmarks/unbound-results-0150.json) and [post hoc checks](../benchmarks/unbound-diagnostics-0150.json).

The two sets of four are different. **4IZE** imported but its reference failed the residue check. **1UCH** had a reference but the app rejected its input. Only three had both a reference and a proposed site. Treat the first failure as a reason to investigate. Other issues may coexist.

| Unbound → bound · CCD | Unedited import or proposal | Reference check | Cα fit RMSD (Å) | First / closest site error (Å) | Protein center error (Å) |
|---|---|---|---:|---:|---:|
| [9C54](https://www.rcsb.org/structure/9C54) → [9C56](https://www.rcsb.org/structure/9C56) · FRJ | Alternate positions | Ambiguous Cα | — | — | — |
| [5H1J](https://www.rcsb.org/structure/5H1J) → [5H1M](https://www.rcsb.org/structure/5H1M) · M7G | Alternate positions | Ambiguous Cα | — | — | — |
| [2VFY](https://www.rcsb.org/structure/2VFY) → [2VFK](https://www.rcsb.org/structure/2VFK) · AMP | Alternate positions | Ambiguous Cα | — | — | — |
| [4IZE](https://www.rcsb.org/structure/4IZE) → [6P9E](https://www.rcsb.org/structure/6P9E) · O6D | No region | Residue mismatch, CME present | — | — | — |
| [3HNY](https://www.rcsb.org/structure/3HNY) → [3HNB](https://www.rcsb.org/structure/3HNB) · 768 | Alternate positions | Ambiguous Cα | — | — | — |
| [4IPC](https://www.rcsb.org/structure/4IPC) → [4LWC](https://www.rcsb.org/structure/4LWC) · 1XU | Alternate positions | Ambiguous Cα | — | — | — |
| [4YUM](https://www.rcsb.org/structure/4YUM) → [4N1R](https://www.rcsb.org/structure/4N1R) · WM3 | Alternate positions | Ambiguous Cα | — | — | — |
| [1SMB](https://www.rcsb.org/structure/1SMB) → [4AIW](https://www.rcsb.org/structure/4AIW) · IHP | Alternate positions | Residue mismatch, OCS present | — | — | — |
| [1UCH](https://www.rcsb.org/structure/1UCH) → [7YV4](https://www.rcsb.org/structure/7YV4) · JXY | Zero occupancy | 202 matched of 202 bound and 206 unbound | 0.673 | — | 13.56 |
| [8Z3H](https://www.rcsb.org/structure/8Z3H) → [8Z3J](https://www.rcsb.org/structure/8Z3J) · R75 | 1 region | 132/132 in both | 0.212 | 2.17 / 2.17 | 10.57 |
| [1NM8](https://www.rcsb.org/structure/1NM8) → [1S5O](https://www.rcsb.org/structure/1S5O) · 152 | 12 displayed of 15 clusters | 591/591 in both | 0.414 | 16.79 / 3.10 (rank 3) | 5.78 |
| [1QMT](https://www.rcsb.org/structure/1QMT) → [1H1H](https://www.rcsb.org/structure/1H1H) · A2P | 1 region | 134/134 in both | 0.313 | 21.28 / 21.28 | 9.44 |

Errors are distances to the transferred ligand heavy-atom centroid. A dash indicates missing evidence. The 2 Å containment test uses all ligand heavy atoms. RMSD measures the protein alignment. No docked poses were created.

| Outcome | Delivered / 12 attempts | Delivered / 4 assessable references | Conditional exact 95% interval |
|---|---:|---:|---:|
| First proposal within 6 Å | 1/12 | 1/4 | 0.6–80.6% |
| At least one displayed proposal within 6 Å | 2/12 | 2/4 | 6.8–93.2% |
| Protein centroid within 6 Å | 1/12 | 1/4 | 0.6–80.6% |
| First applicable center within 6 Å | 0/12 | 0/4 | 0–60.2% |
| Applicable hit with containment | 0/12 | 0/4 | 0–60.2% |
| Contained applicable hit and automatic preparation | 0/12 | 0/4 | 0–60.2% |

The 12-case column counts delivered successes and retains eight unknown references. It cannot estimate localization accuracy. The exact intervals condition on assessability and assume independent trials with common probability. This selected sample, the overlap between reference and import failures, and the wide intervals limit generalization. Among the three paired observations there was one grid-only hit, one centroid-only hit, one miss by both and no shared hit. One prediction was missing and eight references withheld. There is no evidence here of superiority or equivalence, including against established pocket-finding tools. No such tool was tested.

### What blocked progress

* **Water review.** Both nearby regions met the box margin but the 3.25 Å source-atom rule blocked both. The first center for 8Z3H had one nearby deposited water oxygen. The third center for 1NM8 had two. Twelve of 14 displayed centers were blocked by waters alone. Only ranks 6 and 12 in 1NM8 were available. The first available one missed by 19.90 Å. Inspecting a candidate tells us where the algorithm looked. Water overlap alone cannot say whether a water is conserved or displaced, whether a ligand binds, or whether deleting the water is justified.
* **Preparation.** Each of the four imports required a chain decision. The adapter took 19.8, 14.8, 76.6 and 14.5 ms through search for 4IZE, 8Z3H, 1NM8 and 1QMT respectively. These single observations exclude user review and preparation. 4IZE stopped on connections. For the others the structure contained 4, 21 and 5 histidines respectively. The separate fixed HIE control still stopped on absent OXT for 8Z3H and 1NM8 and connections for 1QMT. 1NM8's deposited sequence continues beyond the observed end. Never add OXT solely because it is absent. No automatic preparation completed among the four imports or the 12 attempts.
* **Import and reference eligibility.** Seven original refusals reported incomplete backbone. All seven contained multiple backbone positions with every required atom name present in the inspected ATOM residues. Four of these seven had a usable option for every alternate group in the existing inspector. That count only checks local alternatives. Compatibility between neighboring choices, global continuity and preparation remain unverified. 1UCH contained 15 zero-occupancy protein heavy-atom records. Canonical sequences also masked modified residues in two pairs. Do not map them to their parents silently.

### What to do next

1. Before a second panel, evaluate explicit coherent alternate states, preserving the original and accounting for coupled residues. Keep unresolved variants blocked. Measure eligible coverage and sensitivity of site rank to the state. Keep the current exclusions in this pilot.
2. Show the obstructing atoms and distinguish water, other ligands, metals and protein. Let users review geometric hypotheses while retaining the preparation block. Require independent justification for any change to hydration, connectivity or termini. Track each decision by source atom identity.
3. Freeze a new family-separated evaluation with independent custody. Predefine site chemistry, matchability, occupancy and evidence thresholds before selecting cases. Compare with established methods under identical input rules, measuring both coverage and site error. No claim about affinity, pose recovery, MD, BBB or clinical performance follows from this test.

## Verification and provenance

The installed Mac worker at `61887e84228f4d5036e2685d7d599d67b51ec353` ran the benchmark. The follow-up used checkout code only for the diagnostic comparison. The source inventory tracks the new importer digest. The earlier commit retains the exact tested version. The [wwPDB data terms](https://www.wwpdb.org/about/usage-policies) cover the archive files. The manifest records the public entities and search hashes. The prediction and score files bind the 36 raw file hashes. Source files remain unchanged locally. The audit is restricted to the deposited models. It does not adjudicate density, assembly biology, alternate-state populations or the correctness of protonation.

Before retrieval, the advisers identified an occupancy check that needed to span all ligand atoms, a gap in the history check, and a coverage denominator that could drop residues lacking Cα. The final controls include a terminal obstruction, deletion and re-addition, and 51/60 withheld versus 54/60 passing. The subsequent interpretation review distinguished the three comparable cases from the two different sets of four. The source check explicitly verifies the checkout importer path.

The [secondary audit](../benchmarks/unbound_diagnostics_0150.py) uses the same raw files and Gemmi library. It reproduced the locked scoring report and used Gemmi's structure view and superposition routine as a second calculation. All four available alignments and reported distances agreed within 10⁻⁶ Å. It checked candidate obstruction, rank and containment without changing the primary outcomes. This is an internal numerical cross-check. No external replication or review decision.

The original study used a new ignored `build/apopairs/` directory with empty `meta`, `raw`, `home`, `scratch` and `logs` subdirectories. The prediction stage is intentionally closed in this history. The [diagnostic program](../benchmarks/unbound_diagnostics_0150.py) can check the locked report offline if those exact input files are available. Run the protocol only under the required authorization. Commands used from the root included `python -B -S benchmarks/unbound_metadata_0150.py`, the frozen two-stage commands, and `python tests/verify_phase1.py`. With the isolated Mac interpreter, `benchmarks/test_unbound_0150.py` passed seven controls, `benchmarks/unbound_diagnostics_0150.py` regenerated the secondary report, and `tests/check_unbound_import.py` passed four diagnostic tests. With `--panel`, all 12 original acceptance decisions were preserved. A separate comparison against the installed worker found identical complete model and lookup digests for all four imports. The source change improves the message on refusal. `python tests/verify_phase1.py` passed 229 software checks with 17 optional skips on the development tree. The installed app was left untouched.
