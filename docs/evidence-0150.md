# Oxiranyl 0.150.0 · Site selection and search evidence

Mac development build 80. Use public or synthetic records. Keep original inputs and an export of the project. Existing portable studies and registry records use their prior schemas. Earlier apps cannot interpret a new void anchor. Reopen those studies in this build or a compatible successor.

## Choose a site

1. In **Docking → Protein** open a PDB or mmCIF file and inspect the original model. Filter **Bound components** by ligand, annotated subunit, chain or residue. A name match is a search aid. Check the author chain and residue, especially in assemblies with several copies. Missing annotations stay missing.
2. Expand the component. Distances use the nearest valid pair of deposited heavy atoms within 5 Å, including alternate locations. A flagged residue may affect several sites. Review nearby preparation flags, histidine ND1 and NE2 positions and water, metal and other component records. Check global flags as well. These distances cannot assign histidine protonation, distinguish mutually exclusive conformations or establish a coordination bond. A deposited component may be an additive.
3. **Remember for Site** records a choice during inspection. After reviewing chain roles and the rigid receptor, explicitly center the box on the remembered component in **Search region**. This requires all of its contacting chains. Confirm the biological assembly, original chemistry and box dimensions. The component itself remains excluded from the rigid receptor.
4. Without a reliable component, use **Explore voids without a bound ligand → Find voids**. Opening a candidate leaves the applied box unchanged. Compare its lining, center, clearance and proposed side. **Inspect source components** returns to the original inspection when a region is blocked. Discarding inspection leaves the study intact.
5. **Use this center and side** applies a clear proposal. Adjust the side to cover the whole ligand. Moving the center manually changes its source. Saving a void requires **Include exact inputs in study**, which stores unencrypted inputs. A standalone box preset cannot preserve this evidence. Review reconstructs the proposal from source, model, retained chains and method. Restoration clears authority to run. No search is launched by selecting a site.

### What the geometric search measures

The heuristic samples retained protein heavy atoms on an origin-anchored Cartesian grid with 2 Å spacing. A grid point must be 3.25–6 Å from the nearest atom center. A ray hits if a grid sample out to 8 Å is within 2.6 Å of a protein atom. At least six of thirteen opposing pairs must hit on both sides. Six-connected clusters require at least three points. Peak enclosure, cluster size, rounded clearance and grid order break ties. Only the first 12 clusters are examined for at least three lining residues within 8 Å. At most 500,000 grid points and 512 per axis are allowed.

The side covers the largest axial half-span about the peak plus 5 Å padding on both sides with a 16 Å minimum. Sizes above 32 Å are withheld. Every original heavy atom, including alternate positions, waters and excluded chains, is checked against the 3.25 Å center exclusion. This fixed radius is purely geometric. It cannot establish van der Waals compatibility. Unresolved source occupancies, unsupported fragment models and X5C remain restricted. Missing residues can expose false cavities. The finite grid and discrete directions are sensitive to rotation and translation. The search does not predict binding or ligand fit.

### Retrospective results

The [fixed rule](roadmap-0150-spec.md) counted each of the [12 structures](../benchmarks/receptor-panel-0111.json) once. Protein coordinates alone determined rank. We then measured distance to any unambiguous target component heavy-atom centroid in that model. The first region was within 6 Å in **3/12** cases. At least one displayed region was within 6 Å in **6/12**. All ten nearby regions contained an original heavy atom within the exclusion radius. None exceeded the size limit. No nearby region qualified as an empty proposal.

| Sources | Outcome |
|---|---|
| 1FKJ, 1YET, 1DRF | First region near the target |
| 1IEP, 2PRG, 3MXF | First nearby region ranked second |
| 3ERT, 1RBP | Incomplete backbone |
| 3PTB | Zero occupancy in protein |
| 3TCT | Ambiguous target centroid |
| 2W26 | Insertion code or duplicate numbering |
| 1X70 | Coupled alternate or link conflict |

The six withheld cases remain in both denominators. In a secondary comparison added after seeing the first results, the unweighted centroid of retained protein heavy atoms was within 6 Å in zero of six assessable structures. The first grid point qualified in three of those six. This crude baseline does not measure the performance of another docking package. These are familiar structures with bound ligands. Testing performance on unbound proteins requires a separate frozen panel. Receptor preparation eligibility remains unchanged.

## Read a project series

In **My Projects → Research overview**, select the exact chemical state and compare its series. The evidence view, saved JSON and printable HTML separate four questions.

* **Which measurements qualify?** Select a reference measurement. Inspect primary points, paired counters and excluded observations in that context. Keep chemical states and compound-level observations distinct. Saved BBB support reports parent overlap and the similarity threshold separately. Neither establishes brain exposure. No model was trained or evaluated for this build.
* **Did the search return the reference?** Expand **Reference recovery by search**. Open the first pose and the nearest returned pose for the same seed. The criterion is symmetry-aware heavy-atom RMSD ≤2 Å in the receptor frame, without fitting the ligand. A lower-rank hit separates recovery from ranking. When no pose qualifies, the cause is unresolved. An incomplete run remains missing. Check reference independence and chemistry separately.
* **What was close?** **Inspect pose proximity** lists the nearest modeled heavy-atom pair and distinct residues within 4 Å of any ligand heavy atom, including the boundary. Ligand labels show Vina type and one-based pose atom order. Distances use rounded model coordinates. Proximity does not identify a hydrogen bond, clash or affinity.
* **Is the follow-up interpretable?** Linked dynamics distinguishes recorded diagnostics from repeated coverage. The latter requires consistent saved views, no diagnostic issues and two or more distinct unflagged recorded seeds per observed temperature. Counts describe the first saved view. Revisions cannot add independent replicas. No new MD was run. Coverage cannot establish equilibration, convergence or independence.

### Stored JQ1 example

The same [six saved studies](evidence-0120.md) provide 18 planned searches. Each start had three seeds. They share a target, and cannot establish transferable accuracy.

| Chemical state | Embedding seed | First within 2 Å | Lower only | No returned match |
|---|---:|---:|---:|---:|
| +1 | 1700 | 0 | 0 | 3 |
| +1 | 1705 | 0 | 3 | 0 |
| +1 | 1709 | 3 | 0 | 0 |
| Neutral | 1700 | 0 | 0 | 3 |
| Neutral | 1701 | 3 | 0 | 0 |
| Neutral | 1714 | 0 | 0 | 3 |

The two neutral starts 1700 and 1714 agree with each other at rank one in all three seeds while both miss the reference. No new JQ1 docking was conducted. Neither the state nor the starting conformer should be selected retrospectively to report success.

### Interrupted work

Reopen the project and review the campaign. A partial archive permits another full schedule. This does not resume an individual search mid-trajectory. Repeated histories require identical reviews and schedules, one complete archive and identical raw output hashes for every previously completed seed. Incompatible results, several complete archives and conflicting outputs stay withheld. Preserve the archives even when the top-ranked poses agree. An original SMILES review is replayed from the exact registered SMILES after checking its converted drawing. The planner never silently substitutes evidence from another state.

Raw schedule entries include cancellations, failures and skipped runs. Unique planned searches count each reviewed engine input and run/seed combination once per chemical state. History holds are separate from geometry or mapping failures. Each archive retains its own counts. Results remain exploratory. Independent controller review, scientific review, prospective controls and a tested rollback are separate requirements for promotion.
