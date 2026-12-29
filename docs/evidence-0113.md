# 0.113.0 · Receptor boundaries and JQ1 starting geometry

## Using the Mac build

* Under **Docking → New study**, open the original mmCIF. Check **Bound components** and the author chain and number before choosing **Remember for Site**. Check the [inspection guide](evidence-0112.md) for alternate positions and lysine choices.
* **Model isolated chains with charged ends** is off by default. It appears only when the whole observed protein passes the checks below. Review both boundary residues, missing counts, the proposed OXT position and the distance to the nearest eligible component. Choose **Check candidate** and **Use checked model** only for an isolated-fragment sensitivity test. Keep all protein chains, review histidine assignments, prepare a rigid receptor, then use a measured component for the site. Reopen the original without that option to discard the model. Leave the case unresolved if charged ends are unsuitable.
* Under **Ligand**, choose **Compare ring starts** to survey 16 ligand-only conformers. Select a start to use for the study. The first choice retains the original default of 1700. A manual seed from 1700 to 1715 is also available. The survey launches no docking. Selecting another input resets the choice. Changing the start invalidates the previous review. Each reviewed study uses **one** starting shape across its Vina searches. Keep separate archives for a planned comparison. Avoid choosing a start after inspecting its reference recovery.
* The survey's ΔE is relative to the lowest converged MMFF94 energy for this graph in this pool. The distance is a proper-rotation fit of **all** ring atoms to the default in fixed atom order. Relative ring orientations can affect it. The survey does not assign protonation, identify a unique minimum, or determine binding strength.
* Under **1.0 readiness → Docking recovery → JQ1**, expand a start to see each search's first and best pose. **Open saved study…** in Docking reads local study JSON. An older archive keeps its original build and engine inputs.

## The same twelve entries

The [pinned panel](../benchmarks/receptor-panel-0111.json) and [primary results](../benchmarks/receptor-results-0112.json) were retained. The original path still has five unmodified imports, seven imports allowing explicit alternate choices, six target-site passes and **one of twelve** complete mechanical receptor and site proposals (1FKJ). The 1FKJ histidine assignment remains unresolved. The 3MXF modeled lysine is still a separate exploratory proposal. No refusal was removed from the denominator.

[Secondary results](../benchmarks/fragment-results-0113.json) add two isolated-fragment proposals. Across all paths **four of twelve** distinct structures now have a mechanical proposal and target site. Three of the four require explicitly modeled atoms. The remaining eight are 3ERT, 3PTB, 3TCT, 1RBP, 2PRG, 2W26, 1DRF and 1X70. See the [original exclusion table](evidence-0112.md#retest-of-the-same-12-public-structures). The secondary stop field refers only to this particular modeling option.

| Entry and observed chain | Missing before / after | Nearest component (Å) | Target | Native box side (Å) |
|---|---:|---:|---|---:|
| 1IEP A 225–498 | 2 / 17 | 19.17 | STI A 201 | 29.8 |
| 1IEP B 225–498 | 2 / 17 | 18.02 | STI B 202 | 30.0 |
| 1YET A 11–223 | 2 / 13 | 22.00 | GDM A 275 | 21.5 |

The fragment model assumes a protonated N terminus and deprotonated C terminus on each observed segment. It leaves every measured protein heavy atom in place. It adds OXT 1.25 Å from C on the external bisector opposite CA and O. The mmCIF sequence must continue at both ends of every chain, with uninterrupted matching polymer labels and observed peptide geometry. The procedure excludes explicit connections, alternate states, missing standard atoms, metals and conflicting contacts. It checks terminal N and proposed OXT against the observed environment including waters. The 2.2 Å conflict screen allows local bonded geometry. Every atom of both end residues, including OXT, must be at least 10 Å from every excluded nonwater component with six or more heavy atoms. This heuristic can miss long-range effects, missing contacts, crystal neighbors and assembly errors. A fragment is an artificial boundary hypothesis. No missing peptide, measured ionization state or authentic terminal chemistry was reconstructed.

All chains retained, HIE throughout for software checks. Independent PDBQT parsing checked every heavy coordinate to 0.001 Å, polar counts and charge sums. Both STI copies and the GDM copy passed the native suggestion and independent centroid and containment checks. Neither 1IEP nor 1YET was docked in this update.

## Why the original JQ1 search missed

[3MXF](https://www.rcsb.org/structure/3MXF) is a known BRD4 pocket. The [deposited component](https://www.rcsb.org/ligand/JQ1) is a +1 graph. The [SGC (+)-JQ1 probe](https://www.thesgc.org/chemical-probes/jq1) is neutral. Both have the same stereochemistry and heavy-atom connectivity. The neutral hypothesis removes one hydrogen and one positive charge. The [experimental paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3010259/) provides binding-mode context. Catalog identity and recovery cannot establish the bound protonation state.

The [plan](roadmap-0113-spec.md) fixed a receptor-blind ligand start policy before the new searches. For each state, 16 of 16 ETKDGv3 starts passed stereochemistry and MMFF94 convergence. The first start is 1700, the second minimizes MMFF94 energy over the other 15, and the third maximizes the minimum fitted all-ring distance from those two. The seven-membered ring comparison below is a **separate retrospective diagnostic**. It fits only that ring to its measured counterpart. The pose endpoint uses the whole symmetry-mapped heavy ligand in the receptor frame **without fitting**, with a hit at ≤2 Å.

| Graph | Start | Initial seven-membered ring RMSD (Å) | Rank one / 3 | Any rank / 3 | Poses within 2 Å / returned |
|---|---:|---:|---:|---:|---:|
| CCD +1 | 1700, archived | 0.592 | 0 | 0 | 0 / 15 |
| CCD +1 | 1705 | 0.066 | 0 | 3 | 8 / 12 |
| CCD +1 | 1709 | 0.060 | 3 | 3 | 8 / 13 |
| SGC neutral | 1700 | 0.591 | 0 | 0 | 0 / 15 |
| SGC neutral | 1701 | 0.060 | 3 | 3 | 6 / 13 |
| SGC neutral | 1714 | 0.587 | 0 | 0 | 0 / 15 |

All six preparations used the same modeled Lys A 141 receptor, no waters, reference-derived 21.5 Å box, Vina 1.2.7, CPU 2, effort 4, at most five modes and seeds 1701–1703. The original three searches were reused after matching the engine-input fingerprint. Fifteen new searches were run. The [full results](../benchmarks/jq1-results-0113.json) include all 83 poses, initial energies, scores, 4 Å residue-neighbor changes and top versus best RMSD. Independent atom correspondence and RMSD checks used PDBQT SMILES indexing, chirality-aware permutations and RDKit CalcRMS. Each unrounded pose RMSD agreed within 0.000001 Å.

The initial ring mismatch persisted across returned poses. Both default starts missed. Changing the starting geometry within the deposited ion recovered a pose at rank one in all three 1709 searches (0.56–0.61 Å). In contrast, start 1705 ranked a roughly 7 Å miss first each time despite best poses at 0.54–0.58 Å. Additional search seeds alone did not cure the original failure. Other torsions changed too, and different charge states have different conformer pools. This design cannot isolate ring shape or protonation as a sole cause. Repeated searches on one known complex are dependent observations. The receptor model used the deposited environment. No independent success rate, affinity, potency or model promotion follows.

## Reproduction and limits

The [JQ1 driver](../benchmarks/jq1_0113.py) uses pinned local inputs, the previous archive and a frozen plan with SHA-256 `4d932def5cbe1cb7dddcc3b5ac1f85fb85f5af54f26aa8a3031245f3f5513038`. Only its search operation launches Vina. Replay reuses the archives. The [fragment driver](../benchmarks/fragment_0113.sh) takes a fresh alphanumeric run ID and an app bundle path. It runs local preparation and native suggestions without docking. The [isolated checks](../tests/check_receptor_0113.py) cover corrupted proposals, environment conflicts, label continuity, replay, manual site rejection, geometry selection and aggregate consistency. Exact archives and raw inputs stay local. New scientific workloads require approval. Formal release and promotion remain on hold.
