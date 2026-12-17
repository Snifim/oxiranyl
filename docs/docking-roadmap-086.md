# Oxiranyl docking roadmap for the Mac

**Decision proposal · 17 December 2026** · Reviewed [0.8.6, build 27](https://github.com/Snifim/oxiranyl/tree/c250411cf26664e97fa40962975dbfbbe6d4c6a6). The links to source below describe that revision. Release numbers are suggestions. This review covers public documentation, published studies and static source inspection. It includes no new docking or independent method approval.

**Keep Vina as the baseline. Build a way to explain why two poses differ.** A researcher should be able to open a saved result, select another pose, ligand or protein conformation, and answer three questions in the same window.

1. **What changed in preparation?** Show the exact molecule, receptor components and assumptions each search used.
2. **What changed in the pocket?** Show which contacts persist, disappear or become uncertain, with the atoms and evidence behind each one.
3. **How robust is that observation?** Show whether it depends on one seed, one receptor conformation, a reference ligand or one scoring method.

The first useful release can answer much of this from existing files. Adding another search engine first would leave the interpretation problems in place.

[Software comparison](#what-to-borrow) · [Source audit](#where-086-loses-information) · [Mac workflow](#how-the-comparison-should-work) · [Architecture](#architecture) · [Benchmark design](#how-to-judge-an-improvement) · [Release order](#release-order)

## What to borrow

The middle column describes published capabilities. The right column proposes Oxiranyl work. Product manuals establish which features exist. Performance claims need separate evidence. Sources reviewed 17 December 2026.

| Software | Documented capability | Practical choice for Oxiranyl |
|---|---|---|
| [AutoDock Vina](https://autodock-vina.readthedocs.io/en/latest/docking_in_batch.html) | A batch can process distinct ligands sequentially. [Selected flexible side chains](https://autodock-vina.readthedocs.io/en/latest/docking_flexible.html) use separate rigid and flexible inputs. | Build a queue of individual studies with separate provenance. Give **Repeat seeds**, **Compare ligands** and **Compare receptors** different controls. Reserve flexible residues for a separately tested mode. |
| [Meeko](https://meeko.readthedocs.io/en/develop/rec_overview.html) | Receptor templates detect mismatched heavy atoms. [Ligand export](https://meeko.readthedocs.io/en/develop/export_usage.html) uses stored graph and index information to recover bond orders. | Offer a guided PDB/mmCIF preparation review. Test the bundled version against the required templates first. Export chemical structures from the verified original graph plus pose coordinates. Withhold chemical export if correspondence fails. |
| [CCDC GOLD](https://www.ccdc.cam.ac.uk/media/gold-1.pdf) | [Rotatable side chains and competitive ensembles](https://support.ccdc.cam.ac.uk/support/solutions/articles/103000306123-does-gold-allow-for-protein-flexibility-) and [optional binding-site waters](https://www.ccdc.cam.ac.uk/media/Documentation/4DDADBC4-A645-4E44-AD37-73D09F04C298/GOLD-DockingWater-tutorial.pdf#page=10) let the model vary. | Begin with independently prepared rigid receptor states and a component manifest. Label the method **Separate rigid searches**. Switching a water marker in the viewer must never change how the search is described. |
| [Schrödinger LigPrep](https://www.schrodinger.com/platform/products/ligprep/) and [Glide](https://my.schrodinger.com/support/article/729) | Ligand preparation can expand ionization, tautomer and stereochemical states. Glide supports positional, core and interaction constraints. [Induced Fit Docking](https://my.schrodinger.com/support/article/739) combines Glide and Prime. | Keep a parent molecule with explicit, reviewed states. Start with user-supplied states. Mark each interaction rule as an observation, a post-search filter or a constraint enforced during search. Disable unsupported modes. |
| [OpenEye FRED, HYBRID and POSIT](https://docs.eyesopen.com/applications/oedocking/introduction.html) | FRED searches supplied conformers. HYBRID uses a known bound ligand. [POSIT](https://docs.eyesopen.com/applications/oedocking/posit/posit_overview.html) estimates pose correctness conditional on binding. | Record the conformer source and every use of a template. Separate **Pocket supplied**, **Template guided** and **Reference withheld**. A model's pose confidence cannot establish whether the ligand binds. |
| [UCSF DOCK 6, section 2.11.9](https://dock.compbio.ucsf.edu/DOCK_6/dock6_manual.htm) | Interaction footprints break down hydrogen-bond, electrostatic and van der Waals terms by residue. | Start with a residue-by-pose contact table. Import numerical decompositions only with their method, units and parameters. A short distance alone cannot supply an energy. |
| [CCG MOEsaic, Dock pane](https://www.chemcomp.com/release_notes/moe20240601/rnotes.htm) | Links interaction and electrostatic pocket surfaces to the docking display. | Link each comparison row to the existing Metal surface, slice and ligand overlay. Keep a labeled legend. Reserve electrostatic coloring for a computed potential with stated units and assumptions. |
| [GNINA 1.3](https://link.springer.com/article/10.1186/s13321-025-00973-x) | Neural models can rank poses from an empirical search. Pose prediction and affinity have different targets. | Import a second ranking of exactly the same poses first. A change in coordinates creates a derived pose. Test the benefit and Mac cost before considering a bundled model. |
| [DiffDock-L](https://github.com/gcorso/DiffDock) | Generates candidate complexes with a model confidence score. Its authors caution that confidence interpretation depends on the input domain. | Support read-only comparison of externally generated candidates, with model version, known pocket information and confidence definition. Keep blind placement in its own benchmark. |
| [Schrödinger CovDock](https://www.schrodinger.com/life-science/learn/white-papers/covdock/) | Distinguishes pre-reaction recognition from evaluation of the covalent complex. | Give free ligands and products separate identities and evidence requirements. Keep unresolved products blocked. A forced bond cannot prove pose recovery. |
| [AutoDock Ringtail](https://ringtail.readthedocs.io/en/latest/) | Indexes docking outputs in SQLite and filters by scores or interactions. | Make saved results searchable across studies by ligand, state, residue, interaction and failure. Keep a rebuildable local index alongside portable study files. |

Two findings change the priorities.

- In the [GNINA 1.3 comparison, Fig. 4 and Fig. S5](https://link.springer.com/article/10.1186/s13321-025-00973-x), changing the default ensemble from 1.0 to 1.3 raised top-ranked success from **37% to 40%** on the Wierbowski cross-docking set. It fell from **69% to 67%** on PoseBusters redocking. These are results for those datasets and protocols. An upgrade can help one task while hurting another.
- In [a published interaction-recovery example, Fig. 1](https://link.springer.com/article/10.1186/s13321-025-01011-6), GOLD and DiffDock-L both produced physically plausible poses within 2 Å for the same complex. The reported interaction recovery was **100% versus 75%**. One missed interaction explains the difference. This illustrates why someone inspecting a ligand needs more than a green RMSD indicator. It is a single example, unsuitable for ranking engines.

## Where 0.8.6 loses information

Keep the [reviewed Mac workflow](repeatability-080.md). It pins Vina 1.2.7, checks the receptor frame, records attempts and ranks, and groups poses by symmetry-aware heavy-atom RMSD in the protein frame. It counts distinct searches supporting a family. It can withhold comparisons if symmetry is too expensive. One reviewed receptor, one defined ligand and up to eight seeds describe a repeatability experiment.

| Observation in the reviewed source | Consequence and proposed correction |
|---|---|
| [The planner](../chemflow/study_plan.py#L139-L158) writes `application="0.8.0"`. [Cargo](../native/Cargo.toml#L3) and the [Mac bundle](../native/macos/Info.plist#L11-L12) specify 0.8.6. | A new record can misidentify its producer. Generate one build manifest, check the UI and worker against it at packaging, and store build, protocol and analysis versions separately. Retain historical declarations with an uncertainty note. |
| [Ligand intake](../chemflow/custom.py#L148-L161) canonicalizes the graph. [Preparation](../chemflow/custom.py#L260-L273) builds a new conformer with a fixed seed. | Repeating Vina varies search seeds while holding this starting conformer fixed. Display **3D regenerated** beside the input. Preserve the original-to-canonical atom map before removing labels. Test conformer sensitivity separately. |
| [Receptor checks](../chemflow/custom.py#L192-L229) verify mapped heavy atoms and nearby omissions, but hydrogen records are counted and skipped. [Component handling](../chemflow/custom.py#L77-L104) distinguishes non-protein records. | The check cannot certify protonation, charges, the correct assembly or retention of an essential component. Add a source-versus-prepared inventory with residue-level exceptions and an explicit decision for every relevant component. |
| [The contact display](../native/src/pocket.rs#L113-L163) keeps the closest heavy-atom pair per residue. | A closer carbon pair can hide a second, directionally plausible polar interaction. Retain the fast nearest-distance label. Compute multiple typed contacts separately from the reviewed chemical graphs. |
| [The reference](../chemflow/study_plan.py#L88-L109), [hit calculation](../chemflow/pose_families.py#L71-L86) and [UI](../native/src/study/protocol.rs#L364-L378) each encode 2 Å. The family cutoff is already adjustable. | Today's values agree. Future changes could silently diverge. Read the reference rule from one validated policy. Keep clustering distance independent. Test values below, at and above the boundary. |
| [Execution and archiving](../chemflow/study_plan.py#L187-L288) write temporary prepared files, record their hashes and save successful output PDBQT. The [example archive](../examples/tutorial/07-repeated-study.json) shows the resulting fields. | A hash can verify bytes supplied later, but cannot recreate them. Distinguish **Results verified**, **Inputs available** and **Ready to rerun**. Preserve exact inputs in an optional local study package. |
| [Restore](../chemflow/study_plan.py#L291-L312) checks the current binary digest, schedule, timeout and analysis identifiers. | Updating a constant could invalidate an otherwise intact archive. Freeze historical readers and test old records against their original rules. Authorize execution separately using the current approved tools. |

### What the existing pilots tell us

The [saved audit](validation-070.md) reports six successful 1IEP leaders across two settings for **one** familiar complex. The three retained free CP-17 leaders missed. [PyMOL reproduced their measured deviations](cp17-comparison.md) of 4.22–5.66 Å. That cross-check used the same saved coordinates. Missing lower ranks prevent distinguishing an unobserved alternative from poor ranking. The free ligand and deposited product also differ chemically. Keep the X5C identity issue blocked under the [covalent gate](validation.md). No general success rate follows from these cases.

## How the comparison should work

**Prepare.** In Structure Library, select a model and choose **Review for docking**. Show the source and actual search inputs side by side. Highlight retained, excluded, missing and unresolved components directly in 3D. Let the researcher inspect the chosen assembly, alternate positions, charge assumptions, site source and ligand stereochemistry. A displayed water can be absent from the search. Say so beside that water. Offer guided export for supported receptor types only after the [retained-peptide and frame controls](validation.md) pass.

**Compare.** Extend the [existing overlay pins](structure-library.md#compare-poses-and-contacts), which currently measure only the active ligand. Pin pose A and select B. Preserve the camera, labels, clipping and opacity. Use the inspector for a compact table. Selecting any row highlights both atom pairs where available. Keep comparison data independent of visibility toggles. Use text in addition to color in both themes.

| Illustrative comparison only | Pose A | Pose B | Interpretation |
|---|---|---|---|
| Residue 1 · polar pair | 2.9 Å | 3.0 Å | Similar distances. Donor orientation unassessed. |
| Residue 2 · carbon contact | Present | Absent | Lost under the stated distance rule. |
| Water 3 · possible bridge | Present in model | Excluded in preparation | Cannot compare the bridge. |
| Family support | 3 of 4 completed | 1 of 4 completed | One of five planned runs failed. Families can occur together. |

Build the detailed view from [ProLIF-style fingerprints](https://link.springer.com/article/10.1186/s13321-021-00548-6). Keep every qualifying interaction's receptor state, chain, residue, insertion code, participating atoms, type, geometry and rule version. Start with proximity, then separately test directional hydrogen bonds, ionic and aromatic contacts. Missing atom identity, protonation or requisite geometry must yield **Unassessed**. Report contact changes and recurrence over the stated observations. Never interpret them as a binding probability or the thermal cloud as an equilibrium population.

**Edit.** Keep the [existing isolated relaxation preview](structure-library.md#preview-a-local-ligand-edit). A proposed **Compare variant** action creates a child molecule, displays graph and stereochemistry changes, marks old scores inapplicable and stages a separate reviewed search. Present real completed results as they arrive. An optimization step or a sequence of independent searches has no physical time axis. Label each frame by its actual origin.

**Compare different structures safely.** Reuse an identical frame directly. Across receptor conformations, save a reviewed protein alignment, matched residues, transformation and fit error. Reject inadequate correspondence. Do not fit the ligand to its experimental pose. For different ligands, compare contacts at matched residues. Only show common-core displacement for an explicit, reviewed atom mapping, with coverage and ambiguities visible. Keep full-ligand recovery for matching chemistry.

## Architecture

Keep the native Rust UI, Metal renderer, isolated Python chemistry worker and pinned local Vina executable. Put the main engineering effort into the boundary between a study and its analyses. That change makes a comparison inexpensive, makes a rerun explicit and protects earlier work when a scientific rule changes.

```mermaid
flowchart TD
    A[Structure Library and ligand records] --> B[Preparation review and atom maps]
    B --> C[Frozen search plan]
    C --> D[Local job queue]
    D --> E[Vina adapter]
    E --> F[Attempt files and original ranks]
    G[Read-only result import] --> F
    F --> H[Versioned pose and contact analyses]
    I[Withheld reference after prediction freeze] --> H
    H --> J[Mac viewer and validation report]
    F --> K[Rebuildable SQLite index]
    H --> K
```

### Separate the identities of search, attempt, analysis and view

The current [plan digest](../chemflow/study_plan.py#L112-L158) covers a reference and grouping cutoff as well as search inputs. Keep a digest for the complete user review. Add distinct identifiers so a display or analysis change cannot be mistaken for a new search.

| Record | What belongs there | What changes when edited |
|---|---|---|
| Prepared state | Source bytes and hash, model and assembly, ligand graph and state, atom maps, transformation, component decisions, preparation software and exact prepared bytes | New state. Retain the parent and old results. |
| Search specification | Prepared input hashes, engine and binary or model digest, effective settings, box, constraints that affect generation, seed schedule and execution environment | New search specification requiring confirmation. Only search-relevant template information reaches the engine. |
| Attempt | Unique batch and attempt IDs, seed, status, exit reason, times, original stdout/stderr with truncation flags, output hash and original pose ranks | A retry appends an attempt. Keep the initial failure and the original denominator. |
| Analysis | Pose IDs, metric and rule versions, clustering cutoff, reference role and digest, correspondence, independent checks, external scores | Compute another report over immutable poses. Changing a clustering cutoff should start **zero** engine processes. |
| View | Camera, layer visibility, opacity, clips, residue pins and selection | Redraw only. Never change scores, stored coordinates or analysis. |

For example, the [synthetic tutorial](repeatability-080.md) already contains a family that appeared in all three searches and ranked first in two. Show **3/3 searches · 2/3 leaders · accuracy unknown**. If the user adjusts grouping, retain the old report and recalculate family membership. If the user changes the ligand charge, create a new prepared state and remove the inherited score. If the user hides the receptor, neither record changes.

### Make four incremental changes

1. **Version the worker contract.** [Rust](../native/src/jobs.rs#L125-L179) currently reads the entire worker response to EOF into a generic JSON value. [Python](../native/worker.py) writes one reply. Start with typed Rust request/result structures for study operations and matching Python validation against shared positive and negative fixtures. Keep one isolated process per job. Support the current single reply while adding bounded, ordered messages for plan accepted, attempt started, attempt saved, failure and completion. Reject conflicting IDs, oversized data and stale results from a superseded study.
2. **Checkpoint each attempt.** [Current recovery](structure-library.md#resume-a-local-copy) protects UI state and saved results. An interrupted worker can still lose unfinished batch output. Write each attempt to a temporary location, verify it, then atomically commit its manifest and emit its ID. Reopen only verified attempts. Show interrupted entries and let the researcher explicitly resume missing work under a matching plan. Exercise cancellation during preparation, search and save. Limit total threads across jobs, start serially and measure before increasing concurrency.
3. **Extract a small engine interface.** Move Vina argument building, execution and parsing out of [study_plan.py](../chemflow/study_plan.py) in stages behind capability checks. First support the existing Vina protocol and one inert result importer. An adapter must describe accepted inputs, supported mechanisms, original rank, score name, units, direction and whether it changes coordinates. Reject unsupported requests before launch. Bind a rescore to its input pose hash. Preserve the original scores. Even [AutoDock and Vina scores](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html) are on different scales. Never average raw values across engines.
4. **Keep the package authoritative.** Store a bounded manifest and files named by content hash. Keep a separate result index using the existing [Structure Library SQLite pattern](../chemflow/library/store.py). Rebuild the index from packages and test deletion of the index on synthetic copies. Import archives as data only. Check paths, lengths, hashes and schema before decoding. Hashes detect changes relative to a trusted record, but do not authenticate the author. Never launch an archived command. Review a newly resolved plan before any rerun.

For the first batch feature, display the planned workload before confirmation. For example, two ligand states × three receptor states × four seeds means **24 individual attempts**. Show missing and failed cells. Keep per-state results visible and use matched budgets. More enumerated states give a compound more chances to obtain an extreme score. Avoid selecting winners by the best score seen anywhere.

## How to judge an improvement

Use the existing [external panel evaluator](../benchmarks/pose_audit.py#L130-L206) as a starting point. It accepts reviewed contact sets, clash counts and chemistry flags from the evaluator. Automate measurement with versioned independent checks before treating those inputs as verified evidence. Preserve the original panel results.

| Question | Fair test | What to report |
|---|---|---|
| Did the interface reproduce the engine? | Under an approved synthetic test, compare the app with the exact same binary, prepared bytes, arguments, CPU count and seed. | Output hashes, rank, coordinates, scores and any tolerance used. [PyMOL](https://pymol.org/) can independently inspect coordinates. Identify the actual engine behind any plug-in. |
| Did a plausible pose reach the saved list? | Evaluate every retained rank with fixed chemistry, mapping and [physical plausibility checks](https://pubmed.ncbi.nlm.nih.gov/38425520/). Keep the original and any minimized version separate. | Rank-one, prespecified top-k, any saved rank, first passing rank, stereochemistry, strain convention, overlaps and typed contact recovery. A lower-rank pass flags ranking as a candidate issue. No saved pass leaves search, filtering, preparation and model mismatch unresolved. |
| Does the result survive another receptor conformation? | Freeze distinct redocking and cross-docking panels. Redocking uses the ligand's own receptor structure. Cross-docking uses a different structure of the same target. Separate known-site, template-assisted and blind tasks, as illustrated by [PoseBench](https://www.nature.com/articles/s42256-025-01160-1). | Paired outcomes by independent complex and family, state sensitivity, failures, elapsed time and memory. Show how many results flip in each direction. |
| Did rescoring help? | Freeze the exact candidate coordinates and rank them twice. Report both complete-pipeline and common-candidate results if an adapter drops any poses. | Top-ranked valid recovery gained, lost and unchanged. State whether any posing, refinement or filtration changed the candidate set. |
| Does the score rank compounds or enrich actives? | Run separate ranking and screening studies with comparable assay endpoints, a frozen split and an appropriate baseline. [CASF-2016](https://pubmed.ncbi.nlm.nih.gov/30481020/) distinguishes docking, scoring, ranking and screening. | Within-target rank correlation for comparable measurements, precision–recall and early enrichment at a prespecified screening budget. No potency, free-energy or selectivity claim from pose recovery. |

**Safeguards for the next authorized benchmark**

- Before unblinding, register eligibility, reference quality, preparation policy, exclusions, software versions, budget, primary outcome and minimum meaningful improvement. Keep development cases, protein families and ligand scaffolds separate from evaluation. Record unknown model-training overlap. Follow the principle of staged disclosure used in [D3R Grand Challenge 4](https://pubmed.ncbi.nlm.nih.gov/31974851/).
- Freeze predictions before exposing evaluation coordinates. Disclose any use of a reference for pocket selection, starting conformer, restraints or reranking. Score in the receptor frame over valid symmetry maps. Exclude imposed atoms from recovery for any future reviewed covalent task.
- Keep the [existing external rule](validation-070.md) identifiable. It requires ≤2 Å free-atom RMSD, ≥70% reference contact recall, no reported clashes, required chemistry checks and passing leaders for at least two thirds of planned seeds. This is a project rule. Changing the definition of a contact or adding a new failure criterion requires a new protocol and separate results.
- Count all planned cases. Show conditional metrics alongside failures and unavailable measurements. Aggregate at the complex level. Seeds are repeats within a complex. For paired comparisons, resample whole protein families and report the uncertainty of the **difference**. The current evaluator withholds its single-method interval below ten families. That floor alone does not establish statistical power.
- Keep any claim limited to the evaluated task and population. Follow the [research gates](validation.md) for controller evidence, independent review and researcher approval. No private inputs belong in this development tree.

## Release order

| Proposed stage | First visible result | Acceptance test before moving on |
|---|---|---|
| **0.8.7 · Record integrity** | Correct build identity, explicit conformer origin, input availability, one reference policy, a readable preparation difference report | A new study reports the actual package version. Old fixtures reopen unchanged. A changed input byte blocks replay. A cutoff-only change reruns no docking. |
| **0.9.0 · Compare** | Pin A/B in the existing inspector, compare multiple interactions, inspect every contributing atom pair and export the evidence | Test a residue with two contacts, unknown hydrogen geometry, an excluded water, mismatched frames and a translated negative control. A failed mapping withholds comparison. Camera and original rank stay fixed. |
| **0.9.x · Repeat and resume** | Guided preparation for supported models, reviewed ligand and rigid receptor queues, completed-attempt previews and restart | A synthetic interruption preserves committed attempts exactly once. Resume respects the original plan. A forbidden retained peptide, shifted receptor and omitted required component all block export. |
| **Later · Alternative methods** | Read-only import, then evaluated rescoring and optional flexibility | Show a paired benefit on the intended held-out task, disclose regressions and resource costs, and confirm rights and local runtime support before packaging. |

Defer full induced fit, competitive water modeling, covalent searches, dynamics and DFT-based energetics until each has a defined scientific question and independent validation plan. For the next build, prioritize the point where a researcher asks **“Why did this pose change?”** Every answer should lead back to identifiable inputs, coordinates and a reproducible measurement.
