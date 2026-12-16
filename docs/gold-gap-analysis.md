# What Oxiranyl can learn from GOLD

**Decision for Oxiranyl 0.7.1 on Apple Silicon · 16 December 2026**

Start with the question a researcher asks after a run. **Did the search return a credible pose, and did it rank that pose first?** A score and a rotating structure cannot answer both parts. Preserve every returned pose, its input identity and its original rank. Then show how often independent searches recover each distinct binding mode.

The comparison covers all 284 pages of the [CCDC GOLD User Guide, 2026.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf), including the contents, 26 numbered sections, eight exercises and five appendices. The baseline is the [0.7.1 source at 2d04b61](https://github.com/Snifim/oxiranyl/tree/2d04b619181e781ace7989c7ceb2ade2df7a42c6). This is a source and documentation review. It makes no performance comparison between engines.

## What matters most

- **Before a study**, show what the prepared receptor contains, which ligand state will enter the search, and where the selected site falls. At present the box starts at the full model center. A recorded exclusion count cannot establish that the relevant components survived preparation.
- **During a study**, distinguish a single search with several returned poses from independent searches. The [Mac worker](../chemflow/custom.py) currently uses one rigid receptor, one rebuilt ligand, a cubic box and a fixed Vina 1.2.7 invocation. Its five possible output modes all come from that one invocation.
- **After a study**, let the researcher compare alternative binding modes, identify missing or uncertain interactions, inspect clashes and compare ranks against a reviewed reference. Without that reference, report repeatability and geometry. Leave pose accuracy unassessed.
- **For direct GOLD comparisons**, start with read-only result import. Keep each engine's raw scores, ranking direction and model preparation separate. Use matched structures and independent geometric checks for comparison.

### Why ranking comes first

In [GOLD tutorial 7, page 262](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=262), the leader lies 7.287 Å from the reference. A pose ranked seventh lies 0.803 Å away. The search found a near-reference pose and the ranking placed it below six others. A top-five report would have hidden that observation. These numbers describe this example alone.

Oxiranyl's [archived controls](validation-070.md) illustrate a different limitation. All six 1IEP leaders passed the original criteria and all 26 returned poses were audited. For CP-17 only three leaders were retained, and all missed. We cannot tell whether an unretained pose was closer. The [X5C identity question](cp17-comparison.md#070-identity-follow-up) also prevents a defensible covalent comparison.

## Feature inventory

The 57 rows below group related features into user tasks. I found 3 present, 36 partial, 17 missing and 1 blocked for the CP-17 case. The count depends on how tasks are grouped and should not be used as a percentage of GOLD functionality.

Read each status against a **new Mac study**. Present means the stated user task exists. Partial includes manual work, a narrower view, a saved example or an audit-only capability. Missing means no corresponding workflow was found. Blocked means the cited evidence cannot support the proposed use. These labels describe coverage, not scientific quality.

**First** builds trustworthy inputs and results. **Next** adds repeated searches and comparative analysis. **Later** needs separate method tests. **Specialist** needs a suitable engine, scientific review or licensed resources. The order is a proposal. The links in the first column jump to the guide.

### Inputs and binding site

| Guide and task | Status | Phase | What exists | Implementation |
|---|---|---|---|---|
| [§1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=8) Software access and versions | Partial | Specialist | Compute lists the local tools and Vina version. No GOLD connection is present. | Detect a separately licensed installation only on request. Keep the base app usable offline and explain unavailable providers. |
| [§2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=9) Engine selection | Partial | First | The wizard identifies the engine, but its search workflow is tied to Vina. | Define a small capability list per provider with supported preparation, scoring and output types. Display the active provider on each result. |
| [§3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=10) Guided setup | Present | First | Protein, ligand, box, review and results pages. | Keep the wizard. Add a persistent readiness summary with links back to the affected step. |
| [§4.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=14) Receptor inventory | Partial | First | PDB and mmCIF import, model choice and heavy-atom checks. Hetero records are counted and skipped. | Capture all components before filtering. Show source, included, excluded and unmatched items side by side. Require a reason for each decision. |
| [§4.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=15) Prepared receptor | Partial | First | A separate reviewed rigid PDBQT is mandatory. A benchmark script prepares one specific system. | Compare chain identifiers, residue identifiers, atoms and coordinates with a reviewed inventory. Build a general exporter only after the [retained-peptide controls](validation.md) pass. |
| [§4.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=16) Protonation and disorder | Partial | First | Ambiguous alternate locations and insertion codes stop import. The user reviews hydrogen and charge assignments externally. | Show exactly which records need review. Preserve original identifiers, chosen alternatives, histidine states, flips and terminal assignments as versioned decisions. |
| [§4.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=18) Bound components | Partial | First | A custom study lacks a selectable inventory of bound ligands and cofactors. | Separate a display reference from receptor inputs. Highlight residual reference atoms, missing cofactors and unreviewed modified residues before enabling a run. |
| [§4.5](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=20) Structural water | Partial | Specialist | Some saved models show water markers. Custom import excludes these components. | Track each water's identity and role. Separate display, retained fixed water and engine-sampled water. Expose only verified modes. |
| [§4.6](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=24) Site selection | Partial | First | Numeric center and a visible 8–32 Å cube. Saved pocket selections are annotations. | Let a picked atom, residue set, reviewed ligand or point propose a site. Preview the exact engine box, center source and excluded atoms. Require confirmation. |
| [§4.6.6](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=32) Cavity suggestions | Missing | Later | Surface slicing and a saved probe field help inspection. | Add optional cavity candidates with extent, volume convention and site provenance. Test against annotated pockets and keep manual selection. |
| [§4.7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=33) Protein hydrogen motion | Missing | Specialist | The custom receptor stays rigid. | Show fixed versus mobile groups in preparation. Offer alternate orientations only where a backend can represent and return them. |
| [§4.9](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=34) Metals and heme | Partial | Specialist | Optional markers in saved examples. No reviewed custom coordination model. | Flag a metal near the site and display its neighbors. Withhold unsupported scoring until coordination, typing and specialized controls are reviewed. |
| [§5.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=40) Flexible side chains | Missing | Later | Residue visibility toggles affect drawing. | Add separate rigid and flexible receptor components with a mapping and a per-pose receptor state. Show chosen rotamers, motion and clashes within the receptor as well as against the ligand. |
| [§5.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=49) Receptor ensembles | Partial | Next | Users choose one conformation. Switching clears the prepared receptor and review. | Start with paired, independent searches per reviewed model. Store the receptor transform, model ID and matched site for every pose. Keep per-model results separate. |
| [§5.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=55) Backbone and soft potentials | Missing | Specialist | No local backbone search or residue-specific softening. | Offer reviewed discrete models first. Gate movable backbones and local potential changes on backend support and comparison with a rigid control. |

### Ligands, scoring and search

| Guide and task | Status | Phase | What exists | Implementation |
|---|---|---|---|---|
| [§6.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=57) Ligand identity | Partial | First | RDKit checks connectivity and specified stereo. The study rebuilds from a graph even if the drawing has 3D coordinates. | Show source, selected record, normalized graph, charge and actual prepared conformer. Preserve the source-to-engine atom map and verify stereo after conversion. |
| [§6.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=58) Ligand states | Partial | Later | One supplied state is used. | Group explicitly reviewed charge, tautomer and stereoisomer variants under a parent ID. Preserve separate state results and record unresolved chemistry. |
| [§6.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=59) Multi-record input | Partial | Next | Workspace selects one record. Another ligand can reuse setup and replace results. | Add a local queue with unique record IDs, per-record checks, limits and failed rows. Add MOL2 or other formats only with round-trip tests. |
| [§6.6](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=61) Covalent links | Missing | Specialist | The app displays an experimental adduct and checks supplied panel metadata. Its search is noncovalent. | Define a product graph, atom correspondence and independent topology review. Treat a constrained overlay as a separate analysis. Require a capable backend for a covalent search. |
| [§6.7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=65) Reaction-aware docking | Blocked | Specialist | No reaction engine. CP-17 and X5C remain unresolved under the proposed mapping. | Keep CP-17 disabled as a recovery claim. A future general workflow needs unambiguous references, reviewed transformations, product stereo and negative controls. |
| [§6.8](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=73) Reference ligand | Partial | First | A saved pose can be pinned in a compatible frame. | Give deposited references, imported predictions and pinned poses distinct roles. Record identity, frame, mapping and any use during site selection. |
| [§7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=74) Atom and bond typing | Partial | First | RDKit and Meeko prepare inputs. A custom result stores display connectivity and PDBQT types. | Provide an atom-by-atom preparation diff for bond order, aromaticity, charge, hydrogens, type and index. Reject unexplained changes or ambiguous mappings. |
| [§8.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=80) Scoring options | Partial | Later | Custom runs use a single Vina scoring path. | Store score name, version, direction, units, parameters and coordinate identity. Separate each scoring family and support additional ones only after checks. |
| [§8.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=81) Score components | Missing | Later | A pose score is shown. Saved strain and field views describe different quantities. | Capture documented terms when the engine reports them. Display unavailable terms as unknown. Keep contact counts, strain and engine fitness in different columns. |
| [§8.7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=109) Target-specific models | Missing | Specialist | No custom fitness parameter sets or equivalent GOLD functions. | Keep vendor scores as imported values. Version any independent model, training scope and held-out evidence. Never substitute one engine's weights for another's. |
| [§9.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=111) Ring conformations | Partial | Later | A generated starting conformer is available. | Introduce reviewed starting conformer sets with persistent IDs. Distinguish multiple starts from ring sampling within a search. |
| [§9.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=115) Bond freedom | Partial | Later | Preparation assigns ligand flexibility without an editable torsion review. | Show which bonds are fixed or rotatable, including amides and relevant nitrogen states. Record user overrides only if round-tripped by the backend. |
| [§9.7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=117) Torsion preferences | Missing | Specialist | No curated distribution editor or per-bond prior. | First add a read-only geometry check with source and scope. Make any search prior an explicit, versioned method with independent data rights. |
| [§10.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=122) Search preferences | Missing | Specialist | Internal offsets and fitting points have no direct UI equivalent. | Report backend-specific capabilities. Keep these unavailable for engines without matching semantics. |
| [§10.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=124) Pose diversity | Partial | Next | Modes, overlays, heatmaps and clouds show alternative poses. | Analyze diversity after the search first. Record duplicate removal and the returned count. Diversity enforcement during search needs a separate capability. |
| [§11.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=129) Distance and hydrogen-bond criteria | Partial | Next | Distances, angles and proximity markers can be inspected. | Save named atom selections and test them against every returned pose. Show pass, fail or unknown alongside raw rank. Label these as post-run checks. |
| [§11.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=136) Regions and pharmacophores | Missing | Later | The search box is the only spatial control in a custom search. | Add typed points, regions, tolerances and optional groups as geometry queries. Record which features were measured and which actually affected a search. |
| [§11.6](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=142) Similarity, scaffold and motif criteria | Missing | Specialist | Visual overlays leave coordinates unchanged. | Require a reviewed mapping and explicit reference use. Separate descriptive matches from enforced restraints. Exclude imposed geometry from independent recovery claims. |
| [§12.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=151) Replicates and stopping | Partial | Next | The custom path uses one fixed seed. The saved pilot has multiple seeds. | Add an explicit run list, per-run status and stop reasons. Keep the originally planned denominator. Do not stop a validation run because early poses agree. |
| [§12.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=152) Search controls | Partial | First | Effort, seed, CPU count, pose cap and timeout are fixed in the worker. | Show the effective protocol before approval. Later allow bounded presets. Preserve the distinction between Vina effort and genetic algorithm settings. |
| [§13](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=159) Rescoring | Missing | Later | Comparing output files checks bytes. An edit preview relaxes the isolated ligand. | Store a new score on the unchanged pose for score-only work. A local search creates a child pose with a displacement and its own score. Preserve the original ordering. |

### Results, reuse and advanced options

| Guide and task | Status | Phase | What exists | Implementation |
|---|---|---|---|---|
| [§14.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=163) Result formats | Partial | First | JSON reopening and PDBQT export. Variant MOL export is separate. | Add a portable manifest, ranked CSV, and mapped SDF where the original graph can be recovered. Verify every exported atom and rank on reimport. |
| [§14.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=166) Retention policy | Partial | First | The worker asks for up to five poses. Study restoration also caps the result at five. | Store each returned pose and record the requested count, returned count, warnings and any filtering. Let display filters hide rows without deleting evidence. |
| [§15.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=169) Local execution | Present | Next | Confirmed local worker, elapsed status, cancellation and a timeout. | Retain a run history with explicit cancelled, failed and completed states. Reject stale results after switching studies. |
| [§15.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=171) Batch and parallel execution | Partial | Next | A single job uses CPU threads. The fixed benchmark runner has separate progress records. | Add a bounded local scheduler, resume unfinished work by run ID, isolate outputs, and expose a non-executing plan check for automation. |
| [§16.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=173) Run records | Partial | First | Command and hashes are saved for completed studies. The custom path has no persistent full run log. | Save sanitized engine output, errors, versions, exit status and timings per attempt. Index by run ID and preserve failures even without poses. |
| [§16.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=181) Progress and replay | Partial | Next | A fixed browser benchmark previews completed trials. Mac atom-edit replay shows isolated relaxation. | Display real completed results as they arrive. Only render intermediate search frames when the engine supplies them. Label progress, optimization steps and physical time separately. |
| [§16.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=181) Pose comparison | Partial | Next | Visual overlays and byte comparison exist. The audit computes symmetry-aware deviation with supplied maps. | Add a same-frame pairwise RMSD matrix and an optional reference column to custom results. Withhold whole-ligand RMSD for unrelated ligands. |
| [§16.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=183) Pose families | Missing | Next | The cloud combines overlap with relative scores. | Cluster comparable poses, display one representative per family and count distinct contributing searches. Expose membership and cutoff sensitivity. |
| [§16.5](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=185) Pocket inspection | Present | First | Surface and ribbons, opacity, sections, labels, measurements and up to four pinned ligands. | Retain the right inspector. Link selections across the table and viewer and save camera, layers and selections separately from numerical results. |
| [§16.5](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=185) Interaction evidence | Partial | Next | The contact label uses the closest heavy-atom pair per residue. The steric inspector is limited to saved 1IEP. | Evaluate all eligible pairs per custom pose. Show supporting atoms, geometry, rule version and uncertainty. Include missed reference contacts and clash locations. |
| [§16.5](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=185) Burial and occupied regions | Missing | Later | The display envelope is a visual approximation. | Compute separately defined exposure changes and region occupancy on fixed coordinates. Document radii, probe, component choices, units and unavailable data. |
| [§17](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=186) Templates | Partial | First | The setup can be reused in-session. Reopening restores the saved view. | Introduce versioned, data-only protocol templates with explicit overrides. Rebind files by hash, invalidate approval after changes and never execute stored commands. |
| [§18](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=188) Contextual guidance | Partial | First | Guide, tooltips, review messages and status explanations exist. | Add a reason and remediation beside each unavailable option. Explain the evidence needed to unlock it. |
| [§19](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=189) Utilities | Partial | Later | The project has inspection and benchmark commands and a packaged worker. | Share validators between GUI and CLI. Add offline study inspection, mapped structure checks, comparison and complex export with provenance. |
| [§20](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=196) Evidence | Partial | First | Saved pilots and an external panel reader. The panel accepts several externally reviewed inputs. | Show the method reference, data split, limitations and review status beside each result. Keep the test of a parser distinct from a test of predictive accuracy. |
| [§21](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=197) Attribution | Partial | First | Individual runtime versions, references and some license files exist. | Add one About and Methods view listing dependencies, citations, versions, licensed features and the components used for this run. |
| [§22](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=198) Training | Partial | Next | A synthetic starter and saved examples exist. | Turn each exercise below into a small read-only lesson with a known outcome and a deliberate failure example. |
| [§23](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=268) Type dictionary | Partial | First | Display elements, PDBQT types and chemical graphs serve different functions. | Keep an explicit typed mapping registry by engine version. Preserve unknown fields and block chemical comparisons when meanings differ. |
| [§24](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=269) Result annotations | Missing | Later | The Mac reader expects Oxiranyl JSON. Workspace can read structures without reconstructing a GOLD study. | Start with user-supplied annotated SDF. Preserve raw tags, rank, receptor state, term names and weighted flags. Require frame and identity review before overlay. |
| [§25](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=278) Genetic algorithm settings | Missing | Specialist | The current engine exposes a different search model. | Show vendor-specific fields only for an adapter that reports them. Compare budgets empirically on a frozen panel. Avoid numerical conversions between algorithms. |
| [§26](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=280) Torsion data format | Missing | Specialist | No external torsion library workflow. | Accept independently licensed, documented sources only. Validate pattern coverage, units and provenance. Report unmatched cases without silently inventing a prior. |

## How to build it

### First — Make a single study reproducible

**User experience.** In New study, add an input summary above the existing Review button. The user can select a site in the viewer and inspect which model, components and prepared ligand will actually be used. Show the exact search settings, warnings and unresolved decisions. Changing a scientific input revokes approval. Changing camera or opacity leaves it intact.

**Implementation.** Introduce an immutable study plan and a separate result record. One function should resolve settings and generate both the human-readable review and the worker request. The existing [review summary](../chemflow/mac_study.py) binds file hashes, graph information, box and versions. The [worker](../chemflow/custom.py) chooses its search arguments separately. Include the complete resolved settings, prepared-input hashes, atom mapping and preparation methods in the plan digest. Keep a versioned rendering digest distinct from scientific provenance.

| Record | Minimum contents | Required behavior |
|---|---|---|
| Plan | Source digests, model ID, receptor inventory, ligand record and state, atom map, site frame, engine build, settings, run list and limits | Recalculate the digest at execution. Review every changed scientific field. |
| Attempt | Plan digest, unique run ID, model, state, seed, timing, status, logs, input and output digests | Record each attempt, including cancellation or failure. A retry cannot erase its predecessor. |
| Pose | Attempt ID, original rank, coordinates, units, atom identities, graph link, receptor state and engine score | A pose is immutable. A geometry-changing edit creates a linked child and clears inherited score validity. |
| Analysis | Pose IDs, mapping and exclusions, definition version, thresholds, values and missing-data reasons | Recompute without altering raw ranks. Label imposed, reference-derived and independent checks. |
| Display | Camera, layer opacity, clipping plane, pins and selections | Reopen independently. Never feed a display transform back into the measured coordinates. |

**First pull requests**

1. Add a shared plan schema in the Python worker and corresponding Rust view model. Snapshot today's defaults as a test fixture. Run review and request generation against the same object. Keep execution behavior unchanged.
2. Add a versioned multi-run reader and writer before raising the pose limit. Open existing `oxiranyl-mac-study/1` files as legacy records. Keep missing metadata unknown. Check sizes, IDs, finite coordinates, mapping uniqueness and raw-versus-parsed consistency. Offer a manifest and results export with explicit inclusion settings.
3. Build a read-only component and ligand comparison in the existing inspector. Preserve chains, insertion codes, alternate identifiers and occupancy for diagnosis. Keep unresolved cases blocked. Add a picked-site preview with a clear warning when the box is still at the whole-model center.

**Exit tests.** Reopen the bundled old study. Round-trip a synthetic seven-pose result without losing rank seven. Detect a swapped atom, altered score, omitted component, shifted frame and changed setting. Verify camera changes leave review valid. A missing engine is reported without starting a process.

### Next — Explain why poses differ

**Results layout.** Add Poses, Families and Contacts beside the existing 3D view. Keep one selected pose across all three. Show run, original rank, raw score, family, reference RMSD if available, contact evidence, clash flags and exclusions. Hovering a row highlights its atoms. Clicking a family displays its members with the same camera.

**Analysis.** Extend [the existing deviation routine](../benchmarks/pose_audit.py) to verified user studies. Require one chemical state and compatible receptor frames. Compute heavy-atom RMSD in the receptor frame over reviewed symmetry mappings. Never fit a ligand to its answer. For different ligands show shared contacts or a separately reviewed common-core comparison. Record the atom coverage.

**Families.** Use complete-link clustering with a recorded distance cutoff and deterministic tie-breaking. Retain both the best-ranked member and the most central member. Report how many distinct completed searches contributed, alongside planned, failed and missing counts. A cluster containing five poses from one search has support from one search. Cluster frequency does not estimate thermodynamic occupancy.

**What the results should say**

| Observation | Interpretation | Next check |
|---|---|---|
| No independent reference | Repeatability and geometry can be assessed. Accuracy is unknown. | Inspect families and model assumptions. |
| Leader passes independent criteria | This case recovered the reference at rank one. | Check other planned runs and the held-out panel. |
| Lower rank passes while leader fails | A qualifying pose was returned but ranked below the leader. | Inspect rank changes, clashes and contacts without changing the evaluation criteria. |
| No returned rank passes | Failure in the retained output. Cause unresolved. | Check preparation, state, frame, model, search coverage and truncation. |
| Missing output or incomplete mapping | Failed or unassessable comparison. | Keep the attempt visible. Do not calculate a favorable statistic from survivors alone. |

**Interaction detail.** Start with distances and directionally supported hydrogen bonds where donor, acceptor and proton state are known. Add salt bridges, aromatic geometry, water-mediated paths, unsupported contacts and steric overlap as individually tested rules. A polar proximity cue must remain a cue when hydrogen geometry is unavailable. Use one evidence record for the 3D highlight, comparison table and export.

**Exit tests.** Use synthetic fixtures with a rank-seven match, a symmetry swap, a 3 Å translation, a missing attempt, duplicate poses from one seed, an absent hydrogen and a different ligand. Check stable assignments after sorting. Show an explicit reason for every withheld metric.

### Later — Compare methods without mixing their scores

**Scoring.** [GOLD §8](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=80) describes ChemPLP, GoldScore, ChemScore and ASP. None is exposed by the current Mac worker. Treat them as separate score families. In the comparison table, keep raw fitness, native rank, re-ranked position and the exact geometry evaluated. For imported terms, distinguish intermolecular contacts from intramolecular strain, constraint penalties and model-specific corrections. A missing term is unknown, never a numeric zero.

[Rescoring in §13](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=159) and [rescore logs in §16](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=178) illustrate why a score may depend on local optimization, hydrogen placement and optional depth scaling. Show whether coordinates changed and which receptor state was evaluated. If a consensus ranking is studied, predeclare a rank-based rule, compare it against each constituent on the same held-out cases and never average incompatible raw units.

**Use capability checks.** Define separate engine operations for preparation review, search, score-only evaluation, local refinement, flexible receptor output and result import. Each operation declares its accepted inputs, method version, return fields and limits. Unsupported choices stay disabled with an explanation. Treat an external file as data. Never run a command or script found inside it.

| Route | What it could add | Boundary to test |
|---|---|---|
| Existing application | Input diff, site selection, immutable history, multiple runs, clustering, evidence-backed contact tables and exports | Can start with synthetic documents and saved results. More output modes require the new reader. |
| Bundled Vina | The [1.2.7 source](https://github.com/forlilab/AutoDock-Vina/blob/v1.2.7/src/main/main.cpp#L162-L200) distinguishes scoring, local search and docking. Upstream documents [batch jobs](https://autodock-vina.readthedocs.io/en/latest/docking_in_batch.html) and [flexible residues](https://autodock-vina.readthedocs.io/en/latest/docking_flexible.html). | Verify each mode against the pinned arm64 executable before offering it. Test failures and changed receptor coordinates. Do not treat a flexible residue's atoms as extra ligand atoms. |
| Read-only GOLD results | Import permitted SDF outputs, original ranks, model IDs, native score terms and declared protocol metadata. | Start with synthetic annotations. Retain unknown fields verbatim. Reject wrong frames, ambiguous mappings, unsupported score meanings and missing receptor states for geometry comparisons. |
| Optional licensed GOLD | Use a separately configured, user-licensed installation through the [CCDC docking API](https://downloads.ccdc.cam.ac.uk/documentation/API/descriptive_docs/docking.html). | Verify access, platform support and method availability. Keep proprietary executables, data and parameters outside the repository and installer. Do not assume a licence or identical engine behavior. |

**Scheduling.** The guide also covers [cluster and cloud execution](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=172). Keep this project local. A bounded queue can process independent study records while preserving cancellation, per-job logs and offline operation. No remote submission is proposed.

**Editing a ligand in 3D.** Show the source pose, edited graph and preview as separate entries. The current replay is an isolated-ligand minimization. A future protein-aware refinement should return a new pose with a separate method and score. Let the user compare the before and after positions, changed contacts and clashes. A fresh global search is a separate confirmed job. The guide describes live progress and completed solutions in [§15.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=169) and [§16.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=181). Neither a sequence of search candidates nor an optimization replay demonstrates molecular dynamics.

**Constraints.** A post-run filter can tell us which poses meet a criterion. It cannot recover a pose the search never returned. Record the criterion, atom set, tolerance, stage and observed violation. Distinguish required matches from optional preferences. Where supported, store any penalty separately. Test a deliberately impossible criterion and verify that it cannot silently turn into a successful unconstrained run.

**Receptor flexibility.** First retain a separate preparation and site for each chosen model. Record the receptor alignment transform and fitting atoms. Compare only compatible frames and show the winning model alongside the pose. Analyze sensitivity across models without pooling incompatible raw scores. A jointly sampled ensemble, moving side chains, mobile water, metal coordination and local softening each require their own tests and evidence.

**Covalent scope.** A valid product and independent atom mapping come before a scored covalent workflow. Preserve the exact imposed geometry, exclude fixed atoms from recovery metrics and omit intended bonded neighbors from clash counts. CP-17 remains blocked pending authoritative identity reconciliation, independent chemistry and local density review. The historical misses alone cannot identify the cause.

## Eight tutorial checks

These are proposed Oxiranyl acceptance scenarios. They use synthetic examples or previously reviewed evidence. They do not reproduce CCDC's files, scoring implementation or example targets.

| Exercise | What to verify | Negative control |
|---|---|---|
| [§22.1](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=199) End to end | Inspect inputs, review the protocol and reopen a study with the original ranks and coordinates. | Change one reviewed setting and confirm approval expires. |
| [§22.2](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=217) Metals | Distinguish a displayed ion, a retained component and a modeled coordination state. | An omitted essential ion must block the claim that the preparation is complete. |
| [§22.3](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=225) Hydrogen bonds | Show donor, acceptor, geometry, uncertainty and any restraint use. | An incompatible orientation must not pass on proximity alone. |
| [§22.4](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=235) Substructure distances | Retain the chosen atom correspondence and measurement for each pose. | A missing or ambiguous substructure returns an explicit unknown. |
| [§22.5](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=242) Flexible side chains | Restore the pose with its own receptor coordinates and compare with the rigid baseline. | Reject a result paired with another receptor state. |
| [§22.6](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=253) Local softening | Preserve the original potential, changed region and unmodified overlap report. | A softened score cannot erase the original clash flag. |
| [§22.7](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=256) Diverse poses | Keep all returned ranks, family representatives and independent run counts. | A rank-seven match cannot be reported as rank-one success. |
| [§22.8](https://www.ccdc.cam.ac.uk/media/gold-1.pdf#page=263) Covalent results | Verify product identity and report displacement on free atoms separately. | An unresolved product or a perfect match confined to fixed atoms cannot pass. |

## Where to implement and test

The following files were inspected at the baseline. Names of new objects and panels above are proposals.

| Work | Existing implementation | First regression to extend |
|---|---|---|
| Study review, settings and restore | [Rust wizard](../native/src/study.rs), [Mac adapter](../chemflow/mac_study.py), [Vina worker](../chemflow/custom.py) | [Packaged study checks](../tests/verify_mac_study.py) cover review, record selection, conformation changes and old study restoration. Add settings invalidation and seven ranks. |
| Preparation and graph mapping | [File reader](../chemflow/molecules.py), [mapped preview](../chemflow/atom_preview.py), [benchmark preparation](../benchmarks/tv_redock.py) | Reuse identity checks. Include a reordered atom, stereo change, ambiguous alternate location, retained peptide and missing component. |
| Jobs and progress | [Desktop process manager](../native/src/jobs.rs), [existing benchmark runner](../chemflow/studies.py), [Mac package](../native/macos/library.sh) | [Job scoping tests](../tests/test_studies.py) cover stale previews. Add cancellation, restart and an incomplete multi-run archive. |
| Pose families and evidence | [Audit functions](../benchmarks/pose_audit.py), [dashboard](../native/src/validation.rs), [saved analysis](../chemflow/benchmark_docking.py) | [Recovery tests](../tests/test_recovery_panel.py) already cover missing attempts and symmetry. Add stable clustering, disjoint atom sets and filtered-out leaders. |
| Viewer and contacts | [Pocket](../native/src/pocket.rs), [overlays](../native/src/overlays.rs), [sterics](../native/src/sterics.rs), [layers](../native/src/render.rs) | Extend [Mac rendering checks](../tests/verify_mac_viewer.py) with frame mismatch, visibility versus analysis and selection after sorting. |
| Engine agreement | [Same-engine check](mac-docking-check.md), [comparison fixture](../tests/verify_mac_vina.py) | Preserve existing same-engine identity tests. Use a separate matched, blinded panel for cross-engine evaluation. |

## What would establish scientific improvement

Freeze the task, eligibility, protocol, atom mapping, reference quality, scoring rule and denominators before looking at results. Keep redocking, cross-docking, screening and covalent recovery separate. Compare methods on the same held-out cases with target families and ligand scaffolds separated from development. Record the preparation and search budget for each engine and disclose any reference used to define the pocket.

Reuse the [external audit plan](../benchmarks/pose-audit.md) where appropriate. Its current pose criteria include an RMSD limit of 2 Å on eligible atoms, at least 70% contact recall, zero severe nonbonded clashes and independently supported identity, strain and stereo checks. The plan uses at least three seeds, counts missing runs and requires two-thirds of planned leaders to pass a case. Its family interval is withheld below ten families. These are project criteria for that task. A screening study requires a separate endpoint and controls.

Report rank-one recovery, best returned pose, recovery within the first k ranks, contact precision and recall, uncertainty, unsupported inputs, runtime and failure counts separately. The [external reader](../benchmarks/pose_audit.py) currently accepts supplied contact sets, clash counts and review flags. It cannot authenticate them or demonstrate blinding. Geometry checks, agreement with a vendor, and assay evidence answer different questions. No score should be presented as a measured binding free energy.

## Review record

**Inputs.** The public [CCDC guide](https://www.ccdc.cam.ac.uk/media/gold-1.pdf) was accessed on 16 December 2026. SHA-256 `1f5b693483a7cf6f0e96282a743cc55fe9d369a3c1bdaa2f3613c254bd3588bb`. Page links use PDF positions in this edition. CCDC can update the file in place. The guide identifies Hermes as the interface and GOLD as the search engine. Oxiranyl's Mac interface uses its own worker with Vina. This distinction matters when comparing results.

**Completed.** Extracted the text and section outline of all 284 pages with pypdf 6.21.4. Inspected the sparse illustration and table pages 68 and 78 and selected interface pages visually. Reviewed guide coverage against source, tests and existing reports. The review groups related controls by user task. It is not a count of feature parity or a test of every menu item in GOLD.

**Software evidence.** The lead ran `python tests/verify_phase1.py` with Python 3.14.10. The suite passed 50 tests and skipped 17 optional checks. Two fresh runs per synthetic input matched original bytes, embedded JSON and repeated reports. Local evidence is in `build/verify-meb725qd` and `build/gold-review/phase1.log`. The inputs were `examples/synthetic.mol` (SHA-256 `274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f`) and `examples/pair.sdf` (SHA-256 `0938ce99b05ff74b53f0dd86d754b7716fa8aa9e2ee73f2dfd265b48f5abad8d`).

**Limits.** No new docking, coordinate retrieval, model evaluation, software installation or independent scientific review took place. No GOLD installation or licence was assumed. New methods, their accuracy and the proposed acceptance tests remain unverified. The [scientific gates](validation.md) still apply. Only Glass can assign independent review after controller checks.
