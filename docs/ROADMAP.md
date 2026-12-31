# Oxiranyl development roadmap

**Use this page to plan and resume development.** It owns the priorities, tradeoffs, current scope, success criteria and next action for every build. Use the newest researcher instruction when it changes direction, then reconcile this page before proceeding. Old conversations, version plans and handoffs are historical context. If a claim conflicts with the source or evidence, record the discrepancy here and verify before relying on it.

## Resume here

| Item | Current position |
| --- | --- |
| Goal | Follow one molecule from a drawing through a defensible experimental comparison. Make the common path usable without coordinate entry, scripting or repeated file imports. |
| Rollback baseline | [0.210.0 build 88](evidence-0210.md). Preserve the running session and verify the backup. |
| Working target | [Phase 1 · guided site selection](#phase-1-guided-site-selection) · protocol v1 · P31–P34. Baseline [0.211.0 build 89](evidence-0211.md) at `fd65514ebdee000e00fa3489181b34cf27f2174c`. |
| Current work | [P32.2a synthetic custody rehearsal](#p322a-synthetic-custody-rehearsal) · Protocol agreed at base `e24d40d76ee15b2296731339432dcfb7d6f3ea18`. Internally controlled, exploratory pilot. [All 30 apo files inventoried](../benchmarks/site-p32/apo-inventory.csv). No rehearsal or eligibility assessment yet. |
| Next action | Seek approval for a synthetic-only rehearsal on the proposed Mac setup. Identify any required system changes separately before making them. Stop at the custody report. Pilot inputs remain withheld from selectors. Holo retrieval and scientific work require separate approval. |
| Blocking limits | Use public or invented records only. The primary BBB predictor is 0.24. CP-17 chemistry, independent release and scientific promotion remain on hold. No authorization carries over from this document. |

**Working agreement.** Discuss as scientific peers. Challenge proposals with evidence, retain failures and distinguish measured outcomes from hypotheses. Main owns implementation and troubleshooting. Use short scientific walkthroughs after meaningful changes. Prefer fewer visible controls, a restrained charcoal Mac interface, discoverable actions, legible units and an accessible alternative to hover. Avoid repeated confirmations for routine navigation. Keep decisions that require researcher input explicit.

**Read selectively.** Start here, then use the [build cycle](build-cycle.md), [operating contract](../AGENTS.md), [repository map](../agents/MAP.md), [handoff](../agents/HANDOFF.md) and [validation gates](validation.md). Verify Git HEAD, the worktree and live coordination status before resuming. The board manages assignments, Git records changes, and evidence records establish what happened. They serve different purposes. This page cannot grant access, lift a hold or substitute for primary evidence.

[Acceptance checklist](#definition-of-success) · [Integration order](#integration-order) · [Research priorities](#beyond-consolidation) · [Updating this plan](#updating-this-plan)

### Hosted validation · 31 December 2026

**CI-1** starts at `f3a8acd0d3e2ba09f7eb7cfc7e887501d64202e5`. Runs 45–55 passed Ubuntu checks but never acquired an Apple Silicon runner. Keep software checks on every push and pull request. Request a Mac for native changes, including compiled inputs, or explicit builds. Preserve the separate installer, controller rehearsal and release gate. No application or study changes.

Accepted the QA concern that a directory filter would miss embedded files and drop browser checks. Move portable Node checks to Ubuntu. Use the full push range or the tested pull request merge against its base. Require positive and negative trigger tests, the offline suite and a hosted software run that skips the Mac on this maintenance change. Revert the scoped CI change if it drops required coverage.

The [current workflow](../.github/workflows/validation.yml) supersedes the trigger list in the pinned release record. The [selector](../tests/native_scope.py) requests Apple Silicon for changes under `native/`, files embedded by Rust, `chemflow/web/research.js` or a push with `[mac-build]` in the head commit message. New branches compare against the common ancestor with the default branch. A tag alone or a deleted ref skips the Mac. A failed comparison blocks software validation. Skips supply no native evidence. Manual installer checks and the distribution gate are unchanged.

**Local checks.** `python -B -S tests/check_native_scope.py` passed four trigger tests. Replaying the three P31–P32 commits skipped the Mac and the preceding three native changes selected it. All four Node commands passed. The first `python tests/verify_phase1.py` run detected an edit to the pinned release source (`build/verify-y9w6_mwp`). Restored that file byte for byte. The repeat passed 246 tests with 17 optional skips (`build/verify-w1f73674`). Check the hosted software result and Mac disposition on the published revision.

## Phase 1 guided site selection

**31 December 2026 · Protocol v1.** The researcher's first question is whether a known target and functional region can lead to a defensible box without typing coordinates. Blind discovery is secondary. The [earlier replay](evidence-0152.md) found no usable center in two comparable cases and two misses in the other two. Keep those cases for development only. The [named-region software checks](evidence-0211.md) leave real coverage unknown.

The **biological anchor** identifies the intended site in a specified assembly and copy. Record the evidence source, feature, chain identifiers and mapped residues or atom. The **docking center** locates the search box. Record its XYZ position, derivation, dimensions, frame, displacement from the chosen residue or group center, and holds separately. A center may move within the pocket without changing its biological assignment. A geometric suggestion cannot establish that assignment. Preserve explicit review and **Apply center**.

### Study checkpoints

- [x] P31 · Freeze public sampling rules, pilot roster, task prompts and exclusions before obtaining coordinates. [Selection record](p31-selection.md) · [Task cards](../benchmarks/site-p31/prompts.csv) · [Checksums](../benchmarks/site-p31/SHA256SUMS)
- [ ] P32 · [Qualify references and check blinding](#p32-reference-qualification-and-blinding) in the development pilot. Resolve failures and lock the independent protocol before any held-out evaluation.
- [ ] P33 · Evaluate guided selection against independently held references. Report blind discovery, difficult cases and human usability separately.
- [ ] P34 · Decide whether P2Rank warrants further study from paired evidence, local cost and rights. Keep any untested comparison open.

These are study checkpoints, separate from the delivered interface in P15. No downloads, runs, new tools, installations or product changes are authorized by this plan. Keep runtime offline. Each retrieval and scientific workload needs fresh scoped approval. Phase 1 ends at site and box review. Defer receptor generation, Vina, DiffDock-L, pose recovery and dynamics to separately approved work. Preserve the [validation gates](validation.md) and all existing holds.

### P31 metadata freeze · 31 December 2026

The approved metadata screen covers 2,809 candidate pairings. The curated site catalogue nominated 56. One pair differed in deposited polymer modifications and six had extra inhibitor instances. Ordering the remaining 49 under the family rule and category caps selected [30 pairs](../benchmarks/site-p31/roster.json), five per category. [All dispositions](../benchmarks/site-p31/screen.csv) are retained. A separate readback reproduced the ordered roster, task balance and source digests. The [checksum list](../benchmarks/site-p31/SHA256SUMS) has SHA-256 `bee757b89a44191d04f9d8e143af577069c0c3e3d83727874d02abb44d5785c5`.

Accepted the structure adviser's critique of the earlier screen. Check both members, distinguish assemblies from deposited chains and retain author and label identifiers. One polymer entity allows homomers but limits interface coverage. Three pilot families overlap previous project records. Preserve all pilot families outside the independent panel. Keep the small additives in cases 26 and 27 for later assessment. Site vacancy, copy correspondence, experimental assignments and ligand quality remain unverified. No replacements, coordinate retrieval, scientific evaluation or application change at this checkpoint.

### Pilot and independent panel

Use one public experimental apo–holo pair, one target site and **one primary guided task per case**. The apo input is unoccupied at the site. The holo structure supplies the hidden bound ligand. A ligand-removed holo input is a separate conformation control. Keep the two results paired, with one vote per case.

| Primary structural category | Pilot | Independent target |
| --- | ---: | ---: |
| Kinases and nucleotide-binding proteins | 5 | 35 |
| Proteases and hydrolases | 5 | 35 |
| Other metabolic enzymes | 5 | 35 |
| Receptors and regulatory proteins | 5 | 30 |
| Multisubunit or interface sites | 5 | 35 |
| Allosteric or secondary sites | 5 | 30 |
| **Total pairs** | **30** | **200** |

1. **Define the sample before inspecting performance.** Record the public archive snapshot, query, release cutoff, rights, family definitions and screening log. Assign overlapping cases first to allosteric or secondary sites, then interfaces or multisubunit sites, then the first applicable remaining row. Retain secondary tags. Within each row order unique candidate pairs by ascending SHA-256 of `site-v1|apo-ID|holo-ID|assembly|site-ID` using canonical archive identifiers and the curator's fixed site key. Process rows in table order and take the first metadata-eligible pairs for each task. Keep one pair per target family in the pilot. Record shortfalls and all exclusions. Never replace a locked case, including one that fails later reference checks.
2. **Screen consistently.** Require matched experimental X-ray structures at ≤2.5 Å, compatible constructs, unchanged site residues, identifiable assembly and copy, and a resolved noncovalent ligand with complete heavy atoms, unambiguous stereochemistry and occupancy. Confirm against the experimental record after separately authorized retrieval. Keep missing, conflicting and incomplete annotations in the sample. Record alternate states, waters, missing atoms and retained components. No silent repair or deletion.
3. **Isolate cohorts.** Exclude previously examined Oxiranyl families from independent testing. Keep related target families, structurally similar pockets and ligand series together across splits. Audit publication dates and training overlap for the exact method versions. Classify uncertain independence as exploratory. Reserve **40 additional challenge cases** for metals, essential cofactors, covalent or modified sites, ambiguous copies and unresolved states. Score appropriate refusals separately. No relaxation of chemistry holds.
4. **Lock before evaluation.** Keep the pilot out of the independent panel. Use pilot discordance and independent family counts to size the held-out comparison for the predeclared gains. The 200-pair allocation is a planning target. Document any revision and power assumptions before selecting the independent roster. Report results for this mix of categories without inferring their prevalence in laboratory work.

### Tasks and reference custody

| Task | Information supplied | Use |
| --- | --- | --- |
| A | Verified residue and subunit | Positive control for exact lookup |
| B | Target and named functional site | Primary guided task |
| C | Target, subunit and functional region | Primary guided task |
| D | Independently documented reference compound and its site context | Secondary guided task |
| E | Whole receptor alone | Secondary blind discovery |

Assign three B and two C tasks in odd-numbered structural categories and two B and three C in even ones (15 each). Aim for equal numbers in the independent panel. Freeze task wording and synonyms from independent biological evidence before inspecting search results. Keep A, D and E in separate sessions. Never reveal an A residue or D compound to rescue B or C. When several sites fit the prompt, request clarification or abstain. Include deliberately ambiguous and wrong-copy controls with expected outcomes fixed in advance.

An independent curator records primary experimental sources, assembly, author and label chain IDs, accepted equivalent copies, site members, functional residues, contacts, ligand identity, coordinates and uncertainties. Require experimental support independent of the annotation under test. Keep the answer key inaccessible to selectors. For E withhold target identifiers, site annotations, ligand coordinates, boxes and ligand-informed chain selection. Never use the matched holo ligand to choose an apo center.

Before prediction, classify deposited annotations as **sufficient** if the prompt identifies a unique intended site or accepted equivalent with at least one directly mapped member. Otherwise classify them as **deficient** and distinguish missing, incomplete, conflicting and unmapped records. Record the availability of separate UniProt evidence before any search. Flag hints derived from the reference complex and keep those trials outside the independent comparison. Preserve their coverage and outcomes separately.

Use a single proper rigid transform from matched protein Cα positions to transfer the holo reference into the apo frame. Follow the [existing transfer controls](unbound-states-0150.md) with at least 50 unique noncollinear matches, ≥90% observed-residue coverage on each side, at least three noncollinear matched Cα positions in the 4 Å contact neighborhood and both global and local RMSD ≤2 Å. Verify participating chains and transform direction. No ligand fit, trimming or best-copy choice after scoring. Withhold disputed references and record the reason.

Independently timestamp the roster, prompts, input hashes, code, versions, eligibility and tie rules, attempt limits, seeds, hardware and costs before evaluation. Seal all proposals, ranks, refusals and failures before releasing references. Keep reference construction separate from prediction. Without independent custody the comparison remains exploratory.

### P32 reference qualification and blinding

**31 December 2026 · Protocol v1.** The researcher accepted a feasibility target of 24 eligible references among the 30 frozen pairs. The question is whether the experimental evidence supports scoring the intended region. A valid reference can coexist with a failed selection. The [P31 roster](../benchmarks/site-p31/roster.json), [selection record](p31-selection.md) and repository history expose the reference identities. Main has seen them. Keep this material and the inventory away from selectors.

**Documentation checks.** The ten P31 file digests matched the frozen list. During drafting, the sandbox blocked two loopback checks in `python tests/verify_phase1.py`. With localhost access the offline suite passed 246 software tests with 17 optional skips. These checks leave every P32 scientific gate open.

**P32.1 · Apo inventory.** Verify the [P31 checksums](../benchmarks/site-p31/SHA256SUMS) and access boundaries first. With scoped approval, retrieve only the 30 original deposited apo mmCIF files from the public PDB archive. Preserve immutable bytes. Log case, accession, URL, retrieval time, source revision, byte count, SHA-256, method, resolution, model and assembly identifiers, failures and retries. Reconcile discrepancies against the freeze before use. Never substitute a newer revision or another pair silently. Stop at inventory. Apply the same rules to the 30 holo files under separate approval. Additional validation reports or density data require their own scope.

**P32.1 result · 31 December 2026 UTC.** At `2ceacecc565d41e8dc79e5b9cca10ed70a27c3f7`, Main verified the P31 checksum list and all ten files, then restricted retrieval to the 30 distinct apo accessions. The older fetcher could reuse unchecked files. A fresh local directory and a separate allow-list avoided that risk. All 30 original mmCIF responses from the RCSB PDB archive arrived on the first attempt (15,296,672 bytes, no redirects, failures or substitutions).

The [inventory](../benchmarks/site-p32/apo-inventory.csv) has SHA-256 `84b7d31ff04b79db82af4a79e894675784edb3096ac3f8246b6af6dffa17b23f`. Gemmi 0.7.5 parsed each complete file. The data block, entry, release and latest revision dates, method, refinement resolution, listed assembly and assembly sizes agreed with P31. All files report model 1. Eleven list multiple assemblies. The inventory pairs assembly IDs and sizes in file order. No biological copy was selected.

Main kept the original bytes read-only in restricted local storage under `build/p32-apo-g7cJ2PDY/raw/`. The adjacent `retrieval.jsonl` and `SHA256SUMS` preserve the attempt history and file digests. Offline readback reproduced the inventory and `shasum -a 256 -c SHA256SUMS` verified all 30 files. These digests pin the received bytes from this point forward. P31 froze metadata only. No inputs were distributed, no holo files were requested and no scientific work was performed. Vacancy, reference eligibility and independent custody remain unverified.

**P32.2 · Custody.** Verify host-enforced separation of files, accounts and logs before distributing inputs. Separate chats alone cannot enforce blinding.

| Role | Access and responsibility |
| --- | --- |
| Reference custodian | Hold the case key, both originals, sources and reference decisions. Seal eligibility and experimental assignments without seeing predictions. |
| Selector | Use only an isolated offline interface, assigned input and permitted task information. No repository, answer key, paired entry, reference logs or lookup access. Exclude anyone familiar with that case's reference from blinded selection. |
| Evaluator | Compare the locked records only after both seals are verified. Keep an audit trail of access, exclusions and disagreements. |

**Pilot decision · 31 December 2026.** Use the internally controlled, exploratory pathway. The public [P31 freeze](https://github.com/Snifim/oxiranyl/commit/23d4a62477e9a5c1e25320c268419a70ffa586d3), prior exposure and shared administration limit independence. Keep Main out of blinded selection. A separate login cannot remove a person's prior knowledge. Reserve independent custody for the future held-out panel.

#### P32.2a synthetic custody rehearsal

**Protocol v1 · Agreed, not yet run.** Can the Mac keep references hidden from selectors and predictions hidden from the custodian through handoff, interruption and recovery? Use only invented records and scripted decisions. Exclude all pilot files, real reference material, structure lookups and scientific computation.

**Proposed setup.** Freeze the build, role permissions, allowed fields, test steps and expected outcomes. Use separate standard accounts and clean offline Oxiranyl sessions. Keep the case key and references on one encrypted volume and predictions on another. Restrict each to its assigned role and unmount it before switching roles. Exclude shared or synced folders, repository access, chat history and external lookup. Record who can administer the host. Verify access with invented files before distributing any task.

**Three invented cases.** Assign random IDs and have the custodian seal the mapping before handoff. Give B a target and named site. Give C a target, subunit and region. Include only permitted annotations for each. Give E the whole mock receptor without identifying text, site hints or answer-derived selections. Use separate sessions with no feedback. Script a B choice, a C abstention and an interrupted E attempt recorded as failed. Plant distinct markers in the hidden reference, case key and prediction records. Confirm each marker is detectable in its authorized source before testing for leaks.

| Check | Required result |
| --- | --- |
| Role boundaries | Each role can open its assigned material. Zero successful unauthorized reads or writes in either direction. The selector cannot access the roster, key or reference workspace. The custodian cannot access predictions. Block early evaluator access. |
| Offline operation and recovery | Check a clean start and a restart after the interruption. Zero external lookups or outbound transfers. Zero forbidden markers or cross-case hints in visible content, filenames, metadata, recent items, caches, logs, exports or restored sessions. Verify offline isolation locally without sending data. |
| Seal integrity | Seal all three selection outcomes before mock reference qualification. Separately seal all three reference dispositions. Retain timestamped SHA-256 manifests apart from the records. On disposable copies, reject every altered, missing, duplicate or swapped record and any premature unblinding attempt. |
| Reconciliation | With intact seals verified, the evaluator opens the key once. Recover exactly 3/3 expected joins, including the abstention and failure, with no omissions, duplicates or retries. Keep the original records and all failed checks. |

**Decision.** Record build, roles, session state, expected and observed results, timestamps, digests and discrepancies. **Pass** only if every planned check has evidence and meets its criterion. **Fail** on any observed violation. Mark **incomplete** if evidence or coverage is missing. Either adverse outcome blocks pilot distribution. Stop on leakage, retain the evidence, correct the cause and repeat the full rehearsal before proceeding. A pass applies only to the tested setup and grants no permission to run the pilot.

**Pilot order after a pass and separate approvals.** Freeze the selection method and allowed inputs. Complete the apo portion of P32.4 across all 30 cases and seal every outcome, including refusals and failures, **before requesting holo retrieval**. Keep P32.3 qualification blind to predictions and seal its decisions before P32.5 unblinding. Keep any later holo control separate. Stop on leakage and retain affected cases in the audit. The **24 of 30 reference-eligible** target is unchanged.

#### Pilot qualification and reconciliation

**P32.3 · Reference eligibility.** The custodian records each gate, evidence, uncertainty and first blocker before seeing outcomes.

| Gate | Required check |
| --- | --- |
| Structural identity | Verify construct, modifications, missing segments, model, assembly operators, partners and author-to-label mapping. Resolve the intended copy or prespecified equivalents. Check generated copies in cases 23, 26 and 28. |
| Ligand identity | Verify the specified instance against the chemical component dictionary and experiment. Require complete heavy atoms, supported stereochemistry, occupancy and noncovalent status. Review alternate states and competing copies. |
| Biological relevance | Independently support the requested region and the ligand's role there. Check packing contacts, alternative sites and evidence circularity, especially for case 30. |
| Apo vacancy | Examine the transferred site for ligands, additives, metals, cofactors, waters and alternate states. Preserve source atoms. Distinguish water obstruction from site occupancy. Review phosphate in 26 and additives and mutation metadata in 27. |
| Transfer | Apply the [protein-only transfer criteria](#tasks-and-reference-custody) above. Record both coverage fractions, correspondence, transform direction, global and local residuals. Retain failures without refitting. |
| Experimental support | Assess available local fit, occupancy, disorder and validation warnings. Withhold if essential evidence is unavailable. Resolution alone cannot establish ligand quality. |

Classify each reference as **eligible** when all gates pass, **withheld** for unresolved evidence or **incompatible** for a demonstrated criterion failure. Record all failed gates. Independently classify the workflow as successful, incorrect, abstained, blocked or failed. Never exclude an eligible reference because Oxiranyl refused the input.

**P32.4 · Selection lock.** For B/C give the [assigned prompt](../benchmarks/site-p31/prompts.csv) and only the evidence allowed by the method below. For E remove identifying text, site hints and reference-derived selections while preserving the whole receptor, required components and frame. Record every input transformation. Isolate tasks and the ligand-removed holo control to prevent carryover. Before any feedback, seal each method's input digest, version, anchor, copy, proposed center, box, candidate order, refusals, warnings, interventions and elapsed time, including failures.

**P32.5 · Reconciliation.** After both records are locked, unblind once. Join by case and method, reconcile all 30 cases and apply the [scoring rules](#scoring-and-acceptance). Report eligibility separately from localization, containment and usable-box recovery. Preserve the original records and document any revised protocol before another authorized evaluation.

### Comparisons

| Method | Role |
| --- | --- |
| M1 · Explicit residue | Use the specified atom or default Cα for A. |
| M2 · Deposited annotations | Search PDB SITE and REMARK 800 or mmCIF sites alone. |
| M3 · UniProt-assisted | Add local UniProtKB features only through verified direct residue-level SIFTS correspondences. No inferred offsets or copy transfer. |
| M4 · Existing void search | Measure geometry alone on E and retain obstruction checks. |
| M5 · P2Rank | Optional offline comparator after approval. Score blind pockets separately from refinement around a supported anchor. |
| M6 · Guided workflow | Primary baseline on B and C. Identify the subunit, inspect deposited evidence, add eligible mapped features, review the specific member and box in 3D, then apply or abstain. |

For M6 record the first explicit selection before any feedback. For ranked lists score the first eligible proposal in original order and report top-three recovery separately. Retain raw ranks and blocked proposals. No retries using the answer key.

For the refinement study, compare direct residue centering with the mean of the unique mapped site Cα positions, an associated void and, if approved, an associated P2Rank pocket. Hold the anchor and box policy fixed. Freeze the association distance, copy constraints, ordering and tie handling on pilot data before independent scoring. Report unsupported refinements as unavailable. Keep these experimental methods separate from the [shipped controls](evidence-0211.md).

### Scoring and acceptance

**Primary endpoint** · Fraction of reference-assessable B and C apo cases delivering a usable guided box on the first M6 selection. Require the correct target, assembly, permitted copy and functional region. A correct center alone cannot rescue a wrong anchor. Require localization, containment and eligibility to apply the center and advance to input review without manual XYZ entry or bypassing holds. Report downstream preparation blockers visible at review separately. No docking is required.

Score an axis-aligned **24 Å cube** in the input frame for every controlled comparison. Localization requires a center within **6 Å** of the unweighted reference ligand heavy-atom centroid. Containment requires **every ligand heavy atom at least 2 Å inside every face**. Score each criterion and their intersection. Flag ligands that cannot fit even at optimal translation under this policy. Retain them in the fixed-box results. Report the actual workflow box dimensions and results separately. Do not resize from the hidden reference.

| Independent evaluation measure | Development target |
| --- | ---: |
| Correct exact lookup among resolvable A tasks | ≥99% |
| Correct named site among B tasks with independently sufficient annotations | ≥95% |
| Correct subunit among uniquely identifiable C tasks | ≥98% |
| Correct biological anchor and localized center across assessable B and C apo cases | ≥85% |
| Full containment among correctly anchored and localized cases | ≥95% |
| **Usable guided box across assessable B and C apo cases** | **≥80%** |
| Silent software identity or mapping errors | Zero observed |
| Manual XYZ entries in successful selections | Zero |
| Median time to correct selection in a separate human study | ≤60 seconds |

**Pilot exit.** Require **30/30 dispositions** and **at least 24/30 eligible references (80%)**, including at least one eligible B and one eligible C in every category. Withheld and incompatible cases stay in the denominator. Require correct recovery of the known synthetic transform and rejection of wrong-copy, disputed and inadequate-coverage controls. Require zero undocumented substitutions, detected leaks, silent identity errors or unexplained outcomes. Any shortfall triggers feasibility review before expansion. Keep failures, never replace locked cases and repeat affected development checks only after authorization. The 24/30 gate measures reference availability. The separate ≥80% usable-box target above applies to independent evaluation.

**Accounting.** Show all scheduled cases, reference-assessable cases, delivered proposals and successes side by side. Use the same eligible references for paired methods. Count import failures, timeouts, abstentions, holds and missing proposals as no delivered success on assessable cases. A missing reference prevents accuracy scoring. Preserve all reasons and first blocker per case.

| Code | Failure | Code | Failure |
| --- | --- | --- | --- |
| F01 | Import unsupported | F07 | Insufficient box margin |
| F02 | Missing annotation | F08 | Unresolved obstruction |
| F03 | Ambiguous or incorrect mapping | F09 | No proposal |
| F04 | Wrong chain or copy | F10 | Preparation unsupported at review |
| F05 | Wrong functional site | F11 | Incorrect assignment presented as reliable |
| F06 | Correct site, missed center | F12 | Reference unassessable |

Report per-task and per-category counts, annotation coverage, conditional accuracy, false assignments, safe refusals, paired wins, losses and ties, and 95% intervals resampling whole target-family groups. Compare each point estimate with its target and show uncertainty alongside it. In later human testing record elapsed time from task presentation to correct application, searches, errors, interventions, failures and timeouts. Keep automated timings separate. An untested endpoint remains unassessed.

**P2Rank decision.** Compare M6 with and without P2Rank on the same prompts. Require a gain in usable boxes of **≥5 percentage points overall** or **≥10 points in the preclassified annotation-deficient subset**. For the qualifying contrast require a positive lower bound on the paired difference using a two-sided 97.5% interval per contrast (Bonferroni adjustment for two comparisons). Require zero silent identity errors and no material increase in wrong selections. A blind hit without biological support stays a discovery result.

Before the independent lock specify acceptable error increases, local time, memory and installation limits, verify licensing and require offline operation. A qualifying result supports further investigation only. Retain the simpler workflow if evidence is insufficient. No affinity, pose, release or scientific promotion claim follows.

## 0.211.0 · Find named regions in the current model

Base `d4fc17e06a8dca859025e3c49d08b2967299feec`. The researcher prioritizes finding a named site without entering coordinates. Build on the Site finder, keep manual selection and voids available. No new engine, network service, docking, simulation, ML or private data. Preserve study schemas, the 0.24 primary model and existing holds. Retain the verified 0.210.0 bundle with its runtime as rollback. Installation requires Mac verification.

1. **Evidence before selection.** Read deposited PDB SITE and REMARK 800 or mmCIF site descriptions and members locally for study previews. Distinguish author, software and unknown evidence. Limit UniProt integration to verifiable residue correspondences under the offline constraint. Never infer positions from sequence offsets, names or proximity. No automatic transfer between copies.
2. **Choose a real anchor.** Search names in Docking → Site. Show the annotation source, exact chain and mapped residues. Explain missing or excluded positions. Review a specific residue or atom with the existing 3D preview and Apply center. Unavailable mappings leave the prior center intact. Keep optional metadata outside frozen protocols and old archives.
3. **Verify.** Use only invented controls and existing bundled public examples offline. Check missing and inconsistent mappings, author versus label numbering, copy selection, chain changes, false keyword matches, stale proposals, absent data and old inputs. Run native, worker, Mac interaction and root software checks, repeat at the published revision and retain a local development record. These checks cannot establish the biological site or validate a docking method.

**Critique and disposition.** Main used the native structure and UX profiles for scoped read-only advice. Accept both findings. A chain filter must never resolve a numbering conflict. Map against the full selected source model before filtering and recheck the exact retained residue when proposing a center. Require direct residue-level SIFTS data and a matching local UniProtKB entry for optional feature lookup. Segment offsets and inferred feature names are out of scope. Prevent name-only results from triggering a false empty state, keep evidence visible through atom changes, and show the applied center once. Verify narrow layouts and independent negative cases.

**Integration and acceptance.** The second structure and QA wave identified unknown symmetry, disputed reverse mappings, stale optional evidence, hidden exclusions and expensive excluded spans. Accept these findings. Withhold disputed members, bound traversal across all copies, keep unmapped reasons and invalidate proposals on evidence changes. Page long results and preserve the source heading. The suggested duplicate Applied label was not reproducible because the existing ready check already excludes pending proposals. Preserve the existing placement.

Prepublication checks on Apple Silicon passed 336 native tests in debug and release, 246 Python software tests and seven isolated worker checks. Seven native tests and 17 optional Python checks were skipped in the standard suites. The first invented mmCIF lacked required model fields, corrected in the fixture. Root verification needed local loopback access. The initial staged app passed compact and wide Metal site checks. Recheck the exact revision after publication and retain local installation and verification records. No generalization claim follows from synthetic annotations. Human navigation, external coverage, independent review and scientific promotion remain unresolved.

## 0.210.0 · From site search to the correct result

Scope agreed against 39edbc4. Reduce duplicate workflow choices. Preserve saved records, all explicit safety holds, the 0.24 classifier and separate approval for science. Test only invented controls and bundled public example handoffs offline. No new docking, simulations, models or data retrieval.

1. **Find the site without coordinates.** One search for named subunits, chain IDs, residues, ranges and component codes. Keep copies separate and offer explicit Cα or named atom selection. Keep geometric voids and manual input as alternatives. Surface provenance and blockers at the choice. Confirm against retained chains and the current model. The structure adviser found that a pending site could silently give way to the previous center. Require a resolved choice before review. Test untouched, canceled, excluded and stale anchors and missing atoms.
2. **Keep identity through navigation.** QA found that dashboard and ABL returns could bypass busy or edit guards. One transition policy must preserve the open study and its actual pose. Validate archive and pose identity before leaving Dynamics. Test failed and successful transitions as well as same-study comparisons.
3. **Remove misleading choices.** UX identified duplicate example and fragment routes, synthetic water labeled as AMBER, and saved results taking the current tool's identity. Retain distinct setup and replay, identify results from their records, bind exports and keep the prior result on failure. Check focused layouts and signed Mac packaging. Main owns these three accepted changes. No human usability or scientific validation claim follows from software checks.

### Integration findings

The second advisory wave identified a stale row count after clearing a mixed site search, a valid source pose that could remain hidden in a cloud and a warning cleared by navigation. Recount after filtering, leave the cloud on explicit source return, and preserve feedback. Remove the second example picker in Saved Studies and its orphaned heading. A hypothesized project preview mix-up depended on two busy checks disagreeing. Both currently read the same session flag. Invalidate prepared previews on fresh replies and failures as a precaution. The first Mac navigation fixture also left an incomplete mock pose for rendering after its assertions. Exercise full synthetic coordinates, reject incomplete returns and restore the fixture before teardown.

Check the exact published tree with the root suite twice, native release tests, isolated Metal windows (including the site flow), existing web checks and a signed inventory. Preserve prior failures in the local record. Human navigation and VoiceOver remain unmeasured. This change addresses selection reliability only.

### Decision before adding another docking engine

Keep one viewer and one study format. A future 0.220 investigation would implement adapters outside the standard install. Compare the existing site method and Vina against P2Rank plus Vina, DiffDock-L alone and any separately specified proposal plus Vina refinement arm. A method must solve an observed failure cheaply enough to justify maintaining it. No model or service is part of 0.210.0.

* Freeze the roster, licenses, model and database versions, exclusions, seeds, attempt budgets, hardware, pose counts and a minimum worthwhile paired improvement before loading outcomes. Separate unknown-pocket tests from known-pocket redocking. No reference ligand or box in blind input. Keep apo and bound structures separate. Group related receptors and ligand series together. Audit training overlap and publication dates. Treat uncertain independence and previously examined panels as exploratory.
* Record every attempt including failed preparation, unsupported chemistry, timeout and refusal. Score localization at ≤6 Å centroid error and report full ligand coverage with ≥2 Å margin per face separately. For each arm report rank-one and best-of-equal-K heavy-atom recovery at ≤2 Å in the aligned receptor frame with symmetry handled and no ligand fit. Require chemical identity, stereochemistry, geometry and protein clash checks. Retain invalid poses in the denominator. Report raw and valid recovery, coverage, resource use and paired target-group uncertainty.
* Keep native confidence, docking score and any independent reranking separate. No affinity inference. Require a held-out gain over the simpler working method, acceptable validity and failure rates, feasible local cost, distribution rights and independent review before promotion. Otherwise retain the simpler workflow. Defer any downstream dynamics comparisons until comparable pose inputs exist.

## 0.202.0 · Scientific context and viewer usability

Base `6ac2b18c0289dbd823044c4fd09a1b7f22a3c039`. One development build. Use existing local tools, invented UI records and bundled display fixtures only. No new scientific workloads, private files, scientific thresholds, project migrations or model changes. Preserve older preferences, holds and export checks. Installation and push authorized for this build. Stop replacement on failed verification. Retain a checked 0.201.0 copy and keep the running window.

1. **Identity first.** From project B open SAR with A first in file order. Select the single eligible B reference or require an explicit choice. Support intentional cross-state comparison. Clearly distinguish project and Workspace on ADME entry, offer explicit transfer, and show the current input beside each action. Keep pose or example identity through Dynamics preparation.
2. **Consistent controls.** Use adaptive navigation, separate actions from sibling views, group recovery and examples, identify settings consistently and give presets, custom colors and resets distinct meanings. Preserve existing keyboard routes and camera state.
3. **Molecular workspace.** Prioritize picking and inspection. Target half the compact central column height with the plot unpinned at 980 × 660 and 115%. Avoid stranded controls. Expose region and site selection without guessing biological identity. Preserve element colors, picking, view and measurement semantics.
4. **Scientific help.** Replace repetitive instructions with precise labels, contextual Guide links and accessible explanations. Keep thresholds, evidence scope, missing diagnostics, units and blockers at the decision. Exercise empty, invalid and changed-input states.
5. **Accessibility and verification.** Check keyboard navigation, modal conflicts with presentation, focus, labels, compact and wide layout, both themes, export guards and compatibility. Exercise software fixtures and Mac window checks, inventory the signed build, run the root suite and keep unresolved human or assistive technology checks explicit. User testing and independent release approval remain separate.

**Critique before implementation.** Accepted the three native advisory findings. QA identified the lost overview reference and an unbound analysis response. Carry explicit observation identity and reject stale responses. Visualization found the chart cap precedes control wrapping. Offer selectable scores even when the inspector is hidden and measure the remaining viewport. UX found that hiding unavailable commands could conceal setup prerequisites. Keep blockers at the action and make task help keyboard reachable. Test direct and back navigation, changing widths, prior Guide filters, and overlapping modals. Main alone integrates.

### Integration and verification

* **Identity** · Choose the only observation on the selected state or require an explicit reference. Show cross-state context. Bind the project, revision, selection, assay settings and ionization inputs to the response. The second QA pass found a path restoring an old anchor after a state change. Removed that restoration and made the worker derive the export context from the rendered analysis. The frozen software roster gains two required identity tests. No previous test was removed or downgraded.
* **Layout** · Move optional published SAR regression inline. Keep docking setup, site search, recovery, examples, and Dynamics inputs separate. On short windows open the score plot from the picker to preserve the 3D area. At 980 × 660 and 115% the instrumented trial measured 299.2 of 573.9 logical points with Analysis enabled and 335.2 without. This is one layout and display example. No time or accuracy improvement can be inferred.
* **Interaction** · Accepted the second UX and graphics findings. Preserve the original Help focus target on repeated F1. Keep Pick legible against matching swatches. Changing tools clears picks while reselecting the same tool preserves them. Protect the plot height at compact boundaries. The prior search phrase Binding Analysis remains an alias.
* **Verification** · Preliminary Apple Silicon checks exercised 325 release-mode tests with seven optional skips. The initial alias and pin interactions failed and were repaired. The isolated WebKit harness used the local page and a mocked renderer at 620, 840 and 1280 px. Signed bundle validation, the clean software repeat and backup comparison belong to the exact revision's delivery record. No human study, VoiceOver certification, model run, docking or simulation. An independent controller is required before release.

## 0.201.0 · Navigation and viewer colors

Base `c248e879fe1edc58a34b79628cd508b81a15a040`. This is a development UI change. Keep saved projects and scientific code, thresholds, endpoint definitions and approval gates intact. Keep the existing Mac runtime. Test with software fixtures only.

* **U1 · Navigation.** Dynamics uses three grouped views, Projects can have ten and Validation uses individual labels. Give peer views the same selected, hover, focus, unavailable and compact behavior. Use measured widths. Keep file and execution commands outside the selection. Do not change selection, trigger actions or reset a camera on resize.
* **U2 · Help.** UX found a stale SAR direction and repeated archive instructions. QA found a workspace replacement consequence only on hover. Accept both findings. Keep source, quantities, caveats, refusals and consequences beside decisions. Put longer explanations in keyboard-accessible disclosures and Guide. Keep palette help outside its search focus loop. Test keyboard activation, saved work and empty states, with compact and wide layouts in both appearances.
* **U3 · Viewer.** Accept user-defined RGB colors with a picker, hex entry and defaults. Preserve element identity, meaningful analysis colors, transparency, depth, coordinates and selection. Read older preferences. Reject malformed colors and test isolated layers, resets and round trips. Check the separate Structure Library. Accept the visualization critique. Mark ordinary carbons explicitly, preserve the camera buffer prefix and keep scores, guides and overlay colors independent.
* **U4 · Delivery.** Recheck the native UI and software suite, build from the committed revision and verify local inventory and signatures. Keep the session and a verified 0.200.0 rollback bundle. No private data, new model or scientific run. Record incomplete checks explicitly.

### Build 86 verification

Follow one saved state through Projects, then use Docking → Layers, change a color and return to Contacts. A single color replaces the repeating backbone shades in both Ribbons and Tubes. Molecules has a separate 3D colors control. In Structure Library, Custom changes the selected representation. Keep the selection and camera independent of paint. Use Guide → Layer colors for interpretation.

* Development checks on Apple Silicon used `cargo test --offline --locked --release --target aarch64-apple-darwin --manifest-path native/Cargo.toml` (319 passed and 7 ignored), `python tests/verify_phase1.py` (244 passed and 17 optional skips), and the three `node tests/check_library_*.cjs` scripts run individually. The native controls cover keyboard selection at two widths, disabled views, malformed RGB input, Escape, black, legacy settings and separation of element, annotation and overlay colors.
* The first run caught an outdated development version. The evidence inventory also detected UI source changes. Refresh only affected code hashes and add coverage for the new display files. Preserve all scientific evidence and eligibility flags. Two HTTP tests required local loopback access. Repeat on the clean revision for the delivery record.
* The Mac Metal window check used `--check-design --custom-colors` and `--day --small-window` in isolated directories. The first inspector wrapped Hex. Reserve space for the button before sizing the menu. The revised compact layout passed visual inspection. The temporary WebKit control check used local HTML, mocked services and a renderer stub at widths 620, 840 and 1280. Discard the asynchronous initialization return value before checking the controls. WebKit service mocks do not test 3Dmol rendering.
* First package check at `b250c85` refused the missing build 86 guide. Include the [build 86 guide](evidence-0201.md) in the package manifest and evidence inventory. The two software runs in the working directory passed but had untracked inputs. Use an isolated copy of the exact Git revision for clean repeatability checks. Retain the working directory and original logs.
* Keep logs in the local build folder. Recheck signatures, revision, inventory and backup before installation. No science runs, new training or private files. VoiceOver completion, independent review, scientific promotion and public distribution remain open.

Design references include [Kole Jain on affordances and feedback](https://www.youtube.com/watch?v=EcbgbKtOELY), [Apple on familiarity](https://developer.apple.com/videos/play/wwdc2026/250/), [naming](https://developer.apple.com/videos/play/wwdc2026/290/), [tab views](https://developer.apple.com/design/human-interface-guidelines/tab-views) and [contextual help](https://developer.apple.com/design/human-interface-guidelines/offering-help). Use [hover and focus guidance](https://www.w3.org/WAI/WCAG22/Understanding/content-on-hover-or-focus/) as an interaction check. No general accessibility conformance claim.

## Decisions and evidence

| Observation | Development consequence |
| --- | --- |
| A saved five-state project looked like static text. The creation button was more discoverable than the saved example. | Make existing work the first choice. Opening and creating are separate actions. Test without hover or a guided tour. |
| The [source audit](roadmap-0160-spec.md) found inconsistent eligibility, recovery and export risks. Some were hypothetical failure paths. | Preserve the new checks. Compare the complete decision across the screen, export and restored archive before retiring code. |
| In the [unbound replay](evidence-0152.md), six of twelve pairs had eligible references. Four were comparable. Two lacked a usable center and two missed geometrically. Both methods recovered zero of four. | Prioritize site evidence, retain refusals and test on new families. Do not infer a population hit rate. |
| In [JQ1 redocking](evidence-0113.md), charged start 1705 recovered the pose within 2 Å in all three searches but never at rank one. Start 1709 recovered it first in all three. | Track sampling and ranking separately. These dependent searches on one known complex cannot establish general performance. |
| During a walkthrough the researcher reported one of five late NPT readings per run. This is an example of an incomplete record, with no independent check of that batch here. | Preserve descriptive access and withhold unsupported contrasts. Verify recording and restart before interpreting temperature effects. |
| In the [BBB comparison](evidence-0110.md), averaging two probes reduced false positives from five to three but corrected none of the original five. True positives fell from 72 to 53. [Learned representations](evidence-0103.md) also missed the development criteria. | Count corrections, losses and deferrals separately. Seek independent protocol-compatible negatives before increasing model complexity. Neither comparison measured the installed primary model. |
| Aggregate SAR coverage can hide an entire unpredicted series. | Keep per-series denominators and measured observations visible even when predictive comparisons are withheld. |

## 0.200.0 implementation record

**Checkpoint 1 base** · `22427d422b96855233b1212bba6226f3145cf4e0`. This section is the versioned specification. New build scopes belong in this file. Link to study protocols, evidence and code where details must stay frozen.

**First checkpoint** · Preserve every existing route, shortcut and menu name. Separate discovery from sidebar layout. In My Projects, list saved records above creation and backups, with a visible open action, archived status, status for inaccessible entries and explicit handling of empty and filtered lists. Keep drafts and confirmation guards. Test with in-memory fixtures, including more than four projects and a narrow window. Preserve direct entry to Properties and Binding Analysis. No computation, inference, schema migration, new tools, UI automation on private data or application replacement. Rollback is a source revert of this checkpoint. No stored project rewrites.

**Acceptance** · Removing a shortcut from a trial sidebar cannot remove a palette command. Commands, tabs and history must not share ambiguous identifiers. Opening an existing synthetic record must request its exact ID without a create, duplicate, import or backup job. First launch, archive filtering, selection, recovery, palette search, previous labels and local exports must stay reachable. Test the software gate, native UI actions and planning links. Record skipped checks and remaining work before moving on.

**Review decisions before implementation** · The interface review identified a filter that could persist after its search box vanished and refresh replies that could discard drafts. Keep filters reachable, bind Open to an ID and preserve the active draft on refresh. Science requested separate counts for unassessable cases and misses. Keep authorized lab installation separate from independent release PASS. Scientific promotion also needs researcher approval, primary evidence, controls and uncertainty analysis. INCOMPLETE or BLOCK keeps the affected gate closed.

### Checkpoint 1

**Implemented in source.** [Command discovery](../native/src/navigation.rs) no longer depends on the sidebar. [History](../native/src/navigation_routes.rs) stores views separately from action identifiers. [My Projects](../native/src/projects/catalog.rs) displays existing records first and opens the chosen ID. Project details appear below the title. Refresh requests the index alone and retains the open draft. A conflicting revision offers explicit reload. No schema change.

**Limits.** The remaining P01, P02 and P07 work includes the full consumer inventory, menu unification, startup recovery order, provenance labels and any available edit times. Other than repositioning project actions, no destination or tool has been removed. The checks exercise in-memory UI controls, without a packaged app or private study. No change in scientific validity, model performance or release status is claimed.

**Software verification.** Darwin arm64, Python 3.14.10 and Rust 1.100.1. Run from the repository root. Source tests are linked here so future sessions can repeat them.

| Check | Result |
| --- | --- |
| `python tests/verify_phase1.py` including the [planning checks](../tests/test_roadmap.py) | 239 passed, 17 optional skipped. Synthetic archives and reports reproduced. |
| `python -B -S tests/check_coordination.py` | 12 passed. |
| `MACOSX_DEPLOYMENT_TARGET=14.0 cargo test --offline --locked --manifest-path native/Cargo.toml --target-dir build/macos-target --target aarch64-apple-darwin --jobs 3 --bin oxiranyl` | 304 passed, seven ignored. Includes keyboard, duplicate names, archived and unreadable entries, a filtered list shrinking below five projects, draft retention and four window widths. |
| Same target using `cargo clippy` with `--no-deps -- -D clippy::suspicious_assignment_formatting` | Passed the specified lint. 34 warnings and a future compatibility warning for `block` remain. |
| `node --test tests/stoichiometry.test.mjs` and the [three browser checks](../.github/workflows/validation.yml) | Six worksheet tests passed. Library export, search and delayed-response checks passed. |

The first root check encountered sandbox restrictions on local sockets and two inventory errors. Retrying with local loopback confirmed both inventory errors. Registered the three required planning tests and pinned the changed source files in a [development inventory](../benchmarks/readiness-development.json). The [installed baseline inventory](../benchmarks/readiness-0160.json), scientific claims and optional test classifications are unchanged. No training, molecular calculations, live app replacement or independent approval was part of this checkpoint.

### Combined build 85

Start at `141cd33a26fe0d1371340daef3bf97d420469e18`. Scope P01–P30 and the removal table. Keep the installed application and saved data untouched while staging. Protect the existing lab session and exchange the app only after local verification against a checked 0.160.0 copy. Roll back by exchanging the prior bundle. Preserve older records for read access.

Before implementation three advisers flagged coupling between the optional BBB candidate and endpoint data, route changes mutating viewer state, and late work surviving a source change. Accept all three. Verify with forbidden-call mocks, narrow and wide views, reused identifiers and late replies. Keep legacy readers and explicit backups. Use software timings and synthetic fixtures only. No live scientific workload or change to the model policy. Gate any removal on a functioning replacement.

### Build 85 verification

Start from the [workflow and migration table](evidence-0200.md#navigation-and-compatibility). The second advisory pass identified a legacy withheld panel exposing neighbor data, commands obscuring active solvent work and an export confirmation outliving a change in the project or pose. The corrected paths reject the incompatible panel, keep run controls reachable and recheck the source. The preview includes scope. A compact Mac capture exposed a crowded four-pose axis. A [rendered regression](../native/src/chart.rs) reproduced it at 540 points. It now checks actual text extents at five widths and three scales. The former direct JSON and CSV buttons and duplicate contact actions were removed. The interface smoke check now exercises the shared Contacts and Results commands. Keep page-specific raw files, edit records, archived evidence, the offline Structure Library and cited aggregates.

| Scope | Evidence and limits |
| --- | --- |
| P01–P02 | The [registry](../native/src/navigation.rs) owns task discovery and toolbars. [Visit](../native/src/navigation_routes.rs) separates page history from file and compute actions. AppKit builds the Go menu from the same definitions and rejects unregistered navigation tags. File and window commands retain their native adapters. Check the remaining preference migrations before retiring them. |
| P03–P05 | File digest, record, generation, project revision, archived pose and batch checks cover the main transfers. [Shared fixtures](../tests/usage_0200.json) separate inspection, restart and descriptive comparison. Earlier generations are discarded on the document path. The app does not yet archive all superseded work or give every historical format the same three decisions. Audit the remaining job families before reusing those results. |
| P06 | Timings below cover controlled inputs and CPU work. Cold filesystem state, end-to-end display latency, disk restore and private-project scale remain unmeasured. |
| P07–P11 | Recovery and saved projects precede creation. [Guide examples](../native/src/guide.rs) require explicit copying or opening. A labeled standalone sample remains in Molecules. The app now previews study, properties, worksheet and BBB exports. Raw files and some local comparison writers still have dedicated actions. Check these separately before removing them. An accessibility query counted direct window elements only. Verify individual controls with VoiceOver. |
| P12–P16 | [Mac transition check](../native/src/navigation.rs) preserves pose, camera, clipping, overlay and scope across Contacts and Results. Compare offers a separate fragment analysis with explicit study selection. Verify pinned residues, clipping and picking together in a rendered comparison before merging the viewers. The edit path labels isolated ligand relaxation. End-to-end derivative mapping after edits requires separate chemistry checks. |
| P17–P21 | [Restart checks](../tests/test_solvent_controls.py) and report rules preserve missing diagnostic evidence. [Document controls](../native/src/document.rs) distinguish original and generated coordinates. Verify the full set of derivative types through project handoff before claiming coverage of all edits. No dynamics or conformer generation was run here. |
| P22–P25 | Local SAR and cited reference aggregates remain distinct. Read-only references retain their reported scope. Coverage includes missed series. [Worksheet controls](../native/src/worksheet/tests.rs) check the same product against both denominators. |
| P26–P30 | [Mocked calls](../tests/test_workspace_0200.py) exercise component selection. [Reader cases](../tests/components_0200.json) cover optional evidence, legacy files and withheld output. The default remains 0.24. No accuracy change, evaluation on people or compounds, or independent model qualification follows from these controls. |

**Software checks.** On Apple M5, arm64, using the commands from checkpoint 1, the root suite passed 244 with 17 optional skips and the native tests passed 313 with seven ignored. The specified Clippy lint passed, with 32 other warnings and a future compatibility warning for block. The native Mac development process also passed the two-record, same-name file change, failed load, history and pose transition check under `--check-projects`. The six worksheet tests, three offline Library checks, coordination checks and `python -I -B -S tests/check_performance_0160.py` passed. The first restart fixtures lacked metrics, an inventory still expected build 84 and an invented report omitted a source identifier. Corrected the positive controls and kept separate refusal cases. Preserve exact revision inventories and repeat evidence with the build. Independent release and scientific gates still apply.

**Timing evidence.** Compared build 84 at `22427d4` with the pre-final build 85 tree `fb63eef3fe82ecc61bfd43c6329f7b1ce1a36bca` before the toolbar cleanup. Two instrumented release runs per side, each with 30 updates per operation. Nearest-rank 95th percentile in microseconds for the full CPU update. No failed run. These are local observations with uncontrolled caching and scheduling.

| Operation | 84 run 1 / 2 | 85 run 1 / 2 |
| --- | --- | --- |
| Invented project catalog | 267 / 120 | 139 / 145 |
| Switch stored poses | 611 / 660 | 564 / 570 |
| Request viewport resize | 241 / 324 | 167 / 270 |
| Recovery round trip in memory | 237 / 606 | 647 / 660 |
| Encode whole archive | 494 / 1220 | 1141 / 1103 |

The five phases took 1.91 and 1.49 seconds on build 84 and 1.68 and 1.48 seconds on the development tree. Recovery warrants investigation. No overall speed claim. The 100% baseline captured 8 project, 19 standard and 19 compact screens in 1.58, 3.45 and 2.64 seconds, with a cumulative child-process peak of 291,586,048 bytes. Keep the separate signed-bundle runs and their capture times, exit codes and peak memory in the local build receipt.

## Definition of success

A researcher opens an existing study, follows the selected molecule and pose through several analyses, understands the limits of each result and exports a record that another person can interpret without the application. They can also open a single molecule without registering a project. The redesign fails if a faster path silently changes the question, chemical form, experimental unit, coordinate frame or denominator.

Ship one integrated lab update after the work below is checked in small independently reversible changes. Keep approval for scientific workloads distinct from permission to change presentation. All test material must be within the approved scope. Confidential projects remain outside the development workspace.

## 1 · Fix the boundaries first

The source references in this document are relative to the repository root.

- [ ] P01 · **Inventory commands and consumers.** Trace sidebar items, keyboard shortcuts, menus, project links, history, saved preferences, guide links, exports, test modes and packaged browser dependencies. Record the old label, destination, preconditions, effects, new owner, fallback and test ID for each. Search traces for consumers before deleting code. A static audit cannot determine how frequently scientists use a capability.
- [x] P02 · **Name routes and actions.** In `native/src/navigation.rs`, `native/src/navigation_routes.rs` and `native/src/main.rs`, replace ambiguous numeric destinations at the boundary with named Rust types. Projects command 14 and tab 9 are distinct from Binding Analysis command 9. Preserve old identifiers wherever persisted. Map one route to a sidebar parent and section. Supply a name, keywords, enabled state and explanation for each action. Generate sidebar, palette and menus from this registry. History stores visits. Back must never repeat a file write, computation, project creation or download.
- [ ] P03 · **Separate navigation from evidence.** Keep the current selection in the UI. Keep the saved source of a calculation immutable. Start with the existing project, archive and trajectory identifiers. A result carries its type, input digest, record, state, relevant receptor and assembly, preparation, run and pose, method version and units. Include project revision when applicable. A view-only example or unregistered document has its own source type. Missing identifiers narrow what a result permits.
- [ ] P04 · **Prevent cross-assignment.** Each background work request snapshots its source and request generation. Match the reply to both before displaying it. Preserve completed work with its source. If the user switches A → B → A, the old response must not overwrite a newer A. Verify exports from the result's recorded source instead of the active screen. Changing the angle of the camera has no chemistry effect. Changing a chemical state or atom mapping invalidates derived preparation and any prior confirmation.
- [ ] P05 · **Separate three questions.** Can the record be viewed? Can it be reused as input? Is the proposed comparison supported? Store reasons and missing fields. A historical docking result may pass only the first. Make scientific rules explicit in the worker. Preserve independent file and provenance checks in Rust. Have both read the same accepted and rejected fixtures.
- [ ] P06 · **Freeze the baseline.** Record cold launch, resizing, project opening, pose switching, recovery and report generation with approved local fixtures and a fixed hardware profile. Record exact build, wall time, high-percentile frame time, peak memory and failure counts. Keep the original outputs. No overall performance claim follows from the earlier isolated allocation tests.

**Exit test.** Launch with an empty catalog. Open record 2, view properties and return using Back. Open another file also containing record 2. Deliver the first reply late and attempt export. The new result must carry its own source or remain unavailable. Repeat with two poses and a failed load.

## 2 · Replace the shell without losing the tools

| Destination | What moves here | What leaves the sidebar |
| --- | --- | --- |
| Projects | Existing project list, research overview, saved studies, snapshots and recovery | Standalone Saved Studies |
| Molecules | 2D/3D, identity, forms, properties and ligand edits | Properties |
| Structures | Library entry, chain and assembly review, experimental maps and elastic modes | A separate route for each structural tool |
| Docking | Setup, pose results, binding analysis, contact and fragment comparisons, strain | Binding Analysis |
| Dynamics | Preparation, runs, local studies, imported trajectories and analysis | Six unrelated peer tabs |
| SAR | Active series, observations, matched comparisons, prediction evaluation | Duplicate static SAR workflow |
| ADME | BBB, ionization, permeability, transport and exposure, limited to supported endpoints | Standalone BBB destination |
| Stoichiometry | Planning, reconciliation and exports | Duplicate unqualified yield terminology |
| Validation | Benchmarks, historical model comparisons, limits and reproducibility checks | Historical experiments in routine results |
| Settings | Compute resources, runtime status, offline settings and appearance | Separate Compute destination |
| Guide | Context links, examples and methods | Dedicated demonstration buttons in research views |

- [x] P07 · **Projects first.** Offer crash recovery before ordinary launch. Otherwise show existing projects first, then creation and import, with backups accessible even when the catalog is empty. Give each row a visible Open action, name, counts and last modification if known. Put revision details on a second line. Label archived and synthetic records in text. Keep the search, archived filter and a clear-filters action visible when filtering is active. Distinguish an empty catalog, no matches and an unreadable index.
- [ ] P08 · **Make examples explicit.** Move New SAR practice, the saved 350 K water replay, the synthetic helix and fixed molecular examples to Guide → Examples. Opening an example initially reads it in an isolated view. Copying it into a project requires an explicit action and carries the synthetic or public-source label. The dedicated startup example must not silently fill an empty research project.
- [ ] P09 · **Use the existing visual language.** Keep system typography, charcoal surfaces and restrained separators. Use a clear keyboard focus ring, visible row affordances, text in addition to color for scientific status, and disclosure buttons for lengthy methods. Retain units, uncertainty, method, exclusions and destructive consequences at the decision. Keep the existing compact section picker in `native/src/appearance/section.rs` and test the actual rendered widths including padding and zoom.
- [ ] P10 · **Make export local to the result.** Replace Export Results in the sidebar with Export in the current tool and a keyboard command. Label the target, format and scope. If multiple results are visible, choose explicitly. Preview the record, pose, selected comparison and exclusions before saving. Add no implicit calculation or file opening. Keep original files separate.
- [x] P11 · **Keep compatibility.** Find by previous terms including Properties, Binding Analysis, BBB, Solvent MD and Compute. Disable actions with a reason if a prerequisite is missing. Structure Library currently has a separate local surface. Preserve its file paths, offline controls and return behavior before considering a native rewrite.

**Exit test.** Starting from an empty app, create, import and find recovery copies. Starting with the existing five-state synthetic project, reach Parent and Anion without creating another project. Exercise sidebar, keyboard and Back at compact and wide widths, in light and dark mode and at 100% and 130% zoom. Confirm long names, subscripts, units, statuses, selected item and actions remain visible. Test keyboard-only use and actual Mac accessibility exposure, not screenshots alone.

## 3 · Consolidate study workflows

### Docking and visualization

- [ ] P12 · Reuse the viewer shared by Docking and Binding Analysis. Make Setup, Results, Contacts and Compare views of the same study. Keep the active archive, pose, camera, styles, clipping, residues, pins and overlays through view changes. If a view requires temporarily hiding a layer, restore the user's settings on exit.
- [ ] P13 · Put fragment comparisons beside pose comparisons. Preserve receptor-frame distances separately from fragment-aligned differences. Keep picking and rendering on the same clipping rules.
- [x] P14 · Rename Thermal cloud to **Docking pose cloud**. Show contributing pose count, study, selection scope and a fixed within-study score scale. State that color encodes local mean Vina score and opacity depends on overlap and display settings. Keep experimental maps separate in controls and figure legends. No conversion to probability, temperature or binding energy.
- [x] P15 · Expose known components, annotated regions and explicit residues before geometry-only proposals. Preserve chain, assembly, copy, box and source information. Do not silently remove waters or promote a shifted point. Keep the CP-17 hold and its explanation reachable in Validation.
- [ ] P16 · Keep Ligand-only relaxation explicit, with a fixed receptor and an iteration axis. A change creates a new ligand state. Recompute chemistry-dependent outputs before reuse. Preserve the untouched parent, state mapping and rollback. Editing a legacy view still requires the verified portable source.

**Exit test.** Change from all poses to leaders, overlay a second ligand, clip, select a residue and switch to Contacts and back. Selection, camera, visibility and scope survive. A hidden atom cannot receive a click. An old archive may display its original poses but cannot borrow an unrelated ligand from Workspace.

### Dynamics

Replace the six peer tabs with **Prepare**, **Runs** and **Analyze**. Inside a new explicit-solvent run, expose preparation, minimization, equilibration, production and review. Do not require a user importing a trajectory to pass through simulated steps. Retain these distinct data types.

| Existing tool | Destination | Keep explicit |
| --- | --- | --- |
| Fragments | Docking → Compare or trajectory analysis for measured frame changes | Pose ensemble versus time series, alignment basis and reference |
| Flexibility | Structures → Elastic modes | Mode number, arbitrary amplitude and no time axis |
| Trajectory | Dynamics → Analyze → Import | Atom order, frame, units and whether timing or periodic information is known |
| Simulate | Dynamics → Prepare → Advanced AMBER input | Current nonperiodic vacuum restrictions and parameter checks. Move the water preset only to Examples |
| Refine | Docking → Edit for geometry, Dynamics → Prepare for parameterized refinement | Geometry edits, minimization steps and physical time remain separate |
| Solvent MD | Dynamics → Prepare, Runs and Analyze | Protocol, system, seed schedule, restart, diagnostic coverage and result source |

- [x] P17 · Keep existing exact archive and pose matching in `native/src/dynamics/solvent/links.rs` and preparation invalidation in `native/src/dynamics/solvent/handoff.rs`. A shared viewer is not authority to transfer coordinates. A failed transfer must not leave an older batch presented as the new result.
- [x] P18 · Give run health priority over plots. Show observed, missing and flagged seeds. Before long production, verify required diagnostics have actually been recorded and kept through restart. Passing the completeness check cannot establish equilibration. Preserve one-of-five older records as incomplete. Do not infer the remaining values from production.
- [x] P19 · Move Coulomb and Lennard-Jones components to advanced pair diagnostics. Carry atom or residue selection, units, method, exclusions and reference frame. Keep these terms separate from whole-system potential and binding free energy.

**Exit test.** Reopen a legacy trajectory, imported coordinates and an incomplete synthetic batch. Ensure each has only the analyses its metadata supports. Change a histidine assignment and reject stale preparation. Restart around a diagnostic boundary and verify that duplicated samples do not satisfy the count.

## 4 · Consolidate molecular and experimental evidence

### Molecules and properties

- [x] P20 · Use one molecule document for the 2D drawing, 3D coordinates, property table and editing tools. Keep the source record separate from a generated conformer and a docked copy. Label the displayed coordinate source. If embedding fails, retain the drawing and mark 3D-dependent actions unavailable.
- [ ] P21 · Preserve direct file opening, record navigation and property export without requiring a project. Project handoff supplies the selected record and requested section. A change in formal charge, stereochemistry or atom identity creates a derivative with a visible parent. It cannot inherit the parent's measured material assignment, pose or prediction by default.

### SAR and worksheets

- [x] P22 · Use one SAR view for local series and reference material. Start with `native/src/projects/research.rs`, `chemflow/project_assays.py` and `chemflow/research.py`. Adapt published aggregate tables only where fields map faithfully. Keep remaining tables as read-only references with citations. Never invent individual replicates, assay conditions or uncertainty to satisfy the schema.
- [x] P23 · Show material, compound or form scope, assay target, protocol, units, relation, replicate identity and uncertainty. Keep observations distinct from predictions. Withhold exact potency differences for incompatible protocols and censored values. A displayed bound is not a measurement at the bound.
- [x] P24 · Show each series' denominator, deferrals and errors alongside pooled results. Retain the development rule of at least 80% coverage in each of at least three scheduled series, plus other existing gates. Label results from fewer series as descriptive. Do not use development thresholds to hide legitimate measured comparisons.
- [x] P25 · Keep Plan and Reconcile distinct in Stoichiometry. The browser already reports percentage of planned theoretical mass. Keep the distinction in export and preserve identity warnings. Test a 1 mmol plan with 0.5 mmol limiting material, 1:1 stoichiometry and 0.5 mmol pure product. The two outputs must say 50% of plan and 100% yield on measured limiting material.

### BBB and ADME

- [x] P26 · Separate the front page into Primary prediction, Molecular properties, Transport and exposure, and Reliability. Keep the 0.24 predictor, policy, overlap checks, reason and unsupported status unchanged. Report a raw score as such. Preserve the distinction between an uncertain call, a withheld calculation and a model never requested.
- [x] P27 · Separate execution in `chemflow/local_bbb.py`. Route the primary predictor, measured neighbors, endpoint panels and candidate research calculations independently. Do not discard measured neighbors or transport endpoints that currently arrive through a candidate panel. Compute only explicitly requested optional work. Separate results by model version, endpoint, source and chemical form.
- [x] P28 · Before switching the default, version the worker response and update `native/src/bbb_panel.rs`, `native/src/bbb_reporting.rs`, `chemflow/projects.py` and research report readers together. Keep a strict legacy reader for `oxiranyl-bbb/4`. Do not make arbitrary missing evidence valid in old files. Historical reports remain readable without inference. New optional sections use explicit statuses.
- [x] P29 · Restrict historical model-performance panels, ZINC experiments and alternative decision thresholds to Validation. Keep passive permeability, transporter assays, total distribution and unbound exposure distinct. Retain GI PAMPA's actual membrane identity. Never average alternate-form scores into a pH prediction. The ADME name must show actual coverage rather than imply an all-endpoint suite.
- [x] P30 · Require predeclared comparisons before any new model can displace the primary. Report paired corrections, new errors and deferrals at comparable coverage, with source and chemistry grouping. The previously inspected 132-parent cohort is a development set. No reserved cohort access or new model work is part of this redesign.

**Exit test.** Use synthetic responses to exercise all reader and export paths without evaluating a model. Count mocked worker calls. A routine BBB request must make zero candidate calls. A record with a withheld prediction and numeric zero must be rejected. A missing component must never become a negative. Reopen a historical report without rerunning it. Compare Parent and Anion without overwriting either state. In SAR, a 16/2/2 roster with predictions only for the largest series must fail the coverage test.

## 5 · Remove implementation debt only after replacement

| Candidate | Action | Proof required before removal |
| --- | --- | --- |
| Old route switches and numeric command maps | Retire duplicated dispatch | Sidebar, command search, keyboard, history, recovery and export run the same cases |
| Static SAR viewer | Remove the second analysis implementation | Each source table retains citation, qualifier, units and scope in either unified SAR or reference view |
| Superseded browser actions | Retire individual paths only | Check Mac Library, browser, CLI and packaging dependencies, offline operation and saved formats. No deletion of the shared web directory |
| Old guide lists, help paragraphs and duplicate test setup | Consolidate by stable topic and fixture | All guide links resolve, critical warnings remain visible, every distinct assertion still runs |
| Older BBB research runtime components | Stop loading by default before considering unbundling | Archived outputs and advertised endpoint tools remain usable. Packaging and model rights checks pass |
| Old file writers | Stop emitting superseded schemas after a documented transition | New readers pass round trips and old files remain inspection-safe. Preserve original bytes and recovery paths |

Retain separate checks where independent readers guard trust boundaries. Keep failures, uncertainty, source metadata, old studies and verification evidence. Preserve export of original records even when new comparisons are withheld. Do not turn an application backup into an implied backup of scientific data.

## Integration order

1. **Baseline and migration fixtures.** Main freezes source and records approval boundaries. QA critiques lost state, damaged files and rollback. Science challenges endpoints and invalid transitions. Graphics checks the same workflows for interpretation, accessibility and hidden controls.
2. **Routes and selection.** Implement and test named actions, compatibility links, selection and export before removing any old entry. Add internal switches for reversibility only, with deletion conditions.
3. **First complete workflow.** Existing project → chemical state → properties → BBB forms → SAR → export → reopen. This exposes the project discovery, duplicate-state and optional-calculation problems early. Test with invented responses and approved existing examples only.
4. **Second complete workflow.** Saved study → compare poses → inspect contacts → verify MD source → view local batch → export. Test negative paths as thoroughly as successful ones. Keep numerical methods fixed during UI comparisons.
5. **Prune, measure and package.** Remove superseded adapters one at a time, preserving compatibility readers. Compare study identity, scientific values, warnings and units across old and new outputs. Where a correction intentionally changes the result, retain the original and explain the difference. Measure performance before claiming a speedup.
6. **Delivery.** Use targeted checks during integration, then the repository software gate from the root, clean repeats, native Mac tests, browser controls, packaging inventory and isolated installed-app checks at the frozen revision. Check light and dark mode, keyboard, compact widths and recovery. Record failures, skipped tests, advisory findings and independent gate status. Back up the installed app and verify rollback separately from compatible project snapshots. Preserve the open session. Install only after authorization and successful checks. Keep scientific promotion separate.

Block the affected change for a changed source attribution, stale export, missing critical warning, lost feature without an alternative, broken legacy reader, unrecoverable project edit or unapproved computation. Keep a new pathway behind its development switch if its replacement is incomplete. Never restore or rewrite a user's study automatically to recover a UI regression.

## Beyond consolidation

Use the stable interfaces for independent scientific comparisons. Prioritize a known-site or annotated-residue workflow with explicit transfer uncertainty, then a fixed-budget comparison of multistart sampling and reranking. Count site, preparation, sampling and ranking failures separately. For dynamics, evaluate data completeness and agreement across independent replicates for named observables. For SAR, use predictions recorded before assay results. For BBB, require protocol-compatible evidence and sufficient independent negatives. Premature scientific changes would confound the redesign comparison.

### Evidence behind the plan

- [0.160 audit decisions](roadmap-0160-spec.md) and [result interpretation](evidence-0160.md)
- [Project and structure review](evidence-0153.md), [site localization](evidence-0152.md) and [JQ1 diagnostics](evidence-0113.md)
- [BBB paired outcomes](evidence-0110.md) and [predeclared development criteria](bbb-0110-plan.md)
- [Scientific controls and isolation](validation.md)


## Updating this plan

1. At the beginning of each substantial change, update **Resume here** with one active objective, its checklist IDs, the base revision, limits and next action. Replace stale priorities here. Keep a short dated reason for reversals. Keep live routing IDs, private information and permission receipts out of Git.
2. Record objections and decisions here before product edits. Make new work answer a distinct question, enable a reproducible operation, prevent a consequential error or measurably improve a workflow. Identify the equivalent capability and rollback before deletion.
3. Use stable P identifiers. Check a box only after its full scope passes. For partial work, leave it open and record the portion verified, evidence, limitations and next action in this section. Never infer progress from a version number or a green software test alone.
4. At a checkpoint, update the same change with the scope and test evidence. Use a product revision or a stable link to the test, then freeze the published revision separately. Record delivery and independent decisions against the exact revision. Keep the release and scientific gates separate. Use Git history for superseded text.
5. Keep the project guide for usage, the handoff for recorded outcomes, the live board for assignments and the [evidence contract](workflow.md) for verification. Link back here wherever future work is mentioned. Do not create parallel active backlogs or rely on an ignored local file. Before closing, make sure a new session can identify the next change and its stopping condition from this page.
