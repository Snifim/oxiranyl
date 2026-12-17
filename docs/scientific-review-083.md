# Oxiranyl 0.8.3 review and proposed next release

16 December 2026 · Apple Silicon build 24 · [source reviewed](https://github.com/Snifim/oxiranyl/tree/c3572b2f63c66955a303c0305ef58799d9521e5e)

**Build the next release around three decisions.** Can I trust this pose enough to inspect it further? Is there evidence for a BBB classification for this particular molecule? Which worksheet values came from the reaction file, and which are assumptions?

| Priority | Concrete change | What would count as success |
| --- | --- | --- |
| 1 | Add a pose quality report and a preparation comparison to every custom study. | A repeated but implausible pose is visibly flagged. Missing evidence cannot earn a pass. |
| 1 | Reword BBB output and separate the live model from its historical benchmarks. | The user can distinguish a model score, a withheld result and a measured endpoint. |
| 1 | Preserve unknowns and roles in the worksheet. | [One example](../examples/worksheet/README.md) imports consistently from two formats and survives review, save and export without invented values. |
| 2 | Benchmark frozen protocols and candidate BBB models independently. | Report paired results, uncertainty, failures, abstentions and coverage on previously unseen cases. |
| 3 | Add multi-ligand queues, alternate receptor states and imported scores. | Every comparison can be reconstructed. Extra attempts cannot win solely by having more chances. |

This is a code, documentation and archived-results review. Vendor documentation establishes feature availability. Only a matched study could establish relative performance. The [worksheet tests](worksheet-083.md) are the new experimental software checks in this review.

## Docking

### What is already working

The older [GOLD feature review](gold-gap-analysis.md) describes 0.7.1. Several high-priority items have shipped. The [Mac study planner](../chemflow/study_plan.py) pins Vina 1.2.7, checks the engine and prepared inputs, records the resolved plan and retains raw successful output. A study can schedule up to eight searches and request up to 20 returned modes per search. The [family analysis](../chemflow/pose_families.py) uses symmetry-aware distances in the receptor frame and counts distinct searches. [Archive verification](repeatability-080.md) recreates reported results from the stored output. Keep these features across any engine change.

The [current viewer](viewer-083.md) can compare layers, overlays, contacts and repeated poses. The cloud is a smoothed visualization of sampled overlap. Opacity, apparent convergence, a camera transition and isolated-ligand minimization provide no evidence of physical residence time or binding free energy. The site can be inspected in multiple models, but a new study uses one defined ligand state and one reviewed rigid receptor.

| Existing evidence | What the result supports | Remaining uncertainty |
| --- | --- | --- |
| [Imatinib in 1IEP](../benchmarks/results.md) | Six of six leaders passed the original criteria. RMSD ranged from 0.297 to 0.371 Å. The [audit](validation-070.md) covered 26 returned poses. | One familiar pocket with a bound starting conformation. Two search settings reuse three seeds. These are not six independent targets or a validation of the entire Mac preparation path. |
| [CP-17 in 8P0T](cp17-comparison.md) | All three saved free-ligand leaders missed. PyMOL measured the same 4.22–5.66 Å deviations on 44 compared atoms. | The comparison spans different chemical states. Missing lower ranks prevent diagnosing sampling versus scoring. The proposed adduct and deposited X5C have conflicting elemental inventories. Keep covalent recovery blocked. |
| [Repeated synthetic study](repeatability-080.md) | Matching prepared inputs and corresponding seeds reproduced the output in two local batches. | Reproducibility alone says nothing about pose correctness on a new target. |
| [External panel evaluator](../benchmarks/pose_audit.py) | Checks a frozen plan and ranked results, includes missing attempts and reports family-level uncertainty. | Contacts, clashes, identity and strain checks are supplied by the submitter. A synthetic panel exercises the arithmetic. A blinded public panel and independent scientific review are outstanding. |

### Comparison with established tools

| Reference | Documented capability | What to implement or compare |
| --- | --- | --- |
| [AutoDock Vina](https://autodock-vina.readthedocs.io/en/latest/docking_in_batch.html) | Sequential screening of many ligands and [selected flexible side chains](https://autodock-vina.readthedocs.io/en/latest/docking_flexible.html). | Expose a queue of individually reviewed studies, each with its own identity, status and archive. The current batch repeats one ligand. Test flexible residues as a separate protocol. |
| [CCDC GOLD](https://www.ccdc.cam.ac.uk/media/gold-1.pdf) | Genetic algorithm searches, side-chain flexibility, competitive receptor ensembles, water options, constraints and distinct scoring functions. | Start with read-only import of licensed outputs, ranks and score direction. Then evaluate state-specific models and constraints. Report constrained and unconstrained results separately. |
| [Schrödinger Glide](https://www.schrodinger.com/platform/products/glide/) | Hierarchical screening, [pharmacophore and core constraints](https://my.schrodinger.com/support/article/923) and a separate [Glide plus Prime induced-fit workflow](https://my.schrodinger.com/support/article/739). | Compare a fixed panel using an agreed preparation policy. Keep rigid docking and receptor remodeling as separate arms. Include preparation failures and wall time. |
| [OpenEye FRED](https://docs.eyesopen.com/applications/oedocking/theory/fred_theory.html) | Systematic placement of a supplied conformer ensemble into one receptor followed by optimization. | Use as a contrasting search approach. Record conformer source, stereochemistry and number of conformers. Do not silently use the experimental conformation as a starting point. |
| [GNINA](https://github.com/gnina/gnina#cnn-scoring) | Empirical search with options for CNN reranking or refinement. The [GNINA 1.3 paper](https://doi.org/10.1186/s13321-025-00973-x) describes the revised models. | First compare rankings on exactly the same unmodified poses. Keep results involving moved coordinates separate. Document possible training overlap and hardware requirements before promising a Mac integration. |

**PyMOL comparison.** Open the same saved files in both programs and compare atom correspondence, frame and measurements. If a plug-in runs Vina, check the exact binary, prepared files, box, seed, CPU count and arguments. A second interface can test reproducibility. A different scoring or search algorithm tests a different question. Keep each engine's native units and ranking direction. Never average raw fitness values across engines.

### The first feature I would ship

Put a compact **Pose quality** section beside the selected pose. Each finding should highlight its atoms and explain the calculation. Show four separate rows.

1. **Preparation.** Display the source and prepared component lists side by side. Flag unresolved protonation, missing atoms, retained inhibitors, missing cofactors, waters, ions, alternate locations and chain mismatches. The [current receptor check](../chemflow/custom.py#L192-L230) compares heavy-atom identities and coordinates. It cannot establish whether the chosen biological state is appropriate. Show unsupported systems before a search begins.
2. **Plausibility.** Check ligand connectivity and stereochemistry after parsing, bond lengths and angles, planarity, intramolecular overlap and protein clashes with explicit bonded exclusions. Compare strain only within a defined molecular state under one stated force field and reference convention. Mark unavailable parameters as unknown. [PoseBusters](https://doi.org/10.1039/D3SC04185A) provides a useful independent checklist beyond RMSD.
3. **Reproducibility.** Report leaders, distinct seeds supporting the family and the denominator of planned attempts. Show failure reasons, returned-rank truncation and alternative families. A frequent family can still be wrong.
4. **Reference recovery.** With a reviewed reference, show rank-one and best-returned pose, first passing rank, contact precision and recall, and per-atom displacement. With no reference, display **Accuracy unassessed**. Label contacts inferred only from distance as proximity. Require donor/acceptor assignments and geometry for stronger interaction labels.

### A fair comparison protocol

- Freeze development exclusions, reference quality, protein family and chemical series, site information supplied to each method, state handling, seeds, failure policy and compute budget. Keep reference coordinates hidden from prediction wherever possible. Declare a known-site task if reference data define the site.
- Run separate panels for self-redocking from an independently generated conformer, cross-docking to another receptor state, and ranking actives against measured inactives. A [comparative redocking and cross-docking study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13551558/) illustrates why those first two tasks need separate reporting. For cross-docking, freeze a protein-based frame alignment without fitting the ligand. Preserve held-out reservations, including 1FPU.
- For pose recovery, retain the [project's proposed external criteria](../benchmarks/pose-audit.md). Require symmetry-aware RMSD ≤2 Å over free heavy atoms, contact recall ≥70%, zero severe clashes and verified identity, stereo, strain and reference quality. Report contact precision as well. For stochastic protocols, require at least two-thirds of planned leaders per case. Count failed attempts. A deterministic engine gets one result per defined input, without duplicated votes.
- Report top-one, top-five and any-returned recovery over the same cases. Where a lower pose passes but the leader fails, test reranking. Where none pass, investigate preparation, receptor choice, search and output truncation. Avoid assigning one cause from the absence of a retained pose.
- Target at least 100 independent complexes for a primary panel. Plan sample size around the precision needed. Compare methods by paired differences with protein-family resampling. Retain the project's minimum of ten families for intervals. For screening, separately report average precision and early enrichment at a fixed library fraction. For potency ranking, use a consistent measured endpoint and report within-series rank correlation. No binding energy or efficacy claim follows from recovery alone.

Leave covalent methods, live in-pocket relaxation, dynamics and quantum calculations for separately specified questions. They cannot settle the existing component-identity discrepancy.

## BBB prediction

### What the user sees and what the numbers mean

The [live Mac predictor](../chemflow/local_bbb.py) uses 300 trees trained on 1,928 Martins parent structures. It reads a radius-2, 2,048-bit Morgan fingerprint without chirality. The displayed descriptors are context for the user. They are not additional features of this model. The [result page](../native/src/bbb.rs) labels scores of at least 0.50 positive, shows a warning and offers a separate historical benchmark. The [portable export check](../benchmarks/build_local_bbb.py) establishes agreement with the original forest on the stored test set. Agreement with the forest cannot establish that its predictions are correct.

From the [published Mac counts and calibration bins](../benchmarks/mac-bbb.json), the following percentages use the recorded class totals.

| Archived cohort | Full comparison | Excluding peptide proxy |
| --- | ---: | ---: |
| Compounds / actual positives | 1,424 / 677 | 1,356 / 667 |
| True positives / false positives | 653 / 574 | 646 / 554 |
| True negatives / false negatives | 173 / 24 | 135 / 21 |
| Positive fraction before prediction | 47.5% | 49.2% |
| Fraction called positive | 86.2% | 88.5% |
| Sensitivity | 96.5% | 96.9% |
| Specificity | 23.2% | 19.6% |
| False positive rate among negatives | 76.8% | 80.4% |
| Precision among positive calls | 53.2% | 53.8% |
| Balanced accuracy | 59.8% | 58.2% |
| AUROC | 0.7295 | 0.7134 |
| Brier loss, lower is better | 0.2661 | 0.2701 |

**The distinction that matters at the bench.** Out of 747 known negatives, 574 were called positive. Out of 1,227 positive calls, 574 were wrong (46.8%). Those questions use different denominators. The positive call raised the observed positive fraction from 47.5% to 53.2% in this sample. Neither percentage can be transferred directly to a different compound collection.

The [Mac benchmark](../benchmarks/mac-bbb.md) reports an AUROC interval of 0.698–0.761. Some ranking signal coexists with a poor decision rule at 0.50. In the highest archived score bin, 155 compounds averaged 0.930 but only 72.3% carried positive labels. The score is uncalibrated. Avoid displaying it as a probability. The [earlier ADMET-AI comparison](../benchmarks/results.md#bbb-classification) had 418 false positives and 76 misses at 0.50, with unresolved training exposure. A model swap would trade errors and needs a fair, independent comparison.

### Five changes before training a larger model

1. **Define what is being predicted.** The current output estimates agreement with a historical binary class. The [B3DB paper](https://www.nature.com/articles/s41597-021-01069-5) distinguishes numerical observations, agreed thresholds, unknown thresholds and conflicting sources. Preserve the source category, species, assay, threshold, units and conflicts. Report high-quality subsets separately. For a question about unbound brain exposure, use a separate measured Kp,uu,brain endpoint with defined conditions. Passive permeability, transporter substrate status, total brain-to-blood partition, unbound exposure and therapeutic activity need different evidence. See [Loryan et al. on unbound brain distribution](https://pubmed.ncbi.nlm.nih.gov/35411506/).
2. **Measure the actual product policy.** The [current builder](../benchmarks/build_local_bbb.py) exports full-cohort confusion counts. The app withholds inputs with at least two backbone-pattern matches and rejects other unresolved inputs. The exclusion row above approximates one rule only. Replay the entire import and eligibility path after approval. Count all incoming records, successful scores, abstentions and parse failures by class and reason. The archived peptide-like group contains only ten positives. Keep it unassessed.
3. **Audit identity and leakage.** [Benchmark preprocessing](../chemflow/benchmark_bbb.py) uses a neutralized largest fragment for overlap keys but fingerprints the selected original string. Multi-fragment rows are rejected on the test side. The app requires a single defined graph. Audit salts, charge conventions, tautomer handling, duplicates and stereoisomers across all paths before changing the representation. Keep both the original structure and the exact model input. Separate a match in the source table from a match actually used for fitting. Track nearest training similarity and data support, including close analogues across nominally different scaffolds.
4. **Separate model choice, calibration and action.** In development, use grouped out-of-fold scores with parent, scaffold and source controls. Compare the frozen forest with a regularized descriptor baseline, a fingerprint plus descriptor model, and a challenger using an alternate representation. Consider a graph model only with documented training exposure. Compare sigmoid and isotonic calibration on held-out development data. Use separate grouped predictions to select an operating point. Follow the cautions in the [calibration guide](https://scikit-learn.org/stable/modules/calibration.html) and [threshold guide](https://scikit-learn.org/stable/modules/classification_threshold.html).
5. **Reserve a final test.** Keep the inspected B3DB comparison as a regression set. Freeze an untouched source- or time-separated test set with parent and analogue overlap controls before further decisions. Apply one locked policy once. Report precision–recall curves, false positives per 100 negatives, missed positives per 100 positives, calibration slope and intercept, reliability bins, Brier loss, coverage, and paired uncertainty intervals resampling related chemical groups. Report results by evidence tier, molecular class and familiarity. A poorly represented class should be labeled unsupported. The [OECD assessment framework](https://www.oecd.org/en/publications/q-sar-assessment-framework-guidance-for-the-regulatory-assessment-of-quantitative-structure-activity-relationship-models-and-predictions-second-edition_bbdac345-en.html) is useful for documenting the limits of an individual prediction.

### Suggested decision rule to test

Assume a false positive costs scarce follow-up work. The researcher should set the acceptable false-positive budget and minimum recall before testing. For illustration, one development objective could be **at most 20 positive calls per 100 known negatives, at least 60 positive calls per 100 known positives and at least 80% coverage**. These are proposed targets. Current performance falls short. If no model meets the agreed limits, keep the feature exploratory.

Count abstentions on positives against the all-input recall target. Report abstentions by class, performance among answered cases and all-input rates, so a model cannot pass by withholding difficult molecules. Pick the highest-recall policy that satisfies the prespecified false-positive and coverage constraints on development data. Report uncertainty against all three goals on the untouched set. Do not select a cutoff from the ten published B3DB bins.

The interface can improve immediately. Replace the confident crossing headline with **Exploratory BBB class** and show the raw model score, endpoint, threshold, training overlap and appropriate error counts together. Use **Withheld** for an unsupported structure. Reserve **Positive evidence / Uncertain / Negative evidence** for a policy with verified cutoffs and domain checks. Keep an uncertainty band and domain thresholds in the model version, export them with the reason for each call, and never turn a withheld result into a negative.

## Recommended order of work

| Milestone | Deliverable | Decision before moving on |
| --- | --- | --- |
| 0.8.4 proposal | Improve the BBB wording, preserve unknown worksheet fields and roles, add an explicit scale review, and expose missing pose checks. | Pass the [reaction import and worksheet checks](worksheet-083.md) including export and recovery parity. No engine or model change required. |
| 0.9.0 proposal | Add pose quality reports for custom studies, read-only comparison imports, and a frozen benchmark specification. | Verify known bad geometry, rank swaps, missing runs, frame changes and ambiguous identity fail appropriately. Keep external scientific claims pending. |
| Subsequent research | Run the approved independent docking panel and separate BBB development and held-out protocols. | Promote only the tested scope after controller evidence, independent review and researcher approval. |

### Review record

Sources above were consulted on 16 December 2026. The review used source code, public documentation and stored aggregate reports. The pose audit JSON has SHA-256 `6fac12391d61fd0b7e81029b9efe751dfac649f387a37eb3d331f8f39072972d`. The Mac BBB report has SHA-256 `943ad247b37e4a256762b8c57d77c56e4cff54f5751cdc97de093e19c89b063b`. The [worksheet record](worksheet-083.md) lists new tests, environment, controls, output locations and limitations.

No new docking, protein coordinate retrieval, model fitting, model inference, private-input processing, licensed-engine testing or independent review took place. A published method's results on its own data do not establish its performance here. The [scientific release gates](validation.md) remain open.
