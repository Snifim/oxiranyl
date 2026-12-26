# Oxiranyl 0.24.0 on Apple Silicon

Build 50 is a local development candidate. Use public or synthetic inputs. Independent review and scientific promotion remain pending.

## Start with the question you want to answer

### Did the search sample a good pose and did it rank that pose first?

In **Docking → Imatinib → Pose list**, open **Ranked vs best sampled**. Each row keeps one docking seed. Compare the rank-one RMSD with the smallest RMSD anywhere in that search, then inspect the pose's contact recall. The second number uses the experimental reference after the search. A good best-sampled result with a poor first rank flags a ranking issue for investigation. A poor best-sampled result also calls for checking sampling, preparation and atom correspondence. Neither comparison isolates a cause.

Expand **Atom labels and bond orders**. Double and triple bonds use two and three lanes. A dashed lane beside a solid one denotes an aromatic bond. Hybridization and charge come from the mapped chemical graph. The 1IEP example uses the saved +1 imatinib graph. Other legacy examples can still have connectivity alone.

In **Compare contacts**, pin two poses in the same frame and open **How are contacts classified?**. **Mixed C···N/O** distinguishes proximity from packing. **Cation–π** uses a ring center and a positive site. **Parallel rings** also checks plane tilt. Select an individual pair for the measured geometry. One residue can give many lines. Count unique residues separately from atom pairs.

### Which bonds change when the ligand relaxes?

1. In a saved 1IEP pose or mapped Mac study, open **Ligand strain and torsions → Measure ligand strain**. The local worker models hydrogens, optimizes them with heavy atoms fixed, then releases a copy into a local MMFF94 minimum. Strain is the fixed-pose energy minus the released energy in kcal/mol. The original study stays unchanged.
2. Select a four-atom path. For imatinib try **C27–C46–N48–C53**. The two inner atoms define the axis. The signed difference uses the shortest turn from the mapped reference. A missing reference appears as a dash. Symmetry-equivalent atom exchanges can change a fixed-map angle.
3. Select **Mark selected axis in gold** or **Color torsional changes**. Disable heatmap and bond stretch first. Teal marks a negative change, violet zero and red +3 kcal/mol or more. Each change sums proper MMFF94 torsion terms centered on that bond, including hydrogen terms. These terms alone cannot account for the total strain. Single bonds can be conjugated or otherwise restricted.
4. Choose **Scan 24 angles**. Drag on the plot to read a target and its energy relative to the lowest converged point. Gold and teal locate the docked and reference angles. Each 15° step starts independently, relaxes with a restraint, then evaluates the physical energy without that restraint. Gaps mean the solver failed or missed the target. Save the JSON for achieved angles, absolute energies, source hashes and model details.

The scan omits protein and solvent. Local minima depend on the starting conformer, protonation, stereochemistry and force field. Keep Vina scores, individual stretch terms, isolated strain and solvated dynamics energies separate. No new docking engine, covalent method or affinity predictor is implied.

### Which partner changed at a hydrogen geometry switch?

Open **Dynamics → Solvent MD → Local studies**. In **Summary**, inspect equilibration, missing diagnostics and replicates first. For a mapped custom complex, reopen the matching docking archive to enable **Show starting pose in Docking**. The return link checks the archive, output, model, receptor, ligand, atom mapping, charge, pose and recorded preparation. It shows the original family assignment. Docking seed and MD seed have different meanings. The bundled 1IEP example links to its recorded run and rank.

In **Atom analysis**, choose a residue and an exact donor, hydrogen and acceptor. Select a transition or pin one sample and advance. For the synthetic practice data try SER A:12, 350 K seed 43, samples 41 and 42. **Freeze partners** compares four coordinate combinations within each run.

| Row | Residue | Ligand |
| --- | --- | --- |
| Reference | Pinned | Pinned |
| Residue moves | Current | Pinned |
| Ligand moves | Pinned | Current |
| Both move | Current | Current |

The middle rows are hypothetical substitutions in the protein Cα frame. They can contain clashes. No forces or relaxation are applied. Compare donor–acceptor distance, hydrogen–acceptor distance and D–H–A angle independently. This test cannot assign causality or a fraction of energy to either partner. Image mismatches and suspected jumps suppress affected comparisons.

**Atom shifts** gives separate A and B distances from each run's reference. In **View vectors in 3D**, a dot or cross marks a short projection toward or away from the viewer. The numeric displacement survives a change of view. A zero displacement has no direction. **Inspector** follows the active event lane and sample.

**Interaction events** retains the original contact, polar, packing and hydrogen screens. New filters use stored aligned coordinates. Ionic candidates use formal ligand charges and conventional Asp/Glu and Lys/Arg identities. Ring screens cover selected Phe, Tyr, His and Trp rings and mapped ligand aromatics. C–H···O requires explicit bonded hydrogen, C–H 0.8–1.25 Å, C–O 2–3.8 Å, H–O ≤2.7 Å and angle ≥120°. This geometric screen does not establish acceptor strength. Salt, cation and aromatic candidates are hypotheses. Inspect individual atoms and consult the in-app thresholds. Switching counts describe recorded samples only.

## How should I read BBB?

Open **BBB**, load a structure or use **Load study ligand**, choose one record and select **Predict BBB**. The model is the existing 300-tree forest. The score uses a connectivity fingerprint and ignores stereochemistry. It has no information about docking scores, pose count, receptor interactions or residence time.

| Display | Rule |
| --- | --- |
| Likely BBB− | Score ≤0.45 within the similarity screen |
| Uncertain | Score between cutoffs or nearest training similarity below 0.2177754677754678 |
| Likely BBB+ | Score ≥0.70 within the similarity screen |
| Withheld | Two or more peptide-backbone proxy matches. No score or category |

Invalid structures stop with an input error. An exact fitting-parent match is an overlap warning. The raw score is uncalibrated. It cannot estimate brain concentration or determine safety. The prior 0.50 call remains visible for comparison.

### What changed on the public comparison?

The [selection script](../benchmarks/bbb_policy.py) used five scaffold-grouped development folds on Martins, with a fifth-percentile similarity floor. Thresholds had to meet positive precision ≥85%, negative predictive value ≥70%, at least 30 calls per class and total coverage ≥30%. On the 1,119 eligible development records, precision was 90.5%. The locked policy was then applied to previously examined B3DB data. The eligibility filter excluded 557 of 1,424 records. Both columns below use the same 867 records across 674 scaffold groups.

| Measure | Original threshold | Three categories |
| --- | ---: | ---: |
| True positives / false positives | 464 / 332 | 390 / 228 |
| True negatives / false negatives | 57 / 14 | 52 / 8 |
| Uncertain, including positive labels | 0 | 189, including 80 positives |
| Positive precision | 58.3% | 63.1% |
| Recall over 478 positives | 97.1% | 81.6% |
| Positive calls per 389 negatives | 85.3% | 58.6% |
| Negative predictive value | 80.3% | 86.7% |
| Coverage among eligible records | 100% | 78.2% |

Across the 1,424 records, only 678 received a definitive new call (47.6%). The rule missed the development precision target. Fewer false positives came with 74 fewer true positives. Uncertain cases remain in recall and false-positive-rate denominators. [Frozen evidence](../benchmarks/mac-bbb-024.json) includes both source hashes, calibration bins and 500 scaffold bootstrap resamples. The new precision interval spans 58.8–67.5%. B3DB was previously examined. A new, independent cohort is still needed.

## Architecture and UI review

The review covered source and regression paths for import, worker dispatch, docking studies, rendering, dynamics, BBB and packaging. It was a targeted review, with a static inventory of 71 Rust and 48 Python files. The list below prioritizes risk to interpretation and data integrity.

| Priority | Observed issue | Change in build 50 | Remaining work |
| --- | --- | --- | --- |
| 1 | A sample or molecule can change while a worker or view still holds the previous selection. The app passes many values through dynamically indexed JSON. | Reject stale BBB replies, bind strain overlays to pose identity, preserve Atom analysis context and gate the source link. | Use typed versioned replies and a shared selection object across all panels. Test late replies, cancellation, switching and restoration together. |
| 2 | False positives remain frequent on B3DB. Thresholds do not transfer cleanly from development. | Show exclusions, overlap, similarity, uncertainty, coverage and the old call. | Lock a genuinely untouched evaluation set, separate endpoints, report subgroup support and compare calibrated scores before changing the forest. |
| 3 | The legacy 1IEP bond table stores stretch parameters. Reading its numeric columns as bond orders would corrupt the display. | Match the separate SDF by element, position, edge set and all 26 saved poses. Preserve force-field topology. | Unify display graphs across older archives. Add blinded multi-target recovery controls and explicit protonation, tautomer and symmetry tests. Keep unresolved covalent cases blocked. |
| 4 | Projection can hide a displacement. Periodic boundaries and coarse samples can hide or invent apparent transitions. | Mark end-on arrows, keep numeric A/B shifts and suppress unsafe partner substitutions. | Unwrap and validate periodic coordinates before quantifying diffusion. Compare longer equilibrated independent replicates and sensitivity to screen thresholds. |
| 5 | App routing, renderer state and scientific labels share large files. The compact layout wraps event filters across multiple lines. | Added separate strain and contact modules, shorter comparison rows and 41-view capture coverage. | Split navigation and display state out of main.rs. Separate selection, event definitions and plotting. Add keyboard navigation and automated layout assertions at more zoom levels. |
| 6 | The Mac packaging path and scientific tests have different dependencies. Cargo flags future incompatibility in block 0.1.6. | Package data and controls with digest checks. Run regression and explicit scientific checks separately. | Audit the dependency upgrade and add an offline packaged-app smoke job. Exercise clean installations and signing separately. |

### Evidence and limits

On Apple M5, macOS 27.0.1, Rust 1.100.1 and bundled RDKit 2026.09.3. The forest stayed fixed. Temporary scikit-learn 1.10.0 and four pinned support wheels were removed after development checks. The original 1IEP study, practice database and input files remain unchanged.

The Mac checks included the Rust suite, Phase I offline verification, synthetic motion and interaction controls, a saved ligand-only scan and replay of four synthetic runs with 201 samples each. Stored and remeasured geometry agreed at all 804 samples for the selected SER A:12 triple. Dark and compact light window captures exercised the UI. These are software and consistency checks. They do not establish general docking accuracy, equilibration or clinical performance. No new docking search, MD, private structures or coordinate retrieval was used. A clean-room independent review remains outstanding.
