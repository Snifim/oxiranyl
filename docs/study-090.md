# Oxiranyl 0.9.0 for Mac · Study records and contact comparisons

**Build 28 · 17 December 2026 · Exploratory use.** The combined update includes the [0.8.7 and 0.9.0 roadmap items](docking-roadmap-086.md#release-order). Start with the [saved imatinib walkthrough](structure-library.md#compare-poses-and-contacts). It requires no new search.

## What does a change mean?

A is the pinned pose. B is the active pose. The viewer keeps the protein coordinate frame fixed. For custom studies, the model, prepared receptor and search box must agree. The comparison does no ligand fitting. The same residue can contribute several rows. A row marked **Both** means that at least one pair met that rule in each pose. Select the row to see whether the same atoms contributed.

| Observation | Measurement and interpretation |
|---|---|
| Heavy atoms | Pairs within 4 Å are retained. Review protein distances below 2 Å first. Check the model and chemistry before assigning a clash. |
| Polar or carbon pair | N/O pairs within 3.5 Å and carbon pairs within 4 Å are proximity cues. |
| Donor geometry | A mapped ligand N–H or O–H points toward a supported protein oxygen. H···O ≤ 2.5 Å, donor···O ≤ 3.5 Å and donor–H···O ≥ 120°. The reverse direction is unassessed. |
| Ionic candidate | Opposite charges use explicit ligand formal charges and conventional Asp/Glu or Lys/Arg side-chain assignments. Protonation can change this classification. |
| Aromatic planes | Centers within 5.5 Å for supported five- or six-membered ligand rings and Phe, Tyr, His or the six-membered Trp ring. Inspect the plane angle before interpretation. |
| Water / ion | A deposited site may be absent from the prepared receptor. Proximity alone gives no evidence of a bridging water or a coordination bond. |

Each atom pair receives one primary class. Short pairs take precedence over donor geometry, then ionic and general proximity classes. Ring comparisons use separate center measurements. Earlier studies may lack mapped hydrogens, charges or rings. Treat missing evidence as unknown. The [comparison implementation](../native/src/pocket/compare.rs) and exported report document these rules. Counts do not measure binding strength.

## What can you reproduce?

[Save a portable study](structure-library.md#keep-and-recheck-a-study) to preserve exact source and prepared files. This is optional and includes every record in the ligand input. Files are unencrypted. Use public or synthetic examples only. Input hashes detect changes relative to a trusted record. They cannot authenticate the author.

- New version 3 records identify the packaged build and preserve the original analysis. A fresh review checks the input bytes and regenerates the preparation. No archived command runs on opening.
- Version 1 and 2 tutorial records remain readable. Their historical metadata stays as recorded. They cannot supply missing source files.
- The search digest covers prepared inputs, engine, arguments, platform and timeout. Regrouping changes the family report without invoking Vina. Reference recovery uses its own fixed 2 Å criterion. Repeating the same ligand embedding does not test sensitivity to the starting conformer.

## Mac verification

Tested on Apple M5, macOS 27.0.1, Rust 1.100.1 and host Python 3.14.10. The bundled worker reported Python 3.12.16, RDKit 2026.9.3, Meeko 0.8.0, Gemmi 0.7.5 and AutoDock Vina 1.2.7.

| Check | Observed |
|---|---|
| Native release | 75 passed. Two additional opt-in hardware tests passed separately. The separate inspector environment for the remaining pipe test was unavailable. |
| Metal | Across 175,616 density values the largest absolute CPU difference was 0.0000023841858. The 8,192-row sparse control had zero difference. |
| Python and archive reproduction | 66 passed and 17 optional checks skipped. For both synthetic fixtures, two fresh inspections produced identical archives and reports. |
| Packaged app | Eight selected offline worker checks passed. Version 1 and 2 records reopened, regrouping preserved the original output digest, and the installed app read both new records unchanged. The installed light and dark comparison frames matched the packaged frames byte for byte. |
| Two synthetic searches | Independent invocations on the same synthetic tutorial with seed 1701, two CPU threads, exhaustiveness 4 and five modes produced identical five ranked poses, raw output and analysis. Changing any of the stored ligand, prepared ligand, receptor or model texts caused rejection. |

The [packaging check](../tests/verify_mac_090.py) defaults to **zero searches**. The paired check and installed build used the same Vina binary. The engine SHA-256 was `823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1`. Both output SHA-256 values were `286abb2e2dbcde9a5a3300e4b76a59187faaf3ab617ccc4ede62adbf8b0bb6a3`.

This tests repeatability on one artificial example. It leaves experimental pose recovery, cross-platform agreement, ranking accuracy and affinity prediction unverified. The [scientific review gates](validation.md) still apply.
