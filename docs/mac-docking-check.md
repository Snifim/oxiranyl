# Can I reproduce Oxiranyl’s docking results?

## What matched on the Mac

On 16 December 2026 we compared one artificial test case on an Apple M5 running macOS 27.0.1. The existing 0.6.0 Mac worker and a separate command-line invocation used the same AutoDock Vina 1.2.7 executable. The release checks confirmed that 0.6.1 preserves that executable, the full packaged worker directory and its dependencies. No second protein, PyMOL plugin or alternate scoring engine was tested in this comparison.

| Check | Observation |
|---|---|
| Input identity | Both paths matched the pinned synthetic receptor, prepared ligand and executable hashes |
| Run configuration | The saved worker arguments matched a separately specified configuration |
| Output | All five ranked poses matched byte for byte |
| Display data | An independent parser recovered the same ranked scores, heavy-atom types and coordinates as the worker |
| Negative control | Changing one reported score while keeping the raw file intact failed comparison |
| Output SHA-256 | `286abb2e2dbcde9a5a3300e4b76a59187faaf3ab617ccc4ede62adbf8b0bb6a3` |

The [opt-in check](../tests/verify_mac_vina.py) pins all five input hashes, records acceptance criteria before execution and keeps the two outputs separately. It uses only the eight-atom artificial receptor and the two-heavy-atom synthetic fixture. This verifies file handling and repeatability for one software path. The receptor has no biological interpretation.

## What a PyMOL comparison means

[PyMOL](https://pymol.org/) displays and measures molecular structures. Identify the plugin and engine before comparing searches. If the other program uses the same Vina binary, compare the actual prepared receptor and ligand files, search space, scoring function, search settings, threads and seed. Matching the original molecule names alone is insufficient. Vina uses a stochastic search and [documents how inputs and seeds affect repeatability](https://autodock-vina.readthedocs.io/en/latest/faq.html).

In the Mac app choose **Results → Run details and comparison**. Review the recorded hashes and settings. Choose **Compare Vina output…** and open the original PDBQT from a separate run. The comparison checks file content, including model order and formatting. It distinguishes exact identity, line-ending differences and the first different line. An identical copy of the same file is only a file check. Differences in formatting or atom order can occur even when geometry agrees. The tool does not align or remap atoms. Saved metadata is descriptive and does not authenticate a study.

## How much confidence should I place in a pose?

| Existing evidence | Defensible interpretation |
|---|---|
| [Imatinib, 1IEP](../benchmarks/results.md) | Six of six top-ranked poses recovered the reference with 0.297–0.371 Å heavy-atom RMSD and all 21 reference contact residues. This was a favorable single-target control with a known pocket and bound starting geometry. |
| [PyMOL cross-check](tv20s-review.md) | PyMOL independently read 26 saved 1IEP poses and agreed on the atom positions and residue contacts. It did not run a second search. |
| [CP-17, 8P0T](validation-summary.md) | Zero of three leaders met the recovery criteria. The modified receptor omitted a catalytic residue involved in the deposited adduct. Treat the pose as exploratory. |
| New structures | The historical controls cannot determine accuracy on an unseen target. A score cannot establish measured affinity, covalency, potency or selectivity. |

## Priorities for the next releases

1. **Study readiness.** Show a persistent checklist for structure identity, selected record, missing components and mismatched inputs. Explain every disabled action beside the control.
2. **Evidence for new targets.** Predefine acceptance criteria, reserve independent systems, include failures and report uncertainty by target. Keep pose recovery, ranking and measured endpoints separate. Require independent review before making stronger claims.
3. **Reproducibility.** Offer a portable, versioned study archive with explicit inclusion choices, checksums and a manifest. Retain a read-only history of comparisons and distinguish a repeated search from an imported copy.
4. **Viewer and accessibility.** Add linked selection between the table and viewer, collision-aware labels, keyboard navigation, adjustable text and tests for clipped content with long scientific names.
5. **Prediction quality.** Give BBB an uncertain outcome, report withheld cases and measure false positives on untouched data. Preserve separate evidence for different endpoints. Avoid interpreting a score as a clinical probability.
6. **Reliability and privacy.** Improve recovery after interruption, warnings for unsaved work, large-file performance and offline tests. Keep private research outside this development environment.

No independent scientific sign-off is claimed. The test does not run during installation, app launch or ordinary unit tests. Future docking tests require fresh authorization under the [project rules](../AGENTS.md).
