# Platform review • 15 December 2026

Public software and documentation only. For linked GitHub projects, dates below are the most recent push reported by the repository API at inspection, in YYYY-MM-DD. None of the listed repositories with push dates was archived. This signals activity, not support, tool quality or validation. License labels refer to source code and do not grant data, model, academic or commercial rights. Only RDKit was installed or exercised for this study.

## Orchestration

| Candidate and evidence | Availability and maintenance | Assessment |
|---|---|---|
| [Codex](https://learn.chatgpt.com/docs/agent-configuration/subagents) | Installed CLI 0.178.0-alpha.5 and desktop tools. Account service, usage limits apply. | Use native Codex assignments with [project profiles](../agents/README.md). Public work only. Keep the scientific runtime independent of agents. |
| [Biomni](https://github.com/snap-stanford/Biomni) | Apache-2.0, 2026-12-14 | Biomedical retrieval and tool execution. Local code may call model APIs or services. Excessive dependencies and data pathways for the current scope. |
| [MADDIE](https://github.com/ninglab/MADDIE) | [PolyForm Noncommercial 1.0.0](https://github.com/ninglab/MADDIE/blob/main/LICENSE), 2026-10-16 | Local multi-stage design framework. Documented Linux, containers and multi-GPU setup exceeds this desktop's demonstrated capacity. Check terms before use. |
| [DrugAgent](https://github.com/FermiQ/drugagent) | MIT file with placeholder attribution, 2025-05-17 | The programming framework's example uses a hosted LLM. Distinct from the [similarly named DTI study](https://mlanthology.org/iclrw/2025/inoue2025iclrw-drugagent/). No method validation inherited from code generation. |
| [ChemCrow](https://github.com/ur-whitelab/chemcrow-public) | MIT, 2024-12-19 | Chemistry tool orchestration. Audit providers, dependencies and dated integrations before reuse. |
| [Covalent-MAS](https://github.com/JamesKInner/Covalent-MAS) | MIT, 2026-09-20 | Modular generation and evaluation with adapters including Vina. Its documentation does not establish support for this cyclic product. No adoption. |
| [CovDock wrapper](https://github.com/Lexie1997/CovDock) | MIT, 2021-10-28 | AutoDock interface, distinct from the commercial product. Stale activity and upstream requirements. No evidence of appropriate cyclic chemistry. |

The previous DrugAgent link in the evidence notes could not be verified. The FermiQ project identifies the relevant programming paper in its README. Avoid adding orchestration while one local Python pipeline and independent review satisfy the task.

## Scientific engines

| Candidate | Availability and maintenance | Useful scope and limits |
|---|---|---|
| [RDKit](https://github.com/rdkit/rdkit) | BSD-3-Clause, 2026-12-15. [PyPI wheels](https://pypi.org/project/rdkit/) | Local CPU graph handling and descriptors. Selected for synthetic tests. Sanitization cannot verify the intended isomer or protonation. |
| [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina) | Apache-2.0, 2026-12-09 | Local CPU baseline. Conventional pose scores do not measure reaction kinetics. |
| [Meeko](https://github.com/forlilab/Meeko) | LGPL-2.1, 2026-12-14 | Local preparation and PDBQT conversion. Audit atom correspondence and representation losses. Tethering alone is insufficient. |
| [AutoDock-GPU](https://github.com/forlilab/AutoDock-GPU) | GPL-2.0, 2026-08-11 | Local accelerated AutoDock with CUDA or OpenCL backend. Requires compatible build and maps. Not interchangeable with Vina scores. |
| [HCovDock](https://academic.oup.com/bib/article/24/1/bbac559/6961470) | 2023 publication, abstract-level benchmark of 207 complexes | No verified current distribution, service availability, reuse license or maintenance commitment. No uploads. Aggregate accuracy cannot resolve this reaction. |
| [Maestro and CovDock](https://www.schrodinger.com/life-science/learn/white-papers/covdock/) | Commercial [license dependencies](https://learn.schrodinger.com/public/getting-started/current/system_requirements/Content/licensing/license_dependencies_smdd.htm), [2026 release notes](https://www.schrodinger.com/life-science/download/release-notes/) | GUI or command line with Glide and refinement. Check institutional entitlement, execution host and custom reaction support with vendor. |
| [MOE](https://video.chemcomp.com/watch/oamYtMVNqacZ9dnJLB1C5v) | Commercial [CCG agreement](https://www.chemcomp.com/release_notes/moe202406/legal.htm). [2024.0601 notes](https://www.chemcomp.com/release_notes/moe20240601/rnotes.htm) verified, latest release unconfirmed | Licensed molecular modeling and covalent docking. Confirm local license, version and product topology coverage before consideration. |
| [OpenMM](https://github.com/openmm/openmm) | [MIT core and LGPL accelerator components](https://docs.openmm.org/latest/userguide/library/01_introduction.html), 2026-12-15 | Local CPU/GPU simulation. Validate force-field parameters for any nonstandard adduct. |
| [GROMACS](https://manual.gromacs.org/current/reference-manual/preface.html) | LGPL-2.1, 2026.4 manual | Local CPU/GPU, [backend-specific builds](https://manual.gromacs.org/current/install-guide/index.html). Fixed topology cannot establish the reaction pathway. |
| [PDBFixer](https://github.com/openmm/pdbfixer) | [MIT](https://github.com/openmm/pdbfixer/blob/master/LICENSE), 2026-12-08 | Local repair with OpenMM. Inventory modified residues, missing atoms and heterogens before and after conversion. |
| [PLIP](https://github.com/pharmai/plip) | GPL-2.0, 2026-12-13 | Local interaction rules with external dependencies. Avoid hosted submissions. Verify chemical assignments and geometry independently. |
| [ODDT](https://github.com/oddt/oddt) | BSD-3-Clause, 2026-11-12 | Local fingerprints and interaction analysis with cheminformatics backends. Record backend and settings, audit disagreements. |
| [PyMOL](https://github.com/schrodinger/pymol-open-source) | [Open-source terms](https://github.com/schrodinger/pymol-open-source/blob/master/LICENSE), 2026-12-13. Commercial distribution separate | Local visualization. Protein selections can retain peptide inhibitors. Use explicit component inventories. |
| [ADMET-AI](https://github.com/swansonk14/admet_ai) | MIT, 2026-02-22 | Local CLI/Python or hosted service. Local v2 and published/web v1 differ. Check model and dataset rights, calibration, peptide coverage and leakage first. |
| [DeepChem](https://github.com/deepchem/deepchem) | MIT, 2026-08-20 | Local ML toolkit. Model-specific dependencies and validation burden. Defer custom training until a reference model fails defined tests. |

No candidate was independently demonstrated to reproduce the exact Thr1–epoxyketone cyclic product. Verify the compound-specific bond graph, ring size, stereochemistry and reaction support before selecting a method. An advertised covalent mode, tether, GPU or single-link template cannot settle this question.
