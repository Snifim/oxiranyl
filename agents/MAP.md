# Repository map and architecture

| Area | Start here | Boundary |
|---|---|---|
| Operation | [README](../README.md), [Mac guide](../docs/structure-library.md), [desktop](../docs/native.md) | Public and synthetic development only |
| Offline inspection | [CLI](../chemflow/__main__.py), [intake](../chemflow/intake.py), [reports](../chemflow/report.py) | Preserve original bytes, check layout, embed JSON |
| Desktop | [Rust entry](../native/src/main.rs), [viewer](../native/src/view.rs), [renderer](../native/src/render.rs), [jobs](../native/src/jobs.rs) | Shared display state and GPU draws. Workers perform isolated optional operations |
| Local projects | [UI](../native/src/projects.rs), [registry](../chemflow/projects.py), [measured observations](../chemflow/project_assays.py), [guide](../docs/projects-028.md) | Separate worker queue, versioned projects, snapshot checks and exact archive retrieval |
| Data integrity | [Document checks](../native/src/document/checks.rs), [recovery](../native/src/recovery.rs), [active export](../native/src/navigation.rs), [archive encoding](../native/src/study.rs) | Verify worker identity and indices, stage recovery, check final bytes before replacement |
| Data and studies | [Library](../chemflow/library/), [study plan](../chemflow/study_plan.py), [record](../chemflow/study_record.py), [custom model](../chemflow/custom.py) | Input identity, preparation, reviewed settings and original frame |
| Pose and batch links | [Navigation](../native/src/dynamics/solvent/links.rs), [index](../native/src/dynamics/solvent/evidence.rs), [catalog](../chemflow/dynamics/solvent_runs.py), [guide](../docs/study-evidence-027.md) | Catalog identifies candidates. The open archive and saved preparation establish correspondence. |
| Scientific evidence | [Protocol](../docs/scientific-validation.md), [Gates](../docs/validation.md), [review history](../docs/review.md), [benchmarks](../benchmarks/README.md), [sources](../references.md) | Distinguish measured endpoints, hypotheses and predictions |
| BBB | [Reporting](../docs/integrity-026.md), [ledger](../benchmarks/bbb_reporting.py), [protocol](../docs/bbb-026-protocol.md), [Guide](../docs/bbb-025.md), [source inventory](../benchmarks/bbb-sources.json), [report](../benchmarks/mac-bbb-025.json), [panel](../native/src/bbb_panel.rs) | Primary 0.24 decision and exploratory 0.25 candidate remain separate |
| Development | [Profiles](../.codex/agents/), [team](README.md), [decision register](../docs/adr/README.md), [current handoff](HANDOFF.md), [0.26–0.30 plan](../docs/roadmap-025.md) | One parent writer. Eight advisory profiles, up to three concurrently. An independent controller assigns review |
| Assignments | [Routing and waves](README.md#recommended-assignments), [handoff fields](handoff.json), [config](../.codex/config.toml), [negative tests](../tests/test_workflow.py) | Distinguish file validation, actual dispatch and independent authorization |
| Automation | [Software checks](../tests/verify_phase1.py), [review verifier](../tests/review_gate.py), [CI](../.github/workflows/), [migration](../docs/workflow.md) | Testing, approval and promotion are separate operations |

The native desktop, browser and CLI run independently of orchestration. The desktop sends explicit job requests to isolated worker modules. The development check runs CLI subprocesses against fixed synthetic assets. A trusted controller retains its own outputs, submits the exact change for automatic review, and verifies the decision separately. No local agent may write approval records for the team.
