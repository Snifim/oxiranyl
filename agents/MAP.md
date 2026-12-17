# Repository map and architecture

| Area | Start here | Boundary |
|---|---|---|
| Operation | [README](../README.md), [Mac guide](../docs/structure-library.md), [desktop](../docs/native.md) | Public and synthetic development only |
| Offline inspection | [CLI](../chemflow/__main__.py), [intake](../chemflow/intake.py), [reports](../chemflow/report.py) | Preserve original bytes, check layout, embed JSON |
| Desktop | [Rust entry](../native/src/main.rs), [viewer](../native/src/view.rs), [renderer](../native/src/render.rs), [jobs](../native/src/jobs.rs) | Shared display state and GPU draws. Workers perform isolated optional operations |
| Data and studies | [Library](../chemflow/library/), [study plan](../chemflow/study_plan.py), [record](../chemflow/study_record.py), [custom model](../chemflow/custom.py) | Input identity, preparation, reviewed settings and original frame |
| Scientific evidence | [Gates](../docs/validation.md), [review history](../docs/review.md), [benchmarks](../benchmarks/README.md), [sources](../references.md) | Distinguish measured endpoints, hypotheses and predictions |
| Development | [Profiles](../.codex/agents/), [team](README.md), [decision register](../docs/adr/README.md), [current handoff](HANDOFF.md) | Single writer. Only assigned specialists. Independent review outside implementation |
| Automation | [Software checks](../tests/verify_phase1.py), [review verifier](../tests/review_gate.py), [CI](../.github/workflows/), [migration](../docs/workflow.md) | Testing, approval and promotion are separate operations |

The native desktop, browser and CLI run independently of orchestration. The desktop sends explicit job requests to isolated worker modules. The development check runs CLI subprocesses against fixed synthetic assets. A trusted controller retains its own outputs, submits the exact change for automatic review, and verifies the decision separately. No local agent may write approval records for the team.
