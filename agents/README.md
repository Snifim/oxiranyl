# Native Codex team

Main takes the current scope and acceptance criteria from [the development roadmap](../docs/ROADMAP.md). Advisers receive scoped assignments. Main records the disposition in that same plan.

Main is the only parent authorized to integrate or write. Follow [coordination](COORDINATION.md) for routing, delivery, recovery and the shared three-adviser limit. A coordinator applies an assigned profile directly. Only Main dispatches other native specialists. A simple local fix can need none. No adviser delegates or approves a release.

All ten profiles inherit the parent model. The lead leaves reasoning effort unspecified. The other rows give the requested effort. The [project setting](../.codex/config.toml) limits concurrent children to three. It does not grant access or authorize workloads.

| Profile | Effort | Responsibility and output |
|---|---|---|
| [lead](../.codex/agents/lead.toml) | Inherited | Own decisions, implementation and evidence. A child with this profile can only advise. |
| [engineering](../.codex/agents/engineering.toml) | High | Architecture, numerical stability, performance and portability across platforms |
| [chemistry](../.codex/agents/chemistry.toml) | High | Chemical identity, stereochemistry, medicinal and computational chemistry, physical assumptions |
| [structure](../.codex/agents/structure.toml) | High | Structural biology, coordinate provenance, assemblies, frames and experimental uncertainty |
| [evidence](../.codex/agents/evidence.toml) | Medium | Primary sources, labels, measurement conditions, provenance and interpretation limits |
| [ux](../.codex/agents/ux.toml) | Medium | Scientific workflows, legibility, interaction, accessibility and usability checks |
| [ml_statistics](../.codex/agents/ml_statistics.toml) | High | Model design, bias, leakage, calibration, uncertainty and independent validation criteria |
| [qa](../.codex/agents/qa.toml) | High | Reliability, data integrity, compatibility, failure paths and proposed regression tests |
| [visualization](../.codex/agents/visualization.toml) | High | Scientific graphics, geometry, picking, shaders, color, GPU risks and visual regression criteria |
| [reviewer](../.codex/agents/reviewer.toml) | High | Independent blocking decision exclusively on automatic independent assignment after successful controller checks |

## Recommended assignments

These are profile options, not a dispatch list. Select only distinct, necessary questions from each wave. A coordinator using a profile already covers that question.

| Work | First | Second | Third if relevant |
|---|---|---|---|
| General software | engineering, qa, ux | | |
| Machine learning and predictive models | ml_statistics, chemistry, evidence | | |
| BBB and ADMET | ml_statistics, chemistry, evidence | engineering, qa, ux | |
| Docking | chemistry, structure, evidence | | |
| Molecular dynamics | chemistry, engineering, evidence | | |
| Protein or ligand preparation | chemistry, structure, qa | | |
| Viewer and molecular graphics | visualization, engineering, ux | | |
| Molecular representation accuracy | visualization, structure, chemistry | | |
| GPU acceleration and performance | engineering, visualization, qa | | |
| Scientific graphs and data presentation | visualization, ux, ml_statistics | | |
| Interface redesign | ux, visualization, qa | | |
| Scientific methodology | evidence, chemistry, ml_statistics | | |
| Bug investigation | qa, engineering, domain specialist | | |
| Cross-platform compatibility | engineering, qa, visualization | | |
| Release preparation | qa, engineering, ux | chemistry, structure, evidence | ml_statistics, visualization |

## Substantial changes

Use these steps within the [permanent build cycle](../docs/build-cycle.md). Record the specification and resolve advisory critiques before product edits.

1. **Understand.** Confirm the objective, current revision, existing behavior, architecture, scientific constraints, risks, acceptance criteria and useful roles. Preserve unrelated work. Confirm claims in the [handoff](HANDOFF.md) against source.
2. **Delegate.** Give each specialist a distinct question using [handoff.json](handoff.json). Specify the full revision, allowed read paths, input hashes, classification, permitted actions, time budget, expected deliverable, acceptance criteria and stopping conditions. A Git tree ID binds tracked inputs at that revision. Hash working inputs separately. Never include confidential content or paths. No recursive delegation.
3. **Investigate.** Use the concise result fields and omit empty optional fields. Separate observations, experimental evidence, assumptions, hypotheses, predictions, proposed work, completed commands, failures, unresolved questions and approvals required. Stop at ambiguity, unavailable evidence, access failures or unsupported scope and report the gap to the lead and researcher.
4. **Integrate.** Check findings against source, resolve conflicts and document dissent. Prioritize scientific correctness, data integrity, reliability, computational reproducibility, performance, user experience, visual quality and maintainability, in that order.
5. **Implement.** The parent alone makes authorized changes and runs checks. Keep runtime offline and development public or synthetic. The [operating rules](../AGENTS.md) and [scientific gates](../docs/validation.md) apply to every wave. Keep the 0.24 primary BBB decision until independent evidence and approval support a change.
6. **Verify.** Run `python tests/verify_phase1.py` at the repository root. Use other checks only within authorization. Retain all outcomes, exact commands, environment, skips, hashes and outstanding issues. An advisory investigation or a passing software check cannot validate a scientific claim.
7. **Document.** Update the handoff, relevant guides, architectural decisions and version records. Link the exact evidence without committing local study files, credentials or approval records.
8. **Request independent review.** Freeze the revision and follow the process below. Keep release and scientific promotion on hold while required evidence or authority is missing.

## Discovering profiles

Use the native role selector when available. If only generic native tasks are available, assign the role explicitly, give the task its repository profile path and hash, and require it to read and apply that file before investigating. Use the configured effort where supported. Record the actual method, dispatch and gaps. Such a task demonstrates explicit use only. Neither TOML parsing nor a task name proves automatic discovery. If native tasks are unavailable, record the limitation and perform only permitted lead work. Never simulate a dispatch. Never use this fallback for the independent reviewer.

## Independent decision

1. Freeze scope, primary sources, inputs, controls, thresholds, exact base and head before evaluating. Keep positive and negative controls separate from development. Follow [all scientific gates](../docs/validation.md), including historical project-specific holds.
2. Give the independent controller the exact revision, [verification command](../tests/verify_phase1.py), permitted scratch and prior evidence. It must run its own checks and retain its job ID, directory, log and outer exit. Only the independent controller may assign a fresh native Codex reviewer automatically after success.
3. Require a fresh context with no implementation participation. Use a host-enforced read-only source mount or account, isolated writable scratch, no credentials, no outbound access and no confidential mounts. Run checks in a disposable exact copy if the original is read-only. A reviewer with no authorized scratch reports INCOMPLETE. Inspect final diff, failure history, claims, controls, provenance, software regressions and independent reproduction.
4. Require evidence for PASS, BLOCK or INCOMPLETE. Every blocking finding needs a fix and a new review. Changes to revision, method, environment, data or scope invalidate sign-off. Only independent PASS can permit release. Scientific promotion additionally needs researcher approval. [Evidence contract and enforcement](../docs/workflow.md) apply.

Profiles express intent. They cannot restrict an inherited tool, sandbox or network policy. Keep untrusted code away from approving credentials. An independent authority verifies identity and signs only after checking original records.
