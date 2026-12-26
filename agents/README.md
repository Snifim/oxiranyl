# Native Codex team

Start with the lead in the parent session. Routine edits and software tests need no delegation. The parent may directly assign up to three concurrent read-only native Codex specialists without Glass. Apply the corresponding profile to each assignment. The lead integrates findings. No specialist can authorize scientific work or approve a release. If that person or capability is unavailable, record the gap. Keep the release gate closed. Never manufacture an assignment.

| Profile | Area | Deliverable |
|---|---|---|
| [lead](../.codex/agents/lead.toml) | Lead | Own the plan, write changes, resolve conflicts and collect evidence. A spawned lead is advisory. |
| [chemistry](../.codex/agents/chemistry.toml) | Chemistry | Identity and physical assumptions, atom mapping, method limits and controls |
| [structure](../.codex/agents/structure.toml) | Chemistry | Assemblies, coordinates, experimental uncertainty and site integrity |
| [evidence](../.codex/agents/evidence.toml) | Evidence | Primary citations, access, distinct endpoints, applicability and uncertainty |
| [engineering](../.codex/agents/engineering.toml) | Lead | CPU and GPU errors, resource limits, portability and regression risks |
| [ux](../.codex/agents/ux.toml) | Lead | Reproduction steps, readability, accessibility and interpretation risks |
| [reviewer](../.codex/agents/reviewer.toml) | Automatic Glass reviewer only | Independent blocking decision on the frozen revision |

Use the smallest relevant set. Give each read-only investigator one nonoverlapping question, paths, input hashes, approved actions, time budget, acceptance criteria, expected result and stopping conditions. Parallelize independent questions within the three-specialist limit. No recursive delegation. Use [handoff.json](handoff.json) and omit empty optional fields in messages. Report conflicts with evidence to the lead and researcher. Keep unsuccessful runs.

The profiles inherit the parent model. Medium effort suits focused evidence extraction and interaction checks. Higher effort suits chemistry, structural uncertainty, numerical reasoning and review. Use a supported model and effort on the host. The project requests at most three concurrent children. No client feature toggles are required to run the routine command.

## Independent decision

1. Freeze scope, primary sources, inputs, controls, thresholds, exact base and head before evaluating. Keep positive and negative controls separate from development. Follow [all scientific gates](../docs/validation.md), including historical project-specific holds.
2. Give the existing Glass controller the exact revision, [verification command](../tests/verify_phase1.py), permitted scratch and prior evidence. It must run its own checks and retain its job ID, directory, log and outer exit. Only Glass may automatically assign review after success.
3. Require a fresh context with no implementation participation. Use a host-enforced read-only source mount or account, isolated writable scratch, no credentials, no outbound access and no confidential mounts. Run checks in a disposable exact copy if the original is read-only. A reviewer with no authorized scratch reports INCOMPLETE. Inspect final diff, failure history, claims, controls, provenance, software regressions and independent reproduction.
4. Require evidence for PASS, BLOCK or INCOMPLETE. Every blocking finding needs a fix and a new review. Changes to revision, method, environment, data or scope invalidate sign-off. Only independent PASS can permit release. Scientific promotion additionally needs researcher approval. [Evidence contract and enforcement](../docs/workflow.md) apply.

Profiles express intent. They cannot restrict an inherited tool, sandbox or network policy. Keep untrusted code away from approving credentials. An independent authority verifies identity and signs only after checking original records.
