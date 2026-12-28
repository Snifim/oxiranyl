# Native Codex migration and verification

**Standing workflow for 0.28.0 and future builds** · Use native Codex specialist profiles for planning and critique. Use an independent controller for automatic post-check assignment to a fresh, isolated Codex reviewer. The repository contains a verifier. Missing independent evidence keeps release on hold.

## Routine development

Read the [map](../agents/MAP.md) and [handoff](../agents/HANDOFF.md). From the repository root with Git and an existing base Python 3.11+ installation, run

```sh
python tests/verify_phase1.py
```

The command captures the revision, dirty flag, OS, architecture, interpreter, dependency records and digests. It checks exactly ten profiles, the three-child limit, required specialist instructions, parent model inheritance, dependency declarations and Cargo version consistency. The signed review verifier imports the same expected role set. The [team guide](../agents/README.md) covers assignment waves and discovery limits. The verifier runs unittest discovery and CLI integration checks without site packages or provider opt-ins. Tests use loopback for local servers. Use a host with external network access denied and loopback permitted. Each run retains a new `build/verify-*/` with commands, exit codes, failures, both archived sources twice, JSON and Markdown, SHA-256 digests and `evidence.json`. Nonzero exit or an absent final record invalidates the run. Preserve partial directories. Local test success is never a controller result.

The fixture hashes and normalized JSON expectations are frozen from revision `05dbea1a7e80c90db6123408323199a914efbbf9`. Only the separately verified interpreter version is omitted from the normalized comparison. The raw reports must match across reruns with the same interpreter. Changes to expectations, required tests or the optional skip set require review. The suite covers negative inputs, output protection, recovery, numerical controls and review failures. The opt-in chemistry, model and public API tests remain skipped. Use `--native` only with a trusted checkout, existing Rust tools and cached dependencies. That adds locked offline Rust tests. It neither installs dependencies nor authorizes ignored hardware tests. Record platform-specific evidence separately.

The hosted **Offline software validation** job runs on pull requests and pushes to main, codex/native-workflows and codex/integrated-research-0900. It uses the existing Ubuntu interpreter without adding dependencies. Retain the evidence record, command log and two copies of each named synthetic fixture and its reports per software run. On successful pushes to the integration branch, also retain the [unsigned request and rehearsal](controller-handoff.md) for the external controller. The runner also uses its working directory for temporary files. This job has read-only repository permissions and supplies software evidence only. It does not run the Apple Silicon installer or the independent review process.

## What changed

| Responsibility | Previous state | Transition |
|---|---|---|
| Runtime | No external orchestrator imports or services in the checkout | Unchanged. No runtime dependencies added |
| Startup | References to ignored, absent `.agentctl/` files | Two tracked documents in `agents/`. No controller state needed |
| Coordination | Parent plus three profiles tied to existing assignments | Ten profiles including eight advisors. At most three concurrent specialists. The parent writes and selects investigators proactively |
| Verification | One worker script, two fixtures twice, text log, separate manual records | Same command, pinned expected values, per-run machine evidence, automatic CI, optional native checks |
| Independent decision | Automatic independent review after controller success | Separate assignment, signature and revision verification. No self-issued approvals |
| CI | One installer workflow, no review condition on upload | Software validation on pull requests and selected pushes. Installer distribution requires an independent check on the exact commit |

The audit covered tracked project instructions, agent definitions, shell and Python tools, workflow files and validation records. Only the root AGENTS.md applied. No accessible controller installation, job queue, assignment transport or automatic review integration was found in this checkout. Legacy mentions in [review history](review.md), [validation records](validation-library.md), [decisions](adr/README.md) and [research notes](../references.md) remain historical evidence. No software or controller data was removed. [Team rules](../agents/README.md) replace repeated routing instructions. A native role description cannot create an independent assignment.

[OpenAI’s subagent manual](https://learn.chatgpt.com/docs/agent-configuration/subagents) documents project role TOMLs, reasoning effort, inherited capabilities and concurrency limits. [Project config](https://developers.openai.com/codex/config-reference/) depends on project trust. At migration the inspected CLI reported 0.177.4, deprecated multi_agent enabled and multi_agent_v2 disabled. These local observations supersede no historic measurement. Role declarations and the CLI settings command were checked. Launch and routing in a fresh trusted session remain unverified. No account settings were changed. The project does not depend on recursive spawning, an undocumented depth key or a child sandbox override.

## Ten-profile check on 26 December 2026

On 0.25.0 the lead dispatched eight read-only specialist tasks in three successive waves. Each used its repository TOML by explicit instruction and confirmed the profile manifest. The generic native task interface exposed task name, message, context, model and effort options. It exposed no profile-name argument. The installed CLI 0.177.4 also rendered that interface in an isolated local prompt inspection. A successful startup config check and passing profile tests demonstrate configuration parsing only. Automatic registration by name remains unverified. Explicit assignments worked without restarting this session.

If a host needs a project reload to refresh its catalog, verify the catalog in a fresh trusted session and confirm the selected role on a harmless read-only task. Do not assume that a reload enables role selection. Never probe the reviewer by dispatching it. The [current handoff](../agents/HANDOFF.md) records actual activity. The dated audit and review histories preserve their earlier configuration.

## Command boundaries

| Operation | Control |
|---|---|
| Routine check | Fixed commands and fixed inputs. No dependency setup, downloads, model work, new docking or dynamics |
| Dependency setup, coordinate retrieval, model fitting, simulation | Separate fresh authorization. Keep `benchmarks/setup.py`, model builders, docking workers, optional Mac integration scripts and `native/macos/package.sh` out of routine checks. They can install, fetch, execute tools or change files |
| Authorized saved-data benchmark | Only `python tests/review_gate.py benchmark` with an expiring researcher signature on the exact revision, script hash and scope `saved-public-pose-audit`. This runs only the existing pinned, offline [pose audit](../benchmarks/pose_audit.py) with no arguments. It refuses an existing output directory. Retain the signed ticket and `build/audit-<revision>/`. No generic command or input path is accepted |
| Release and scientific promotion | Separate verified decisions. No agent holds a signing key. Read-only code review, isolated scratch, external identity control and trusted policy enforcement are mandatory |

Use a host-enforced public-only checkout without private mounts, credentials or outbound access. A script cannot prohibit direct shell execution or stop someone replacing files. Review candidate code before running it. Keep signing, the durable job ledger and deployment outside the development host. The controller must consume benchmark approvals once across hosts. Local directory reuse protection alone is insufficient.

## Evidence contract

The trusted operator invokes `python tests/review_gate.py release` or `python tests/review_gate.py science` in a clean checkout. Use a separately approved verifier and immutable, independently provisioned evidence on the controller. Do not grant secrets or trust an edited verifier from a pull request. Exit 0 accepts the specified purpose only, 1 blocks and 2 marks missing or incomplete evidence or invalid usage. Any other error blocks. A software release cannot authorize a study.

Store the records outside Git under `build/attestations/<40-character HEAD>/<purpose>/`. Never commit approval evidence into the revision it approves. Use plain files and directories. Do not use links.

- `decision.json` is one JSON object. All purposes require integer `schema` 1, `purpose`, `revision`, a specific `scope` and timezone-aware ISO `expires`. The benchmark ticket additionally requires `approved` true, `researcher` and `script_sha256`. The controller must verify fresh permission before running the worker.
- For release or science, include `base` as the reviewed ancestor SHA, `diff_sha256` over the raw bytes of `git diff --no-ext-diff --no-textconv --binary --full-index BASE HEAD`, distinct `implementer`, `controller` and `reviewer` identities, `assignment` equal to `codex-automatic`, separate `job_id` and `review_id`, `fresh_context` true, integer `outer_exit` 0, `verdict`, `unresolved` and `review`. The latter maps final_diff, implementation, science, controls, regressions and reproduction to their verdicts. All must pass with no unresolved findings. Use uppercase PASS, BLOCK or INCOMPLETE. IDs use lowercase letters, digits, underscore, dot or hyphen and begin with a letter or digit.
- Retain two separate complete run directories as `controller/` and `independent/`. Include the two raw evidence.json SHA-256 digests in that order in `runs`. Use the same interpreter version, dependencies, flags and platform-specific expectations. Run from fresh isolated scratch. Verify provenance and independent execution in the job ledger. Different timestamps alone cannot establish independence.
- The `files` object maps `controller.log` and `review.md` to their byte hashes. The reviewer must examine the complete change, logs, implementation, limitations, regressions, primary evidence, failures and independent reproduction. Include platform-specific check evidence and exact artifact hashes in the signed record where applicable. Stop on dissent or ambiguity.
- For science, also bind `protocol.md`, `sources.md`, `controls.json`, `uncertainty.md` and `researcher.md` in `files`. Include the distinct `researcher`, `approved` true and a `gates` object with chemical_identity, receptor, covalent_model and benchmark verdicts. Require explicit adjudication of scope and applicability by the independent reviewer and researcher. No gate may be silently omitted. Apply the complete [validation requirements](validation.md). File hashes cannot assess scientific adequacy.
- Each required authority signs identical decision bytes using [OpenSSH detached signatures](https://man.openbsd.org/ssh-keygen) with namespace `oxiranyl-ROLE-v1`. Retain `controller.sig` and `reviewer.sig` for release, add `researcher.sig` for science. Only `researcher.sig` applies to the benchmark ticket. Signers are independent custodians of the actual records. Never let an author or agent sign on their behalf.
- A POSIX administrator independently provisions root-owned, non-group/world-writable `/etc/oxiranyl/allowed_signers` (physical `/private/etc` on macOS) and protected parents. Use one line per principal in the form `ROLE/id ssh-ed25519 BASE64_PUBLIC_KEY`. No duplicates, comments, wildcards or shared keys. Use a distinct person per role and verify all contributors against authenticated identities. A local name cannot prove a person’s identity. Missing trust, signatures or artifacts fails closed. No keys were provisioned by this migration.

## CI and remaining controls

The [software workflow](../.github/workflows/validation.yml) uses an existing runner interpreter and read-only checkout. It retains synthetic evidence for 14 days. Runtime inspection requires no external service. The [Mac workflow](../.github/workflows/macos.yml) checks the approved App ID, name, exact SHA, status, conclusion and expiry before artifact upload. Missing approval blocks distribution, including manual workflow dispatch. This is a distribution check on the source revision. Artifact identity still requires a recorded build checksum.

On 17 December GitHub reported main unprotected with no required checks. Repository code alone cannot protect direct pushes. Before relying on this process, an administrator must install or connect an independently controlled verifier, set `OXIRANYL_REVIEW_APP_ID`, and require the software job and the trusted App’s `oxiranyl/release` check. Require independent PR approval, dismissal of stale approvals, protected workflow changes and no bypasses. Require approval on the actual merge revision before distribution. The external App must publish [a check run](https://docs.github.com/en/rest/checks/runs#list-check-runs-for-a-git-reference) only after verification and set its external ID to `oxiranyl-release-v1/<SHA>/<expiry Unix seconds>`. Invalidate it immediately on revocation or changed evidence. Pin the [expected GitHub App in branch rules](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-protected-branches/about-protected-branches). These external controls remain pending. Until then, a trusted human custodian must hold distribution and scientific promotion. No green workflow can substitute for reviewer judgment.

## Cutover and rollback

Demonstrate a native fresh-context reviewer in an isolated host, protected identity separation, automatic post-controller assignment, independent reruns, rejected negative controls, signed evidence and revocation on a nonproduction revision. Obtain explicit researcher authorization before changing independent review routing. Preserve previous review records and holds.


Official documentation accessed 17 December 2026.
