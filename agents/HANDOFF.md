# Active handoff · 26 December 2026

Check the branch, revision, working changes and [map](MAP.md) before resuming.

## Team expansion and assessment before 0.26.0

**Scope and identity.** The baseline on `codex/bbb-evidence-0250` is `d5cadc2d206190c1911cebc2edac502acf6244fe`, tree `cc4d53d7022c3965d038d1e46c6f683321b1ee75`. Cargo and the Mac plist agree on 0.25.0 build 51. Only workflow instructions, new specialist profiles, documentation and software verification changed. Preserve unrelated local files. The [roadmap](../docs/roadmap-025.md) is proposed work.

**Observed dispatch.** The parent used generic native tasks with explicit profile reads. The SHA-256 of the 13-entry assignment manifest was `9f2420657a1c4bb2e3b4d202f148263c255afd88759989000bfd714cd192600b`. Recreate it from the project root with `shasum -a 256 AGENTS.md agents/README.md agents/handoff.json .codex/agents/*.toml` in filename order. The ten profiles inherited the parent model. The parent used the session default and requested each specialist's declared effort. No automatic role registration or runtime effort introspection is claimed. The installed CLI's isolated startup check succeeded. Its prompt exposed the generic spawn interface without a profile selector. See [discovery limits](../docs/workflow.md#ten-profile-check-on-26-december-2026).

| Wave | Explicit native tasks completed | Findings from tracked source or saved evidence |
|---|---|---|
| 1 | ml_statistics, chemistry, evidence | Calibration and deferrals, source-level separation, ligand mapping, stereo checks, conflicting identity and provenance |
| 2 | engineering, qa, structure | Progress and payload limits, cancellation, recovery and save paths, ensemble alignment and assembly scope |
| 3 | visualization, ux | Picking versus clipping, reference bond offsets, data context on export and navigation, calibration readability |

**Execution and exceptions.** The lead inspected the listed project instructions, working status, source and profile consumers. All investigators reported the assigned manifest checks. The visualization task paused when it saw the expected map edit and completed its follow-up against frozen Git objects. No task acted as independent reviewer. Local evidence is in `build/team-025/`. On macOS arm64 with Python 3.14.10, `python -B -S -m unittest discover -s tests -p test_workflow.py -v` passed 12 checks. The initial `python tests/verify_phase1.py` retained two denied loopback binds in `build/verify-3klhxvc7`. A shell wrapper also used a read-only zsh variable after that run. With localhost permitted the same command passed 99 tests and skipped 17 optional checks in `build/verify-fj0reorp`. Both synthetic inputs reproduced twice. This was a working-tree run. Use the exact clean revision and its separate evidence for handoff. Do not place a signature or approval in the candidate commit.

**Interpretation.** The code risks are static findings pending reproduction. No new experimental evidence, model training, evaluation, performance measurement, simulation, coordinate retrieval, GPU rendering, external source retrieval, dependency change or installation occurred. The existing 0.24 decision, CP-17, 9SDR, SAR, noncommercial and other scientific holds remain unchanged.

**Pending.** No accessible Glass controller or independent decision was available. Release and scientific promotion remain INCOMPLETE. Provide clean-revision evidence to the authorized controller when available. Only Glass may assign independent review, and scientific promotion also needs researcher approval. Begin future work from the [team workflow](README.md) and require fresh permission for scientific operations.

## BBB development candidate 0.25.0

**Observed.** Branch `codex/bbb-evidence-0250` started at `7e3e07e`. Routine native delegation is enabled at `81c64cf`. Chemistry, evidence and interface specialists provided read-only findings. The parent wrote the changes. Glass retains automatic independent review. No controller or approval is claimed.

**Executed.** The approved public data work used the [frozen plan](../docs/bbb-025-plan.md), [input hashes](../benchmarks/bbb-sources.json) and [report](../benchmarks/mac-bbb-025.json). Local evidence lives under `build/v025`. Initial access failures, malformed rows, RDKit warnings and two non-identical calibrator hashes were retained. A fixed reduction order produced identical fit3 and fit4 outputs. Synthetic packaging checks and Apple M5 render checks covered the three BBB views. The first sandboxed software run could not bind loopback. The permitted loopback run passed. No private studies, receptor downloads, docking or dynamics.

**Predictions and limits.** Read the [user guide](../docs/bbb-025.md). The calibrated candidate made five fewer false-positive calls on a previously examined cohort. A prospective advantage is unproven. Further work requires verified negative data, external evaluation and additional scientific approval. The 0.24 predictor remains the primary call.

**Pending.** Retain a frozen verification report on the exact published revision. Return it to the authorized controller when available. Keep scientific promotion and distribution INCOMPLETE until the independent gates pass.

## Historical pocket tools candidate

**Integration.** The development branch `codex/pocket-tools` joins native workflow revision `9d3d86f00413bd3168e3c78a27e29d9b5c71f6f7` and viewer revision `d507d28c166c611a1ac887c1b4ba898c6939c175`. See [methods, controls and usage](../docs/pocket-tools.md). No new Glass assignments or independent reviewer available. INCOMPLETE for release and scientific promotion.

**Executed by lead.** Apple Silicon development checks used the existing Rust 1.100.1 and Python 3.14.10. The working tree passed `python tests/verify_phase1.py` in `build/verify-ehyzojwf` with 77 passes and 17 optional skips. Both fixtures matched twice. The final working native suite used `cargo test --offline --locked --release --target aarch64-apple-darwin --manifest-path native/Cargo.toml` with 93 passes and three ignored. The capture flag `--check-093` produced nine isolated Metal renders in `build/pocket-tools/candidate`. Logs under `build/pocket-tools` retain earlier compile failures from shadowed local bindings, corrected before these checks. The block 0.1.6 dependency still produces a future compatibility warning. The first push dry run lacked terminal Git credentials. Use the connected repository and verify object identities.

**Limits.** The calculations exercised synthetic software controls. Renders used saved public and synthetic examples only. No docking, simulation, coordinate retrieval, private data, model evaluation, new dependencies, installer or scientific validation. No scientific predictions. The [dynamics proposal](../docs/dynamics-feasibility.md) is an assessment only.

**Next.** Check the exact GitHub head and capture a fresh routine report for that revision. Use the existing controller for independent review when available. Do not treat a local PASS as release authority.

## Earlier migration evidence

Migration base is `05dbea1a7e80c90db6123408323199a914efbbf9`. The [viewer candidate](https://github.com/Snifim/oxiranyl/commit/d507d28c166c611a1ac887c1b4ba898c6939c175) lives on a separate branch. Neither branch approves the other.

**Observed.** The local CLI was 0.177.4. No tracked Glass controller or accessible assignment state was found. No new specialist or reviewer was dispatched. Repository settings reported no required checks on main. The lead added native role profiles, a bounded routine validator, separate verification of approvals and workflow definitions. See [migration details](../docs/workflow.md). Independent review is INCOMPLETE.

**Executed by the lead.** On macOS arm64 with Python 3.14.10, `python -m unittest discover -s tests -v` and `python tests/verify_phase1.py` passed 66 tests with 17 optional skips on the base. The migration suite passed 75 with the same skips. The working candidate also passed 81 native tests with three ignored using `--native` and Rust 1.100.1. The compiler warned about future compatibility of block 0.1.6. Both synthetic inputs were archived twice and both raw reports were identical before and after. Local baseline is `build/verify-ld9otcbt` and the native run is `build/verify-o9jf5j3c`. Input and expected normalized report hashes are in [the validator](../tests/verify_phase1.py). The CI artifact records its own exact revision. Do not treat worker records as controller evidence.

**Failures and controls.** An initial lint failure exposed an implicit assignment rule. Direct Mac tests also detected the system temporary-directory alias. Both were corrected. [The first Linux CI run](https://github.com/Snifim/oxiranyl/actions/runs/50178157009) exposed a one-step difference in compound 50’s calculated log ratio between math libraries. The regression now independently computes 64-digit decimal logarithms of the binary inputs. The saved report must match the rounded reference exactly. Each runtime log must match it or an immediately adjacent float. Other fields still require equality. Production calculations and saved data are unchanged. Negative tests cover stale or incomplete decisions, changed artifacts, missing approval, role reuse, disallowed commands and incorrect CI issuers. No authentic decision, credential or production authority was created.

**Scientific scope.** No new observations on molecules, hypotheses tested, predictions or validated conclusions. Existing [validation gates](../docs/validation.md), [experimental discrepancies](../docs/validation-summary.md), 9SDR restrictions and [review history](../docs/review.md) remain in force. Model installation or evaluation, new docking, simulations and coordinate retrieval require fresh approval.

**Pending.** Run the routine command on the frozen candidate, retain the exact evidence, and use the existing authorized controller for independent review. Only Glass can assign the reviewer. Confirm trusted native profile loading and demonstrate protected review and negative controls before requesting permission to retire any Glass function. The administrator must configure the verifier, independent identities and branch rules. Keep release and scientific promotion blocked.
