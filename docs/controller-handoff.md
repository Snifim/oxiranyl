# Preparing the independent release review

## Design record

Base d6f978605c7706ca72e6741517526bb019a63545, tree a721306e2b28230ee589c81e2cb26424e4366ef0. Static advisory work used the same tree locally. This is a review tooling change. Application code and independent authority remain unchanged.

1. A successful development branch software run should produce a small unsigned request. Bind repository, revision, tree, workflow run and attempt, roster, pinned inputs, job log and evidence. Retain it with GitHub's existing software artifact. No privileged workflow, secrets or permission changes. Never publish an approval from candidate code.
2. For an independently administered controller, provide a standard-library intake step. Require externally verified job metadata, independently selected base and head, the exact clean source mirror and a fresh controller software run with captured outer exit. On success emit a deterministic work item for the host's automatic assignment queue. Rehearsals must stay visibly ineligible. No dispatch from this checkout, no reviewer choice, signature creation, model evaluation or scientific authorization.
3. Engineering controller098 called out untrusted repository code, short-lived CI evidence, incorrect branch substitutions, replay and dirty workers. Keep authenticated triggers, immutable job storage, atomic deduplication, isolation, reviewer scheduling, identity and signing outside the candidate. Use the job's actual tested revision. Never infer a successful external delivery.
4. QA controllerQA098 identified placeholder dependency declarations, ambiguous file inventories, hard-linked files, identical logs, invalid timestamps and extra blocking verdicts. Tighten evidence verification. Retain invalid, missing and failed controls. Test ordinary software records, altered requests, simulated failures and a separate Mac rehearsal. Neither adviser grants approval.

Rollback disables unsigned request ingestion and preserves the existing independent release hold. Existing evidence must meet the current review requirements. Reproduce missing evidence from a frozen revision, never edit signed records. No app replacement or data migration is involved.

## What now runs on GitHub

On a successful software run for a push to `codex/integrated-research-0900`, the existing read-only validation job retains an unsigned `review-request.json`. The request identifies one revision, workflow, Git tree, run, attempt, roster, log and evidence file. A second local run rehearses intake and records `rehearsal.json`. Its immediate parent base exercises the protocol only. No person is assigned. A repeated run in the same job provides no independent evidence.

Accept only a completed **successful** trusted workflow run. GitHub also retains partial artifacts on failure. A green check only covers the software job. The Mac application has a different inventory from the test worker. Approval for a source revision does not identify a package built from another revision.

## One-time setup for an independent operator

The repository owner can nominate a lab software custodian or research computing team independent of the implementation. The operator controls the queue and must arrange a separate reviewer identity and fresh isolated review environment. No credentials or private laboratory data belong in this repository. No administrator should install unreviewed code with release or signing permissions.

1. On a separately managed host, configure a read-only receiver for completed GitHub Actions runs. Authenticate the event with the operator's service and confirm the run and artifact against GitHub. Check repository, workflow path and independently approved workflow contents, push ref, exact SHA, attempt, actor, final outcome and artifact digest. Reject stale, foreign, superseded, duplicate or ambiguous events. Archive the original run and artifact before the 14-day deadline. Keep the untouched ZIP and independently generated metadata in trusted operator storage. The [archive adapter](controller-archive.md) handles the file inventory in private scratch. Never execute artifacts.
2. From the trusted ledger, choose the last reviewed base and tested head. Prepare a full-history clean mirror at that exact head. Validate the independent verifier pins and the test roster against the operator's approved versions before running any command. Keep candidate code in unprivileged scratch with no credentials, confidential mounts or external network. Allow only the required loopback tests. Use a separate service for dispatch. Archive the received evidence outside the checkout. The archive adapter identifies both the original hosted folder and the rehearsal. Neither is eligible as the fresh run.
3. In fresh scratch run `python tests/verify_phase1.py` and retain the unmodified output directory, log and actual outer exit status. On failure stop. Transfer its frozen result into the operator's matching read-only verifier mirror at the same relative `build/verify-*` path. Keep complete separate copies with no shared hard links. The verifier environment must match this controller run. Run the following command only inside the isolated environment with approved code and trusted host-supplied arguments.

```sh
python -I -B -S tests/controller_handoff.py prepare \
  --archive "$ARCHIVED_ZIP" --metadata "$VERIFIED_EVENT" \
  --result "$LOCAL_RUN" --outer-exit "$WORKER_EXIT" --job-id "$JOB_ID" \
  --run-id "$RUN_ID" --attempt "$ATTEMPT" --base "$REVIEWED_BASE" --revision "$TESTED_HEAD"
```

4. The adapter checks the exact clean source, ancestor, complete binary diff, both hosted records and the separate software run. It writes one unsigned JSON item only on success. Use the controller's actual exit status, trusted job ID and selected base. Never copy these values from an untrusted request. The adapter cannot authenticate an event, sandbox a process or establish who ran it. Reject malformed output, nonzero exit or any mode other than `pending`. Drop rehearsal output before it reaches the live ledger.
5. Once independent routing has explicit authorization, the external scheduler must atomically deduplicate by the work item's key, retain source and prior evidence, then automatically assign a fresh read-only reviewer with no implementation participation. Record delivery and acknowledgement against a distinct review ID. Retry with the same identity on delivery failure. Require independent reproduction and review of all six areas. No acknowledgement, no decision. Never use the two GitHub runs as the two signed runs.
6. Follow the [signed evidence contract](workflow.md#evidence-contract). A separately administered verifier must accept the exact signed decision before its GitHub App can report `oxiranyl/release`. Only the independent service needs permission to write checks. Limit installation to the intended repository, set the trusted numeric App ID and pin the required check to that App in branch rules. Test expiration, failure, stale revisions, revocation and a changed candidate on a nonproduction revision before activation. Keep the installer closed until then. Scientific promotion requires its own evidence and researcher signature.

## Recheck and limitations

The engineering recheck identified unverified hosted hashes and a potential collision between rehearsal and live delivery. Intake now verifies both original files and fixture digests, and keeps the two key spaces separate. QA found that a Cargo command without test results could be mistaken for a completed native run. Require explicit completion, no failures, accounted-for identities and matching outcomes for the current single binary. A new target or a different test harness needs a reviewed parser. The UTC timestamp check allows five minutes of clock skew. A local test originally used a linked temporary path and the old log fixture omitted the output directory. The corrected tests use a resolved path and cover both valid and missing original directory names.

No controller host, trusted signers, reviewer transport or repository administration is created by these tools. The local rehearsal and GitHub job cannot lift a release hold. Neither sends a message to a reviewer.
