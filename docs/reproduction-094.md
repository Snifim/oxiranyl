# Preparing a development handoff after 0.94.0

The installed Mac build 59 comes from `678f237b5e06133b5e078cb66773ee072c48e252`. These extra tools belong to a later software revision. Test that revision in its own clean checkout. Keep the earlier candidate and its records separate. Neither a local repeat nor its JSON can authorize scientific use or a release.

## Check all offline software tests

QA identified a gap in relying on a passing count. An unrelated test could replace a missing regression. The [manifest](../tests/standard_suite.txt) lists the exact 158 passes and 17 opt-in tests in the clean build 59 log, plus five required controls for the inventory and discovery checks. Changes to these entries require review. The test runner never regenerates this list.

The ordinary command invokes discovery with site packages disabled. It verifies test names, duplicate entries and which tests are marked optional. A site-enabled discovery checks identity only because additional dependencies can enable optional tests. The development inventory also checks the actual logged outcomes from the standard run. A dynamic skip, a changed identity, a missing result or a replacement test blocks that inventory. The existing independent review process retains its own requirements.

From the repository root in a clean, isolated checkout with loopback and the existing Python interpreter, run the following twice.

```sh
python tests/verify_phase1.py
```

Retain each printed directory and every failed attempt. Use the exact published commit and both directories in chronological order.

```sh
python -B tests/development_packet.py build/verify-FIRST FULL_COMMIT \
  --base 678f237b5e06133b5e078cb66773ee072c48e252 --repeat build/verify-SECOND
```

The comparison requires matching test identities and outcomes, interpreter, platform, dependencies, source tree, binary patch digest, claim sources and all fixture bytes. Both run records, logs and timestamps must be distinct. The tool checks the complete Markdown wrapper and JSON encoding as well as the embedded content. It fails if the recorded log changes between ledger verification and parsing. The optional native suite has extra commands and belongs in a separate record.

QA also flagged a possible log change between reads, iterator consumption during skip checking and insufficient discrimination between duplicate and incomplete manifests. The controls cover all three, including a valid CRLF manifest and a changed log whose parsed results would otherwise agree.

## Transfer for independent verification

Give the authorized controller the full base and proposed revision, Git tree, full-index patch digest, manifest and run digests, platform and dependency record, original evidence directories, and failure history through the approved channel. Keep local paths and operational details out of public uploads. Require an independent reproduction from reviewed source and a separate automatic assignment under the [evidence contract](workflow.md). Two runs by one implementer cannot establish independence or prove when a study was blinded. A controller or researcher must not accept a local flag in place of an independent decision.

Review the [eight open claims](../benchmarks/readiness-094.json) separately. The [study plan](evidence-094.md), [assay criteria](sar-protocol.md), [BBB protocol](bbb-026-protocol.md) and [validation requirements](scientific-validation.md) remain unchanged. Missing data rights, unresolved chemistry, incomplete evidence or outstanding review keep the affected claim on hold.
