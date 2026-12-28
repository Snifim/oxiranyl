# Hosted evidence intake · specification for the operator

Development base 5ddf1afc0bf940361ab8827dd6dac2ab167840b0, tree 31e66fdb05d3f179d1c5a717e4726fc67a642d68. Operator tooling is isolated from the installed app. No app or data migration, new permissions, release decision or scientific work. The lead owns implementation. Native engineering and QA provided read-only advice and remain INCOMPLETE for release.

1. Priority 0. QA intake099 found a second hosted result that a copied controller job could reuse. The external controller must supply independently authenticated metadata for the successful push, latest attempt, unique artifact, source and workflow. Reject overlap of either hosted evidence file or log with the fresh run. Keep the real base, controller job ID and exit code independent of any artifact contents.
2. Priority 0. Engineering intake099 found that the original directory name matters to log verification. Accept one bounded ZIP with exactly the expected records in private scratch. Use the trusted digest, filenames, checksums and file inventory. Match each original pair together and keep all hosted bytes apart from the fresh worker.
3. Preserve the existing CI rehearsal. Replace the manual prepare command with one requiring the complete archive. Add a separate archive rehearsal that cannot mark a job assigned or approved. Test failures, malformed and ambiguous inputs, swapped attempts, replayed files and successful disposable rehearsals. Preserve opt-in holds, no live routing, no credentials and no protected settings. The operator must separately audit the verifier before trusting it.
4. Rollback stops intake. Do not revert to accepting a single hosted folder. Keep the original archives and event logs. Drafts, passing CI, local rehearsal and the absence of an operator can never authorize deployment.

## Using the adapter

Read [the host setup](controller-handoff.md) first. Run from the verified mirror in isolated scratch. Only an independently approved operator may use the pending queue. Store a captured archive and a separate JSON metadata file in protected storage outside that mirror. Treat both as untrusted until the operator has authenticated the event and the original artifact. The adapter cannot establish freshness or authenticity by itself.

| Metadata fields | Supplied independently by the host |
|---|---|
| repository, workflow, ref, event | Repository full name, path to the approved validation workflow, full branch ref and push event |
| revision, tree, workflowSHA256, roster | Full commit ID, Git tree ID and lowercase SHA-256 digests of the approved workflow and test roster |
| run, attempt, latestAttempt | Positive integer run ID, attempt and independently confirmed latest attempt |
| status, conclusion | Completed workflow with successful conclusion. Values are `completed` and `success` |
| artifactId, artifact, size, digest | Positive integer artifact ID, exact artifact name, byte length and `sha256:` followed by the lowercase digest of the original ZIP |
| unique, expired | Boolean true for the sole matching artifact of that run and attempt, false for expired |

Use the [prepare command](controller-handoff.md) with `rehearse-archive` in place of `prepare` to exercise the complete reader without emitting a pending item. The older `rehearse` command only tests two runs inside CI. Production intake no longer accepts a single directory. Operator code and its supporting verifier modules must be separately pinned before use. For an older candidate, the approved archive adapter and handoff files can be supplied together from an external directory. Load only approved dependencies from the exact clean verifier mirror. Never grant signing or scheduler credentials to the process.

The adapter accepts the current flat artifact layout with the two JSON documents and two 14-file records. Preserve both original verify directory names. Input limits are 2 MB for the ZIP, 1 MB per regular member, 6 MB expanded in total and 4,096 bytes for each envelope. A workflow layout change requires verification before enabling intake. No fallback to permissive extraction is supported. Retain full raw inputs and output, including failures. Check the latest event, job identity, authorization, artifact ownership and revocation again immediately before the external host atomically enqueues a pending item. Never dispatch from a rehearsal. Unavailable evidence or an unexpected exit keeps the release closed.

## Recheck

Engineering intake099b identified an input that might grow while reading. Check the opened handle and cap each read. QA intake099b identified mutable fixture metadata, insufficient stale event coverage and missing pending-mode controls. Use independent in-memory dictionaries and exercise both modes only with invented events. Check all authority flags remain false. Native advice provides no release authority. A local test ZIP cannot confirm the hosted layout. No independent service has been provisioned.
