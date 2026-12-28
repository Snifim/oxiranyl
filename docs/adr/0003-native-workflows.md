# 0003 Native development and external review

17 December 2026 · Proposed cutover. Routine tooling implemented on the migration branch. Independent decision pending.

Use the existing Python entry point for repeatable work, a single Codex writer and role-specific read-only briefs for judgment. Keep approval outside the candidate checkout. From 0.28.0 onward the [build cycle](../build-cycle.md) uses native Codex advisors. An independent controller automatically assigns a separate reviewer after checks pass. Do not give a model signing authority. Require signed evidence, a clean revision and explicit researcher approval for promotion. Preserve the [initial decision](0001-offline.md), including its two-reviewer condition for the deferred 9SDR audit.

A new scheduler would duplicate the host and increase the attack surface. Native role files alone cannot guarantee independence or prevent unauthorized commands. An externally controlled verifier and human custodian retain that responsibility. See [migration, limitations and rollback](../workflow.md).
