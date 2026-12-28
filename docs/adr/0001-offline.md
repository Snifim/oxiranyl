# 0001 Offline inspection
Accepted 2026-12-15 by lead for implementation. Independent review pending.

## Context and decision

Researchers need reproducible local inspection without services. Use Python argparse, pathlib and one JSON model embedded in Markdown. This keeps the runtime dependency-free and limits checks to a narrow V2000 subset. An installed command requires a packaging backend.

## Alternatives and consequences

Use the current [independent review process](../workflow.md) outside the runtime. The [framework comparison](../../references.md#literature-and-software-screening) records provider, licensing and reproducibility costs. Manual review remains necessary for chemical identity. Require both formats to reproduce byte-for-byte for identical filenames, bytes and interpreter. Block the [9SDR audit](../../references.md#first-benchmark-and-backlog) until parser review and access approval. Require two reviewers, zero unexplained graph differences and rejection of the mismapped control before proceeding.

A notebook adds state and manual steps. Snakemake adds installation cost for one operation. Revisit a workflow engine when multiple dependent jobs require caching and restart. Agent frameworks introduce tool and data governance requirements without demonstrated benefit for deterministic intake. See [review gates](../../references.md).
