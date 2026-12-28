# Project records and recovery · 0.99.2

## Exporting the registry

Registry CSV keeps signed numbers such as negative formal charge and cLogP numeric. Text that can resemble a spreadsheet formula stays quoted with a protective apostrophe. Use the new final column `recordNumber` to match the record shown in the app and study reports. The existing `record` column starts at zero for compatibility. The first structure has record 0 and recordNumber 1. For earlier spreadsheets, export again from the saved project. Do not strip apostrophes indiscriminately.

## Recovering an earlier version

Back up the registry before making changes. See the [backup guide](evidence-098.md). In My Projects, choose an earlier revision in project options. Review both version numbers. Confirmation appends a copy and keeps the original versions. Refreshing to a different revision clears the confirmation. If another window writes after you select a version, refresh and review it again.

A checksum can match a malformed record. Recovery and backup check the project structure, source and parent links, observation identities and historical fields. Missing or damaged source bytes stop recovery. This does not rederive a graph, validate the chemistry or prove that a report is scientifically correct. If recovery fails, keep the original folder and check an independent backup before doing anything further. Never repair a checksum manually.

## Cancelling long reads

Cancel project task discards a pending comparison, measurement preview, research report, study report or snapshot export, even if a successful reply is already queued. It cannot retract a file already saved. No storage format changed. The current development environment remains limited to public or synthetic inputs.
