# Oxiranyl 0.26.0 · Mac guide

Build 52 is a local development candidate. Use public or synthetic inputs. Independent release review is pending.

## Keep the right molecule in view

1. Choose **Molecular Workspace → Open structure** and select a MOL or SDF file. Try `examples/pair.sdf` for a two-record practice file. Its structures look alike, so check the record number.
2. Select record 2, choose an atom and adjust the view. Choose **Generate 3D** to create a separate preview. The imported coordinates remain available.
3. The app checks the request, exact source bytes, selected record, atom and bond order, coordinates and stereo labels. If it cannot verify the response, read the message and check the drawing. No coordinates are silently repaired.

## Save a checkpoint and resume it

1. Open **Saved Studies**. With **Autosave** enabled, choose **Save copy**. Look for the saved confirmation. If the view is ineligible, finish loading or close the active edit first.
2. Open a different file, then return to **Saved Studies** and select the copy. Choose **Resume**. The app checks the document, selected record and atom, worksheet and any associated study before switching. A canceled or rejected recovery keeps your previous session in view.
3. Confirm the file, record, selection, camera and worksheet. Review the inputs before starting any calculation. Recovery omits transient previews and execution approvals. It does not archive a dynamics trajectory.

The app keeps up to six recent local copies under normal operation. A manual save starts a separate copy. The next changed autosave uses another slot. Further autosaves for the same session update that slot. Use separate study exports for durable records.

## Export the result on screen

Use the sidebar or **⌘K** and type **Export**. Read the source, scope, format and size, then choose **Choose location…** or **Cancel**. If the result changes during confirmation, start again.

| Page | Export |
|---|---|
| Docking or Binding Analysis | The selected study in JSON. Built-in data includes stored variants. The custom archive retains original ranks. |
| BBB | The selected file and one-based record in JSON, including the decision and reporting context. A withheld record has no assigned class. |
| Properties | Calculated properties for all records in the current file. |
| Stoichiometry | CSV report for the worksheet. Use **Save worksheet** for an editable copy. |
| Dynamics | Use the report action in the active study. The global command is unavailable. |

A custom draft stays selected when Binding Analysis is unavailable. Select an existing study explicitly to inspect its contacts. A study archive has a maximum size of 64,000,000 UTF-8 bytes. The writer checks the encoded size before opening a save panel and replaces the destination only after writing and syncing the new file. The built-in examples' JSON exports are evidence records. Use the custom-study reader for compatible Oxiranyl study archives.

## Read a BBB report

Choose **BBB → Predict BBB → Performance**. The 0.24 primary score is a raw forest output. The exploratory 0.25 score uses sigmoid calibration. Both refer to historical binary labels. The models and thresholds are unchanged.

* Find the marked **candidate** range. For example, 0.803 falls between 0.80 inclusive and 0.90 exclusive. The 345 records in that range had a mean score of 0.853 and 60.9% carried a BBB+ label. The percentage describes a group. It cannot give the probability of a particular molecule entering the human brain.
* On wider screens, the bar shows the observed BBB+ fraction and the tick marks the mean score. A star flags fewer than 30 examples. The final range includes 1.00. At a boundary, an inequality preserves the side of the cutoff even when rounding would hide it.
* Expand **Calls, deferrals and denominators**. Of 1,424 archived records, 867 met the eligibility rules and both models scored 851. The primary and candidate respectively made 678 and 667 calls. Candidate deferrals comprise 16 feature failures, 25 similarity exclusions and 159 intermediate scores.
* Among 389 negative labels the candidate produced 223 false positives. Among only the 269 negative labels receiving a call, 46 were classified correctly. These rates use different denominators. Five fewer false positives overall cannot tell us which individual errors were corrected or deferred.
* Expand **Uncertainty and paired 95% intervals** to see the uncertainty of aggregate changes. Individual transitions were never archived. The exported `reporting` object carries the selected range, denominators, reasons and an explicit null for missing transitions. `exportedBy` identifies the app build.

See the [archived comparison and limits](bbb-025.md), [credits](bbb-025-credits.md) and [future external evaluation protocol](bbb-026-protocol.md). No new accuracy or clinical claim follows from these changes.

## Developer notes

The [ledger and paired accounting](../benchmarks/bbb_reporting.py) are for a future separately authorized offline build. The source reader retains raw rows, locators, source hashes, terms, endpoint-specific observations, attribution where available, explicit unknowns, exclusions, conflicts and duplicate links. Original studies and compilation IDs are separate. A source ID alone cannot establish independence.

Future approved fits write `source-ledger.json` and `paired-decisions.json` alongside local build evidence. Keep those files out of distributable bundles and Git. The paired summary checks the roster and both sets of margins before producing one 3 × 3 matrix per true class. Each row is the primary decision, each column the candidate decision. Their order is negative, positive, deferred. A missing ID fails the comparison. A zero denominator produces null. These controls were tested with invented data only. No old comparison was rerun or reconstructed.
