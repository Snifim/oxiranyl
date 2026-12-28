# Oxiranyl 0.91.0 · Research data and guide

This academic Mac development build keeps 0.24 as the active decision and 0.25 as a comparison. The new BBB model is a research diagnostic with a serious calibration limitation. No independent validation, release approval or approval for private inputs is implied.

## Using the app

* **Validation → Data & evidence** shows the dataset inventory, calls and deferrals without requiring a structure. Expand **Where did the false positives go?** to see which calls became deferrals. Expand **Paired differences and calibration** to see error rates and uncertainty.
* **BBB → Predict BBB → Research & logD** shows the model estimate of octanol/water distribution at pH 7.4, the three closest fitting references with their measured values, and a separate 0.91 score. Use **Check this score against historical labels** to compare the score with the positive fraction for its range. The similarity measure is Tanimoto similarity of chiral circular fingerprints. Parent overlap ignores stereochemistry and neutralizes charge where possible. A matching parent can have a different input state. The reference values belong to the listed IDs. Below similarity 0.35 the app withholds the logD estimate. Missing local bundles and unsupported inputs have explicit statuses.
* **My Projects → BBB forms** compares previously saved states. A new local prediction also adds logD to its form and the HTML research report. Historical imports keep their original bytes. Recomputing creates another result. Only matching local forms contribute to the 0.24 range. A predicted pH 7.4 endpoint cannot determine a pKa, individual species, transporter activity or human brain exposure. Ionization scenarios remain separate.
* **My Projects → Compare series** lists ranges for repeated observations when the exact state, context and construct match, measurements are exact and replicate IDs distinct. Open a range for the observation IDs. The screen excludes those records from correlations and activity cliffs. A range alone cannot establish replicate independence or statistical significance.
* **Validation → Current study** reports run and seed, top versus lower-rank reference recovery, no hit, incomplete or unavailable, when a reference exists. These are geometry comparisons. Docking scores cannot establish affinity. Docking, trajectory and overlay views place aromatic dashes inside the ring using supplied bond orders. Shared edges use a deterministic shortest cycle. Missing ring geometry suppresses the dashes. Edge-on perspective can still compress the two strokes.
* **Solvent MD → Contacts** shows the selected residue’s per-temperature occupancy mean and range for complete runs, including zeros, and differences for matching seeds. Each run has equal weight. Inspect pending runs and diagnostic warnings before comparing temperatures. A saved sparse fingerprint can omit a residue absent for the entire run. Inconsistent schedules and masks block ranking. The display cannot demonstrate equilibration, rates or a temperature effect. A project index retains links and diagnostics, not the full trajectory. Keep the original archive, database and report.

## What the experiment found

The binary [development plan](bbb-091-plan.md) predates fitting. We screened 9,116 qualitative Atlas rows. Of these, 4,902 matched a prior parent, 3,921 were unsupported or unresolved and 42 shared comparison scaffolds. The 251 remaining rows joined 3,491 legacy rows. Family and comparison filters removed 878 records linked to the comparison set, 93 with label conflicts and 33 with incomplete tautomer enumeration. Of 2,738 retained records, 187 parents were new. The final fitting pool contained 762 Martins, 1,533 B3DB and 169 Atlas rows. A disjoint pool of 274 records calibrated the selected linear model. The 0.91 fit is smaller than the 0.25 fit despite adding data.

A separate post-fit audit found disagreement within or across sources for 190 of 3,292 shared parents. Of those, 49 were in the retained development pool. This flags identity and provenance questions. It does not establish which source is correct. Duplicate Atlas records never entered training. The audit did not change the fit, decisions or thresholds. Of 1,574 quantitative logBB records, 928 shared a parent, 633 were unsupported or unresolved and 13 had another parent. The quantitative rows were audited separately and did not supply class labels.

| Retrospective B3DB comparison | Primary 0.24 | Research 0.91 |
|---|---:|---:|
| True positive / false positive | 390 / 228 | 290 / 136 |
| True negative / false negative | 52 / 8 | 0 / 0 |
| Deferred / total | 189 / 867 | 441 / 867 |
| Coverage | 78.2% | 49.1% |
| Positive predictive value | 63.1% | 68.1% |
| Negative predictive value | 86.7% | Undefined |
| Positive recall over 478 positives | 81.6% | 60.7% |
| False positive rate over 389 negatives | 58.6% | 35.0% |

Of 1,424 archived cases, 867 met comparison eligibility. The research model deferred 347 intermediate scores, 83 low similarities and 11 feature failures. The fitted sigmoid maps a raw probability from 0 to 1 into 0.4365–0.8919. **The 0.35 negative cutoff is unreachable.** At the prespecified 0.70 positive cutoff the same model made 261 false positives with 78.3% coverage. On 856 common scores ROC AUC rose from 0.660 to 0.680 while Brier loss worsened from 0.262 to 0.290. The mean score for the 620 cases in the 0.80–0.90 bin was 0.864 with 61.8% positive labels. This is substantial overprediction. The comparison was previously examined. Original-study independence remains unverified. See the [aggregate report](../benchmarks/mac-bbb-091.json) and [external evaluation requirements](bbb-026-protocol.md).

The [logD experiment](logd-091-plan.md) used 4,200 records. There were 772 unsupported cases, 2,776 fit records and 652 held-out records grouped by related chemistry. Mean absolute error was 0.728 log units versus 0.941 for the fit median. Of 652 test records, 548 passed the similarity floor with mean absolute error 0.695. This is an internal test of one source. See [aggregate results](../benchmarks/logd-091.json).

## Source credits and build boundary

- [BBBP-Atlas](https://cadd.zju.edu.cn/bbbp/), CADD Research Group, College of Pharmaceutical Sciences, Zhejiang University, accessed 28 December 2026 UTC. Academic research only. Qualitative labels have unverified experimental provenance. Source tables [qualitative](https://cadd.zju.edu.cn/bbbp/media/qualitative/bbbp_complete.json) and [quantitative](https://cadd.zju.edu.cn/bbbp/media/quantitative/bbbp_complete.json) are [hash pinned](../benchmarks/atlas-091.json). Original data, row decisions and fitted weights stay local.
- AstraZeneca measurements deposited in [ChEMBL](https://www.ebi.ac.uk/chembl/), via [MoleculeNet](https://github.com/deepchem/deepchem/blob/master/deepchem/molnet/load_function/lipo_datasets.py) and [DeepChem Lipophilicity.csv](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv). Retain attribution and [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) for ChEMBL data. We filtered records, derived features, selected fitting references and trained an estimator. Results are our analysis. No endorsement is implied.
- [Earlier source acknowledgements](bbb-025-credits.md) apply to the 0.25 and inherited data. Retain noncommercial use and source restrictions. Never publish restricted rows, training logs, weights or structures in the development repository.

The app performs inference offline. Source builds include aggregate diagnostics. Authorized local academic builds may supply both hash-checked bundles through OXIRANYL_ACADEMIC_091 before signing. Missing optional assets leave primary predictions available. The app requires no training tools. Reproduction uses the approved, pinned public inputs and dependencies recorded in the build evidence. See [scope and findings](build-091.md).
