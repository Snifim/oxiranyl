# What the source papers support

This page covers the first 19 groups. See the [remaining 28 and full queue accounting](exposure-followup.md) for all 47.

**19 candidate pairs, 5 publications, 0 admissions to training.** The database reproduced both printed numbers exactly for 17 pairs. One more agreed at the database’s coarser precision. The last pair has a conflicting compound assignment. Those results describe transcription fidelity. They cannot establish that the two ratios refer to the same dosing arm, that the samples reached equilibrium, or that the values predict human brain exposure.

This follow-up to [build 71](evidence-0103.md) uses the [method screen](exposure-methods.md). It leaves the Mac app, 0.24 predictor, model comparisons and reserved cohorts unchanged. The [aggregate file](../benchmarks/exposure-papers-0103.json) contains no assay rows or structures.

## Reading the evidence

The total ratio, Kp, compares total drug in brain and plasma. The unbound ratio, Kp,uu, compares their free concentrations. In a binding-adjusted calculation the relation is

**Kp,uu = Kp × fu,brain / fu,plasma**

where fu is the fraction unbound. This assumes a common sampling context, compatible concentration conventions and appropriate binding measurements. A ratio derived from total concentrations and binding is dependent on those inputs. Counting it again as independent evidence would overstate support.

The previous screen narrowed 47 co-reports to 31 with matching point descriptions and then to 19 with corroborating structured fields. The five sources below cover those 19 only. The table uses the paper labels in the [source manifest](../benchmarks/exposure-paper-sources.json). Each row counts pairs, including unresolved cases.

| Source and experiment | Pairs | Both exact | Rounded | Unresolved | Main limitation |
|---|---:|---:|---:|---:|---|
| A · [M5 antagonists](https://pmc.ncbi.nlm.nih.gov/articles/PMC11345818/), rat | 6 | 6 | 0 | 0 | Single animal in the ratio protocol. One cassette context |
| B · [CVN293](https://pmc.ncbi.nlm.nih.gov/articles/PMC11089555/), mouse | 5 | 5 | 0 | 0 | Three binding calculations need clarification |
| C · [IP6K inhibitors](https://pubmed.ncbi.nlm.nih.gov/39096294/), mouse | 4 | 2 | 1 | 1 | Conflicting labels, collection times and unassigned dosing arms |
| D · [CVN636](https://pmc.ncbi.nlm.nih.gov/articles/PMC10107911/), rat | 2 | 2 | 0 | 0 | Multiple possible sampling times |
| E · [Presenilin inhibitors](https://discovery.ucl.ac.uk/id/eprint/10176323/), mouse | 2 | 2 | 0 | 0 | Early sampling and mixed-species binding |
| **Total** | **19** | **17** | **1** | **1** | **All withheld** |

Across the 38 individual fields, 17 total ratios were exact and two agreed after rounding. Eighteen unbound ratios were exact and one could not be attributed. Ten pairs in A and C had machine-readable structures in the reviewed supplements. All ten matched their ChEMBL molecular graphs, preserving specified stereochemistry. The other nine had no equivalent CSV check here. A matching graph alone cannot establish dosed form, sample identity or a resolved absolute configuration.

## Source decisions

**A · Tables 3–6, PDF pages 6, 7, 10 and 11.** The paper has seven rat pairs. Only six belonged to the frozen queue. The [compound file](https://doi.org/10.1021/acs.jmedchem.4c01193.s002) confirmed their study identifiers. The [methods](https://doi.org/10.1021/acs.jmedchem.4c01193.s001), pages S19–20 and S22–24, describe a single 0.2 mg/kg IV dose, one male Sprague-Dawley rat and a 15-minute terminal plasma and whole-brain collection. They describe LC-MS/MS and binding adjustment. Preserve the Table 5 cassette heading separately. Single dosing can occur in a cassette. No per-compound replication or precision can be inferred from the other pharmacokinetic panels.

**B · [Article PDF](https://assets-global.website-files.com/6486ebbeeb4d608c86f87606/6614323e96b72a04777cd292_Burli%20et%20al%202024%20ACS%20MCL%20-%20CVN293.pdf), Table 3, page 3.** The header, footnote e and text identify mouse brain and plasma at four hours after 10 mg/kg oral dosing. Equilibrium dialysis supplied binding fractions. All five ratios fit the printed free concentrations within rounding. Only two also fit the total ratio and binding fractions. Two discrepancies are large. One misses the rounding boundary by less than 0.001 in ratio units. Possible explanations include a different aggregation rule, rounding earlier in the calculation or transcription. The [supplement](https://doi.org/10.1021/acsmedchemlett.4c00035.s001), pages S24–25, names C101248 and describes several doses and times. Do not transfer its full regimen, perfusion or sampling details to every analog. Table 4 contains other species.

**C · [Supporting tables S3 and S4](https://doi.org/10.1021/acs.jmedchem.4c00190.s001), PDF pages 4–5, and [CSV](https://doi.org/10.1021/acs.jmedchem.4c00190.s002).** The publisher abstract and supplements were available. The main article text was unavailable openly in the sources checked. S3 reports a total ratio for a label with an empty unbound cell in S4. The CSV leaves both ratio cells empty for that label and lists a pair under a different label. The two structures differ. Preserve the missing assignment. Similar numbers cannot resolve it.

Of the other three groups, one has a 30-minute IV entry supported for the total ratio. One ChEMBL 30-minute IV description maps to a serial experiment with brain tissue collected at 24 hours. The intraperitoneal entry also involves serial sampling. For these two serial groups, S3 footnotes a–c identify the listed plasma value as a peak and brain sampling at 24 hours. The denominator actually used for the printed ratio remains uncertain. S4 reports unbound ratios by compound without identifying a specific dosing arm. The supplement also mixes binding species, including a mouse annotation under a rat column. Exclude all four from binding reconciliation. Do not substitute another route or a calculated tissue value.

**D · Table 2, PDF page 3.** The [supplement](https://doi.org/10.1021/acsmedchemlett.2c00529.s001), S13 and S17, describes rat binding and a separate oral 3 mg/kg tissue cohort, three animals per time point, up to three times over four hours. The source materials reviewed do not establish a unique four-hour sample for the displayed ratios. The discrete PK cohort has a different sampling schedule. Arithmetic compatibility alone cannot determine the exact calculation or time.

**E · [Journal pre-proof](https://lirias.kuleuven.be/retrieve/82933896-7753-401b-9dac-c0266d821253), Tables 4–6 and page 44, and [accepted manuscript](https://discovery.ucl.ac.uk/id/eprint/10176323/1/De%20Strooper_Bicyclooctanesulfonamides%20as%20PSEN-1%20selective%20GSIs_Revised.pdf), Table 6.** Both copies agree on the two positive-enantiomer pairs. The study describes male mice, three per group, 2.5 mg/kg IV and sampling after five minutes. Preserve the Swiss and CD1 descriptions separately. Table 6 reports plasma in ng/mL and brain in ng/g. Preserve those scales and the printed ratio convention. The reported means and SEM for total concentrations do not give individual uncertainty for unbound ratios. Table 5 uses mouse plasma and rat brain homogenate. The [chemistry supplement](https://ars.els-cdn.com/content/image/1-s2.0-S022352342300692X-mmc1.pdf) did not resolve the calculation. The two article copies represent one study.

## Arithmetic checks

For each positive number printed to a given decimal place, allow half a unit in that last place on either side, including the endpoints. Preserve trailing zeros. For a quotient, divide the lowest possible numerator by the highest denominator for the lower bound and reverse these choices for the upper bound. Compare the intersection of the resulting intervals with the printed unbound interval. These are exact rational bounds on rounding alone. They do not estimate experimental uncertainty.

| Check | Compatible / examined | Interpretation |
|---|---:|---|
| Total ratio and same-species fractions in A, B and D | 10 / 13 | All three discrepancies are in B |
| Printed free concentrations in B and E | 7 / 7 | The numerical concentration quotient is plausible |
| Both checks simultaneously in B | 2 / 5 | The free and binding calculations must share a possible value |
| E only, mixed binding and printed total ratio | 1 / 2 | Exploratory consistency check |
| E only, mixed binding and quotient of mean total concentrations | 2 / 2 | A different summary can change the outcome |

These checks overlap. A mean of individual ratios can differ from a ratio of group means. The alternative calculation in E illustrates sensitivity to that choice. It cannot identify the original method or justify substituting a calculated value. No animal-level observations were reconstructed.

## Highest-value follow-up

1. Resolve **C** using an authoritative compound-to-arm mapping, including plasma collection times and the unbound calculation. Do not repair the label by position or value.
2. For **B**, recover unrounded totals, the binding values actually applied and aggregation rules. For **D**, recover the time point or time summary associated with Table 2.
3. For **A** and **E**, confirm independent replication, biological matrices and variability. Verify exact dosed form, concentration limits and any censoring for every source before considering an endpoint-specific dataset.

The most useful additional evidence would be independent studies with matched brain and plasma samples, assay-specific binding, known timing and replicates. None of these groups establishes equilibrium, human BBB class, transporter mechanism or prospective model performance. They remain outside all training, threshold selection and validation.

## Reproducing the check

The [post hoc specification](roadmap-exposure-papers.md) records scope and critique. Use the [offline checker](../benchmarks/exposure_papers.py) with the approved ledger and original 47-row CSV from the [prior screen](exposure-methods.md). Place the 17 pinned files in an isolated public-data directory using the manifest file names. The five ChEMBL document crosswalks are separate snapshots from the versioned ledger. A live API response can change. Stop on any digest mismatch. The checker makes no network requests.

~~~text
python -B -S -m benchmarks.exposure_papers --template LEDGER QUEUE PUBLIC_DIR PUBLIC_DIR/table-review.json
python -B -m benchmarks.exposure_papers LEDGER QUEUE PUBLIC_DIR NEW_DIRECTORY
python -B -S tests/check_exposure_papers.py
~~~

Between the two commands, transcribe the tables above into the blank template. Use decimal strings with a leading zero when below one. Preserve the number of printed digits, including trailing zeros. Enter JSON null for the missing S4 value. Do not enter an alternative label’s value. Every array begins with total and unbound ratios, in that order.

| Paper | Remaining entries in order |
|---|---|
| A | Rat plasma and brain fractions unbound, as fractions |
| B | Mouse plasma and brain percentages free, then free plasma and brain concentrations in µM |
| C | None. Use S3 total at the selected route and S4 by label, retaining S3 precision |
| D | Rat plasma and brain fractions unbound, as fractions |
| E | Table 5 mouse plasma and rat brain percentages free, Table 6 free plasma and brain levels, then total plasma and brain means without SEM |

The tool compares a digest of the whole transcription after sorting JSON keys and removing formatting whitespace. It verifies the PDF bytes without extracting the observations automatically. A mismatch requires source review. The **context** field records one principal review note per group. Other caveats in the text can overlap. The graph check uses RDKit 2026.09.3 canonical isomeric SMILES as supplied, with no modeled protonation, stripping of salts or neutralization. The local review file and the transcription stay out of version control. Only the aggregate is intended for publication.

## Provenance and limitations

Open sources checked on 28 December 2026. The source manifest includes SHA-256 digests and retrieval locations. The six ACS supplement files also matched the publisher repository file checksums. The publisher lists those supplements under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Article and supplement rights remain with their respective holders. No source files or compound-level measurements are redistributed. ChEMBL method and identity summaries are adapted from [EMBL-EBI ChEMBL](https://www.ebi.ac.uk/chembl/) under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The original exposure ledger uses ChEMBL 37.

Some direct article and supplement routes were unavailable. Open repositories and the article copy linked above supplied the evidence used. The first spreadsheet parser stopped on a repeated label outside the selected rows. The final parser requires unique labels in the reviewed subset and the one conflicting comparator. It reads only the first structure block in the multi-table sheet. The source checks and synthetic regression controls establish reproducibility of the implementation. They cannot validate the original assays or the manual transcription independently.

## Verification record

On Apple Silicon, the lead ran the template and comparison commands above on both approved input reconstructions, using the existing isolated Mac interpreter for RDKit. Both blank templates, both local adjudication files and both aggregate reports were identical byte for byte. Aggregate SHA-256 is `40b573ac4ebfc01d8fc06f80ad73fda0e04db24bb7d6eac9a3574424c382ee4d`. The reconstructions share the same source files and manual transcription.

The lead also ran `python tests/verify_phase1.py`, `python -B -S tests/check_exposure_papers.py`, `python -B -S tests/check_exposure_methods.py` and `python -B -S tests/exposure_packet.py`. The root check passed 229 software tests and skipped 17 optional tests. All ten paper controls, six method controls and the prior aggregate checks passed. The QA advisory led to explicit failures for duplicate JSON fields, blank structures, invalid comparison states and malformed aliases. No model, docking or dynamics experiment was run for this audit.
