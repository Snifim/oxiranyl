# Reviewing co-reported brain and plasma ratios

This offline follow-up uses the [build 71 ChEMBL inventory](evidence-0103.md). It narrows the literature review queue. It changes no predictions, application files or previous training decisions. See the [post hoc specification](roadmap-exposure-methods.md), [screen](../benchmarks/exposure_methods.py) and [aggregate results](../benchmarks/exposure-methods-0103.json).

## How much evidence survives the method checks?

The first screen yielded 76 co-reports. After setting aside the 29 in the two featured assay sets, 47 remained across 20 documents and 44 distinct parent keys. A co-report links one total and one unbound record by source identity and organism context. It cannot establish that both measurements refer to the same samples.

| First applicable disposition | Groups | What to check |
|---|---:|---|
| Explicit matching dose, route and sampling time | 31 | Check source tables for exposure definitions and which conditions apply to the reported compound |
| Multiple routes or doses | 6 | Recover the exact arm or keep separate |
| Unspecified sampling time | 6 | Recover time after dosing, including infusion start or end where relevant |
| Time window | 2 | Determine whether a time point, mean or integrated quantity was used |
| Different dose and route | 1 | Keep the two observations separate |
| Ambiguous endpoint wording | 1 | Distinguish unbound fraction from unbound concentration ratio |

The 31 point-condition matches include 15 rat and 16 mouse groups in 11 documents. Five groups have different analytical wording, four have different sex reporting, two involve cassette administration and one concerns a disease model. These flags overlap. A difference in reporting can reflect omitted detail. Do not infer different experimental methods from wording alone.

For example, the mouse records CHEMBL4626251 and CHEMBL4626263 both specify two hours. One describes 10 mg/kg orally, the other 1 mg/kg intravenously. Pairing these values would confound the comparison. Two other groups marked with an equality relation carry a textual upper limit on time. The parser retains the bound.

## First sources to check

The [subsequent paper audit](exposure-papers.md) checked all 19 and identified conflicting compound labels, sampling ambiguities and arithmetic discrepancies. The [follow-up](exposure-followup.md) accounts for the other 28. Keep the original review queue unchanged.

For 19 groups, the numerical and route properties on both sides corroborate the point conditions stated in the descriptions. The references below come from the pinned ChEMBL metadata. They are targets for primary-table review. No experimental outcome from these papers entered training.

| ChEMBL-linked source | Species | Conditions in database | Groups |
|---|---|---|---:|
| [10.1021/acs.jmedchem.4c01193](https://doi.org/10.1021/acs.jmedchem.4c01193) | Rat | 0.2 mg/kg IV, 15 min | 6 |
| [10.1021/acsmedchemlett.4c00035](https://doi.org/10.1021/acsmedchemlett.4c00035) | Mouse | 10 mg/kg oral, 4 h | 5 |
| [10.1021/acs.jmedchem.4c00190](https://doi.org/10.1021/acs.jmedchem.4c00190) | Mouse | 1 mg/kg IV, 30 min or 30 mg/kg intraperitoneal, 24 h | 3 and 1 in separate arms |
| [10.1021/acsmedchemlett.2c00529](https://doi.org/10.1021/acsmedchemlett.2c00529) | Rat | 3 mg/kg oral, 4 h | 2 |
| [10.1016/j.ejmech.2023.115725](https://doi.org/10.1016/j.ejmech.2023.115725) | Mouse | 2.5 mg/kg IV, 5 min | 2 |

Only the six observations from the first paper state a single dose in both descriptions. One source supplies all six. Even if independently verified, that set alone cannot support a cross-study comparison. Missing regimen wording does not imply repeat dosing.

Connect documents and parent keys before method exclusions. Across all 76 groups there are 21 connected components. The 47 follow-up groups occupy 19 components. The 31 point matches occupy 11. Counts include only members of the displayed subset, preserving links through excluded rows. These are lower-level dependency checks. They cannot rule out shared laboratories, related scaffolds, duplicate reporting or different names for the same series.

## Reproduce the local review sheet

Use the original, approved snapshots. The script checks source digests before extracting conditions. Run from the project root with standard-library Python. The output folder must be unused.

~~~text
python -B -S -m benchmarks.exposure_methods RAW_DIR CURATED_DIR/assays-local.json NEW_DIRECTORY
python -B -S tests/check_exposure_methods.py
~~~

The CSV uses one row per co-report. Filter **structured_agreement** to **matching point fields** to find the 19. A route is oral (po), intravenous (iv), subcutaneous (sc) or intraperitoneal (ip). Read the **time_type** fields before interpreting numbers. Slash-separated entries describe alternatives or bounds. Analytical tokens help locate wording differences. They are insufficient to identify an instrument. The sheet preserves source, document, compound, record, both activity IDs and assay IDs. It excludes structures and exposure values.

For each group, record the primary table and compound key, check chemical form and regimen, identify the numerator and denominator matrices, determine how free concentrations were measured or calculated, and recover replicate counts, variability and detection limits. Keep unresolved cells explicit. All initial dispositions are **withhold**. Store annotations in a separate working copy. Editing a sheet never changes model eligibility.

## Verification record

The lead ran the two commands above against curated5 and curated6 in the approved local working area. Both method reports and CSV files were byte-identical. The six synthetic tests exercise conflicting conditions, multiple routes, hidden bounds, original versus standardized time units, numeric corruption, mixed sex descriptions, regimen contradictions and links across excluded groups. QA advisory qa103e flagged trailing-number misinterpretation, field availability versus agreement and missing identifier columns. The final parser refuses unrecognized dose syntax and keeps these concepts separate. It targets the pinned descriptions only. Reassess any new wording before reuse.

Adapted from [ChEMBL 37, EMBL-EBI](https://www.ebi.ac.uk/chembl/) under [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). Changes include condition normalization, cross-checks and aggregated counts.
