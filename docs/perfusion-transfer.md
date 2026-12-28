# What does a second BBB study actually replicate?

Public source audit after [0.104.0](evidence-0104.md) · 28 December 2026 · Research notes and offline checks only

**Keep the existing predictor and reserve data unchanged.** Of 85 comparison observations in [Tsinman et al., Table V](https://pmc.ncbi.nlm.nih.gov/articles/PMC3034772/#T5), 74 have a cited source also used in training. The remaining 11 represent six compound names and eight references. None established matched independent replication in the evidence available here. This does not establish a rate of data leakage or a failure of that paper's stated aim. Its authors used the comparison to investigate transport effects. It would be a poor test of performance on new compounds from independent labs.

## Follow a measurement from clearance to a later table

1. [Dagenais et al., 2009, section 2.3 and Table 2](https://www.richardbeliveau.org/wp-content/uploads/245.Dagenais.pdf#page=10) report 19 wild-type and P-glycoprotein-deficient CF-1 mouse pairs. The protocol uses single-time-point perfusion in male mice, buffered medium at pH 7.4 and 37 °C, LC-MS/MS and a vascular correction. The clearance ratios for all 19 pairs were compatible with the displayed precision. This supports the arithmetic in the effect column. A transporter intervention changes the experimental condition.
2. [Table 3 and its continuation](https://www.richardbeliveau.org/wp-content/uploads/245.Dagenais.pdf#page=11) give 18 mouse rows marked as originating in the same work. Compare the **observed** log PS, keeping the calculated prediction column out. We linked 17 by name and one by the paper's D-fluorophenylalanine abbreviation. The corresponding L entry remains separate and absent from this subset. Recomputing a transformed value cannot provide another biological repeat.
3. [Tsinman et al.](https://doi.org/10.1007/s11095-010-0280-x) explicitly cite the [2009 paper](https://doi.org/10.1016/j.ejps.2009.06.009) as reference 11 for 36 rows in Table V. Of those, 30 are in training and six in the comparison. Eighteen intervention fields are blank. For the 18 explicitly deficient observations, 17 link to an earlier Table 3 observation and all 17 have the same printed log PS. The later L-labelled row has no earlier counterpart in that Table 3 subset. The earlier gabapentin row has no match in the later reference 11 subset. Keep both gaps. This establishes a shared cited source and numerical agreement, without establishing individual sample identity.
4. Four Table 2 names also appear in [Smith et al., 2024, Table 2](https://doi.org/10.1186/s12987-024-00584-y). Three durations fall inside the later reported range. The fourth does not. The later source reports radiotracer methods on those entries, with no definitive row-level identification of species or genotype. The reported media and flow procedures and the dependence on binding also need adjudication. A matching name or duration alone cannot certify independent replication.

## Sensitivity to the assumed flow

The uptake clearance Kin and flow F must share units. Under the paper's stated conversion, invert Kin = F × (1 − exp(−PS/F)). When F and Kin are in mL per 100 g per minute, the quantity compared with Table 3 is

```text
log10(−F × ln(1 − Kin/F) / 6000)
```

The divisor converts the product to mL/g/s. This conditional calculation cannot identify a solute's true flow or binding correction. It requires 0 < Kin < F. The derivative of PS with respect to Kin in common units is F/(F − Kin), so small differences become more important close to the flow limit. Never clip a value at that boundary.

| Flow assumption in mL/100 g/min | Printed values compatible | For review | No finite interval | Total |
|---|---:|---:|---:|---:|
| 430, the stated training conversion in section 2.3.3 | 10 | 8 | 0 | 18 |
| 255, historical marker used in our post hoc sensitivity check | 15 | 0 | 3 | 18 |

The [plan](roadmap-perfusion-transfer.md) records when the second calculation was introduced. In the paired results nine rows were compatible under both assumptions, six changed from flagged to compatible, and three became unassessable, including two formerly flagged. Comparing only the 15 finite cases would hide the change in coverage. We cannot tell whether alternative flow values, input aggregation, rounding outside our assumed precision or other unpublished steps explain the discrepancies. Do not substitute a different flow per compound or infer an error by the authors from this exercise.

Among the original 19 pairs, three means per genotype reach or exceed the historical marker. Every printed mean was below 430. For one deficient arm the mean plus one SD reached or exceeded 430. This is a numerical stress check, neither a biological limit on an individual nor a sampling interval. For arithmetic checks we used closed half-digit intervals, fixed conditional flow, high-precision decimal operations with outward bounds and a second calculation in the forward direction using expm1. Forward and inverse classification totals matched.

## Which records cross the published split?

A name here is a case-folded printed label. A source is a reference ID inside this particular article. A link pairs those two keys. We did not use structural matching or assume that blank intervention fields are wild type. The 108-name property rosters in Tables I and II share a single fluorophenylalanine label where Table V separates D and L, giving 109 distinct printed names. Preserve this difference. All 282 PS-to-log conversions in Table V were compatible after applying its 10⁻⁴ mL/g/s scale.

| Unit | Training | Comparison | Shared | Union |
|---|---:|---:|---:|---:|
| Printed name | 81 | 45 | 17 | 109 |
| Article-local citation | 39 | 28 | 20 | 47 |
| Name and citation link | 141 | 75 | 22 | 194 |

Each comparison observation enters one category, independent of the number of matching training records.

| Match against training | Rows |
|---|---:|
| Same name and citation together | 23 |
| Both seen separately, never together | 4 |
| Citation only | 47 |
| Name only | 0 |
| Neither | 11 |

Sixteen of the 22 shared links have an explicit mdr1a-deficient training entry and a blank intervention field in the comparison. Sample provenance is unresolved. A repeated citation could contain new animals or a genuinely different experiment. A new citation could reuse a prior observation. Neither direction proves independence.

## Audit of the 11 remaining rows

Seven of these observations cover two names, caffeine and antipyrine, also present in the newer Smith table. That comparison is a separate screen. Do not subtract seven and claim that the four residual records form a valid test.

| Source in Table V | Rows | Available evidence and next step |
|---|---:|---|
| [29 · Takasato](https://pubmed.ncbi.nlm.nih.gov/6476141/) | 2 | Abstract describes rat perfusion with different fluids and flows. Identify the exact arm and any later reuse. |
| [78 · Bradbury](https://pubmed.ncbi.nlm.nih.gov/1190324/) | 1 | Abstract describes intracarotid injection. Reconcile the uptake model and route before comparing with perfusion. |
| [79 · Levin](https://pubmed.ncbi.nlm.nih.gov/827606/) | 1 | Bibliographic evidence only. Recover the table, protocol and sample origins. |
| [80 · Abbott](https://pubmed.ncbi.nlm.nih.gov/24981621/) | 1 | Methods overview. Trace to the original quantitative study. |
| [81 · Rapoport](https://pubmed.ncbi.nlm.nih.gov/466480/) | 3 | Bibliographic evidence only. Verify original methods, units and possible source reuse. |
| [82 · Rousselle](https://pubmed.ncbi.nlm.nih.gov/10727512/) | 1 | Abstract describes both rat perfusion and mouse injection. Resolve formulation and the verapamil condition marked in Table V. |
| [84 · Rice](https://pubmed.ncbi.nlm.nih.gov/15689167/) | 1 | Abstract compares paclitaxel with an analogue. Confirm the parent control and the specific rat measurement. |
| [87 · Wu](https://pubmed.ncbi.nlm.nih.gov/9593963/) | 1 | Abstract describes two procedures. Determine which produced the value and the exact plasma-volume correction. |

A defensible next comparison needs measured endpoints, verified chemical forms, disjoint originating experiments, laboratory and cohort provenance, compatible conditions and uncertainty. Freeze exclusions and the target population before any model assessment. Keep paired perturbations together whenever the goal is generalization to new chemistry. Historical calculations here do not change the 0.24 predictor.

## Reproduce the aggregates

The [clearance check](../benchmarks/perfusion_transfer.py) and [citation check](../benchmarks/perfusion_lineage.py) use pinned inputs with no runtime network access. The [clearance summary](../benchmarks/perfusion-transfer.json) and [citation summary](../benchmarks/perfusion-lineage.json) contain digests. Obtain the [author-hosted PDF](https://www.richardbeliveau.org/wp-content/uploads/245.Dagenais.pdf), [Smith XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11650849/fullTextXML) and [Tsinman XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC3034772.1/PMC3034772.1.xml) only within applicable permissions. Redistribution or training rights were not established. No source tables or predictions are distributed here.

Use Python 3.11+ and pdfplumber 0.11.9 for the public inputs. The synthetic checks require only the standard library. From the repository root the invocations are

```sh
python -m benchmarks.perfusion_transfer dagenais.pdf 11650849.xml
python -m benchmarks.perfusion_lineage pmc3034772.xml dagenais.pdf 11650849.xml
python -B -S tests/check_perfusion_transfer.py
python -B -S tests/check_perfusion_lineage.py
```

The PDF reader is specific to this file. Inspect the rendered header, both halves of Table 3 and its rotated continuation before accepting a new source version. This source places the minus glyphs about 4.48 points from their own numeric baseline, farther than those belonging to the previous row. A failed sign or layout check stops extraction. The citation script rejects changed units, source links and group boundaries. Synthetic tests cover near-flow singularities, unit scale, rotated rows, missing signs, unmatched names, duplicate arms, stereoisomers and ambiguous links.
