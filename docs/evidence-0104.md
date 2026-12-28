# Which BBB question can the evidence answer?

Oxiranyl 0.104.0 · Mac laboratory development build 72

Open **BBB → Endpoint guide** before loading a molecule, or search for **BBB perfusion**. The same page lives under **Validation → Data & evidence**. Choose the quantity you need. Check the units and the limitation before using a result.

| Research question | Choose | Interpretation |
|---|---|---|
| Does the structure resemble earlier labeled examples? | BBB class | Model 0.24 remains primary. A class or score alone cannot establish human exposure. |
| Does the molecule diffuse through a membrane? | GI PAMPA or Brain PAMPA | The High passive prediction uses gastrointestinal membrane data. Lipid composition, pH and reporting limits matter. Neither assay has active transport. |
| Could efflux matter? | P-gp or BCRP | Keep substrate status, efflux ratios, log ratios and inhibition distinct. |
| How fast can it enter tissue under the reported conditions? | Perfusion | PcS is permeability multiplied by capillary surface area per gram. Uptake clearance can also depend on perfusate flow and binding. |
| How much drug reaches brain relative to plasma? | Total ratio or Unbound ratio | Specify total versus free, species, steady state or exposure window, and the denominator. A high total ratio can accompany strong tissue binding. |

In **Perfusion**, choose a calculation, then open **How were these counted?** for the joint result or **What counts as replication?** for the source comparisons. **Export all evidence** includes the selected question, units, limits and check under `endpointGuide`. Other endpoints export a null perfusion check. `perfusionAudit` always includes the full aggregate, source hashes and reading notes. `transferSelection` still tracks the separate ChEMBL view. The export contains no project molecules. These controls do not rescore anything.

The [public survey](bbb-atlas.md) and [rat replication audit](bbb-repeats.md) explain why large database totals can yield very few eligible replications. For example, 17 recurring rat structures led to 23 comparisons. None established independent matched replication in that queue.

## What was verified

[Smith et al. (2024)](https://doi.org/10.1186/s12987-024-00584-y) report 125 solutes in the abstract. The discussion mentions 78 selected for little evidence of active efflux and 50 additional solutes. Table 5 has 26 rows with mixed experimental arms. We cannot reconcile those populations as disjoint sets. The calculation below uses only the 78 rows each in Tables 2 and 3. The authors used male Sprague–Dawley rats and CF-1 mice. Species cannot be assigned reliably from each table row. Table 2 gives 68 saline, three artificial blood, six combined and one unspecified medium. Reported N ranges from 4 to 189 with median 18. Those counts do not identify independent laboratories or even distinct animals across solutes.

The [parser](../benchmarks/perfusion.py) checks pinned headers and each printed sequence against PDF pages 21–24, with normalized spacing and nonbreaking hyphens. This checks transcription across two representations of the same paper. It cannot establish that every value was assigned to the correct column in the paper. We verified flow and tracer headers in the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11650849.1/12987_2024_584_MOESM1_ESM.xlsx). It supplies no verified independent cohort for this check. Source material © Smith et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adaptations include parsing, name matching and computed counts.

There are 75 exact name matches and 77 ignoring case. Midazolam and Midasolam remain unlinked. Two linked rows lack a neutral fraction. Name linkage permits cross-checking a paper's arithmetic only. It does not establish chemical identity for training. No value or spelling was repaired.

For each displayed decimal use a closed interval of half a unit in its last printed place, including the exponent. Positive factors are multiplied by interval endpoints. Neutral percentages are divided by 100 and bounded above at one. The assumed surface area is 100 cm²/g. Calculate base-10 logs in the units printed in the tables. A conversion is compatible if intervals overlap. These are rounding assumptions, not error bars or tests of equivalence. Rounding may differ from the authors’ procedure.

| Relation | Compatible | For review | Unassessed |
|---|---:|---:|---:|
| PcS and neutral fraction × PoS at pH 7.40 | 68 | 7 | 3 |
| Pc and neutral fraction × Po | 69 | 6 | 3 |
| PcS and Pc × area | 75 | 2 | 1 |
| PoS and Po × area | 77 | 1 | 0 |
| Log PoS, mL/s/g basis | 78 | 0 | 0 |
| Log Pc, cm/s basis | 78 | 0 | 0 |
| Log Po, cm/s basis | 77 | 1 | 0 |
| Table 2 CV conditional on SD | 68 | 10 | 0 |
| Table 2 CV conditional on SE and independent N | 0 | 78 | 0 |

Count each Table 3 row once across the first seven checks. Of 75 complete rows, 67 were compatible throughout and eight had a flag. Of three incomplete rows, one also had a flag. No count is a measure of prediction accuracy.

* N-acetyl-cysteine has a factor of 100 discrepancy between the displayed Po and the value implied by PoS with the assumed area. Its printed log also warrants review.
* Kynurenic acid has a neutral fraction shown as 4.6 × 10⁻⁷ percent. Taken literally, PcS divided by the fraction implies approximately 26,087 mL/s/g versus 2.60 in Table 3. Inspect original units and provenance before attributing a cause.
* The two Pc-to-PcS flags involve diazepam and flunitrazepam. Table 3 references averaging. The paper describes four diazepam experiments varying flow or protein, with a pooled PoS near 0.90. A flag need not indicate a transcription error.
* Under the SD scenario, compare 100 × spread with CV × mean. Under SE, multiply the left side by √N as well. The combined SD or SE heading, pooling and unknown sampling units prevent inference of uncertainty type from either count.

## Replication search

This targeted, retrospective search included compound, perfusion, clearance, flow-marker and tracer terms. The following contrasts document why a candidate was held. Abstract or excerpt evidence can flag a problem but cannot qualify an experiment. No systematic completeness claim is made.

| Candidate | Evidence inspected and reason for hold |
|---|---|
| [Smith et al.](https://doi.org/10.1186/s12987-024-00584-y) | Four diazepam experiments within one report test different conditions. Table 7 concerns half-times. Nine entries cite external sources, five refer to the study lab and two mix both. None of those counts establishes independent PcS replication. |
| [Earlier perfusion compilation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3034772/) | Selection methods and Table I describe 596 starting PS values and 282 selected values for 108 molecules. Transporter interventions and untreated observations can share molecules across 197 development and 85 comparison values. Trace the original experiments before any split. |
| [Rat sucrose uptake](https://pmc.ncbi.nlm.nih.gov/articles/PMC4638185/) | Published results for the control and inflammatory arms use uptake slopes over 5, 10 and 20 minutes. Smith Table 2 lists a combined medium over 1–10 minutes. A shared tracer does not match those protocols. |
| [Mouse glyburide perfusion](https://pmc.ncbi.nlm.nih.gov/articles/PMC3787228/) | The published comparison uses diazepam clearance as a flow reference. It cannot provide an independent flow-corrected permeability value in that comparison. |
| [Rat analytical comparison](https://pubmed.ncbi.nlm.nih.gov/28238901/) and [mouse microdialysis](https://pubmed.ncbi.nlm.nih.gov/30115645/) | The abstracts distinguish radiolabel from intact sucrose and extracellular fluid from whole tissue. This motivates an analyte check. It is insufficient to diagnose contamination of Smith samples. |

**Decision** · No matched independent replication was established in this review. Zero rows entered training or validation. Recover experiment IDs, specific analyte and form, species, medium, flow, tracer quality, transport state, sample counts and uncertainty. Require independent comparable experiments with recorded sample origins and a prespecified tolerance before using their agreement as evidence. Preserve held-out studies and all existing model decisions.

## Reproduce offline

Use the four source names and SHA-256 digests in the [aggregate](../benchmarks/perfusion-0104.json). A fresh retrieval or changed source requires separate review. Produce the local PDF text in UTF-8 with pdfplumber 0.11.9 using the following operation on the pinned PDF. The extraction is offline and outside the app.

```python
import pdfplumber
from pathlib import Path

with pdfplumber.open("perf.pdf") as pdf:
    body = "".join(f"\n---p{i}---\n{page.extract_text()}\n"
                   for i, page in enumerate(pdf.pages, 1))
Path("perf.txt").write_bytes(body.encode("utf-8"))
```

From the repository root run `python -B -S -m benchmarks.perfusion DIRECTORY` to reproduce the JSON, and `python -B -S tests/check_perfusion.py` for synthetic arithmetic, negative controls and aggregate checks. Manual source judgments remain labeled separately. The [build specification](roadmap-0104-spec.md) records scope. Neither software verification nor source reconciliation authorizes release or model promotion.
