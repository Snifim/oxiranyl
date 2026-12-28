# Do the rat measurements replicate?

Public BBB audit 2 · 28 December 2026 · development source after build 71

**We could verify no independent, protocol-matched replication in this queue.** That conclusion applies to the 17 recurring rat structures identified in the [endpoint survey](bbb-atlas.md). It does not rule out independent experiments elsewhere. The comparison was retrospective. No observations entered model development, evaluation or promotion.

In **BBB → ChEMBL exposure → Unbound ratio**, expand **How were the rat comparisons checked?** The display and the exported `ratRepeatAudit` share the [aggregate](../benchmarks/bbb-rat-repeats.json). This view is included in [build 72](evidence-0104.md).

## What counted

The [ChEMBL 37](https://www.ebi.ac.uk/chembl/) inventory had 504 screened rat unbound brain-to-plasma values on 448 exact molecular graphs. Across 17 graphs linked to more than one paper, 40 activity rows linked to 19 documents and 19 distinct PubMed records. We checked each DOI using [Europe PMC metadata](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=(EXT_ID%3A19764786%20OR%20EXT_ID%3A25494650%20OR%20EXT_ID%3A31514017%20OR%20EXT_ID%3A33619967%20OR%20EXT_ID%3A31732255%20OR%20EXT_ID%3A21059857%20OR%20EXT_ID%3A24189054%20OR%20EXT_ID%3A29293004%20OR%20EXT_ID%3A35144038%20OR%20EXT_ID%3A22112383%20OR%20EXT_ID%3A27939174%20OR%20EXT_ID%3A29089231%20OR%20EXT_ID%3A30910459%20OR%20EXT_ID%3A35944850%20OR%20EXT_ID%3A30608678%20OR%20EXT_ID%3A31784320%20OR%20EXT_ID%3A31787491%20OR%20EXT_ID%3A34967623%20OR%20EXT_ID%3A36475697)%20AND%20SRC%3AMED&format=json&resultType=core&pageSize=25). We counted every unordered pair of papers once per shared graph. That produced **23 comparisons across 18 distinct pairs of papers**. Multiple rows within one paper do not multiply the count.

| First issue in order of screening | Comparisons | Reason to look more closely |
|---|---:|---|
| One or both publications indexed as a review | 10 | Follow the citation to the originating experiment. |
| [Genotype conflict](bbb-atlas.md) in CHEMBL4823491 | 6 | The database arm and the source table disagree. |
| At least one shared indexed author name | 6 | Check the laboratory and the source samples. A shared name alone cannot establish reuse. |
| No preceding flag | 1 | The two methods differ. The original supplement also flags a quantification problem. |

Flags overlap. Counting all flags gives 10 comparisons involving reviews, seven involving the held assay and seven with a matching author name. Four comparisons had multiple records on at least one side. Five comparisons shared at least one database value. Two had a review as their first flag and three had a shared author name. Equality of rounded values cannot prove reuse, just as disagreement cannot disprove independent replication.

The screen uses exact graphs including stereochemistry, retained charge and salts. Different encodings or states may hide additional repeats. Author names are case-folded and whitespace-normalized. Names may be homonyms or indexed differently. Only the indexed Review flag is counted. Individual reports may include previously published results. Full texts and raw observations were unavailable for some sources, so the flags are triage, never a determination of authorship or research integrity.

## One compound explains the difference

The one remaining pair links [Fridén](https://pubmed.ncbi.nlm.nih.gov/19764786/) and [Orozco](https://pubmed.ncbi.nlm.nih.gov/31732255/). In [Fridén Table S6](https://doi.org/10.1021/jm901036q.s001), footnote f for loperamide credits the [originating experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC2949109/). It used a four-hour infusion at 4 µmol/kg/h, twice the nominal database rate. The experiment used a brain-slice estimate and corrected for residual blood. Count the cited experiment once.

[ChEMBL assay 4376721](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL4376721) describes a 10–20 h Wistar Han infusion, compared with four hours in Sprague-Dawley rats in the earlier record. These are database descriptions. We could not verify the later per-compound administration or animal counts independently. The [publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0223523419309651-mmc1.docx) gives structure indices and coefficients of variation (CVs). Its row 55 matches the shared graph. The brain concentration CV is missing because some measurements were below quantification. Neither the number below the limit nor a bound on the resulting ratio can be inferred.

| Orozco rat supplement check | Count out of 56 |
|---|---:|
| Numerical plasma concentration and plasma unbound fraction CVs | 56 |
| Numerical brain unbound fraction CV | 53 |
| Numerical brain concentration CV | 36 |
| All four numerical CVs | 35 |
| Exact structure match to the rat assay | 52 |
| Exact match and all four numerical CVs | 33 |

We joined tables by compound number and linked to the rat assay by exact structure before comparing missingness. Four mouse measurements in the same publication were outside this comparison. Eighteen of the 52 matches lacked a brain concentration CV. A separate missing marker on the fraction table indicates that some replicates exceeded one. Both uppercase and lowercase missing markers occur. Even with all four CVs, estimating uncertainty for a ratio requires information about the sample size, pairing, censoring and covariance. The 33 are candidates for source review only.

## What would clear a record

Keep the primary study, exact material and assay arm, sample provenance, protocol, dispersion and quantification limits together. Establish distinct laboratories and biological samples before judging agreement. Retain discordant results. For an external validation also rule out previous use for fitting, calibration, selection or interpretation under the [existing plan](bbb-026-protocol.md).

The [development intake](../benchmarks/endpoint_intake.py) links assay, experiment and sample-set identifiers before excluding a record. It requires a shared protocol and checks strain, dose and genotype for exposure and membrane type for PAMPA. It holds recognized source identifiers for the genotype, quantification and membrane reviews across partitions. Publication-level holds are conservative. A custodian must resolve additional aliases and document the individual experimental arms before any use. The check cannot certify a record by itself. The frozen eligibility exercise is unchanged.

## Reproduce the counts

Using the existing research tools from [audit 1](bbb-atlas.md), stage the unchanged ChEMBL ledger as `assays-local.json`, the Europe PMC response as `rat-papers.json` and the publisher supplement as `orozco.docx`. Run `python -m benchmarks.bbb_repeats DIRECTORY` from the project root. Source digests are pinned in the [code](../benchmarks/bbb_repeats.py) and aggregate. Live metadata may change. A changed file requires a new review. Run `python -B -S tests/check_bbb_repeats.py` for offline software controls without the raw files.

The article and supplement remain subject to publisher terms. Only aggregate results, article identifiers, source links and checks are included. ChEMBL 37 adapted by grouping, comparison and annotation, attributed to EMBL-EBI under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Preserve the [other source terms](bbb-025-credits.md).
