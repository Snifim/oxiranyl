# Can the available membrane studies validate a BBB prediction?

28 December 2026 · Research follow-up to [0.104.0](evidence-0104.md)

**The strongest lead is a disagreement.** Two labs report loratadine on opposite sides of the 2.5 efflux-ratio threshold at a nominal 10 µM. That makes it useful for investigating assay transfer. Neither measurement by itself resolves brain exposure. No new training or validation examples were admitted. The installed predictor and its outputs are unchanged.

## How the retest was traced

[Kotze, Goss and Ebert](https://doi.org/10.3390/pharmaceutics17111455) selected efflux observations from the literature, then looked more closely at outliers. Their [supplement](https://mdpi-res.com/d_attachment/pharmaceutics/pharmaceutics-17-01455/article_deploy/pharmaceutics-17-01455-s001.zip) includes a workbook and a PDF. Table S6 has 59 selected rows for 41 printed names across two transporters. Fifty-three are MDR1 and six are BCRP. A new MDCK-MDR1 result is sometimes repeated next to multiple literature values. Every one of the 29 filled entries in that column links to one of the 18 measurements on PDF page 11, section 5. Each measurement contributes once to the count of retests.

| Retest subset | New measurements | Historical links | Below 2.5 on retest | Same stated concentration, links | Different | Alternatives or range | Assumed |
|---|---:|---:|---:|---:|---:|---:|---:|
| All printed | 18 | 29 | 12 | 1 | 17 | 7 | 4 |
| Require a documented MDR1 disposition and no exclusion | 16 | 22 | 12 | 1 | 12 | 5 | 4 |
| Also set aside the single-replicate case | 15 | 21 | 11 | 1 | 12 | 5 | 3 |

All corresponding historical entries came from the high side, including equality. **12 of 18 is a count in a selected outlier sample.** It cannot estimate an assay error rate, general reproducibility or model accuracy. Five S6 rows spanning three names have empty decisions. Four distinct names have an explicit exclusion. The text also names zotepine, absent from S6. Blank decisions stay unknown. Workbook decisions are applied within transporter. Article exclusions are tracked separately. The last row is a sensitivity check. A lack of a single-replicate footnote provides no guarantee of independent experiments.

In [Obradović et al.](https://doi.org/10.1007/s11095-006-9149-4), printed p. 318, visual inspection distinguishes a 10 mM stock from a **10 µM final assay concentration**. Text extraction had misread the unit. For the nine historical links to Tables I and II, all nine workbook ratios match division of the printed B→A by A→B permeabilities in the no-cyclosporin arm within 10⁻¹². All nine agree with the printed ratio category. No inhibitor arms entered this calculation. Seven of those nine have a retest link in S6. Only the loratadine link matches a single reported concentration. Its historical ratio was above 2.5 and the later ratio below. The two protocols differ in shaking speed (150 vs 450 rpm). Cell history, timing, recovery, sample independence and measurement uncertainty still require reconciliation. The [original article check](../benchmarks/efflux-reference.json) verifies transcription and arithmetic separately from the [retest comparison](../benchmarks/efflux-retests.json).

Seventeen of 18 directional pairs on PDF page 11 were compatible with their displayed ratios under a half-unit rounding interval for each printed number. Clomipramine carries the single-replicate note and the rounding flag. Directional recoveries ranged from 32% to 101%. In section 6 on page 12, 39 of 44 ratios passed the same check. A ratio of rounded means can differ from a mean of ratios. Flags require source review, with no replacement or imputation. The separate concentration series has seven compounds. Four span both sides of 2.5 across concentrations. The repeated concentration in one series contributes two rows and one concentration level. These data do not establish the cause of any between-lab difference.

## What survives matching by structure and protocol?

In the workbook, S1 and S2 list reported efflux ratios. S4 provides concentration information. The audit matches each of 279 rows across these tables, checks formula cells against literal divisions and keeps assay targets separate. A reported ratio at 2.5 belongs to the upper group for this paper. There are three such MDR1 ties. This threshold is a convention of the source, without an implied clinical or BBB decision rule.

| Successive requirements | MDR1 structures | Spanning 2.5 | BCRP structures | Spanning 2.5 |
|---|---:|---:|---:|---:|
| At least two cited papers | 48 | 23 | 9 | 0 |
| Require a pair with one identical explicit concentration | 22 | 5 | 5 | 0 |
| Also require one component and no detected unspecified stereochemistry | 8 | 1 | 4 | 0 |

The starting denominators are 227 MDR1 rows, 107 parsed graphs, and 52 BCRP rows, 32 graphs from 50 parsed rows. Both failed rows remain in the coverage denominator. Matching uses canonical isomeric graphs with charge and salt components retained. A clean stereochemistry screen cannot prove that the tested materials were the same. A structural repeat qualifies as spanning the cutoff only if a qualifying pair itself disagrees. The screened subset is descriptive. Its lower disagreement count does not establish improved reliability.

The [35 citations](../benchmarks/membrane-citations.json) are keyed to workbook reference-sheet row numbers. All have distinct publication IDs. Twenty contain the indexed DOI verbatim ignoring case, fourteen lack a DOI and the [Gertz citation](https://pubmed.ncbi.nlm.nih.gov/20368326/) appears truncated. The [Mukkavilli publication](https://pubmed.ncbi.nlm.nih.gov/29521222/) has a year discrepancy between bibliography and index. Treat those as metadata flags. Article identity alone cannot establish independent samples. The protocol review used the papers where available and indexed abstracts elsewhere. It did not recover every original assay table.

* **MDR1.** The eight leads have 12 structure–reference-pair links. Two involve studies reporting parental-cell normalization ([Chen](https://pubmed.ncbi.nlm.nih.gov/15616150/), [Feng](https://pubmed.ncbi.nlm.nih.gov/17962372/)). Check whether each value is a simple directional quotient or a quotient divided by the parental-cell value. The other ten links need original arm confirmation. [Polli](https://pubmed.ncbi.nlm.nih.gov/11602674/) and [Mahar Doan](https://pubmed.ncbi.nlm.nih.gov/12438524/) share authors. Treating those two as one source does not change the 22 because the Polli concentrations are ambiguous. Even the largest contributor, Polli with 38 observations, needs arm-level tracing.
* **BCRP.** The four leads yield five structure–reference-pair links. One pairs [mouse Bcrp](https://pubmed.ncbi.nlm.nih.gov/18523872/) with [human ABCG2](https://pubmed.ncbi.nlm.nih.gov/16686368/). The other four include a [canine MDR1 knockout study](https://pubmed.ncbi.nlm.nih.gov/33007277/) paired with [Mukkavilli](https://pubmed.ncbi.nlm.nih.gov/29521222/) or [Poirier](https://pubmed.ncbi.nlm.nih.gov/24989889/). Resolve the exact cell background and the monolayer arm before comparison. The [largest BCRP contributor](https://pubmed.ncbi.nlm.nih.gov/30794795/) accounts for 18 rows with alternative concentrations.
* **Biogen.** The [public panel](https://github.com/molecularinformatics/Computational-ADME/blob/685c9c828b23d8672572c21f82bb7e0780dfba2f/ADME_public_set_3521.csv) contains 2,642 log ratios from 3,521 compounds. Keep 879 blank outcomes missing. One collection supplies 2,594 measured ratios. Nine graphs also occur in Kotze MDR1. The [supplement, section 10](https://doi.org/10.1021/acs.jcim.3c00160.s001) describes a distribution difference between internal and public MDR1 results. The public file alone cannot recover paired fluxes, replicate dispersion or assay independence. Keep log ratios on their own scale.

## Passive permeability

The [NCATS study](https://doi.org/10.3389/fphar.2023.1291246) and [natural product screen](https://doi.org/10.1038/s41598-025-90888-2) describe stirred porcine-brain-lipid plates, 50 µM test material, 0.5% DMSO, 60 minutes, UV readout and three shared plate controls. They come from the same program. Of six overlapping graphs, four are on the same side of 10 × 10⁻⁶ cm/s and two differ. The [earlier audit](bbb-atlas.md) details bounds, missing readouts and ties. An unquantified result stays unknown. A bound gets a category only if the entire allowed interval qualifies. GI PAMPA and the Kotze hexadecane membrane partition experiment answer separate questions.

Two other studies used 20 mg/mL porcine brain lipid in dodecane. [Table 5](https://doi.org/10.3390/ijms25010479) reports duplicate measurements in PBS at pH 7.4. [Table 2](https://doi.org/10.1016/j.bioorg.2025.109190) describes pH 7.5, 2% DMSO, 250 µM compounds, 18 hours at 25 °C, recovery above 75%, and at least three independent experiments in triplicate. Both rank verapamil above theophylline. The second-to-first mean ratios are 2.118 and 1.100 respectively. Bracketed expectations were excluded. The ordering is informative as a control, while a shared numeric calibration remains unsupported.

## Reproduction and next decisions

See [scope and checks](roadmap-membrane.md) and [machine-readable aggregates](../benchmarks/membrane-panels.json). The analysis never makes a network call. Use Python 3.11+, RDKit 2026.09.3 for graph counts, and pdfplumber 0.11.9 for the PDF checks. Use the [pinned source URLs and hashes](../benchmarks/bbb-atlas-sources.json) for bbb.csv, bbb.json, shahpmc.xlsx, kotze.zip and biogen-pin.csv. Use the article XMLs identified by PMC number and SHA-256 in the aggregate. Put 10722238.xml, 11876671.xml and 12655371.xml alongside those five inputs in SOURCE. Put [10779086.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10779086.1/PMC10779086.1.xml) and [12648443.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12648443.1/PMC12648443.1.xml) in CONTROLS. Save a Europe PMC REST search for the 35 MED identifiers in the citation file as CONTROLS/indexed.json. Use lite JSON with page size 40. The parser checks title prefixes, first authors, years and DOI identities against the reviewed records. Changed bibliographic fields need review.

```sh
python -m benchmarks.membrane_panels SOURCE CONTROLS
python -m benchmarks.efflux_retests SOURCE
python -B -S tests/check_membrane_panels.py
```

Only with lawful local access and after visually checking the final unit on p. 318, the optional third check is `python -m benchmarks.efflux_reference SOURCE ARTICLE.pdf --visually-confirmed-final-um 10`. It expects the printed tables on PDF page 3 in the reviewed layout. No licensed source pages, private URLs or assay rows are included. No training or redistribution rights are inferred.

Next prioritize reconstructing both directional permeabilities, cell background, dosing, inhibitor arms, sample independence and recovery from the original papers for the 12 MDR1 and five BCRP links. Keep parent-normalized ratios separate. Prepare a future study specification before assessing predictive accuracy. All results here are retrospective source checks.
