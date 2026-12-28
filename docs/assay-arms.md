# Can the 17 transporter comparisons support independent validation?

28 December 2026 · Follow-up to [Compare assays](evidence-0105.md) · [Prespecified checks](roadmap-assay-arms.md)

**No pair currently qualifies.** All 12 papers have matching publication records. The 17 screened links involve 28 distinct observations. An earlier [arithmetic check](membrane-panels.md) covers both permeability directions for one of those observations. The other side of that link remains unresolved. For 16 links neither side has both directions verified. Missing evidence is an audit limitation. It tells us nothing about how often a result would replicate.

| Workbook target | Screened structures | Different paper pairs | Structure and paper-pair links | Distinct observations | Links with both sides documented |
|---|---:|---:|---:|---:|---:|
| P-gp | 8 | 6 | 12 | 18 | 0 |
| BCRP | 4 | 3 | 5 | 10 | 0 |

“Documented” here requires the two measured directions in the same source experiment, arm and ratio definition. That check alone would still leave material identity, independence, assay transfer and measurement uncertainty to resolve. No compounds entered training, scoring or validation. The installed build and the 0.24 model are unchanged.

## Findings that affect the build

* **A cutoff can hide a discrepancy.** The [Xiao abstract](https://pubmed.ncbi.nlm.nih.gov/16686368/) and the [Kotze supplement](https://doi.org/10.3390/pharmaceutics17111455) give different numbers for the screened observation at the same nominal concentration. Both fall on the same side of the workbook's 2.5 threshold. The abstract discusses direct efflux and a separate comparison against parental cells. The original table and the exact control arm are needed before attributing the difference to an error, a normalization or a different experiment. Retain both records and exclude the link.
* **A numerical match can hide a column ambiguity.** Four Hellinger workbook values match the displayed raw MDCK-MDR1 column in two same-author institutional documents, [Table 2 on page 16](https://repo.lib.semmelweis.hu/bitstream/handle/123456789/259/hellingereva.t%C3%A9zis_angol.pdf?sequence=5#page=16) and [Table 13 on page 81](https://repo.lib.semmelweis.hu/bitstream/handle/123456789/259/hellingereva.d2.pdf?sequence=1#page=81). One also matches the corrected column. Column provenance remains unconfirmed for all four. These tables display the forward permeability and ratios. Deriving a reverse permeability from the ratio would be circular. Both documents may describe the same work as the [publication](https://pubmed.ncbi.nlm.nih.gov/22906709/).
* **A replicate count needs a unit.** [Wegler et al., Fig. 5](https://uu.diva-portal.org/smash/get/diva2%3A1484890/FULLTEXT01.pdf#page=6) show several cell backgrounds, including human BCRP expressed after canine MDR1 knockout. The caption describes a representative experiment in triplicate. Treat it as one experiment for that figure. Direct measurements from a differently edited cell line need separate assessment. The article names supplementary information even though the Europe PMC supplemental flag was negative.
* **One observation can affect several comparisons.** There are 34 appearances across the links and only 28 observations. The check retains the physical sheet, row, printed ID and S4 row within a frozen workbook. It groups by target, exact graph and reference pair, preserving all matched concentrations underneath. It rejects duplicate directions and never completes a raw ratio using a corrected value or a different arm. Even agreement across all these links could not be interpreted as 17 independent tests.

## Coverage by original publication

Reference numbers follow the S2 bibliography. The counts below are distinct candidate observations for the paper. All 12 indexed abstracts were checked against the DOI and publication year. OpenAlex flagged an open full text for one paper. Europe PMC flagged no supplements for these 12 records. Index flags do not establish availability. Open publisher, repository and supplement searches yielded limited table access. Some publisher requests failed, including direct downloads of the Wegler PDF. The open indexed full text was readable. No restricted copy was opened in this follow-up.

| Reference | Observations | Evidence available and remaining question |
|---|---:|---|
| [6 Carrara](https://pubmed.ncbi.nlm.nih.gov/17624703/) | 3 | MDCKII-MDR1 and PAMPA both appear. Isolate the directional cell assay and its conditions. |
| [8 Chen](https://pubmed.ncbi.nlm.nih.gov/12584158/) | 1 | The abstract covers animal and cell results and parental comparisons. Confirm the exact material and cell arm in the table. |
| [9 Chen](https://pubmed.ncbi.nlm.nih.gov/15616150/) | 1 | The abstract describes parental normalization. Verify the screened observation and its role separately from any substrate controls. |
| [16 Feng](https://pubmed.ncbi.nlm.nih.gov/17962372/) | 2 | Human and mouse systems, transwell comparisons and other assays are reported. Resolve raw versus parental-normalized columns. |
| [19 Hellinger](https://pubmed.ncbi.nlm.nih.gov/22906709/) | 4 | Related tables give a partial cross-check. Need the measured reverse direction, column provenance and experiment identifiers. |
| [27 Mahar Doan](https://pubmed.ncbi.nlm.nih.gov/12438524/) | 6 | A threshold and permeability measurements are described. Recover the relevant arms and paired directional results. This paper participates in eight links. |
| [30 Muenster](https://pubmed.ncbi.nlm.nih.gov/18523872/) | 1 | Mouse Bcrp is reported. Do not treat as a repeat of human ABCG2. |
| [31 Mukkavilli](https://pubmed.ncbi.nlm.nih.gov/29521222/) | 1 | Multiple transfected and parental systems are discussed. A relative fold change cannot substitute for measured permeabilities. |
| [33 Obradović](https://doi.org/10.1007/s11095-006-9149-4) | 1 | Prior no-inhibitor audit covered every one of nine workbook observations from this reference. One survives this screen. This is the sole prior carryover. |
| [37 Poirier](https://pubmed.ncbi.nlm.nih.gov/24989889/) | 3 | Separate cell and vesicle measurements. Confirm the exact cell background and original directional assay. |
| [49 Wegler](https://doi.org/10.1016/j.xphs.2020.09.039) | 4 | Knockout and control backgrounds differ. Resolve pretreatment and exact figure or supplementary arm for each row. |
| [51 Xiao](https://pubmed.ncbi.nlm.nih.gov/16686368/) | 1 | The abstract check flags a differing value. Investigate the original column and normalization. |

Among 792 possible sets of five papers, just one includes both references for 12 links. It consists of references 6, 19, 27, 37 and 49. This reading priority gives each paper equal cost and ignores numerical outcomes. Access to these five papers would still leave five links requiring other papers. The most useful next evidence is the original directional tables for references 27 and 19 and the raw versus corrected assignments for reference 51. Record final concentration, matched inhibitor state, pH, duration, recovery, replicate unit, uncertainty and sample independence in that order of review. Study selection for predictive validation needs its own prospective design.

## Reproduction and limitations

The [aggregate](../benchmarks/assay-arms.json), [input manifest](../benchmarks/assay-arm-inputs.json), [offline audit](../benchmarks/assay_arms.py) and [synthetic controls](../tests/check_assay_arms.py) contain no compound-level measurements. Inputs are local and subject to the original providers' terms. The program never downloads anything.

* Run `python -B -S tests/check_assay_arms.py` for the synthetic and aggregate checks. These need no source files beyond this checkout.
* For a separately authorized repeat using the pinned RDKit version, use `python -B -m benchmarks.assay_arms ATLAS_FOLDER METADATA_FOLDER`. Supply the [pinned Kotze supplement](../benchmarks/bbb-atlas-sources.json) as kotze.zip. The audit reuses the historical S1/S2 versus S4 consistency checks. A duplicate in the legacy index halts processing. This reader only accepts the pinned contiguous workbook layout.
* Use [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search) with SRC MED, the 12 [PMIDs](../benchmarks/membrane-citations.json) listed above, resultType core and JSON format for epmc.json. Use [OpenAlex](https://api.openalex.org/works) filtered by the same PMIDs for alex.json, with DOI and locations. Both result sets must contain exactly those 12 works. Digests cover the abstract strings. A dated per-paper snapshot checks both index flags separately. Open availability can change. Keep future observations in a separate snapshot.
* Verify the two institutional PDFs visually and by hash. For the four screened reference 19 observations at the specified final concentration, transcribe the source filename, lowercase name, raw and corrected columns into local companion.json as arrays of strings. Use period decimal separators and preserve printed precision. Use Table 2 first and Table 13 second, in printed row order, with Python's default JSON spacing and no trailing newline. The input digest checks this transcription. Neither the source rows nor the PDFs ship. The Wegler figure interpretation and access limitations are manual observations. No automated check independently confirms them.

This audit cannot resolve measurements absent from the available records. It intentionally fails closed on changed files, duplicate locators, ambiguous assignment or incomplete prior coverage. No failed match is a negative BBB label.
