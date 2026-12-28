# Brain exposure evidence across 20 publications

**All 47 follow-up pairs have a recorded disposition. No new training labels were admitted.** Of the latest 28 pairs, 12 matched both reported numbers. In two of these 12 the numbers originate in different experimental contexts. Another study provided only ranges. For 15 pairs, the available public material was insufficient to check both values. This review changes neither the installed application nor the 0.24 predictor.

A pair here is one total brain-to-plasma ratio (Kp) and one unbound ratio (Kp,uu) linked by a database record and organism context. This definition allows two entries to be compared without assuming the same animals, sampling time, method or dose. An exact match means the two numbers appear under the corresponding label in the source, regardless of their compatibility as an experiment.

| Review group | Pairs | Both exact | Agree after rounding | Disputed label | Range only | Insufficient open data |
|---|---:|---:|---:|---:|---:|---:|
| [First five publications](exposure-papers.md) | 19 | 17 | 1 | 1 | 0 | 0 |
| Matching point descriptions in remaining papers | 12 | 4 | 0 | 0 | 0 | 8 |
| Other remaining descriptions | 16 | 8 | 0 | 0 | 1 | 7 |
| **Whole follow-up queue** | **47** | **29** | **1** | **1** | **1** | **15** |

The [method screen](exposure-methods.md) retained 47 groups outside the two featured assay sets. Of these, 31 had matching point descriptions and 19 also had corroborating structured fields. This review covers the other 12 point descriptions and 16 remaining groups across 15 publications. One paper contributes to both new strata. The label counts describe evidence availability and agreement within a selected queue. They cannot estimate database-wide error or prediction performance.

## What changed after checking the sources

**The same two numbers can describe different experiments.** In M the total ratio comes from an oral exposure experiment at peak concentration. The unbound ratio can be reconstructed from fitted concentrations at half-maximal receptor occupancy. In P the total and unbound values come from oral and intravenous dosing respectively. Neither pair should be used to estimate a binding correction for a single arm.

**Timing and pooling matter.** N supplies two discrete collection times with the same rounded results. S supplies a single average across three doses at one time. T reports ranges whose two lower endpoints appear as individual database numbers. Counting these as independent pairs, or interpreting the lower endpoints as matched, would change the evidence.

**Independent samples are scarce.** The 28 groups cover 27 source records, 26 ChEMBL molecule IDs and 25 grouping parents. One source record occurs in two species. Its molecule ID also appears in another publication. In R two distinct IDs share a parent. The two supplemental structures agree when stereochemical marks are removed and differ when retained. Preserve each chemical identity and keep related studies together in any future data split. These checks do not determine absolute stereochemistry or prove experimental independence.

## Evidence by publication

Letters continue the [first review](exposure-papers.md). The [manifest](../benchmarks/exposure-followup-sources.json) maps each letter to a DOI, PMID and ChEMBL document. The [aggregate report](../benchmarks/exposure-followup-0103.json) lists the counts for each paper. The following interpretations are manual judgments from the cited materials. No software step automatically assigns a paper’s methods to individual assay rows.

| Paper | Groups | Finding |
|---|---:|---|
| F · [BACE-1 sulfamides](https://pubmed.ncbi.nlm.nih.gov/22984865/) | 3 | [Supplement, Table S4](https://doi.org/10.1021/jm3009426.s001) gives total concentrations at three hours in wild-type and knockout mice. It cannot establish the queued one-hour pairs or genotype. |
| G · [M5 modulator, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3876027/) | 1 | Both numbers match. The article reports 10 mg/kg oral at one hour in two male rats. [Supplement p. 35](https://doi.org/10.1021/jm4013246.s001) describes an intraperitoneal dose with sampling at 15 minutes. Keep the protocols distinct. |
| H · [mGlu5 antagonists, Table 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC5484149/pdf/#page=5) | 3 | Both values match for all three. Two male rats per mean, 10 mg/kg oral at one hour. Footnote c identifies mouse brain homogenate. [Supplement pp. 24 and 33](https://doi.org/10.1021/acs.jmedchem.7b00410.s001) describes rat brain for dialysis and rat tissue collection. Triplicate wells do not add animals. The assay species is unresolved. |
| I · [BACE1 oxazines](https://pubmed.ncbi.nlm.nih.gov/29733614/) | 2 | [S38 and S40–41](https://doi.org/10.1021/acs.jmedchem.8b00002.s001) support 30-minute IV sampling in a two-rat cassette study. The listed oral and IV dose order suggests 1 mg/kg IV, while ChEMBL assigns 0.5 mg/kg IV. Serum and plasma wording also need clarification. No replacement dose was inferred. |
| J · [Aryl sulfonamides](https://doi.org/10.1021/acs.jmedchem.9b01032) | 2 | [Figure S5](https://doi.org/10.1021/acs.jmedchem.9b01032.s003) describes plasma PK for another compound. Neither that profile nor the accompanying data establishes the two strain-specific brain pairs. See the [CSV](https://doi.org/10.1021/acs.jmedchem.9b01032.s001). |
| K · [AAK1 inhibitors](https://pubmed.ncbi.nlm.nih.gov/34270254/) | 2 | One record covers a mouse observation without time and a timed rat disease-model observation. The [immunoblots in Figure S4](https://doi.org/10.1021/acs.jmedchem.1c00472.s001) cannot assign brain exposure timing. |
| L · [Dihydroisoxazoles](https://pubmed.ncbi.nlm.nih.gov/24215237/) | 1 | Once-daily dosing specifies frequency. Elapsed sampling time and the ratio calculation are absent from the [chemistry supplement](https://doi.org/10.1021/jm401274b.s001). |
| M · [P2X7 antagonists](https://doi.org/10.1016/j.bmcl.2015.12.052) | 1 | Both values appear in the [indexed article text, pp. 259–260](https://www.academia.edu/111181597/Preclinical_characterization_of_substituted_6_7_dihydro_1_2_4_triazolo_4_3_a_pyrazin_8_5H_one_P2X7_receptor_antagonists). Table 5 reports 10 mg/kg oral at Tmax, two or three rats. Results near Figure 3 discuss binding-adjusted exposure at an estimated 0.8 mg/kg occupancy ED50. Keep the fitted result separate. The 30-minute occupancy measurement cannot supply elapsed Tmax. |
| N · [GDC-0084, Figure 1, note a](https://pmc.ncbi.nlm.nih.gov/articles/PMC4834666/pdf/#page=4) | 1 | Both values match. The unbound endpoint is a concentration ratio. The article and [S9–11](https://doi.org/10.1021/acsmedchemlett.6b00005.s001) describe 25 mg/kg orally, three female mice per time, separate groups at one and six hours. Preserve one co-report and both times. Exclude rat CSF. |
| O · [PHD-1 inhibitors](https://doi.org/10.1021/acs.jmedchem.7b00352) | 4 | Four pairs match the B/P and Kp,uu columns of the [CSV](https://doi.org/10.1021/acs.jmedchem.7b00352.s001). Neither the CSV nor the [supplementary methods](https://doi.org/10.1021/acs.jmedchem.7b00352.s002) establish which cassette route, dose and time apply to each pair. |
| P · [ALK2 inhibitors, Table 5 and p. 10074](https://www.reactionbiology.com/wp-content/uploads/2023/07/2020_Smil_NanoBRET_J.Med_.Chem_.pdf#page=13) | 1 | Both numbers match. The total ratio is oral 10 mg/kg. Footnote b indicates male CD-1 mice at two hours, differing from the general heading and nearby prose. The unbound estimate uses male CD-1 mice at two hours after 1 mg/kg IV. The [manuscript](https://publications.diamond.ac.uk/pubman/downloadpublicationdocument?publicationDocumentId=4501) describes the same study. |
| Q · [c-Abl inhibitors](https://pubmed.ncbi.nlm.nih.gov/34583507/) | 2 | [Table S1](https://doi.org/10.1021/acs.jmedchem.1c01022.s001) supplies one labeled structure. A window through 24 hours cannot establish an AUC or a terminal sample. The [correction](https://doi.org/10.1021/acs.jmedchem.1c01988) concerns prior work. |
| R · [AAK1 heterocycles](https://pubmed.ncbi.nlm.nih.gov/35171586/) | 3 | The [supplement](https://doi.org/10.1021/acs.jmedchem.1c01966.s001) and [CSV](https://doi.org/10.1021/acs.jmedchem.1c01966.s002) allow identity checks. The specific exposure times and free-ratio calculation remain unverified. |
| S · [M4 modulator, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5304297/) | 1 | Both values match. [S6–7](https://doi.org/10.1021/acsmedchemlett.6b00461.s001) describes 1, 3 and 10 mg/kg oral mono-HCl in fasted male rats, 90 minutes, seven or eight animals per dose. The authors averaged individual Kp values across doses and adjusted the mean for binding. Preserve the tension with the table’s generic two-to-three-animal note. |
| T · [CVN766, text preceding Figure 7](https://www.sciencedirect.com/science/article/pii/S0960894X24000313) | 1 | Both database numbers are lower limits of separately reported ranges. Neither the article nor the [supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0960894X24000313-mmc1.docx) links the minima to a common experiment. Do not borrow tissue selection or times from the receptor occupancy series. |

## Numerical checks and next decisions

Use the [earlier rounding method](exposure-papers.md#arithmetic-checks). The two rat calculations in G and S were compatible with their reported binding fractions. All three H rows were compatible with both the printed free concentrations and the binding adjustment, even though the binding species remains disputed. In M the quotient of total concentrations at Tmax agrees with the printed total ratio. Separately, multiplying the brain-to-plasma EC50 quotient by the ratio of unbound fractions agrees with the printed free estimate. This supports a context distinction. Arithmetic alone cannot prove how the authors obtained it. No binding calculation was attempted across the two arms in P or the ranges in T.

For a future quantitative rodent endpoint, first recover individual observations and variance for N, the oral arm in G and the pooled analysis in S. Resolve the H tissue conflict and the I dose order with authoritative method records. Obtain open, arm-specific exposure tables for the remaining gaps before considering expansion. These data cannot establish human BBB class, a transporter mechanism, distribution equilibrium or improved predictive accuracy.

## Reproduce the offline audit

Read the [specification](roadmap-exposure-followup.md). Use the frozen 47-row queue and ledger from the [method review](exposure-methods.md) and the 42 byte-pinned files listed in the manifest. These comprise 15 ChEMBL crosswalks, six article copies for five studies, and 21 supplements from 14 publications. The downloaded ACS files matched all 20 publisher checksums. Two additional articles, M and T, were reviewed through indexed text. The manifest records those URLs separately. Those two page versions are not byte-pinned. Some article routes returned access errors. Open full texts were unavailable for F, I, J, K, L, O, Q and R in the sources checked. Coordinate attachments were excluded.

~~~text
python -B -S -m benchmarks.exposure_followup --template LEDGER QUEUE PUBLIC_DIR PUBLIC_DIR/followup-local.json
python -B -m benchmarks.exposure_followup LEDGER QUEUE PUBLIC_DIR NEW_DIRECTORY
python -B -S tests/check_exposure_followup.py
~~~

After generating the empty template, independently transcribe the cited observations under their printed labels. Use strings with a leading zero when below one and retain trailing zeros. The checker verifies a digest of the complete sorted transcription. The PDF and HTML checks bind file versions. Manual interpretation and transcription remain separate steps. Stop for review if any input differs.

| Paper | Array fields in order |
|---|---|
| G and S | Total ratio, unbound ratio, rat fractions free in plasma and brain |
| H | Total ratio, unbound ratio, plasma and brain fractions free, then free plasma and brain concentrations in nM |
| M | Reported total and unbound ratios, plasma and brain concentrations at Tmax, plasma and brain EC50s, plasma and brain percentages bound |
| N and P | Total and unbound ratio as printed, keeping P’s two contexts distinct |
| Q | One labeled SMILES from S1, joining the wrapped line without whitespace |
| T | Lower and upper total ratio, then lower and upper unbound ratio |

O values are read from its CSV. Seven CSV files and the Q table support graph comparisons for 18 groups, all matching as specified. The other ten are unchecked. RDKit 2026.09.3 compares canonical isomeric SMILES without stripping salts or neutralization. The stereo diagnostic for R is a separate comparison. The local template and detailed result contain source-level information and must stay out of version control.

## Verification and rights

A subsequent open text for M allowed an additional numeric check. The evidence specialist distinguished its occupancy-derived estimate from the total exposure at peak concentration. QA identified risks from truncating source aliases, repeated records across species and interrupted writes. The final controls address those cases.

The two approved input reconstructions share one transcription and source set. The aggregate SHA-256 is `d22b00506d31acbcb89671894bffec7af9eebb6ef5762dba2509ddb91f1fe290`. They reproduced byte-identical aggregate and detailed files. The earlier aggregate remained identical after extending the shared record matcher. The lead ran the three commands above plus `python tests/verify_phase1.py`, `python -B -S tests/check_exposure_papers.py`, `python -B -S tests/check_exposure_methods.py` and `python -B -S tests/exposure_packet.py` on Apple Silicon. The root check passed 229 tests with 17 optional skips. All 26 targeted controls and prior aggregate checks passed. These are software and reporting checks. No training or independent scientific validation took place.

Public evidence reviewed 28 December 2026. ChEMBL summaries adapted from [EMBL-EBI](https://www.ebi.ac.uk/chembl/) under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The original ledger uses ChEMBL 37. The ACS supplement records list [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Article and supplement rights remain with their holders. No raw papers, structure strings or per-compound assay measurements are published here.
