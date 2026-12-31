# P31 · Guided site pilot selection

**31 December 2026 UTC · Metadata freeze v1.** [Protocol and next action](ROADMAP.md#phase-1-guided-site-selection) · [Roster](../benchmarks/site-p31/roster.json) · [Task cards](../benchmarks/site-p31/prompts.csv) · [Screening log](../benchmarks/site-p31/screen.csv) · [Checksums](../benchmarks/site-p31/SHA256SUMS)

Thirty development pairs cover six categories, each with five distinct target families under the rule below. Fifteen tasks give a biological site name (B). Fifteen give a subunit and a functional region (C). The intended use is to practice locating a known region without XYZ entry. All 60 accessions are distinct. **No occupancy, biological assignment, ligand completeness, alignment or docking result has been verified.** Any later failure stays with its original case ID.

## How to use the records

This page and the roster contain reference hints. Keep them away from selectors. For a future authorized exercise, supply only the assigned unbound input and its primary prompt. Keep the registered alternative wording for a separately recorded query. Do not give the alternative as feedback about a wrong answer. A selector who has seen the corresponding reference cannot supply an independent blinded result. The development pilot has no independent custody or validation status.

The [roster](../benchmarks/site-p31/roster.json) records the selection rationale, literature leads, method, release and revision dates, organism, sequence digests, assembly, label and author chains, operator expressions, component records and provisional ligand instance. The biological assignment remains separate from a future geometric proposal. No coordinates appear in these records.

## Ordered roster

The first column is the suffix of the stable P31 case ID. The number in the second column identifies the category in roadmap order, followed by the task letter. The component code identifies the intended reference ligand. The last column links to a source for the intended region or its experimental context. A citation or depositor description alone cannot certify the site.

| Case | Task | Target | Apo candidate | Holo candidate | CCD | Region and source |
| --- | --- | --- | --- | --- | --- | --- |
| 01 | 1B | Human HSP90α N-terminal domain | [5J2V](https://www.rcsb.org/structure/5J2V) | [5J20](https://www.rcsb.org/structure/5J20) | 6FJ | [ATP pocket](https://doi.org/10.1038/s41467-017-02258-w) |
| 02 | 1C | Human adenylate kinase 4 | [2AR7](https://www.rcsb.org/structure/2AR7) | [2BBW](https://www.rcsb.org/structure/2BBW) | GP5 | [nucleotide-binding cleft](https://pmc.ncbi.nlm.nih.gov/articles/PMC2676352/) |
| 03 | 1B | Mouse Irgb6 | [7VES](https://www.rcsb.org/structure/7VES) | [7VEX](https://www.rcsb.org/structure/7VEX) | GTP | [GTP-binding site](https://doi.org/10.26508/lsa.202101149) |
| 04 | 1C | Human DDX3X catalytic core | [5E7I](https://www.rcsb.org/structure/5E7I) | [5E7M](https://www.rcsb.org/structure/5E7M) | ANP | [ATP-binding pocket](https://doi.org/10.1074/jbc.M115.700625) |
| 05 | 1B | Arabidopsis putative sugar kinase Q8L794 | [5HTR](https://www.rcsb.org/structure/5HTR) | [5HTX](https://www.rcsb.org/structure/5HTX) | ADP | [adenine nucleotide pocket](https://doi.org/10.1371/journal.pone.0156067) |
| 06 | 2C | Mouse kallikrein 7 | [5ZFH](https://www.rcsb.org/structure/5ZFH) | [6AHS](https://www.rcsb.org/structure/6AHS) | 9YO | [serine protease active site](https://doi.org/10.1016/j.bmcl.2018.11.011) |
| 07 | 2B | Human RNase 4 | [1RNF](https://www.rcsb.org/structure/1RNF) | [2RNF](https://www.rcsb.org/structure/2RNF) | UM3 | [uridine recognition site](https://doi.org/10.1006/jmbi.1998.2288) |
| 08 | 2C | Human NEU2 | [1SNT](https://www.rcsb.org/structure/1SNT) | [2F12](https://www.rcsb.org/structure/2F12) | HTM | [sialidase active site](https://pubmed.ncbi.nlm.nih.gov/15501818/) |
| 09 | 2B | Human MTH1 | [6JVF](https://www.rcsb.org/structure/6JVF) | [3ZR0](https://www.rcsb.org/structure/3ZR0) | 8OG | [oxidized purine substrate pocket](https://doi.org/10.1016/J.FEBSLET.2011.07.017) |
| 10 | 2C | Human acidic mammalian chitinase | [3FXY](https://www.rcsb.org/structure/3FXY) | [3RM9](https://www.rcsb.org/structure/3RM9) | 613 | [chitinase active site](https://pubmed.ncbi.nlm.nih.gov/19241384/) |
| 11 | 3B | Chicken PARP catalytic fragment | [2PAW](https://www.rcsb.org/structure/2PAW) | [1PAX](https://www.rcsb.org/structure/1PAX) | DHQ | [NAD donor site](https://doi.org/10.1073/pnas.93.15.7481) |
| 12 | 3C | Fruit fly agmatine N-acetyltransferase S171A | [7CIU](https://www.rcsb.org/structure/7CIU) | [7CIV](https://www.rcsb.org/structure/7CIV) | ACO | [acetyl-CoA donor site](https://pubmed.ncbi.nlm.nih.gov/29044148/) |
| 13 | 3B | Arabidopsis MGD1 | [4WYI](https://www.rcsb.org/structure/4WYI) | [4X1T](https://www.rcsb.org/structure/4X1T) | UDP | [UDP-sugar donor pocket](https://doi.org/10.1111/tpj.13129) |
| 14 | 3C | Rat ART2.2 | [1GY0](https://www.rcsb.org/structure/1GY0) | [1OG1](https://www.rcsb.org/structure/1OG1) | TAD | [NAD donor site](https://doi.org/10.1021/BI034625W) |
| 15 | 3B | Human galactose mutarotase | [1SNZ](https://www.rcsb.org/structure/1SNZ) | [1SO0](https://www.rcsb.org/structure/1SO0) | GAL | [galactose-binding site](https://doi.org/10.1074/jbc.M402347200) |
| 16 | 4C | Human evectin-2 PH domain | [3VIA](https://www.rcsb.org/structure/3VIA) | [3AJ4](https://www.rcsb.org/structure/3AJ4) | SEP | [phosphatidylserine headgroup site](https://doi.org/10.1073/pnas.1109101108) |
| 17 | 4B | Arabidopsis KAI2 | [4JYP](https://www.rcsb.org/structure/4JYP) | [4JYM](https://www.rcsb.org/structure/4JYM) | KKN | [karrikin pocket](https://doi.org/10.1073/pnas.1306265110) |
| 18 | 4C | Human CD33 | [6D48](https://www.rcsb.org/structure/6D48) | [6D4A](https://www.rcsb.org/structure/6D4A) | FVP | [sialic acid binding site](https://doi.org/10.1016/j.isci.2019.07.023) |
| 19 | 4B | Human cytohesin-2 Sec7 domain | [4JMI](https://www.rcsb.org/structure/4JMI) | [4JMO](https://www.rcsb.org/structure/4JMO) | JAF | [ARF recognition surface](https://doi.org/10.1021/jm4009357) |
| 20 | 4C | Fruit fly SAMTOR | [8GMZ](https://www.rcsb.org/structure/8GMZ) | [7YRJ](https://www.rcsb.org/structure/7YRJ) | SFG | [SAM sensing pocket](https://pubmed.ncbi.nlm.nih.gov/35776786/) |
| 21 | 5B | Arabidopsis PYL2 | [3KL1](https://www.rcsb.org/structure/3KL1) | [3NR4](https://www.rcsb.org/structure/3NR4) | PYV | [abscisic acid receptor pocket](https://doi.org/10.1074/jbc.M110.160192) |
| 22 | 5C | Yeast orotidine 5′-phosphate decarboxylase | [1DQW](https://www.rcsb.org/structure/1DQW) | [1DQX](https://www.rcsb.org/structure/1DQX) | BMP | [OMP-binding site](https://doi.org/10.1073/pnas.030409797) |
| 23 | 5B | Mouse muscle adenylosuccinate synthetase | [1J4B](https://www.rcsb.org/structure/1J4B) | [1LOO](https://www.rcsb.org/structure/1LOO) | GTP | [GTP pocket](https://doi.org/10.1074/jbc.M203730200) |
| 24 | 5C | Yeast triosephosphate isomerase | [1YPI](https://www.rcsb.org/structure/1YPI) | [2YPI](https://www.rcsb.org/structure/2YPI) | PGA | [triose phosphate site](https://doi.org/10.1021/bi00480a010) |
| 25 | 5B | Mouse STING | [4KC0](https://www.rcsb.org/structure/4KC0) | [4KBY](https://www.rcsb.org/structure/4KBY) | C2E | [cyclic dinucleotide pocket](https://doi.org/10.1107/S0907444912047269) |
| 26 | 6C | Human farnesyl diphosphate synthase | [4XQR](https://www.rcsb.org/structure/4XQR) | [5JUZ](https://www.rcsb.org/structure/5JUZ) | YL4 | [allosteric inhibitor pocket](https://doi.org/10.1021/acs.jmedchem.6b01888) |
| 27 | 6B | Human cathepsin K C25S | [5JH3](https://www.rcsb.org/structure/5JH3) | [5JA7](https://www.rcsb.org/structure/5JA7) | 6HM | [allosteric effector site](https://doi.org/10.1002/1873-3468.12495) |
| 28 | 6C | Human muscle fructose-1,6-bisphosphatase | [5ET5](https://www.rcsb.org/structure/5ET5) | [5ET6](https://www.rcsb.org/structure/5ET6) | AMP | [allosteric AMP site](https://doi.org/10.1107/S2059798316001765) |
| 29 | 6B | Human acetyl-CoA carboxylase 2 | [3GLK](https://www.rcsb.org/structure/3GLK) | [3GID](https://www.rcsb.org/structure/3GID) | S1A | [soraphen-binding site](https://doi.org/10.1016/j.molcel.2004.11.034) |
| 30 | 6C | Human p38α | [4E5B](https://www.rcsb.org/structure/4E5B) | [8YD9](https://www.rcsb.org/structure/8YD9) | 6GI | [ATP-independent allosteric inhibitor site](https://www.rcsb.org/structure/8YD9) |

## Sampling frame

The selection is **purposive, then deterministic within the curated catalogue**. This is a feasibility sample enriched for recognizable biological tasks. It cannot estimate archive-wide coverage. The framing choices favor tractable single-protein systems, close constructs and roles with a documented region. Heteromeric complexes and poorly described target families are underrepresented.

1. Queried the [RCSB Search API](https://search.rcsb.org/) on 31 December 2026 for experimental X-ray entries released through 31 December 2025, resolution ≤2.5 Å, one polymer entity and the 16 taxonomic lineage IDs in [source.json](../benchmarks/site-p31/source.json). The release limit fixes a complete calendar year. Current revisions of older entries remain possible. The source taxa cover selected mammalian, plant, yeast and other model organisms. One polymer entity permits repeated subunits of the same protein. This choice limits category 5 to homomeric assemblies.
2. The zero-nonpolymer query returned 4,862 IDs and the positive-count query returned 40,275. A separate title query for the words “allosteric allostery” returned 290 overlapping IDs. This enrichment aids discovery of secondary pockets and biases that category toward explicit descriptions. Membership in these pools alone says nothing conclusive about the target site. No search for deposited SITE annotations or UniProt feature availability determined inclusion.
3. Intersected the lists with the [RCSB 100% entity clusters](https://www.rcsb.org/docs/grouping-structures/sequence-based-clustering), retaining four-character PDB IDs with entity 1. Of 1,198 retained groups, 1,130 had both zero- and positive-count entries. The others contributed to the secondary-site screen. Cluster membership only generates candidates. Exact construct comparisons follow separately.
4. To bound metadata retrieval, within each group order uppercase PDB IDs by ascending SHA-256 of the UTF-8 string `p31-frame-v1|ID`. Keep the first zero-count entry and up to four positive-count entries. In groups with an allosteric title hit, keep up to two and five respectively and include all positive-count title hits. Cross the retained zero-count IDs with the retained positive-count IDs. This gave 2,753 unique pairings. For the secondary-site supplement, inspect only the first five positive-count candidates per title-hit group. Pair those containing only small additives (all components ≤5 dictionary heavy atoms) with the positive-count title hits in that group, excluding self-pairs. This added 56 pairings. [groups.csv](../benchmarks/site-p31/groups.csv) preserves the input lists for both products.
5. Requested descriptive fields through the [RCSB Data API](https://data.rcsb.org/) for 4,224 sampled entries. Compared 37 previous project IDs from the [0.150 manifest](../benchmarks/unbound-0150.json), 22 already in the sample. [entries.csv](../benchmarks/site-p31/entries.csv) records the 4,239 distinct entries. For 177 targeted entries we also checked assembly generators, chain and component identifiers, source organism and the deposited polymer description including modification tokens. Empty detailed fields elsewhere mean unrequested. No structural file, atom position, site geometry or model was requested.

The archive [usage policy](https://www.rcsb.org/pages/usage-policy) identifies PDB archive files as CC0. Preserve deposition and primary paper attribution. The record uses identifiers and factual metadata. Separate source terms apply to integrated annotations and publications.

## Curation, ranking and exclusions

I grouped tasks by their biological question. Secondary and allosteric sites take precedence, followed by multisubunit assemblies. For monomers, an energy or signaling nucleotide pocket belongs in category 1. A nucleotide being hydrolyzed as substrate belongs with hydrolases. Metabolic donor and product sites belong with transferases or other metabolic enzymes. A receptor or regulatory domain is classified by the recognition task. For example, the KAI2 task asks about signal perception, and the ARNO task concerns a recognition surface on a single isolated domain. Category 5 records the oligomeric context without assuming every ligand spans an interface.

The [region catalogue](../benchmarks/site-p31/regions.tsv) is a deliberate shortlist of sites, prompts, synonyms and reference component choices from entry descriptions and publication metadata. No software performance entered this choice. There was no exhaustive biological adjudication of other targets. The 377 pairs outside the target catalogue are **unsampled**, including plausible alternatives. The [screen](../benchmarks/site-p31/screen.csv) keeps each pair, first disposition, other applicable filters and the ranking key for nominations.

| First disposition in screening order | Pairs |
| --- | ---: |
| Previous Oxiranyl ID on either side | 30 |
| Historical title, chemistry or provenance caution on either side | 26 |
| Mixed or unsupported experimental method or resolution | 11 |
| Polymer type or length below 50 | 45 |
| Canonical polymer descriptions differ | 1,914 |
| Missing, multiple or different UniProt accessions | 27 |
| Missing on both sides or conflicting Pfam sets | 61 |
| Missing assembly or different first assembly size | 90 |
| No candidate component of at least seven dictionary heavy atoms | 161 |
| Outside the curated target list | 377 |
| Different site, component or complex context on a shortlisted target | 11 |
| Deposited polymer modification mismatch | 1 |
| More deposited instances of the chosen ligand than deposited protein chains in assembly 1 | 6 |
| Family already selected | 13 |
| Category already full | 6 |
| **Frozen for the pilot** | **30** |
| **Total screened** | **2,809** |

- The native structure adviser identified biases in the [old single-chain screen](../benchmarks/unbound_metadata_0150.py). Main retained the broader assemblies, checked both IDs for historical cautions and avoided a blanket kinase exclusion. The 37-ID comparison is a limited overlap audit. It cannot establish independence from the full development history or training data.
- Before final ordering, the initial catalogue contained 34 target regions. The 6IRX and 6IRY canonical descriptions match, but 6IRX has eleven selenomethionine tokens absent from 6IRY. Preserve that exclusion. Additional metadata review brought the matched 7CIU and 7CIV donor pair into the candidate catalogue before ranking. The original catalogue is all rows of the frozen TSV except the final row. Its digest is in the source record. No post-lock substitution is allowed.
- Of 56 nominations across 35 target regions, 49 passed the detailed metadata filters. Require matching species and deposited sequence strings, no additional branched entity, and assembly 1 with a consistent copy count and the nominated ligand present in the proposed holo entry. Six FPPS complexes had extra inhibitor instances per deposited chain. Withhold them to avoid choosing among ambiguous locations. [nominations.csv](../benchmarks/site-p31/nominations.csv) records these checks. Chain tuples use label ID, author ID and operator expression. Ligand tuples use CCD, label ID, author chain, author number and operator expression.
- The family key is the union of the two entries' Pfam accessions. Both nonempty sets must match. If one is absent, require identical deposited sequence, accession and source species before using the other. This applies to 5JH3, whose matched holo entry supplies PF00112. A shared accession with any earlier selected family prevents another vote. This conservative domain rule can group unrelated functions and miss remote homologs.
- For each eligible pair use the lowercase hexadecimal SHA-256 of the UTF-8 string `site-v1|APO|HOLO|1:1|site-ID` without a newline. Substitute uppercase accessions, assembly 1 on each side and the catalogue's exact site key. Process categories 1 through 6 in order and hashes ascending within each. Both prompt forms are specified for every nomination. Take the first five distinct eligible families per row, alternating B, C, B, C, B for odd rows and C, B, C, B, C for even rows. A family already used takes precedence over a full category in the log.
- Use the first deposited apo protein label in lexical order and its first operator as the provisional focus. C names its author chain and, when needed, operator. B does not reveal a chain. Use the first matching holo ligand label and first listed operator as the provisional reference. Keep all other instances and operators visible to the curator. Author chain equality cannot establish copy correspondence. Withhold ambiguous transfers. Never switch to the closest ligand after seeing results.

## Limits and evidence

**Three known overlaps.** HSP90α (01) shares PF13589 with 1YET, kallikrein 7 (06) shares PF00089 with 3PTB, and RNase 4 (07) shares PF00074 with 1QMT and 1H1H. All 30 pilot families stay outside the independent panel. Preserve the full catalogue for future overlap checks.

**Apo is provisional.** Twenty-eight inputs contain no nonpolymer entity in the search record. FPPS (26) includes phosphate. Cathepsin K (27) includes acetate, chloride and sulfate. Their target sites may be obstructed. Keep these records intact. The cathepsin K titles both specify C25S, but the apo mutation field is empty. Check the actual construct. Cases 23, 26 and 28 require generated assembly copies. The broad p38α prompt (30) has a depositor description and an unresolved independent site assignment. Requests for clarification and safe abstentions remain possible.

**Boundary.** The [task cards](../benchmarks/site-p31/prompts.csv) fix the wording and take precedence over shorthand labels here. The reference site, actual occupancy, stereochemistry, covalent status, missing atoms, waters, symmetry, tolerated copies, independent annotation support and global and local transfer checks remain open. Preserve each disputed or ineligible case for accounting. No coordinate access, structure analysis, benchmarking, model evaluation, installation, docking or simulation took place.

**Provenance.** Base `fd65514ebdee000e00fa3489181b34cf27f2174c` plus the existing local Phase 1 roadmap text. The [source record](../benchmarks/site-p31/source.json) stores the three search requests, response and cluster digests, GraphQL templates and exclusions. The [batch log](../benchmarks/site-p31/batches.csv) stores ordered IDs and request and response hashes. Substitute a compact JSON array of the listed IDs for `IDS` in its template. Digests use SHA-256. The initial sandbox connection failed and the first source-organism field was rejected by Search. The successful request uses lineage IDs. These retrieval failures are separate from candidate exclusions.

The local metadata receipt directory is `build/site-p31-uIjSLPkd`. Actual commands there included `python -B -S meta.py frame`, `python -B -S frame.py get`, `python -B -S extra.py`, `python -B -S taxonomy.py`, `python -B -S augment.py`, `python -B -S history.py`, `python -B -S ranking.py`, `python -B -S records.py` and `python -B -S readback.py`. The separate metadata readback matched the saved search and batch digests, pair lists, first dispositions, ordering, family counts, prompt assignments and roster identifiers. These are record integrity checks only. The [roadmap](ROADMAP.md#phase-1-guided-site-selection) owns later work and approval boundaries.
