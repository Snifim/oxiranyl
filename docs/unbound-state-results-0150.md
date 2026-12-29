# What explicit alternate positions changed · Oxiranyl 0.150.0

**Four original files imported directly. Reversible copies brought the total to 8 of 12.** Six pairs had a supported reference. Only four pairs had both a supported reference and displayed proposals. Among those four, one first-ranked center and three centers at any rank were within 6 Å. All three nearby centers were water-blocked. Only two proteins (2VFY and 1NM8) had any applicable center, and neither had one near the reference. The workflow delivered a nearby eligible center for **0 of 12 attempts**. This exploratory test used the same 12 pairs after their earlier outcomes were known. It measures sensitivity to specified choices. There was no new docking, preparation run, dynamics, model evaluation, coordinate retrieval or app installation.

[Original comparison](unbound-results-0150.md) · [Follow-up protocol](unbound-states-0150.md) · [Recorded choices, blockers and results](../benchmarks/unbound-states-0150.json) · [Water measurements](../benchmarks/unbound-water-0150.json)

## What counts as success

A pair counts once at a stage if any tested choice reached that stage. The two tested alternatives gave the same stage counts. Their agreement is not independent replication. All 12 attempted pairs remain in the denominator. The reference rules changed for this follow-up, so the geometric results cannot establish a gain in predictive accuracy.

| Stage | Original study | Follow-up |
|---|---:|---:|
| Strict import or fully replayed copy | 4 | 8 |
| Geometric search completed, including empty results | 4 | 6 |
| At least one region displayed | 3 | 5 |
| Reference met the study's alignment and component checks | 4 | 6 |
| Both a reference and a displayed region | 3 | 4 |
| First region within 6 Å | 1 | 1 |
| Any displayed region within 6 Å | 2 | 3 |
| Any region available to apply, regardless of distance | 1 | 2 |
| Available region within 6 Å | 0 | 0 |

The three nearby regions were all obstructed by deposited water under the original 3.25 Å exclusion. Only 8Z3H put a nearby, adequately sized box first in the separate water review list. No water was removed or deemed dispensable. No candidate received an exception.

## What happened on each protein

| Unbound ID | Alternate choices and search | Reference support or reason for withholding |
|---|---|---|
| 9C54 | Five residues changed together. Four regions in the higher occupancy copy and three in the runner-up. The first center was unchanged. | 258/287 on the less covered chain (89.90%). Held below the fixed 90% cutoff. |
| 5H1J | 16 residues across 15 groups. Both copies imported. Five fractional atoms without alternate labels at ARG A:260 blocked search. | 657 matches, 11 local contacts. No search result. |
| 2VFY | One tied choice at CYS A:282. Both copies gave the same six ranked centers. | 202 matches, 8 local contacts. Rank 6 was 5.25 Å away and failed the box margin. First clear center missed by 9.40 Å. |
| 4IZE | Original imported. Zero regions. | Modified residue mismatch. |
| 3HNY | 13 residues across ten tied groups. Both copies imported. Seven fractional atoms without alternate labels at THR M:2272 blocked search. | 130/156 matches. |
| 4IPC | Two groups had no complete compatible assignment. | 96/123 matches. |
| 4YUM | One coupled group had no complete compatible assignment. | 91/165 matches on the less covered chain. |
| 1SMB | One unresolved group. | Modified residue mismatch. |
| 1UCH | Original still blocked by zero occupancy. | 202 matches, 14 local contacts. Local RMS 1.62 Å with one residual as high as 3.74 Å. |
| 8Z3H | Original, one region. | 132 matches, 10 local contacts. First center 2.17 Å away with sufficient margin. |
| 1NM8 | Original, 12 regions. | 591 matches, 12 local contacts. Rank 3 was 3.10 Å away with sufficient margin. First clear center missed by 19.90 Å. |
| 1QMT | Original, one region. | 134 matches, 6 local contacts. Missed by 21.28 Å. |

Four pairs supported two explicit in-memory copies each. Three other pairs with alternate positions were withheld. The remaining five were unchanged controls. Only **2VFY** had both successful alternate searches and a usable reference. One of its two equal-occupancy choices was labeled highest solely by lexical order. Neither alternate is a preferred physical state on this evidence. In 9C54 the two copies exchanged ranks 2 and 3 and lost one region between them. The missing reference prevents calling either ranking better. In 5H1J and 3HNY the occupancy holds prevent interpreting a zero count as absence of a cavity.

## Why center proximity is insufficient for water decisions

After locking the results, a [second calculation](../benchmarks/unbound_water_0150.py) measured the flagged unbound oxygen positions relative to the transferred ligand and deposited bound waters. All distances are in Å. These comparisons use the same protein fit and remain subject to its error. They were added after seeing the outcomes and have no effect on scoring.

| Unbound oxygen | To proposed center | To nearest transferred ligand atom | To nearest eligible bound water |
|---|---:|---:|---:|
| 2VFY A:2059 | 1.95 | 5.73 (N7) | 2.37 (A:2125) |
| 8Z3H A:467 | 1.38 | 1.06 (CAR) | 7.30 (A:523) |
| 1NM8 A:781 | 2.68 | 3.41 (O3) | 0.64 (A:696) |
| 1NM8 A:837 | 0.64 | 0.96 (O3) | 2.65 (A:696) |

**2VFY** illustrates the distinction. A water can block the geometric center while sitting 5.73 Å from the nearest reference ligand atom. Changing that water decision alone would leave the same failure of the 2 Å interior-margin test.

**1NM8** illustrates why a blanket deletion rule is inappropriate. A:781 sits close to a modeled bound water position. A:837 lies near a transferred ligand oxygen. Both have the same nearest bound water, so the distances cannot establish one-to-one correspondence. Distances near 1 Å flag severe overlap in the superposition. They do not demonstrate an observed displacement process or identify a particular water across crystals. The comparison used only unambiguous full-occupancy water oxygens. Occupancy, packing, local alignment, coordinate uncertainty and sampling can all affect interpretation.

In **8Z3H** the 1.06 Å superposition distance is similar in scale to the largest local Cα residual (1.14 Å). That residual is a fit diagnostic. It cannot supply an error bound for the water or ligand. Revisit the local model before attributing a physical mechanism.

For a future inspector, show each blocker, occupancy, alternate label, center distance and nearest supported ligand distance separately. Keep hydration decisions explicit and carry them into saved records. When a reference is absent, leave the ligand distance unavailable. Never use reference coordinates to rank prospective predictions.

## Verification record

The [methods commit](https://github.com/Snifim/oxiranyl/commit/9dff9076f764fc3b270aeb4b7f83bd32f351ae93) preceded the reviewed-copy runs. The original panel and results at `f8cc971a0506822376c05392fbb0e45c0806a04c` remain unchanged. The methods apply only to this development comparison. They require the retained public files and the isolated 0.150.0 Mac runtime.

* Ran `benchmarks/test_unbound_states_0150.py` with bundled Python 3.12 using `-I -B`. Eight synthetic checks passed. A first synthetic copy lacked sequence labels and was correctly withheld. The suite retains this negative control alongside a labeled copy. Altered recipe digests stop execution. A hidden ninth nonwater atom prevents water-only classification.
* Ran `benchmarks/unbound_states_0150.py` twice under the same isolation. Both reports matched SHA-256 `cc95b24fbfa7b159476c126e29e3b04d2e751c51557e9b77264f75df8822292a`. Original mmCIFs, component records and prediction hashes were checked before and after. Each state stores its choices and any failure. Imported copies had to reproduce source bytes, retained positions, selected view and complete model. The output contains no rewritten coordinate files.
* Ran `benchmarks/unbound_water_0150.py` as a post hoc cross-check. Gemmi superposition agreed on reference mapping, global RMSD and nearby ranks in the four jointly assessable cases. The comparison field distinguishes held rows from measured misses. Separate roles reviewed the interpretation, mapping controls and counts. They raised the risk of pooling contacts across incompatible alternates, so only unambiguous full-occupancy atoms could support the frozen local check.
* Ran `python tests/verify_phase1.py` from the repository root. 229 software checks passed, 17 optional tests skipped. Software reproducibility does not establish independent scientific validation. No promotion or release decision.
