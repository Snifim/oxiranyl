# Inspect nearby points in a water-blocked region

Oxiranyl 0.152.0 · Mac development build 82

## Use the comparison

1. In Docking → Protein, review the model and apply chain roles. Resolve alternate positions only when the source supports the choice. The same review is available on Site.
2. Expand **Explore voids without a bound ligand** and choose **Find voids**. Use **Water review** to see all qualifying holds. **Nearby** narrows the list to those with a passing alternative. Numbers stay in the original order.
3. Open a region and choose **Locate in viewer**. The cross marks the original peak, circles mark water oxygen positions and squares mark other obstructions. A hollow diamond marks the alternative. The dashed line shows separation, never a bond or a path. When the projection overlaps, rotate the structure. The printed shift is always the three-dimensional distance. Clear the marker to resume site editing.
4. Compare the box side and nearest heavy-atom distances at the two centers. The nearest atom can change. Original atoms include those omitted by chain selection. Retained atoms define the geometric search. Check the lining and the original structure before drawing conclusions.
5. **Save comparison…** writes a local JSON receipt containing hashes, numerical geometry, original obstruction coordinates and identifiers. Treat it as structural data. With the same app version, file, model and roles, find voids and choose **Check comparison…**. The app runs a fresh search locally and compares the entire file byte for byte. Reformatting, missing fields, altered evidence or other versions can fail the check. This verifies reproducibility of the record only. The app never loads settings from the receipt. **Save site review…** remains available for the previous format.

A passing point cannot be applied. No water was removed, no site approval changed and no receptor, box or docking archive was rewritten. Original clear peaks still require separate biological review. If the region is implausible, use an independently justified residue or reference site.

## What the replay found

We fixed the [plan](roadmap-0152-spec.md), method and scoring code at Git revision 70f0ba7eaaeecb0d40ebfc615c4f59e1cd9769fa before this replay. The [lock](../benchmarks/nearby-lock-0152.json) covers sources and prior controls. Unbound proposals were recorded before scoring. These 12 pairs were already known during development. The work is exploratory and provides no independent validation.

| Outcome, one primary copy per pair | Unbound identifier |
| --- | --- |
| Incompatible alternatives | 4IPC, 4YUM, 1SMB |
| Import withheld | 1UCH |
| Partial occupancy hold | 5H1J, 3HNY |
| Search completed, no qualifying region | 4IZE |
| Regions found, no eligible reference | 9C54 |
| Reference and regions, no usable center in either arm | 8Z3H, 1QMT |
| Reference and usable centers, both arms missed | 2VFY, 1NM8 |

Six pairs had eligible references. Four allowed comparison, including the two with no usable center. The criterion required a distance of at most 6 Å to the transferred ligand centroid and at least 2 Å margin on **every** ligand heavy atom. The first geometrically eligible proposal succeeded in **0 of 4** before and **0 of 4** after. Any-rank successes were also zero. There were no first-rank changes, gains or losses. A missing reference or a refused import is not a geometric miss.

Among 24 displayed primary peaks, 4 were already clear and 20 qualified for water review. Three of those 20 had a passing neighbor. Each is listed below using the one-based viewer rank. Distances are to the transferred centroid.

| Structure | Rank | Shift (Å) | Side before → after (Å) | Distance before → after (Å) |
| --- | ---: | ---: | ---: | ---: |
| 2VFY | 5 | 2 | 16 → 16 | 24.27 → 24.52 |
| 1NM8 | 7 | 2 | 16 → 16 | 21.91 → 22.20 |
| 1NM8 | 10 | 4 | 22 → 18 | 22.17 → 21.03 |

Neither center passed with either side length in any row. The runner-up 2VFY copy repeated the rank 5 result. It contributes no extra vote. The first eligible original centers missed the reference (2VFY rank 3 at 9.40 Å and 1NM8 rank 6 at 19.90 Å). Neither was replaced. The other two comparable pairs had no eligible center in either arm. Clearing a water obstruction did not solve localization here. The next comparison should test independent site information before changing geometric thresholds. These data cannot justify automatic shifts, water displacement, affinity claims or a general success rate.

## Reproduction and limits

The search visits other 2 Å grid samples within 4 Å in the same six-connected region. It requires three lining residues within 8 Å, original heavy-atom clearance at least 3.25 Å and side at most 32 Å. The smallest shift wins. Ties use more opposing directions, larger rounded retained clearance, then XYZ order. [Predictions](../benchmarks/nearby-predictions-0152.json) have SHA-256 `e8b2de06d96c6612758badd03035f136f6424d9cdd2bc649cd943ed7b162680a`. The [paired results](../benchmarks/nearby-results-0152.json) retain both sizes, ranks and alternate copies. The raw comparison rows use zero-based rank. The outer prediction and scoring records use one-based rank.

With the authorized local panel and matching isolated Mac runtime, run `python3.12 -I -B benchmarks/nearby_0152.py predict` and compare stdout to the existing prediction file. Run the same command with `score` and compare to the existing results. Append `--packaged` to check the installed worker. Keep the original files unchanged. No coordinate downloads, new docking, dynamics or model evaluations are part of this check. Existing research and release holds continue.
