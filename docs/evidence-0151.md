# Inspect a pocket before preparing the receptor

Oxiranyl 0.151.0 · Mac development build 81. Use public or invented inputs in this environment.

## Start with the experimental structure

1. Open **Docking → Protein** and choose a PDB or mmCIF file. Inspect the original before creating a copy. Confirm the model, assembly and author chain. If a known ligand identifies the site, use **Bound components** and **Remember for Site**.
2. For alternate positions, open **Preview shared labels**. Review the members and mean occupancy for each label. Set a single group or use first or second choices across groups. These buttons replace draft choices. **Undo choice** restores the previous selection. Individual residue choices remain editable. Check split groups and any remaining occupancy flags.
3. **Check candidate** rebuilds the copy. **Use checked model** repeats the check before replacing the active setup. The selected copy treats chosen alternatives as fully occupied for modeling. The source bytes and deposited occupancies stay available. A fractional atom without an alternate label stays fractional. Use **Save inspection** to retain the inventory, proposed choices and source identifiers.
4. Review and apply the chain roles. Before preparing a rigid receptor or choosing a ligand, open **Explore voids without a bound ligand → Find voids**. An unresolved occupancy in a retained chain instead opens a hold with **Atoms to review**. Return to the original or obtain independently reviewed evidence. Removing a chain solely to pass a check can remove the site itself.

## Read the results

| Filter | Interpretation and next action |
| --- | --- |
| Clear | The center passed this obstruction and size screen. Verify the biological site, all relevant chains, cofactors and box coverage. |
| Water review | Only full-occupancy, unambiguous water oxygens were detected inside the exclusion radius and the box fits. Application stays disabled. Check structural evidence for these waters. |
| Other holds | Inspect mixed or ambiguous records, other source atoms, excessive dimensions or truncated detail. Keep unresolved proposals withheld. |

The number on each void is its original displayed rank. A filter leaves that rank unchanged. **Locate in viewer** draws a projected cross at the center, circles for water and squares for other source atoms. This overlay shows positions through the protein, including atoms outside the retained model. Rotate to inspect depth. **Clear marker** restores viewer picking and resize handles. The active box stays separate.

**Save site review** writes all displayed candidates, even those hidden by the filter, with source and model digests, chain roles, obstruction coordinates and a checksum. Keep this file local. JSON indices start at zero. The app numbers voids from one. This inspection note cannot reopen a study or authorize a search.

Continue through receptor and ligand review to **Site**. Reopen the void list for the same model and chain selection. Only **Use this center and side** applies an eligible proposal. Confirm the box in context. Include exact inputs for portable replay. A saved study reconstructs the original proposal independently. An inspection draft, marker and filters do not enter the archive.

## Method and limits

Adjacent alternate residues in file order on a chain and residues with alternate heavy atoms within 4 Å are linked transitively. A group suggestion requires a usable common label. Mean occupancy gives one vote to each residue. Ties use lexical order. A second draft uses the second option wherever available and retains the first elsewhere. Nearby labels need not describe correlated conformations. New copies check duplicate atom labels and peptide continuity at selected residues. Geometry alone cannot resolve missing experimental information.

The [geometric method](evidence-0150.md) is unchanged. Candidate clearance measures the retained model. Obstructions include all original heavy atoms strictly closer than 3.25 Å to the proposed center, even in excluded chains or unchosen alternate positions. A displayed distance is rounded. It measures distance to a grid point. The test does not measure a ligand contact, water affinity or displacement energy. The nearest 64 obstructions are shown per candidate. Excess counts and boxes over 32 Å remain held.

## Verification and next decision

The [frozen comparison](unbound-state-results-0150.md) was replayed offline with the original 12 pairs. The test checks all 36 file hashes. Only unbound coordinates enter proposal generation. Four structures imported directly, four with reversible choices and four stayed withheld. Of the eight imports, 5H1J and 3HNY still held five and seven fractional atoms. Six structures reached search, five had proposals. Including both drafts where available yielded 33 displayed proposals, 27 flagged for water review. These figures count repeated structures. The three nearby sites from the prior comparison stayed blocked. No docking, dynamics, model evaluation or independent validation was performed for this change.

The 1.0 decision is still open. Prioritize a separately designed test of water handling and blinded localization before changing selection rules. Keep unsuccessful cases in the denominator. An easier inspection path establishes usability and traceability only.

The opt-in Mac check is `tests/check_lab_0151.py --panel` with the isolated bundled Python. Add `--packaged` for a staged or installed bundle. The approved raw panel stays outside Git. The ordinary Rust suite covers edits, undo, filters, marker overlap and corrupted responses. The ignored `packaged_wire_format` test also needs the staged interpreter in `OXIRANYL_SITE_PYTHON`. Release and scientific promotion remain held. The 0.24 BBB model stays primary.
