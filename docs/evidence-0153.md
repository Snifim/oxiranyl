# Oxiranyl 0.153.0 · Research workflow

Apple Silicon local development build 83. [Specification](roadmap-0153-spec.md) · [Original site comparison](evidence-0152.md) · [Research and release limits](validation.md)

## Work from a known source

* **Docking → New study → Protein.** Drop one local PDB or mmCIF file into the empty study or use the file picker. Finish any current import first. Review retained chains, copies and excluded components. File annotations can identify a subunit candidate. They cannot identify the relevant biological assembly on their own.
* **Site.** Search the subunit descriptions or use a chain ID, residue name, component code or range such as `A:310–325`. Chain IDs are case-sensitive. Review the coordinates for the selected residue, component or proposed Thr OG1 atom. Choose **Apply center** and inspect the full box. A first observed threonine may follow a gap. A residue center uses Cα. Changing the filter clears an unconfirmed choice. The protein surface has no unique atom identity. Clicking the surface no longer sets a center. Box handles remain available.
* **Void search.** Keep the hold, clearance, obstruction and comparison result in view. **How are holds decided?** opens the relevant Guide entry. **Files** groups saved evidence. A nearby point cannot authorize water removal or release the original hold. Check the entire box and justify the site independently.
* **My Projects.** The active study must be stationary on a custom result with the exact inputs present. For an MD link, open the corresponding saved batch and choose its starting pose. Check the destination state and revision in the confirmation. A changed source, destination or pose invalidates the request. The archive, the diagnostic index and the local trajectory serve different purposes. Back up the separate trajectory store to keep playback.
* **Dynamics → Solvent MD.** Read the docking source and preliminary eligibility before investing in preparation. Chain, inventory, size and label checks can rule out an input. Full mapping, chemistry, parameters and review still control preparation. Preserve important cofactors or additional chains even when this prevents simulation. The water example lives under **Simulate**. Fragments, flexibility, trajectory review and refinement retain distinct purposes.
* **Structure Library.** The initial search mode is offline. Local filtering stays local. A live public lookup displays the query and destinations before sending. Existing transfers can continue. This control does not establish isolation for confidential work. Keep this development tree limited to public and invented material.

## Paired site localization

Open **Validation → Compare site localization**. The frozen retrospective example keeps all 12 attempts. Six lack a reference, two with a reference are withheld, and four are comparable. Both methods scored 0/4. Two comparable cases yielded no center in either arm. Six searches on the same 1IEP complex also remain one complex. Site recovery, pose availability, ranking and experimental affinity answer different questions.

To evaluate a separate panel, identify the methods, inference unit, reference eligibility, transfer rule and protein families in advance. Save the roster before entering outcomes. The lock only separates steps in this session. For a prospective study, independently timestamp the protocol and predictions before unblinding. Document any withheld cases separately. Avoid using a matched holo ligand to choose an apo site.

Use one case per line. This invented example groups two cases into one family.

```text
pair1 family1 paired
pair2 family1 paired
pair3 family2 no-reference
pair4 family3 withheld
```

Enter exactly one row per paired case in the same coordinate frame. Supply case ID, A distance, A minimum margin, B distance, B minimum margin, in Å. Enter decimal values with up to 12 decimal places. Use two hyphens separated by a space only for a method that proposed no eligible center. An unmeasured outcome must stay missing and blocks scoring.

```text
pair1 4.8 2.1 - -
pair2 7.3 -0.2 6 2
```

Use the first eligible center per method. Measure distance to the transferred ligand heavy-atom centroid. The minimum signed margin is the smallest distance to any box face over all ligand heavy atoms, negative outside. For an axis-aligned cube, subtract the largest absolute atom-to-center coordinate difference from the half side. A hit requires distance ≤6 Å and margin ≥2 Å. In this example A and B each hit one of two paired cases. B gains one and loses one. Counts include pairs without centers, separate missing references from holds, and retain family membership. The report relies on supplied measurements and cannot verify alignment, independence or genuine blinding.

## Interpreting evidence

* The solvent writer records the same reading at the last NPT step and production sample zero. A complete diagnostic record must agree on temperature, pressure and density in both native review and project verification. Incomplete records cannot establish equilibration. A consistent boundary is only an integrity check. Consider trace stability, sampling support and independent replicate variation separately.
* The BBB page retains 0.24 as primary. A deferral is different from opposing classifications. For the historical comparison, 867 of 1,424 entries were eligible and the candidate called 667. Review coverage, false positives and uncertainty together. The historical intervals include zero. No model was promoted.
* **Research overview** distinguishes state measurements from whole-compound observations and simulations. Use matched assays for SAR. Workspace distinguishes supplied, generated and unverified geometry. A validated drawing or a successful conformer generation cannot independently determine the biological state.

## Verification and remaining gates

The advisory reviews covered archive selection, delayed file selection, surface ambiguity, retained copies, the threonine shortcut, decimal underflow, the stored panel and diagnostic consistency. Offline controls exercise these paths. No project migration, new docking, simulations, training, model evaluation, private records or public network queries are required. A controlled external localization study, independent chemical and statistical review, isolation testing on appropriate infrastructure and the separate controller remain outstanding. No release or scientific promotion is authorized.
