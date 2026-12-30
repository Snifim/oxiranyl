# Oxiranyl 0.201.0 · Navigation and colors

## Switch views

Use a rounded group to change the view. When the labels would wrap, choose the current view name to open its menu. With the group in focus, Left and Right move between available views. Tab moves focus. Export and other commands sit outside that group. When **Why disabled?** appears, open it for the reason.

* **Projects** keeps the selected compound while switching views. Open **Measurements** to enter observations. **SAR** compares compatible observations. **Examples** opens a separate section of Guide. Creating a practice project is an explicit action.
* **Molecules** shares the current record between **Structure** and **Properties**. The active file name, record and coordinate source matter. A 2D input can remain flat after an unsuccessful 3D attempt. Inspect the original stereochemistry before interpreting a generated conformer.
* **Docking** switches between the active study and **Contacts**. Opening a pose in Refine can replace the current refinement workspace. The original docking study remains available.
* **Dynamics** separates **Prepare**, **Runs** and **Analyze**. Choose the method below the phase. For a loaded solvent batch, use **Batch view** to find its evidence and available analyses. A missing diagnostic remains missing after a change of view. Fragment comparisons and elastic modes do not represent elapsed simulation time.

## Pick a color

In **Docking → Layers**, show the representation to be changed. Click the swatch to choose a color visually. For an exact base color, select **Hex**, enter six digits such as `#398A82`, and click **Apply** or press Return. Escape or Cancel discards the draft. Choose **Original** in the layer menu to restore one layer. **Reset colors** restores all docking colors without changing opacity.

| View | Color control | What stays separate |
| --- | --- | --- |
| Surface | Surface swatch | Opacity, cut faces, lighting and depth |
| Ribbons or tubes | Shared backbone swatch | The surface and pocket wires |
| Pocket wires | Wire carbon | Highlighted residue bonds and other elements |
| Ligand | Ligand carbon | Heteroatoms, comparison marks, distance guides and quantitative bond colors |
| Molecules | 3D colors | The source drawing and docking display |
| Structure Library | Select Custom, then use the swatch or hex field | Cartoon or surface uses the chosen color. Ball and stick changes carbon only. Return to a named scheme to restore it. |

Lighting, transparency and nearby objects change the pixel color. A common backbone color hides the repeating segment shades. Choose colors that contrast with other elements and the background. A user color has no energy, charge, chain or exposure interpretation. Use atom labels to verify identity. Color changes do not move atoms, rerun a calculation or establish an interaction.

## Evidence boundary

This update changes display and navigation. It keeps the 0.24 BBB classifier primary and leaves the existing scientific limits intact. Reference comparisons, saved examples and software tests cannot establish predictive performance on a new system. Use the [research workspace guide](evidence-0200.md) for the evidence paths and reporting limits.
