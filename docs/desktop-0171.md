# Oxiranyl desktop · 0.17.1

Build 42 includes the [0.17.0 solvent workflow](solvent-md.md). Your existing open window keeps its running build until you save, quit with ⌘Q and reopen the app in Applications. Use the information button in the toolbar to check the build.

## Arrange the window

- Choose **Oxiranyl → Settings** for System, Light or Dark. System follows macOS. The layout icon beside the sidebar button also offers a Theme menu. Structure Library picks up shared preferences when its window regains focus.
- Choose **Expanded**, **Compact** or **Hidden** in the layout menu. Hover over compact icons for names. Drag the right edge of an expanded sidebar or the left edge of an inspector. Use **Restore layout** to restore panel sizes. Narrow windows can hide expanded navigation automatically. Enable edge reveal in Settings if you prefer to bring it back with the pointer.
- Use ⌘1 for navigation and ⌘2 for the main inspector. In a docking model use ⇧⌘P to present, Escape to return and ⇧⌘E to export a picture. The Dynamics workspace has a separate **Inspector** control where a model is available.
- In Binding Analysis, enable pocket labels and choose the measurement mode in the viewport. Pick two atom markers for distance or three for an angle. The middle atom is the vertex. **Layers** still opens the inspector. Representation choices move into a picker in narrow views.
- Drag the top of the **Analysis** panel to resize it. Double-click its grip to reset its height. Hide it with the same button to recover the full viewport. Panel choices and sizes are stored in local layout preferences, separately from scientific records.

## Read results

In the docking view, **Analysis** shows Vina scores in source order. Points are separate poses. Select a point to inspect the corresponding pose. The horizontal axis is the original row number even when the result table has been sorted. A docking score is a ranking aid. It cannot establish affinity or give a time sequence.

Click a column heading in a sortable results table for ascending order, again for descending and a third time for the original order. Drag the divider to increase a column width. Double-click to reset widths. Long values keep their minimum display width. Scroll horizontally when necessary. Sorting uses the displayed leading number for uncertainties and qualified values. Read the inequality, units and uncertainty before comparing. A dash denotes missing information. Sorting leaves source records and exports in their original order.

In **Dynamics → Solvent MD → Compare in 3D**, select two runs, then choose **Analysis**. The solid line and circular marker represent A. The dashed line and square represent B. Each plot shares its own scale across both runs. Hover for the recorded sample and values. The markers follow saved 3D snapshots, which can be less frequent than the plotted samples. Use the playback slider to move through available structures. RMSD is in Å. Potential energy is in kJ/mol for the entire solvated box. Review equilibration and replicate variation before interpreting differences. Short test traces cannot establish temperature effects or binding stability.

## Design and verification notes

- The Rust desktop shares colors, spacing, typography and control states through [appearance](../native/src/appearance/design.rs). [Charts](../native/src/chart.rs) use a separate palette. Atom identities, contact classes and quantitative molecular overlays retain their scientific encodings. Light mode shades pale silhouettes in the fragment shader. The camera projection, depth and layer opacity are unchanged.
- The window stays opaque so content behind it cannot change molecular contrast. Native controls honor platform appearance. The Mac bridge reads Increase Contrast, Reduce Transparency and Reduce Motion. Timing preferences affect interface transitions only. System fonts and symbols stay local. Portable icons use vector paths.
- Design references include Apple's [macOS guidance](https://developer.apple.com/design/human-interface-guidelines/designing-for-macos), [sidebars](https://developer.apple.com/design/human-interface-guidelines/sidebars) and [accessibility guidance](https://developer.apple.com/design/human-interface-guidelines/accessibility).
- For app-only screenshots, launch the packaged executable in a new empty scratch directory with `--check-design`. Add `--day` for light mode or `--small-window` for a smaller window with 115% scaling. The harness uses built-in displays. The optional `--saved-display` requires exactly one isolated copy of the public solvent display fixture under `smoke-studies`. It uses catalog and load only. Never point it at a user's studies. The harness switches themes while comparing source molecule coordinates and, when supplied, the saved solvent records and playback coordinates.
- Input focus, table order, plot boundaries, legacy layout loading, contrast and panel geometry have native regression tests. Mac captures and software tests do not provide independent scientific or release approval.
