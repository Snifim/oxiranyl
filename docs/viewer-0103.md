# Molecular viewer and pose table

Oxiranyl 0.10.3 · Build 37 · Development candidate

## Check the chemical drawing

Open [Bond-orders.mol](../examples/tutorial/Bond-orders.mol) in **Molecular Workspace**. On a packaged Mac, choose **Both** to compare the flat drawing with the supplied coordinates. Click atom 7, the carbon bonded to oxygen. Its label should show **sp²**. Click atom 10, the terminal nitrogen, for **sp**. The coordinate view uses the original flat coordinates until you explicitly choose a different source.

| What you see | Meaning |
|---|---|
| One solid stick | Single bond in the supplied graph |
| Two or three parallel sticks | Double or triple bond |
| Solid stick and shorter dashed line alongside | Explicit aromatic order |
| Thin link in a connectivity-only record | Order unavailable |
| Dashed line between different molecules | A measurement or contact guide |

Open **Atom labels and bond orders** for atom numbers, available formal charges, isotope and stereo tags, and individual connections. The two views can use different aromatic drawing conventions. For example, the 2D drawing may alternate single and double lines around the ring. Atom numbers start at one. Raw neighbor-order stereo tags depend on the graph ordering. Check the source drawing before assigning an absolute configuration.

The Mac reader takes hybridization from its sanitized drawing copy when the atom identities, charges and endpoints match. The original graph supplies bond order and directions. The V2000 reader preserves explicit orders, annotation codes and charge and isotope records without trying to assign hybridization. For unsupported or ambiguous data, keep the original and review the chemistry. The display never estimates order from a distance.

Newly reviewed Mac studies carry a separate display graph in heavy-atom pose order. The viewer checks elements and endpoints before displaying the annotations. It uses the same orders for pose overlays, score-colored traces and compatible **Dynamics → Fragments** records. Old files can omit these annotations. An archive checksum provides an integrity check only. Protein wires and trajectory links can show connectivity without a complete chemical graph.

## Keep a contact in view

1. In **Docking**, choose **Imatinib · ABL · 1IEP**, run 1, pose 1. Click **Compare contacts** and advance B to pose 2.
2. Choose **H geometry**, then **A ASP 381**. Enable **Show lines** and **Contact atom labels**.
3. Switch from **Wireframe** to **Layers → Surface + wire**. The same selected comparison remains visible. Try **Ribbons** and **Both**. Lower the surface opacity to see a buried ligand. Labels use separate backgrounds and yield space around the ligand. If they cannot fit, the inspector retains the pair details.
4. **Ligand only** temporarily hides the protein and its annotations. Returning to a protein view restores them. Changing the pose or structure can invalidate prior measurements.

The initial view uses ribbons and element-colored ligand sticks. Where a ribbon cannot be built, the viewer falls back to a surface. A regular session remembers explicit representation, layer colors and opacities, pocket wire radius, width and water/ion visibility. A saved recovery copy can restore its own camera. The Mac title bar shares the toolbar area. Reduce Transparency and Increase Contrast select solid backgrounds. The viewport stays opaque in both appearances. Windows retains its standard window controls.

## Read the result

**Run** identifies the search and **Rank** the ordering inside it. The **Vina** column shows the stored score to three decimal places in kcal/mol. **Family** groups similar poses according to the study cutoff. For example, three poses from a single run count as one supporting run. A filtered table shows the family once in the picker. Narrow panels put the optional details below the score. Use **Validation → Current study** for reference RMSD, failed runs and the denominator for recurrence. Recurrence alone cannot establish binding.

In the imatinib **Pose list**, enable **MMFF94 bond stretch** to color the active ligand’s bonds in any protein representation. The term uses the current pose geometry and saved force constants and reference lengths. Those parameters convey no bond orders. Teal, violet and red correspond to 0, 1.5 and at least 3 kcal/mol. A score heatmap uses a separate color scale. The stretch overlay leaves the coordinates unchanged. An isolated optimization in the atom editor is a separate operation. None of these values establishes binding free energy.

## Why imatinib?

Standard Docking opens the saved CP-17 example. The thermal shortcut uses imatinib because the bundled 1IEP example has repeated searches, a noncovalent crystal reference and contact-recall measurements. Use it to compare search rank with geometric recovery. Success on one preselected pocket cannot establish accuracy for other ligands or targets.

Keep the proteasome examples separate. [The CP-17 record](cp17-comparison.md) has unresolved adduct chemistry. The carfilzomib display measures distances to reference positions. A future proteasome benchmark needs an independently verified complex, explicit reaction state and atom mapping, predefined success criteria, negative controls and separate authorization under the [validation gates](validation.md).

## Software checks

The working Apple Silicon candidate passed 104 native checks with three ignored and one deliberately excluded test that would evaluate saved MMFF parameters. The overlay tests supplied fixed synthetic color values. The [reader checks](../tests/check_viewer.py) passed all three tests, including an invalid-valence control. The packaged viewer check uses `--check-viewer` in a fresh output directory. The saved synthetic study check uses `--check-080`. The regression suite `python tests/verify_phase1.py` passed 77 checks with 17 optional skips. Both fixture archives and reports matched across repeats.

These checks cover software behavior. They do not qualify the chemistry, predict affinity or provide independent approval. Windows and live macOS accessibility setting changes still need direct checks.
