# Separate ligand translation, rotation and internal deformation

Oxiranyl 0.22.0 · Mac build 48 · development candidate

## Compare two saved samples

1. Open **Dynamics → Solvent MD → Local studies** and open a batch. Check **Summary** for warnings. The analysis uses previously saved frames. Reopening a study leaves missing equilibration diagnostics missing.
2. Choose **Motion → Ligand motion**. Select the two temperatures and seeds. A is solid and B is dashed. For a single completed run both panels show the same trajectory.
3. Pick a reference. **Input pose** uses the original prepared ligand. **Sample 1** uses the first recorded production frame of each run. These can differ after minimization and equilibration.
4. For a change between specific samples, enter **41**, choose **Pin current sample**, then advance to **42**. Both runs now compare their own sample 42 with their own sample 41. Check the time in ps before comparing different studies. Click any of the three graphs to move the shared cursor.
5. Choose **View sample in 3D**. Try **Original**, **Centered** and **Best fit** in order. The thin violet-carbon reference moves. The recorded pose with gold carbons stays in the protein frame. **Hide** removes the reference. **Atom shifts** ranks corresponding heavy atoms by their current separation in each panel. With **Best fit** selected, the largest shift shows where the rigid fit leaves the largest residual.
6. Use the arrow buttons for one saved sample at a time. Playback can skip samples in long trajectories. **Follow ligand** moves the camera, which can conceal translation. Use **Fit both** to see displacement in protein context. **Overlay A/B** adds the other recorded ligand in teal, independently of the violet reference.
7. **Motion details** returns to the measurements. **Fragments & RMSF** keeps its original definitions even while a sample is pinned. **Export report** includes the current motion reference and all completed runs. Reopening the study resets the reference to the input pose.

## Read the numbers

| Measure | What it tells you |
| --- | --- |
| Translation, Å | Distance between the two heavy-atom centroids after the protein Cα alignment |
| Rotation, degrees | Shortest angle of the proper rotation that best aligns the centered reference to the current ligand, from 0° to 180° |
| Deformation, Å | Heavy-atom RMSD remaining after centering and rotating the reference |
| Total RMSD, Å | Difference in the protein frame before either ligand correction |

The fit uses equal weights and fixed atom identities. It excludes hydrogens, scaling, reflections and atom permutations. The [NIST account of the Kabsch–Umeyama algorithm](https://www.nist.gov/publications/purely-algebraic-justification-kabsch-umeyama-algorithm) describes the constrained least-squares problem. A line or a single point cannot determine a unique rotation. The viewer withholds the angle and fitted overlay for an ambiguous fit. The minimum residual can still be measured.

The bars show a breakdown of **squared** RMSD. Centering removes the squared translation. Rotation fitting removes the difference between centered RMSD squared and deformation squared. The remaining fraction is deformation squared divided by total RMSD squared. At zero displacement, percentages are undefined. A large rotation angle alone says little about how far individual atoms moved.

The angle describes net orientation relative to the chosen reference. It cannot count full revolutions. A moving side chain can influence the whole-ligand fit. Symmetry-equivalent atoms retain their original labels. Periodic image changes can produce apparent jumps in translation. Check the protein alignment, contact history, replicate variability and equilibration warnings before interpreting a trajectory. These measurements alone cannot establish a binding mechanism or affinity.

## Report and checks

The JSON field `motion.sample` is null for the input pose. Otherwise it is the zero-based reference index, so sample 41 appears as 40. Rows follow the order of `runs`. Each row records reference coordinates, centroid displacement vectors, reference-to-sample rotation matrices, angles and distances. Coordinates are row vectors. Subtract `referenceCenter`, multiply on the right by `matrix`, then add `referenceCenter` and `delta`. The field `fitGain` uses Å². Array positions refer to all saved samples, including those skipped by playback.

The offline synthetic controls in `tests/check_ligand_motion.py` cover known rigid transforms, internal change, mirror images, ambiguous orientation, fixed atom mapping, hydrogen exclusion and coordinate-frame invariance. The Mac saved-display check compares the three rendered overlays with the corresponding worker RMSDs. These are software checks. Independent scientific and release review remain pending.
