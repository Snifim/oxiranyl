# Inspect a change in hydrogen geometry

Oxiranyl 0.23.0 · Mac build 49 · development candidate

Open **Dynamics → Solvent MD → Local studies**, reopen a batch and read the warnings in **Summary**. Choose **Atom analysis**. The inspector reads completed runs from the saved study. It needs no new integration. Missing equilibration data remain unavailable.

## Follow a single event

1. For the 100 ps synthetic practice batch with 201 samples, choose **A · 350 K · seed 43**, **B · 350 K · seed 42**, then **SER A:12**. Choose **A:12:OG · A:12:HG · Lig:1:O4**. Other studies can have different atom IDs, contacts and sampling intervals.
2. In **Interaction events**, choose **Selected D–H–A** and **A**. Click **Loss 41 → 42**. The app pins sample 41 of each run, then displays sample 42 at 20.500 ps. The table compares both times in both runs. Select **Any H geometry** to check whether another triple met the criteria for that residue.
3. In **Dihedrals**, choose **Hydroxyl**. Compare Cα–Cβ–Oγ–Hγ with χ₁, N–Cα–Cβ–Oγ. The central two atoms identify the axis. The two measurements follow different bonds. Click a chart or use the sample arrows. **Pin sample** changes the reference for both atom and ligand motion. **Input pose** returns to the prepared input, which can differ from sample 1.
4. In **Residue motion**, compare backbone, side-chain and local RMSDs. Look at the individual OG, HG and O4 shifts under the table. A change in separation alone does not tell you which atom moved.
5. Choose **View vectors in 3D**. Turn **Polar H** on, select **A:12:HG** and choose **Vectors → Selected H** to isolate its arrow. Try **D–H–A**, **Torsion**, **Residue** and **Ligand** for context. A circle marks the reference position and an arrow points to the current position. Rotate the view to see motion along the viewing axis. On a small display use **View → Fit atoms** or collapse **Analysis** for more space.
6. **Atom details** returns to the selected sample. **Export report** includes the active analysis, its reference, the selected atom IDs, and rows for all completed runs. The UI counts samples from 1. JSON indices start at 0. Reopening starts from the input reference.

For a different torsion, use **Dihedrals → Clear selection**. Search for a first solute atom, then pick three successive bonded neighbors and choose **Plot angle**. Alternatively, choose **Pick torsion** in 3D and click four visible atoms in order. Use **Undo** for a misplaced click. If an atom is obscured, use the lists. The measured quartet appears under **Plotted torsion**. A missing hydroxyl hydrogen cannot be reconstructed by this viewer.

## What each measurement represents

| Readout | Definition and limits |
| --- | --- |
| Selected D–H–A | Exact donor, explicit hydrogen and acceptor. The menu lists triples meeting the [saved geometry criteria](dynamics-0180.md) at least once in the batch. A triple can be absent throughout one run. |
| Any H geometry | At least one qualifying triple for the residue. Compare with the named triple to detect a partner change. |
| Contact, Polar, Packing | A heavy-atom pair within 4 Å, an N/O pair within 3.5 Å, or a C/S pair within 4 Å, respectively. Categories can overlap. Geometry columns still follow the named triple. |
| Gain or loss | Change in the saved flag between consecutive observations. The transition occurs somewhere within the sampling interval. Events before the first frame, after the last or between observations cannot be counted reliably. |
| Dihedral and Δ | Signed angle about the middle bond and shortest signed change from the reference in [−180°, 180°). The chart breaks at wraparound. Collinear planes and missing atoms give unavailable values. |
| Backbone and Side | Equal-weight heavy-atom RMSDs after the saved protein Cα alignment. Backbone includes N, CA, C, O and OXT when present. |
| Local side and Local H | RMSDs after expressing the selected residue in its own N–CA–C frame at each time. Origin at CA, x toward C, y in the plane toward N, z along x cross y. A singular frame gives no local measurement. Local H covers explicit polar hydrogens on this residue, including backbone hydrogens. These RMSDs cannot be added to recover total movement. |
| Atom shifts and vectors | Distances in Å and projected reference-to-current displacements in the saved protein frame. The residue and ligand groups use heavy atoms. Each run has its own reference. Blue marks protein, ochre ligand and violet hydrogen. Short projections under one screen point are omitted. Camera centering and ligand best-fit overlays do not change the measurements. |

The app flags inconsistent nearest-contact images and ligand centroid jumps larger than 45% of the shorter adjacent cubic box side. It suppresses affected arrows and atom shifts. This heuristic cannot recover unwrapped paths or detect every image change. Use the saved hit flags for counting. Rounding a displayed distance can change which side of a threshold it appears to fall on.

These are observations of sampled model coordinates. They cannot establish causation, bond lifetime, binding affinity or a preferred docking pose. Compare replicates and check equilibration before proposing an interpretation.

## Software checks

With the existing offline NumPy runtime, run `python -B -m unittest discover -s tests -p check_solvent_probe.py -v`. The opt-in controls exercise a pure hydroxyl turn, rigid translation and rotation, wrapped angles, singular frames, pair exchanges, image discontinuities and invalid atom paths. Native tests cover event flags, reference lookup, connected picks and angular plot boundaries. These are software controls. Independent scientific review remains pending.
