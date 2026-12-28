# Oxiranyl 0.91.0 · Aromatic bond placement

The proposed 0.90.1 fix is included here. Base `06b57c091d4e287c5feea8fd6132995ed6aafa58`, build 55. In Docking → Wireframe a substituent can put one dashed stroke outside a six-membered ring. The same display code is used in sticks and overlays.

## Scope and critique

* Visualization found that the first adjacent atom chooses the side. Reproduce with a substituent listed first. Use the shortest closed path of supplied aromatic bonds through each edge. Center the solid stroke on the bond and point dashes toward the ring interior. For a shared edge use stable atom-index tie breaking. Render a centered link if no reliable interior exists.
* Chemistry flagged that aromatic atom labels and force constants cannot establish edge order. Use only supplied aromatic orders. Preserve the original coordinates, ordering, stereo metadata, unassigned edges, inter-ring single bonds, picking and colors. No migration, new tools or recalculation. Keep the same orientation rule in highlights and trajectory views, including reference coordinates.
* Defer changes to double and triple bond projection, pose numbering and edited-preview labels. They have separate risks and are outside the reported defect.

## Acceptance and recovery

Test a displaced substituent, reversed edges and order, 3D rotation, fused and linked rings, incomplete and degenerate data, and the mesh positions of actual dashes. Run native tests and the root verifier. Check the Mac graphics path with saved display data only. No docking, simulation, evaluation or private projects. This is a software patch. Scientific and release holds remain. A local installation requires specific approval, a verified copy of 0.90.0 and a reversible exchange with the session left open. Restoring that bundle reverses the display change.
