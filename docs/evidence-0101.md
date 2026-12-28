# Oxiranyl 0.101.0 · Workspace lab guide

Build 69 is for synthetic and public development records. It keeps the 0.24 BBB predictor primary. No changes to docking, simulation protocols or scientific release status.

## Inspect a flat molecule

Open Molecular Workspace and choose a MOL, SDF or expanded CDXML drawing. Verify the file and the one-based record number. On Mac, **Generate 3D** builds a separate candidate. Verify the atom labels against the original drawing. Switch **Generated 3D** off to inspect the source. Selecting **2D drawing** returns the table to the source coordinates. Selecting an atom opens its position in the coordinate view. Inspection and its ZIP always describe the source.

A failed embedding can mean the search exhausted its budget. A failed stereo check can mean the input is ambiguous or the generated configuration disagreed with it. Read the reason beside the viewer. On a flat input with a drawing, the app returns to that drawing. **Source XY** shows the original flat coordinates. For 3D input the supplied geometry remains available. For ambiguous centers and double bonds the message lists up to four locations using the one-based atom numbers in the coordinate table. Review connectivity and the selected record. If needed, open an independently checked 3D SDF. Avoid changing the chemistry just to obtain a picture.

**My Projects → Compounds → Save 3D conformer** uses the same preview method. The saved result records attempts, seed, start type and iteration budget. Older records retain their original metadata. A preview supplies one possible geometry. It establishes neither a minimum-energy structure nor a bound pose.

### How preview recovery works

ETKDGv3 gets up to three single-threaded starts with enforced chirality. The first two use seeds 1700 and 1701 and iteration limits 80 and 160. The third uses random initial coordinates with seed 1702 and limit 240. Each start uses a fresh hydrogenated copy. A 25-second search budget limits starts to at most 10 seconds apiece, subject to RDKit timeout handling. Setup and verification take additional time. Timing, runtime and platform can affect which attempt succeeds.

Only embedding failure triggers another start. Eligibility requires one connected molecule with 1–200 heavy atoms, resolved supported stereochemistry and no enhanced stereo groups. The app checks finite coordinates, atom order, molecular identity and assigned tetrahedral and double-bond stereo against the spatial result. A valid geometry can be planar. The app does not invent depth to change its appearance.

## Read calculated and reference values

Use **Properties** from the active structure and choose **Calculate properties**. The record number and methods identify what the table describes. Descriptors use the supplied chemical form and do not depend on generation of a conformer. Average molar mass and exact mass have different uses. Review form, assay fraction and any solvation before entering worksheet masses. Display rounding leaves the report unchanged. cLogP alone does not establish pH-dependent distribution.

On wide windows the drawing and descriptors appear side by side. Reference observations are separate. Filter solubility by solvent and check temperature, pressure, form, method and source where available. Repeated measurements stay separate. Melting, decomposition and boiling observations are shown when present. A missing match, an ineligible form and unavailable data have different explanations. Enhanced stereochemistry requires review before matching a reference or describing a worksheet participant.

## Calculate a yield

**Plan** compares assay-adjusted isolated mass with planned theoretical mass. **Reconcile** uses measured reactant amounts and reviewed coefficients to determine the limiting amount. Check the equation, material forms and assay basis. A missing value differs from a measured zero. A percentage above 100 warrants review.

Existing worksheet columns stay in order. **Yield (%)** is populated only in Reconcile. **Of planned theoretical mass (%)** is appended for Plan. Both can be blank if the inputs are insufficient or the theoretical mass is zero. Older exports require checking Mode before interpreting the percentage.

## Export and compare records

Structure Library’s **Export summary** copies public citation fields to JSON or CSV. For an imported file it supplies only the generic kind, source and file count. Review public identifiers before sharing. **Full record for local use** includes identifying details such as saved notes and paths. Original file exports remain unchanged.

In My Projects → Series study, a withheld comparison displays its reason above the individual records. A reference measurement describes the intended comparison. Check the inclusion decisions for each row before drawing conclusions about the series.
