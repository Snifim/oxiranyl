# Thermal Cloud and Structure Library verification protocol

Frozen before the first integrated run. Use public metadata and small public examples, synthetic geometries and synthetic map arrays. No docking, training, private inputs or affinity inference.

* Compare every voxel of a two-pose asymmetric synthetic cloud against a direct double-precision minimum-distance Gaussian calculation (σ 0.8 Å, radius 2.4 Å). Exclude voxels within 0.00001 Å of the discontinuous cutoff from numerical equality and count those separately. Require maximum absolute errors of 0.00001 or less in both normalized channels, bounds 0 ≤ weighted score ≤ weight ≤ 1 within rounding, and 16-bit packing error below 0.000008. Test coincident atoms, selection and run leaders independently. A cloud shows sampled poses, never thermodynamic occupancy.
* Compare analytic heavy-atom overlaps with translated and rotated pairs and reject unknown elements and nonfinite coordinates. Require distance agreement within 0.00001 Å and no positive overlap for exact contact.
* Verify the native Mac renderer with the saved 1IEP example. Capture app-only frames for all poses, leaders and individual sticks, inspect for visible rendering and distinct geometry, and record the adapter and errors. Hardware observations apply only to this machine.
* Check a synthetic map of known shape, spacing and voxel values, including truncated and oversized cases. Reject corrupt transfers and compare SHA-256 across save and reopen. Verify duplicate and offline behavior in temporary storage. Compare public identifiers and provenance fields against official metadata. Provider outages remain failures or unassessed checks, never negative biological results.
* A failure blocks the affected claim. Independent Glass review remains necessary before scientific promotion. These tests do not validate pose recovery, affinity, drug activity or experimental map interpretation.

## Evidence from the Apple Silicon integration

Development observations from December 2026 use public saved models, synthetic files and read-only repository queries. The initial [Thermal Cloud run](https://github.com/Snifim/oxiranyl/actions/runs/49714147375) compiled both Metal shaders and ran 17 native tests with three optional checks ignored. The independent double-precision loop compared 9,261 voxels with the optimized implementation. No voxel fell within the excluded cutoff margin. The greatest absolute channel difference was 9.10 × 10⁻⁸, rounded up. The packing and rigid-transform assertions passed. On a physical M5 running macOS 27.0.1 the app rendered a 220,088-triangle pocket and three distinct frames with Metal. Visual review confirmed that the leader cloud stays distinct from the selected lower rank and that the sticks view shows individual poses.

A separate post-implementation audit in `tests/test_pose_audit.py` recalculates the 26 archived imatinib pose RMSDs using graph permutations that preserve element and stored bond parameters. It compares all 2,229 receptor atoms with ligand atoms in the deposited frame. It checks residue membership at 4 Å, atom-pair counts below 2 Å, reference contact recall and the existing 2 Å / 70% recovery rule. All 26 matched. Six of six run leaders and seven of 26 poses met the archived rule. The six runs reuse three seeds across two search efforts. They do not represent six independent targets. A 6 Å translation must remain visible, and a missing atom must cause rejection. This audit reuses saved coordinates and cannot resolve chemical identity from the compact graph or independently validate the preparation. The earlier [CP-17 failures](tv-redocking.md) remain relevant.

## Structure Library checks

The base Python 3.12 suite passed 40 tests with 17 skips, including the opt-in public integration test. The separate opt-in run passed all 13 library tests. The browser suite passed 32 tests. The synthetic MOL and SDF archives and both reports were byte-identical on repeat inspections. Negative controls covered checksum failure, truncation, invalid identifiers, disk space, file modification, unsupported extensions and a missing network. A simulated partial download resumed at byte 3 and produced the expected digest. Integer map conversion and interrupted download resume both failed initially, then passed after correction. Synthetic map checks covered four MRC modes and both byte orders, an explicit grid stride, spacing, offsets and rejection of invalid dimensions and nonfinite sampled density.

Live checks included the [RCSB 4HHB entry](https://www.rcsb.org/structure/4HHB), [EMD-1001](https://www.ebi.ac.uk/emdb/EMD-1001), [AlphaFold P69905](https://alphafold.ebi.ac.uk/entry/P69905), [PubChem CID 2244](https://pubchem.ncbi.nlm.nih.gov/compound/2244) and a Zenodo metadata search. The native WebKit window rendered 4HHB with chain controls. The browser flow saved 4HHB and found it under Favorites. EMD-1001 rendered once but repeated large transfers encountered EOF and network errors. The smaller [EMD-1003](https://www.ebi.ac.uk/emdb/EMD-1003) rendered with a stride of 2. Chromium reported WebGL draw warnings on the map path. The captured map was visible. These checks do not establish full map alignment, precision of decimated data or reliable multi-gigabyte transfer on all networks.

For the offline checks run `python tests/verify_phase1.py`, `node --test tests/*.test.mjs` and the locked native tests from the repository root. For explicitly approved live checks use `OXIRANYL_PUBLIC_TESTS=1 python -m unittest discover -s tests -p test_library.py -v`. The UI requests only public records. No new docking, DFT, training, screening or experimental assay evaluation was performed.

## Integration references

- [RCSB Search](https://search.rcsb.org/), [Data API](https://data.rcsb.org/) and [file formats](https://www.rcsb.org/docs/programmatic-access/file-download-services)
- [EMDB OpenAPI schema](https://www.ebi.ac.uk/emdb/api/schema) and [archive](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/)
- [Zenodo records API](https://developers.zenodo.org/), [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) and [AlphaFold OpenAPI](https://alphafold.ebi.ac.uk/api/openapi.json)
- [3Dmol.js viewer](https://3dmol.org/doc/GLViewer.html) and [volume data](https://3dmol.org/doc/VolumeData.html)

## Mac 0.4.1 software checks

On 15 December 2026 the Apple M5 running macOS 27.0.1 displayed the two-atom V3000 fixture through Finder and the packaged WebKit library. The mixed SDF selector switched between a single bond and a double bond. A malformed file was rejected and the following valid input opened. The six bundled-worker tests in `tests/verify_mac_properties.py` cover synthetic descriptors, original bytes including line endings, opposite tetrahedral tags at identical coordinates, charge, isotope, mixed SDF, expanded CDXML and negative controls. These checks do not cover every ChemDraw export or establish a molecule’s identity.

For display verification, the two [pinned input archives](../chemflow/public-inputs.json) matched their SHA-256 checksums. The [offline label check](../native/verify_labels.py) matched all 2,229 packed 1IEP protein atoms and 47,550 packed 8P0T protein atoms to the original coordinate records. The initial 8P0T comparison stopped on an author numbering mismatch. Using the label chain and sequence fields used by the saved model resolved it. Regenerating the table produced identical bytes. Synthetic controls checked a 1 Å separation, a 90° angle, selection source mismatch and collision avoidance.

The native tests passed in three groups of 21 standard tests, two hardware controls and one isolated report-pipe test. Maximum absolute CPU versus Metal field difference was 0.000002385 over 175,616 synthetic samples. On-screen SAR and BBB checks used a 980-point window. The initial Properties screenshot exposed split numeric values, corrected with measured columns and verified in the revised view.

The label filter describes proximity in a saved frame. Sampling, biological effects, affinity and thermodynamics remain outside these checks. Independent Glass review remains pending.

## Mac 0.5.0 software checks

On 15 December 2026, the Apple M5 development build used the packaged arm64 worker for one authorized offline test. A synthetic two-residue coordinate fixture and the two-atom synthetic MOL produced five poses. The check required finite values, the expected atom count and bond map, matching input hashes and an unchanged saved result after reload. A modified render coordinate failed the saved-study check. The Mac viewer then replayed the same result for pose, residue and cloud display checks.

The packaged checks in `tests/verify_mac_study.py` cover opposite tetrahedral assignments and signed volumes, double-bond geometry, ambiguous input, mixed SDF record selection, receptor mismatch and out-of-range inputs. The read-only library test uses temporary synthetic data. The viewer comparison includes a V3000 wedge drawing. No private files or public receptor studies were used for this test.

These checks exercise software behavior. They provide no evidence of pose accuracy, affinity, biological activity or general coverage of ChemDraw exports. Independent review remains pending.
