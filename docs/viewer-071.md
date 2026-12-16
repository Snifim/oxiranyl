# Oxiranyl 0.7.1 · Mac viewer checks

## What changed

The Layers button now opens the right inspector. The active representation and camera framing no longer assign opacity presets. Both layer values persist for the current session. Use **Restore opaque view** for an explicit reset.

The viewer caches the protein display grid as an 8-bit texture when it builds the mesh. The front plane samples that grid in the model frame at the surface threshold. A depth-tested gray face distinguishes the exposed interior. The fill follows surface opacity and can be disabled. Grid sampling, quantization and mesh interpolation can produce small differences along the rim. The surface is a smoothed display envelope. It cannot establish a physical boundary, binding interaction or density value.

Cut depth, slice center and width are in Å along the viewing axis. The ligand buttons use the selected pose's atom centers in the current rotation. They apply a 0.5 Å display margin. They leave all coordinates and saved results intact. See the [trackpad guide](structure-library.md#see-the-pocket-in-3d).

## Reproduction

Run the standard native release tests and the package script from [desktop setup](native.md). The pointer tests exercise layer changes at 0%, 37% and 100%, a hidden inspector, both Shift-scroll axes, pinch and Option-scroll, fine motion, bounds, orientation and ligand fitting.

Run the packaged executable with `--check-071` in an empty directory. Use another empty directory for `--check-070`. Both produce app-only PPM captures. Run `python tests/verify_mac_viewer.py FOLDER` from the repository root on each folder. These checks use built-in public examples and the synthetic panel.

The 0.7.1 check samples every sixth pixel in both dimensions in the central portion of the model. It counts a change when a color channel differs by more than six out of 255. It allows up to 0.2% changed samples on return to Both or when switching the fill on a transparent surface. It also requires a visible difference for ribbons, each fill and the two section modes. These thresholds are rendering checks.

## Local observations on 16 December 2026

The lead ran Rust 1.100.1 with the locked dependencies on Apple M5 and Python 3.14.10. The first compile exposed a mismatch between borrowed GPU data and owned fallback data. Both paths now pass slices to the same mesh and texture builder. The 44 standard and three opt-in native tests passed. The standalone Metal compiler was unavailable. The app compiled shaders at runtime and rendered all 19 views on Metal.

At surface 0.37 and ribbons 0.72, switching to Surface changed 29.75% of the sampled pixels. Returning to Both changed 0.00% relative to the starting view. Fill changed 59.88% of cutaway samples and 69.85% of slice samples. At zero surface opacity it changed 0.00%. The legacy occlusion check counted 4,711 visible gold pixels with the opaque surface and 23,083 with the transparent surface.

The Python suite passed 50 tests with 17 optional environment and provider checks skipped. Two runs of each Phase I fixture matched source archives and reports. SHA-256 values were `274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f` for synthetic.mol and `0938ce99b05ff74b53f0dd86d754b7716fa8aa9e2ee73f2dfd265b48f5abad8d` for pair.sdf.

The arm64 signature, disk image and checksum checks passed. The local disk image SHA-256 was `a4c03a11195b76a277b161731d14f29cdfdb11a74c84403bb9fdfe9abb285542`. Local logs and captures are under `build/071`, with Phase I reports in `build/verify-ecka9p50`. The previous installer remains under `build/071/previous`.

## Limits

Gesture tests used simulated input. Physical trackpad feel remains unverified. No installation, new docking, coordinate download or model evaluation was performed. These engineering checks carry no independent scientific sign-off.
