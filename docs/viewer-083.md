# Oxiranyl 0.8.3 · Mac viewer and recovery checks

The [Mac guide](structure-library.md#adjust-the-workspace) shows the controls. This record covers the desktop shell, saved-file restoration and display of existing results. The lead ran these software checks on 16 December 2026 with the public examples and synthetic fixtures. There was no new docking, model evaluation, coordinate download or scientific sign-off.

## What to expect

- When a hidden sidebar or inspector slides in, the viewer keeps its size. Pinning the panel reserves space. The dark panels use solid charcoal. The resize handle has a 12-point hit area and a one-device-pixel hover cue. A scrollable area shows a rounded 8-point thumb on pointer entry, widening to 11 points at the bar.
- **Hide all residues**, **Show residues** and **Pocket labels** retain the camera. Selecting a residue deliberately shifts the center. **Fit ligand** and **Reset view** deliberately change framing.
- For the cloud opacity control `x` from 0 to 1, display gain is `x × (1 + 5x³)`. Dense regions can saturate. **Focus cloud** caps the displayed surface and ribbon opacities at 0.12 and 0.25 while the cloud is visible. The stored settings, pose coordinates, scores and overlap calculation stay the same. Shadows and smooth normals are display effects.
- Recovery is local and enabled by default. It keeps at most six unencrypted JSON copies. **Resume** requires user action and clears approvals. The [recovery limits](structure-library.md#resume-a-local-copy) describe what to export separately.

## Reproduce the checks

Use the [Mac setup](native.md#apple-silicon) and a fresh output directory for each capture. Use an isolated home for the test processes. The switches below capture the application only. They use the packaged worker and the bundled tutorial. Keep optional scientific checks off.

```sh
python tests/verify_phase1.py
cargo test --locked --release --target aarch64-apple-darwin --manifest-path native/Cargo.toml
bash native/macos/package.sh
```

For a tested installation, run the following from the project root. Point `app` at the packaged executable instead to test a candidate.

```sh
set -e
app=/Applications/Oxiranyl.app/Contents/MacOS/Oxiranyl
root=$(mktemp -d "$PWD/build/viewer-083.XXXXXXXX")
for check in 083 071 080
do
  mkdir -p "$root/$check/home"
  (cd "$root/$check" && HOME="$PWD/home" CFFIXED_USER_HOME="$PWD/home" "$app" "--check-$check" >render.log 2>&1)
done
python tests/verify_mac_083.py "$root/083"
python tests/verify_mac_viewer.py "$root/071"
python - "$root/080/roundtrip.json" <<'PY'
from pathlib import Path
import json, sys
saved = json.loads(Path(sys.argv[1]).read_bytes())
reference = json.loads(Path("examples/tutorial/07-repeated-study.json").read_bytes())
if saved != reference or len(saved["poses"]) != 30:
    raise SystemExit("Saved tutorial changed")
PY
```

## Local results for build 24

The [tested code](https://github.com/Snifim/oxiranyl/commit/929f5e997e90fe0695201ae8b38ad67e447697b8) ran on Apple M5, macOS 27.0.1, with Rust 1.100.1 and Python 3.14.10. The locked native release suite passed 56 tests. Three additional checks ran separately with the hardware and packaged resources. All three passed, including the synthetic worker pipe and CPU versus Metal density comparison. Maximum absolute difference was 0.0000023841858 over 175,616 points.

| Check | Observation |
| --- | --- |
| Packaged and installed app | Both passed 17 interface views. The rotated 1624 × 1270 model image was byte-identical after each hide and restore cycle. Hidden and visible versions differed. |
| Panels | Moving the simulated pointer to either edge revealed the requested panel. After scrolling in the inspector and leaving, the 1888 × 874 model matched its initial image. The inspector thumb measured 16 physical pixels at 2×. |
| Contrast | The inspector hover cue differed from its background by 23 grayscale levels out of 255 in both themes. Dark panel samples at three heights on each side were all 24. The full light-mode comparison image matched build 23 exactly. |
| Layer changes | Switching Both → Surface changed 27.87% of sampled pixels. Returning to Both changed 0.00% relative to the original. The cut and slice fills changed 58.98% and 69.33% relative to the open sections. With a transparent surface the fill changed 0.00%. |
| Recovery | The saved tutorial restored with approvals cleared. The separate archive round trip reproduced the full JSON value including all 30 poses. |
| File checks | 60 Python tests passed. The suite skipped 12 RDKit, three model, one chemistry-tool and one public API test. Both synthetic fixtures produced matching archives, embedded JSON and reports in separate fresh directories. |

The initial pointer test dismissed the temporary panel too early. The final test uses timed input. An early hover cue measured 93 levels in Dark and was replaced with fixed grays. A pointer over an atom added a hover label during an image comparison, so the final comparison keeps the pointer off atom markers. The sandbox initially blocked local loopback tests. The suite passed with loopback access. The standalone Metal compiler was unavailable locally. Metal compiled the shaders at runtime. The small tutorial’s full assembly still used the CPU surface fallback when its grid was out of bounds.

Local ignored evidence is under `build/083/` in `build24.log`, `hardware24.log`, `flat24/`, `installed24-083/`, `installed24-071/`, `installed24-080/` and `phase24-local.log`. The repeated fixture outputs are under `build/verify-pympqwgk/`. The failed attempts are preserved locally. The ad hoc signature, installed bundle and backup were checked on this Mac. A separate [GitHub installer run](https://github.com/Snifim/oxiranyl/actions/runs/49933061901) builds its own disk image.

| Local file or input | SHA-256 |
| --- | --- |
| Installed arm64 executable | `76866984aa4ac748aae2de294265a37d4f92fb9bf4249f27b0fc8ec03271bfb4` |
| Local disk image | `e590fbf5465c74caa02a5f1bc99c793ba536abf5ac0ffb4d2ec92dbb64663d07` |
| Rotated model PNG | `dd0e6290c5199f916fb158cd473a1c64efd3b94b2f0b415a859087184cdda3f4` |
| `examples/tutorial/07-repeated-study.json` | `902ab38a390b3e2ba8550cea44ce79b3cb60c518c597f6182ff77091ebd4a697` |
| `examples/synthetic.mol` | `274da6e0b471742966f8ca1c16ce65b1312252fd238e32ea092480cae7cbf48f` |
| `examples/pair.sdf` | `0938ce99b05ff74b53f0dd86d754b7716fa8aa9e2ee73f2dfd265b48f5abad8d` |

Pixel comparisons apply within the same session and renderer. Different GPUs, scaling or system fonts can change images. These tests do not establish docking accuracy, physical dynamics, affinity or BBB performance. Independent Glass review and scientific promotion remain separate.
