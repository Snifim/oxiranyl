#!/bin/bash
# Run from repository root, with the app bundle as argument. No runtime installs.
set -euo pipefail
bundle=$1
cache=build/library
dest="$bundle/Contents/Resources/library"
mkdir -p "$cache" "$dest/chemflow/web" "$dest/chemflow/library"
fetch() {
    local url=$1 path="$cache/$2" sha=$3
    if [[ ! -f "$path" ]]; then
        curl -fsSL --proto '=https' --retry 3 "$url" -o "$path.download"
        echo "$sha  $path.download" | shasum -a 256 -c -
        mv "$path.download" "$path"
    fi
    echo "$sha  $path" | shasum -a 256 -c -
}
fetch 'https://registry.npmjs.org/3dmol/-/3dmol-3.0.0.tgz' viewer.tgz d1b5e401c24d97816c5d2d7b381b735ed5ada38cc1aae5a6e836a0d707ac953c
fetch 'https://files.pythonhosted.org/packages/51/e9/3a7820be2bb0fe53b6bc9c3be26d3d1158004e4c3ab953aa6840b955b1e9/truststore-0.10.5-py3-none-any.whl' trust.zip 9aaaedaefaf06d8b206278cf8b5012bc897f485a874503501e12d776df78951c
fetch 'https://github.com/astral-sh/python-build-standalone/releases/download/20261215/cpython-3.12.16%2B20261215-aarch64-apple-darwin-install_only_stripped.tar.gz' runtime.tgz 608715a9847420a9928bdf8d2fb8138b85fdd688880a5f957c25513160597255
tar -xOf "$cache/viewer.tgz" package/build/3Dmol-min.js > "$dest/chemflow/web/3Dmol-min.js"
tar -xOf "$cache/viewer.tgz" package/LICENSE > "$dest/3Dmol-LICENSE.txt"
unzip -qo "$cache/trust.zip" -d "$dest"
tar -xzf "$cache/runtime.tgz" -C "$dest" python
cp native/macos/library_boot.py "$dest/"
cp chemflow/__init__.py "$dest/chemflow/"
cp chemflow/library/*.py "$dest/chemflow/library/"
cp chemflow/web/library.{html,js,css} "$dest/chemflow/web/"
xcrun swiftc -target arm64-apple-macosx14.0 -O native/macos/library.swift -o "$bundle/Contents/MacOS/LibraryWindow"
codesign --force --sign - --timestamp=none "$bundle/Contents/MacOS/LibraryWindow"

# Separate module directory used only by the offline descriptor process.
props="$bundle/Contents/Resources/properties"
mkdir -p "$props/chemflow"
fetch 'https://files.pythonhosted.org/packages/a7/a9/c5aab08a14e225ccea187905d7d90b4d8dd2e68ba0757d8a2de84b090091/rdkit-2026.9.3-1-cp312-cp312-macosx_11_0_arm64.whl' rdkit-8ad5221d00.whl 8ad5221d009dcba0da76674095ba5ed8e45449e103dec7a1e43a8c12ef4ffe37
unzip -qo "$cache/rdkit-8ad5221d00.whl" -d "$props"
fetch 'https://files.pythonhosted.org/packages/8a/92/6de34324a266b73c04ba977db5864b9016500076b26f09078a565f527d34/numpy-2.5.5-cp312-cp312-macosx_14_0_arm64.whl' numpy-a3856a97e4.whl a3856a97e48ed8371c680fb04120b99fbcc29f2076ebe6dc3deb34f77947c5ca
unzip -qo "$cache/numpy-a3856a97e4.whl" -d "$props"
fetch 'https://files.pythonhosted.org/packages/39/4b/f2ed53d83aa44ac19599ac0a54897f867fafb95f406980d1e24083f8cbe3/pillow-13.0.0-cp312-cp312-macosx_11_0_arm64.whl' pillow-fc481f742c.whl fc481f742ccda20e9ed760b8f978dff50f2a4e9bc253ac167fb0a05b0783ef52
unzip -qo "$cache/pillow-fc481f742c.whl" -d "$props"
cp chemflow/{__init__.py,intake.py,report.py,lab.py,lab-reference.zip,properties.py,molecules.py,projects.py,project_assays.py,research.py,project_links.py,project_diagnostics.py,project_report.py,campaign.py,pocket_search.py,site_inspection.py,series_evidence.py,series_print.py,project_backup.py,receptor_scope.py,scheme.py} "$props/chemflow/"
cp native/worker.py "$props/"
# Fail packaging if the worker and app would identify different releases.
release=$(plutil -extract CFBundleShortVersionString raw "$bundle/Contents/Info.plist")
build=$(plutil -extract CFBundleVersion raw "$bundle/Contents/Info.plist")
grep -Fxq "version = \"$release\"" native/Cargo.toml
cp "$OXIRANYL_BUILD_METADATA" "$props/chemflow/build.json"
test "$(plutil -extract application raw "$props/chemflow/build.json")" = "$release"
test "$(plutil -extract build raw "$props/chemflow/build.json")" = "$build"
cp benchmarks/pose_audit.py benchmarks/ranking_study.py "$props/chemflow/"

# Pinned Apple Silicon components. CI stages arm64 binaries even on an Intel host.
fetch 'https://files.pythonhosted.org/packages/b0/3e/a6497e1c2c9bc6ed2b79e0f2d31a4ce509fd2a9eed4e4f7ac63eda8113cb/gemmi-0.7.5-cp312-cp312-macosx_11_0_arm64.whl' gemmi-5682920985.whl 5682920985109c6a08616ae9aae080f8b46a9714534dc864b535e3e6d203d5b8
unzip -qo "$cache/gemmi-5682920985.whl" -d "$props"
fetch 'https://files.pythonhosted.org/packages/a5/f6/a5b82f8abbe14d134691b8b903696f701d25a081353a29dc655c364d9e62/scipy-1.18.1-cp312-cp312-macosx_14_0_arm64.whl' scipy-7bbf207c44.whl 7bbf207c4453ce1ad2e00b17313852b33310b83090c2311bdaf97f93c0380d12
unzip -qo "$cache/scipy-7bbf207c44.whl" -d "$props"
fetch 'https://files.pythonhosted.org/packages/88/a0/4bbe2a480bdc278e9709ba2b536afc63fafd8cf5d51c247decd267c07277/meeko-0.8.0-py3-none-any.whl' meeko-38e73da7f0.whl 38e73da7f0b11f7f8f0bfb2c481ccd148b8dfb9957522655b5cb0c4f6d68d1d6
unzip -qo "$cache/meeko-38e73da7f0.whl" -d "$props"
fetch 'https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_mac_aarch64' vina-1.2.7-arm64 823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1
fetch 'https://raw.githubusercontent.com/forlilab/AutoDock-Vina/v1.2.7/LICENSE' vina-license cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30
install -m 755 "$cache/vina-1.2.7-arm64" "$bundle/Contents/MacOS/vina"
test "$(lipo -archs "$bundle/Contents/MacOS/vina")" = arm64
codesign --verify --strict "$bundle/Contents/MacOS/vina"
cp "$cache/vina-license" "$props/Vina-LICENSE.txt"
cp docs/bbb-025-credits.md docs/data-091.md docs/evidence-092.md docs/evidence-093.md docs/evidence-094.md docs/evidence-095.md docs/evidence-096.md docs/evidence-097.md docs/evidence-098.md docs/evidence-099.md docs/evidence-0991.md docs/evidence-0992.md docs/evidence-0100.md docs/evidence-0101.md docs/evidence-0102.md docs/evidence-0103.md docs/evidence-0104.md docs/evidence-0105.md docs/evidence-0106.md docs/evidence-0110.md docs/evidence-0111.md docs/evidence-0112.md docs/evidence-0113.md docs/evidence-0120.md docs/evidence-0150.md docs/evidence-0151.md docs/evidence-0152.md benchmarks/atlas-091.json benchmarks/bbb-sources.json "$bundle/Contents/Resources/"
cp benchmarks/mac-bbb-024.json chemflow/{bbb_features.py,bbb_research.py,bbb_panel.py,bbb-panel.json.gz,imatinib-graph.json,bbb-policy.json.gz,ligand_review.py} "$props/chemflow/"
cp benchmarks/mac-bbb.json "$props/chemflow/"
cp chemflow/{custom.py,rigid_receptor.py,structure_review.py,fragment_ends.py,ligand_starts.py,mac_study.py,study_plan.py,study_record.py,pose_families.py,local_bbb.py,atom_preview.py,bbb-forest.json.gz,studies.py,sar.py,public-inputs.json} "$props/chemflow/"

# Explicit local academic build only. Keep the optional data out of public builds.
if [[ -n "${OXIRANYL_ACADEMIC_091:-}" ]]; then
    for f in bbb-research-091.json.gz logd-091.json.gz; do
        case "$f" in
            bbb-*) pin=a80661b759306e78e3c30d37a836d2d8985f970a7777535e7e80c844ead22285 ;;
            logd-*) pin=b52224072a92ca64f78c4a93f7b343b51e854da9fcd593b009fafaeac08bebde ;;
        esac
        cp "$OXIRANYL_ACADEMIC_091/$f" "$props/chemflow/$f"
        test "$(shasum -a 256 "$props/chemflow/$f" | awk '{print $1}')" = "$pin"
    done
fi

# CPU dynamics. Load only from the isolated app worker.
fetch 'https://files.pythonhosted.org/packages/b7/e3/6186297d001c6107d1615f3f8b9b5d06a38de991cfa2fa987467a448e848/openmm-8.6.1-cp312-cp312-macosx_10_12_universal2.whl' openmm-1ab4a634ae.whl 1ab4a634ae3d0b0784dc5731ae5efb658ec92baf0e4a139c72f6510309791d22
unzip -qo "$cache/openmm-1ab4a634ae.whl" -d "$props"
fetch 'https://raw.githubusercontent.com/openmm/openmm/8.6.1/docs-source/licenses/Licenses.txt' openmm-Licenses.txt 437b7168cc997abea3b5f2a9e0fb6894f96de77b9c69be428ccfcfe9bed58293
fetch 'https://raw.githubusercontent.com/openmm/openmm/8.6.1/docs-source/licenses/GPL.txt' openmm-GPL.txt 8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903
fetch 'https://raw.githubusercontent.com/openmm/openmm/8.6.1/docs-source/licenses/LGPL.txt' openmm-LGPL.txt 9ccf26cfe845e0eb8bb58053e47366e7ab6b697ae010f7650978d4b71b7d1fc1
cp "$cache"/openmm-{Licenses,GPL,LGPL}.txt "$props/"
mkdir -p "$props/chemflow/dynamics/data"
cp chemflow/dynamics/abl16.json chemflow/dynamics/gcg.json chemflow/dynamics/helix.json chemflow/dynamics/*.py "$props/chemflow/dynamics/"
grep -Fxq "BUILD = \"$release\"" "$props/chemflow/dynamics/solvent_runs.py"
cp native/data/{abl,docking,labels}.json chemflow/web/{tv-results,tv20s}.json "$props/chemflow/dynamics/data/"

# Optional local development build. No ambient PATH lookup or package downloads.
if [[ -n "${OXIRANYL_AMBER_PREFIX:-}" ]]; then
    python3 -I native/macos/amber_runtime.py "$OXIRANYL_AMBER_PREFIX" "$props/amber"
fi
