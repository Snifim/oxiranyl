#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../.."
[[ "$(uname -s)" == Darwin ]] || {
    echo 'Build on macOS with Rust and Xcode command line tools.' >&2
    exit 1
}
export SOURCE_DATE_EPOCH="$(git show -s --format=%ct HEAD)"
export MACOSX_DEPLOYMENT_TARGET=14.0
rustc -Vv
cargo --version
export CARGO_TARGET_DIR="$PWD/build/macos-target"
mkdir -p "$CARGO_TARGET_DIR"
bash native/macos/build-record.sh > "$CARGO_TARGET_DIR/macos-toolchain.txt"
stage=$(mktemp -d "$CARGO_TARGET_DIR/package.XXXXXXXX")
bundle="$stage/image/Oxiranyl.app"
exe="$bundle/Contents/MacOS/Oxiranyl"
mkdir -p "$bundle/Contents/MacOS" "$bundle/Contents/Resources" "$stage/Oxiranyl.iconset"
cp native/macos/Info.plist "$bundle/Contents/"
plutil -lint "$bundle/Contents/Info.plist"
xcrun swift native/macos/icon.swift "$stage/Oxiranyl.iconset"
iconutil -c icns "$stage/Oxiranyl.iconset" -o "$bundle/Contents/Resources/Oxiranyl.icns"

# Compile the same MSL used at runtime even on a headless runner.
check_shaders() {
    local developer source="$1"
    for developer in "$(xcode-select -p)" /Applications/Xcode_16*.app/Contents/Developer; do
        [[ -d "$developer" ]] || continue
        if DEVELOPER_DIR="$developer" xcrun -sdk macosx metal -c "$source" -o "$stage/check.air" 2>"$stage/shader.log"; then
            test -s "$stage/check.air"
            echo "Compiled Metal shaders from $(basename "$source")"
            return 0
        fi
    done
    if [[ -f "$stage/shader.log" ]]; then cat "$stage/shader.log" >&2; fi
    if [[ "${GITHUB_ACTIONS:-}" == true || -x "$(xcrun -sdk macosx -f metal 2>/dev/null)" ]]; then
        echo "error: Metal shader check failed" >&2
        return 1
    fi
    echo "Metal compiler unavailable. Runtime compilation requires a Metal device."
}
check_shaders native/src/compute/kernels.metal
export OXIRANYL_DENSITY_MSL="$stage/density.metal"
target=aarch64-apple-darwin
export OXIRANYL_BUILD_METADATA="$stage/build.json"
args=(--locked --release --target "$target" --manifest-path native/Cargo.toml)
if [[ "$(uname -m)" == arm64 ]]; then
    cargo test "${args[@]}" -- --nocapture
else
    # Execute the same UI and data tests on the host, then link the arm64 binary.
    CARGO_PROFILE_DEV_DEBUG=0 cargo test --locked --manifest-path native/Cargo.toml -- --nocapture
fi
test -s "$OXIRANYL_DENSITY_MSL"
check_shaders "$OXIRANYL_DENSITY_MSL"
cargo build "${args[@]}"
install -m 755 "$CARGO_TARGET_DIR/$target/release/oxiranyl" "$exe"
archs=$(lipo -archs "$exe")
if [[ "$archs" != arm64 ]]; then
    echo "error: Expected an arm64 executable, got $archs" >&2
    exit 1
fi
echo "Verified executable architecture $archs"
otool -L "$exe"
bash native/macos/library.sh "$bundle"
codesign --force --sign - --timestamp=none "$bundle"
codesign --verify --strict --verbose=2 "$bundle"
python3 -B tests/mac_inventory.py "$bundle" "$(git rev-parse HEAD)" > "$CARGO_TARGET_DIR/macos-inventory.json"
ln -s /Applications "$stage/image/Applications"
cd build
dmg=Oxiranyl-Apple-Silicon.dmg
for attempt in 1 2 3; do
    if hdiutil create -volname Oxiranyl -srcfolder "$stage/image" -ov -format UDZO "$dmg"; then break; fi
    if [[ "$attempt" == 3 ]]; then echo "error: Unable to create disk image" >&2; exit 1; fi
    sleep 4
done
hdiutil verify "$dmg"
shasum -a 256 "$dmg" | tee "$dmg.sha256"
shasum -a 256 -c "$dmg.sha256"
if [[ "${GITHUB_ACTIONS:-}" == true ]]; then
    echo "::notice::Verified $archs image $(cat "$dmg.sha256")"
fi
