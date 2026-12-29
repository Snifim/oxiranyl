#!/bin/bash
# Invoke at build time from a clean checkout. Keep the report outside the signed app.
set -euo pipefail
revision=$(git rev-parse --verify HEAD)
git diff --quiet HEAD --
test "$(git show -s --format=%ct HEAD)" = "${SOURCE_DATE_EPOCH:?missing source epoch}"
printf 'source=%s\nepoch=%s\ntarget=aarch64-apple-darwin\ndeployment=%s\n' \
  "$revision" "$SOURCE_DATE_EPOCH" "${MACOSX_DEPLOYMENT_TARGET:?missing deployment target}"
printf 'host=%s\n' "$(uname -m)"
rustc -Vv
cargo -V
if [[ "$(xcode-select -p)" == *Xcode*.app/* ]]; then
  xcodebuild -version
else
  xcrun clang --version | sed -n '1p'
fi
xcrun --sdk macosx --show-sdk-version
shasum -a 256 native/Cargo.lock native/macos/guides.txt native/macos/library.sh
