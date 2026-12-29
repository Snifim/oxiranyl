#!/bin/bash
# Offline, opt-in. Only "dock" starts searches. Use one directory for the full sequence.
set -euo pipefail
case "$1" in collect|sites|verify|dock|replay) ;; *) exit 2 ;; esac
[[ $2 =~ ^[a-zA-Z0-9_-]+$ ]] || exit 2
d="$PWD/build/lab0112/$2"
app=/Applications/Oxiranyl.app
if [ "$1" = sites ]; then
    test -f "$d/results.json"
    test ! -e "$d/source"
    mkdir "$d/source"
    git archive HEAD | tar -xf - -C "$d/source"
    { echo; sed 's/"1X70",/"1X70", "secondary",/' benchmarks/receptor_sites_0111.rs; } >> "$d/source/native/src/study/pocket_review.rs"
    cargo test --offline --locked --manifest-path "$d/source/native/Cargo.toml" --target-dir "$PWD/native/target" --jobs 2 \
        --bin oxiranyl study::pocket_review::coverage_0111 -- --ignored --exact
    test -s "$d/models/sites.json"
    exit 0
fi
if [ "$1" = collect ]; then
    test ! -e "$d"
    mkdir -p "$d/models" "$d/home" "$d/tmp"
fi
codesign --verify --strict "$app"
test "$(plutil -extract CFBundleShortVersionString raw "$app/Contents/Info.plist")" = 0.112.0
env -i PATH=/usr/bin:/bin HOME="$d/home" TMPDIR="$d/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    "$app/Contents/Resources/library/python/bin/python3.12" -I -B benchmarks/receptor_panel_0112.py "$1" "$d"
