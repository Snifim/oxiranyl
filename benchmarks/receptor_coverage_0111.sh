#!/bin/bash
# Opt-in Mac audit with pinned local files. No downloading, editing inputs or docking.
set -euo pipefail
case "$1" in first|repeat|review-a|review-b) ;; *) exit 2 ;; esac
rev=8ec723010a8a6047f772f722acc114a79af2fadd
d="$PWD/build/lab0111/coverage-$1"
app=/Applications/Oxiranyl.app
test ! -e "$d"
codesign --verify --strict "$app"
test "$(plutil -extract gitCommit raw "$app/Contents/Resources/properties/chemflow/build.json")" = "$rev"
mkdir -p "$d/source" "$d/models" "$d/home" "$d/tmp"
git archive "$rev" | tar -xf - -C "$d/source"
printf '\n' >> "$d/source/native/src/study/pocket_review.rs"
cat benchmarks/receptor_sites_0111.rs >> "$d/source/native/src/study/pocket_review.rs"
audit() {
    env -i PATH=/usr/bin:/bin HOME="$d/home" TMPDIR="$d/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
        "$app/Contents/Resources/library/python/bin/python3.12" -I -B benchmarks/receptor_coverage_0111.py "$1" "$d"
}
audit collect
cargo test --offline --locked --manifest-path "$d/source/native/Cargo.toml" --target-dir "$PWD/native/target" --jobs 2 \
    --bin oxiranyl study::pocket_review::coverage_0111 -- --ignored --exact
audit summarize
shasum -a 256 "$d/coverage.json"
