#!/bin/bash
# Offline development-only verification on already-pinned inputs. No docking.
set -euo pipefail
[[ "$1" =~ ^[a-zA-Z0-9]+$ ]]
app="$2"
d="$PWD/build/lab0113/$1"
test ! -e "$d"
mkdir -p "$d/home" "$d/tmp" "$d/source"
audit() {
  env -i PATH=/usr/bin:/bin HOME="$d/home" TMPDIR="$d/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    "$app/Contents/Resources/library/python/bin/python3.12" -I -B benchmarks/fragment_0113.py "$1" "$2"
}
audit collect "$1"
git archive HEAD | tar -xf - -C "$d/source"
{ echo; cat benchmarks/receptor_sites_0111.rs; } >> "$d/source/native/src/study/pocket_review.rs"
cargo test --offline --locked --manifest-path "$d/source/native/Cargo.toml" --target-dir "$PWD/native/target" --jobs 2 \
  --bin oxiranyl study::pocket_review::coverage_0111 -- --ignored --exact
test -s "$d/models/sites.json"
audit verify "$1"
