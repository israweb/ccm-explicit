#!/bin/sh
# Assemble a flat scratch working directory build/ that mirrors the layout the scripts were written for:
# every source file, stored log/pickle/json and data file in one directory (copies, so stored results are never overwritten).
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$ROOT/build"
for d in "$ROOT"/src/*/ "$ROOT"/certificates/*/ "$ROOT"/data/; do
  [ -d "$d" ] && cp -n "$d"* "$ROOT/build/" 2>/dev/null || true
done
