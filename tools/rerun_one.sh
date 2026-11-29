#!/bin/sh
# usage: tools/rerun_one.sh <manifest> <id>   -- re-run ONE manifest row in its own private copy of build/ (parallel-safe, resumable).
# Result line -> build_rows/<id>.res (skipped if it already exists), full stdout -> build_rows/<id>.out
ROOT=$(cd "$(dirname "$0")/.." && pwd)
M=$1; I=$2
mkdir -p "$ROOT/build_rows"
[ -s "$ROOT/build_rows/$I.res" ] && exit 0
[ -d "$ROOT/build" ] || "$ROOT/tools/mkwork.sh"
rm -rf "$ROOT/build_rows/w_$I"; cp -r "$ROOT/build" "$ROOT/build_rows/w_$I"
RC_BUILD="$ROOT/build_rows/w_$I" python3 "$ROOT/tools/runcheck.py" "$M" "$I" > "$ROOT/build_rows/$I.tmp" 2>&1
cp "$ROOT/build_rows/w_$I/_out/$I.out" "$ROOT/build_rows/$I.out" 2>/dev/null
mv "$ROOT/build_rows/$I.tmp" "$ROOT/build_rows/$I.res"
rm -rf "$ROOT/build_rows/w_$I"
