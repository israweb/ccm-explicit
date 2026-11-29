#!/bin/sh
# regenerate certificates/RERUN_REPORT.md from tools/rerun_header.md + build_rows/*.res + tools/rerun_notes.tsv
cd "$(dirname "$0")/.." && (cat tools/rerun_header.md; python3 tools/mkreport.py) > certificates/RERUN_REPORT.md
