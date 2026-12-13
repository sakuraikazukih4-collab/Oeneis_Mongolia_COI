#!/usr/bin/env bash
# Run from anywhere: bash run_all.sh
# 1. K2P distances (MEGA-CC) and Supplementary material 5
# 2. Table 2 (uses results/megacc/K2P.meg written by step 1)
set -euo pipefail
cd "$(dirname "$0")"

command -v megacc >/dev/null || { echo "megacc (MEGA-CC) not found in PATH" >&2; exit 1; }

python3 script/1_supplementary5_distances.py
python3 script/2_table2_coi_summary.py