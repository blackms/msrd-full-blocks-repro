#!/bin/sh
# q = 5: Run A (C, forbidden points, no symmetry beyond B_1), Run B (python, line weights, descending order),
# Run B-orbit (python, Stab(B_1)-orbit representatives at level 2).      run_q5.sh [outdir]
#   PY, BIN, outdir: as in run_orbit.sh
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$HERE/../../out/m2_search}
BIN=${BIN:-$HERE/../../build/msrdA}
PY=${PY:-python3}
mkdir -p "$OUT"
"$BIN" 5 2 5 5 full 1 0 "$OUT/q5_A_full.json" 4 > "$OUT/q5_A_full.log" 2>&1
$PY "$HERE/searchB.py" 5 orbit --collect 5 --out "$OUT/q5_B_orbit.json" > "$OUT/q5_B_orbit.log" 2>&1
$PY "$HERE/searchB.py" 5 full --collect 5 --out "$OUT/q5_B_full.json" > "$OUT/q5_B_full.log" 2>&1
