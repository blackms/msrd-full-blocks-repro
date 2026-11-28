#!/bin/sh
# Orbit-reduced runs of both programs:  run_orbit.sh q p n [outdir]
#   python (line weights) computes the H-orbits on admissible B_2 and c_j(O); C (forbidden points) recounts c_j
#   under the same representatives, and once more with its own first admissible subline ("-").
#   PY     = python interpreter          (default: python3)
#   BIN    = path of the msrdA binary    (default: ../../build/msrdA relative to this script)
#   outdir = where the json/log files go (default: ../../out/m2_search relative to this script)
set -e
q=$1; p=$2; n=$3
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${4:-$HERE/../../out/m2_search}
BIN=${BIN:-$HERE/../../build/msrdA}
PY=${PY:-python3}
mkdir -p "$OUT"
$PY "$HERE/searchB.py" $q orbit --collect $((q-1)) --out "$OUT/q${q}_B_orbit.json" > "$OUT/q${q}_B_orbit.log" 2>&1
$PY -c "
import json, sys
d=json.load(open(sys.argv[1]))
open(sys.argv[2],'w').write(''.join(' '.join(map(str,o['rep_codes']))+'\n' for o in d['orbits']))
" "$OUT/q${q}_B_orbit.json" "$OUT/q${q}_reps.txt"
"$BIN" $p $n $q $q reps "$OUT/q${q}_reps.txt" "$OUT/q${q}_A_reps.json" $((q+1)) > "$OUT/q${q}_A_reps.log" 2>&1
"$BIN" $p $n $q $q reps - "$OUT/q${q}_A_first.json" $((q+1)) > "$OUT/q${q}_A_first.log" 2>&1
