#!/bin/sh
# Unreduced Run A (C) split over W workers on the level-2 index:  run_full_par.sh q p n W [outdir]
#   BIN    = path of the msrdA binary   (default: ../../build/msrdA relative to this script)
#   outdir = where the per-worker json/log files go (default: ../../out/m2_search relative to this script)
set -e
q=$1; p=$2; n=$3; W=$4
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${5:-$HERE/../../out/m2_search}
BIN=${BIN:-$HERE/../../build/msrdA}
mkdir -p "$OUT"
pids=""
w=0
while [ $w -lt $W ]; do
  "$BIN" $p $n $q $q full $W $w "$OUT/q${q}_A_full_w${w}of${W}.json" $q > "$OUT/q${q}_A_full_w${w}of${W}.log" 2>&1 &
  pids="$pids $!"
  w=$((w+1))
done
rc=0
for pid in $pids; do wait $pid || rc=1; done
exit $rc
