#!/bin/bash
cd "$(dirname "$0")"
O=../out
( /usr/bin/time -f "%e s wall" -o $O/rank2q2_m6.time ./rank2q2 6 > $O/rank2q2_m6.log 2>&1; if [ -e $O/sys_rank2q2_m6.txt ]; then ./validate $O/sys_rank2q2_m6.txt > $O/validate_rank2q2_m6.log 2>&1; fi ) &
( export OMP_NUM_THREADS=1
  for a in "11 1 5" "13 1 5"; do tag=$(echo $a | tr ' ' '_'); ./quad4_cert $a 0 > $O/quad4cert_$tag.log 2>&1; ./certcheck3 $a 0 < $O/quad4cert_$tag.log > $O/certcheck3_$tag.log 2>&1; done ) &
wait
