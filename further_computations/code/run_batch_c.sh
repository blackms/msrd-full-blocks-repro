#!/bin/bash
# batch c: side searches (3 single-threaded streams) + more PR/join runs (3 OpenMP threads)
cd "$(dirname "$0")"
O=../out
t() { /usr/bin/time -f "%e s wall" -o "$O/$1.time" "${@:2}" > "$O/$1.log" 2>&1; }
( t arcsub_F16_1blk_t13 timeout 2400 ./arcsub 2 2 1 13 ) &
( t rank2comp_5_1 timeout 3000 ./rank2comp 5 1 0; t gfcheck_2_1_5 timeout 900 ./gfcheck 2 1 5 ) &
( t mono5_5_1 timeout 900 ./mono5 5 1 0 nofull; t mono5_7_1 timeout 900 ./mono5 7 1 0 nofull; t mono5_2_3 timeout 900 ./mono5 2 3 0 nofull; t gfcheck_3_1_4 timeout 900 ./gfcheck 3 1 4 ) &
( export OMP_NUM_THREADS=3
  t quad4_2_4_5_skip0 ./quad4 2 4 5 0
  t quad4_7_1_7_skip0 ./quad4 7 1 7 0
  t quad4_13_1_5_skip1 ./quad4 13 1 5 1
  t quad4_2_2_10_skip1 ./quad4 2 2 10 1
  t quad4_2_3_7_skip0 timeout 4200 ./quad4 2 3 7 0 ) &
wait
