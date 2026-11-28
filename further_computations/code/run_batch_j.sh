#!/bin/bash
# batch j: second runs (other primitive polynomial) for (16,5) and (7,7), 2 threads each
cd "$(dirname "$0")"
O=../out
export OMP_NUM_THREADS=2
( /usr/bin/time -f "%e s wall" -o $O/quad4_2_4_5_skip1c.time ./quad4 2 4 5 1 > $O/quad4_2_4_5_skip1c.log 2>&1 ) &
( /usr/bin/time -f "%e s wall" -o $O/quad4_7_1_7_skip1c.time ./quad4 7 1 7 1 > $O/quad4_7_1_7_skip1c.log 2>&1 ) &
wait
