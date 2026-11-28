#!/bin/bash
# batch e (1 thread): exact maximum for (2,1^b), k = 4 over F_16; second program for (3^3,2) over F_64
cd "$(dirname "$0")"
O=../out
: > $O/arcsub_F16_targets.log
for t in 9 10 11 12; do timeout 500 ./arcsub 2 2 1 $t > $O/arcsub_F16_1blk_t$t.log 2>&1; echo "t=$t exit $?" >> $O/arcsub_F16_targets.log; done
/usr/bin/time -f "%e s wall" -o $O/bf332_2_2.time timeout 2400 ./bf332 2 2 0 > $O/bf332_2_2.log 2>&1
