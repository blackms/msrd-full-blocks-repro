#!/bin/bash
cd "$(dirname "$0")"
O=../out
/usr/bin/time -f "%e s wall" -o $O/rank2comp_v2_2_2.time ./rank2comp_v2 2 2 0 > $O/rank2comp_v2_2_2.log 2>&1
/usr/bin/time -f "%e s wall" -o $O/rank2comp_v2_5_1.time timeout 5400 ./rank2comp_v2 5 1 0 > $O/rank2comp_v2_5_1.log 2>&1
