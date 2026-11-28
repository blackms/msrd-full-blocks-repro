#!/bin/bash
cd "$(dirname "$0")"
O=../out
t() { /usr/bin/time -f "%e s wall" -o "$O/$1.time" "${@:2}" > "$O/$1.log" 2>&1; }
t quad4_13_1_5_skip1b ./quad4 13 1 5 1
t quad4_2_2_10_skip1b ./quad4 2 2 10 1
t quad4_2_4_5_skip1b ./quad4 2 4 5 1
