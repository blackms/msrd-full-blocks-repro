#!/bin/bash
# batch b: second runs (different primitive polynomial, different complete test, independent brute force)
cd "$(dirname "$0")"
O=../out
t() { /usr/bin/time -f "%e s wall" -o "$O/$1.time" "${@:2}" > "$O/$1.log" 2>&1; }
# (1) independent brute force, definition-level weights, opposite normalisation
t bf4_3_1_5 ./bf 4 3 1 5 0
for a in "3 1 5" "2 2 5" "5 1 5" "3 1 7"; do t "bf3_$(echo $a | tr ' ' '_')" ./bf 3 $a 0; done
# (2) quad4 again with another primitive element (other representatives, other samples, other order)
for a in "3 1 5" "2 2 5" "5 1 5" "7 1 5" "2 3 5" "3 2 5" "3 1 7" "2 2 7" "5 1 7" "3 1 8" "3 1 9" "3 1 10" "2 2 9" "3 1 11"; do
  t "quad4_$(echo $a | tr ' ' '_')_skip1" ./quad4 $a 1
done
# (3) quad4 with the plain hyperplane sweep as complete test
for a in "3 1 4" "2 2 4" "3 1 5" "2 2 5" "5 1 5" "3 1 7" "3 1 8"; do
  t "quad4_$(echo $a | tr ' ' '_')_skip1_sweep" ./quad4 $a 1 -sweep
done
# (4) remaining first runs
for a in "11 1 5" "13 1 5" "2 2 10"; do t "quad4_$(echo $a | tr ' ' '_')_skip0b" ./quad4 $a 0; done
t quad4_11_1_5_skip1 ./quad4 11 1 5 1
