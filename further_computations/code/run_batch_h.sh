#!/bin/bash
# batch h: certificates for every rejected joined candidate (quad4 step 2), checked from the definition
cd "$(dirname "$0")"
O=../out
for a in "5 1 5" "7 1 5" "2 3 5" "3 2 5" "2 2 7" "5 1 7" "2 2 9" "11 1 5" "13 1 5"; do
  tag=$(echo $a | tr ' ' '_')
  ./quad4_cert $a 0 > $O/quad4cert_$tag.log 2>&1
  ./certcheck3 $a 0 < $O/quad4cert_$tag.log > $O/certcheck3_$tag.log 2>&1
done
