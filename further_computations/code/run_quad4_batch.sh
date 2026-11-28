#!/bin/bash
# batch of quad4 runs; args: list of "p e m" triples separated by ';'
cd "$(dirname "$0")"
IFS=';' read -ra L <<< "$1"
for a in "${L[@]}"; do
  tag=$(echo $a | tr ' ' '_')
  /usr/bin/time -f "%e s wall, %M KB" ./quad4 $a ${2:-0} > ../out/quad4_${tag}_skip${2:-0}.log 2> ../out/quad4_${tag}_skip${2:-0}.time
done
