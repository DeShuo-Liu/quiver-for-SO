#!/bin/bash
# compiles the programs of this folder and those of ../../sp3_to_sp5_all_orbits/search that are used here
cd "$(dirname "$0")"; O=../../sp3_to_sp5_all_orbits/search
printf '%s\n' "exact12p exact12p.cpp" "foldings foldings.cpp" "loops loops.cpp" "unitary_trees unitary_trees.cpp" "unitary/unitary unitary/unitary.cpp" "unitary/t4 unitary/t4.cpp" "unitary/copies unitary/copies.cpp" $(for x in exact/gq gauge/trunc12 double/treeu double/loopu double/treet double/loopt double/serx; do [ -x $O/$x ] || echo "$O/$x $O/$x.cpp"; done | tr ' ' ',') | tr ',' ' ' | xargs -P 4 -L 1 g++ -O3 -march=native -fopenmp -o
