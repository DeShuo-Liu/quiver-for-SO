#!/bin/bash
# compiles everything in this folder, four programs at a time
cd "$(dirname "$0")"
printf '%s\n' "exact/gq exact/gq.cpp" "gauge/exact12 gauge/exact12.cpp" "gauge/exact8 gauge/exact8.cpp" "gauge/trunc12 gauge/trunc12.cpp" "gauge/foldings gauge/foldings.cpp" \
 "double/treeu double/treeu.cpp" "double/loopu double/loopu.cpp" "double/loopv double/loopv.cpp" "double/treet double/treet.cpp" "double/loopt double/loopt.cpp" "double/serx double/serx.cpp" \
 | xargs -P 4 -L 1 g++ -O3 -march=native -fopenmp -o
