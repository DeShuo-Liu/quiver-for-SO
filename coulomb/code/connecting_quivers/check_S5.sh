#!/bin/bash
# S5 (used for (2^4) of sp(4)) as series in t for eight background fluxes m,n.    BUILD: folder for the program
cd "$(dirname "$0")"; B=${BUILD:-/tmp}; g++ -O3 -o $B/s5 s5.cpp; for x in "0 0" "2 0" "2 2" "1 1" "4 0" "4 2" "3 1" "3 3"; do echo $x 28; done | xargs -P 4 -L 1 $B/s5 | sort
