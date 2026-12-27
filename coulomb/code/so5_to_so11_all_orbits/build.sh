#!/bin/sh
# Compiles the C++ programs.  Needs GNU g++ with OpenMP.
cd "$(dirname "$0")" || exit 1; F="-O3 -march=native -fopenmp -std=c++17"
g++ $F -o allord allord.cpp && g++ $F -o serz serz.cpp && g++ $F -o search/tree search/tree.cpp && g++ $F -o search/ser search/ser.cpp && g++ $F -o search/loop search/loop.cpp && g++ $F -o search/scan ../so8_all_orbits/search/scan.cpp && echo compiled
