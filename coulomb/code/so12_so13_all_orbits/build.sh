#!/bin/sh
# Compiles the C++ programs, also those of ../so5_to_so11_all_orbits.  Needs GNU g++ with OpenMP.
cd "$(dirname "$0")" || exit 1; F="-O3 -march=native -fopenmp -std=c++17"
../so5_to_so11_all_orbits/build.sh && g++ $F -o orbloc orbloc.cpp && g++ $F -o allords allords.cpp && g++ $F -o serz12 serz12.cpp && echo compiled
