#!/bin/bash
# The searches of section 5 with quiver_search.cpp.   usage: ./run.sh T | regular
# arguments: rank, target, largest 2Delta of the smallest flux of a node (over-balance + 2), largest multiplicity of an edge, SU nodes 0/1, closed loops, smallest and largest number of further nodes, largest number of U(1) factors,
#            nodes that are fixed and balanced ; their edges, bounds for the fluxes.   LOOPS: adjoint or antisymmetric hypers per node.  Only quivers that agree through t^8 are printed; the last line counts the quivers.
cd "$(dirname "$0")"; mkdir -p logs; python3 targets.py; [ quiver_search -nt quiver_search.cpp ] || g++ -O3 -march=native -fopenmp -o quiver_search quiver_search.cpp; Q=./quiver_search; export BQ=4
if [ "$1" = T ]; then
 LOOPS=2 $Q 2 T2.txt 32 3 1 4 1 2 9 ";" 6 12 > logs/T2.log 2>&1                        # control: finds SO(2) - Sp(1) with eight half-hypers
 LOOPS=2 $Q 3 T3.txt 32 3 1 4 1 3 9 ";" 6 12 > logs/T3.log 2>&1
 LOOPS=2 $Q 4 T4.txt 14 2 1 4 1 3 9 ";" 6 12 > logs/T4_up_to_3_nodes.log 2>&1
 LOOPS=2 $Q 4 T4.txt 14 2 0 0 4 4 9 ";" 6 12 > logs/T4_trees_4_nodes.log 2>&1
 LOOPS=0 $Q 4 T4.txt 12 2 0 1 4 4 9 ";" 6 12 > logs/T4_one_loop_4_nodes.log 2>&1
else                                                                                     # (6) of sp(3), about half an hour on two cores
 for f in 1 2; do LOOPS=3 $Q 9 sp3_6.txt 14 2 0 9 $f $f 9 "d1,c1,d2,d1;0-1:111,1-2:111" 6 10 > logs/regular_sp3_$f.log 2>&1; done
 for p in $(seq 0 39); do PART=$p/40 LOOPS=3 $Q 9 sp3_6.txt 14 2 0 9 3 3 9 "d1,c1,d2,d1;0-1:111,1-2:111" 6 10 2>&1; done > logs/regular_sp3_3.log
fi
