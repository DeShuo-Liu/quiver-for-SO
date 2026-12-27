#!/bin/bash
# compiles the evaluator and runs all checks; output in logs/
cd "$(dirname "$0")"; mkdir -p logs; [ -x evaluate ] || g++ -O3 -march=native -fopenmp -o evaluate evaluate.cpp
for x in check_series check_charges partial_lattices check_list gauge_rules check_foldings dual_partitions quotients; do python3 $x.py > logs/$x.log 2>&1; echo "$x: $(tail -n 1 logs/$x.log)"; done
for n in 3 4 5; do python3 orbit_series.py $n; done > logs/orbit_series.log; echo "orbit_series: $(grep -c 'same as' logs/orbit_series.log) of 43 the same"
python3 cubic_vertex.py 14 > logs/cubic_vertex.log; echo "cubic_vertex: $(grep -c equal logs/cubic_vertex.log) of 3 equal"
