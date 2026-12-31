#!/bin/bash
# compiles the programs and runs all checks (about ten minutes, most of it for check_charges, cover_quotients and nonnormal); output in logs/
cd "$(dirname "$0")"; mkdir -p logs; O=../sp3_to_sp5_all_orbits
[ -x $O/evaluate ] || g++ -O3 -march=native -fopenmp -o $O/evaluate $O/evaluate.cpp
[ -x orbit_series ] || g++ -O3 -march=native -fopenmp -o orbit_series orbit_series.cpp
for x in check_series check_charges partial_lattices check_list dual_data cover_quotients nonnormal; do python3 $x.py > logs/$x.log 2>&1; echo "$x: $(tail -n 1 logs/$x.log)"; done
python3 dual_data.py runs > logs/dual_data_runs.log; echo "dual_data runs: $(tail -n 1 logs/dual_data_runs.log | cut -c1-150)"
python3 cubic_vertex.py 6 12 > logs/cubic_vertex.log; echo "cubic_vertex: $(grep -c equal logs/cubic_vertex.log) equal"
python3 orbit_series.py 6 > logs/orbit_series.log; echo "orbit_series: $(tail -n 1 logs/orbit_series.log)"
