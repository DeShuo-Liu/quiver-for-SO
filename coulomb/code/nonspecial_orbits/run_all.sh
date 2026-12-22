#!/bin/bash
# Repeats every check of this folder and rewrites all_90_quivers.txt and logs/.  Needs python3 with numpy.
# About seven minutes on eight cores; the exact series of so(16) and so(17) take most of it.
cd "$(dirname "$0")"; mkdir -p logs

# 1. the list, and every non-special orbit of so(5) to so(17) against the exact series through t^12
python3 list_quivers.py
python3 rule.py 6 ns 5,6,7,8,9,10,11,12,13 > logs/ns_05_13.log &
python3 rule.py 6 ns 14     > logs/ns_14.log &
python3 rule.py 6 ns 15     > logs/ns_15.log &
python3 rule.py 6 ns 16     > logs/ns_16.log &
python3 rule.py 6 ns 17:0/2 > logs/ns_17a.log &
python3 rule.py 6 ns 17:1/2 > logs/ns_17b.log &
wait

# 2. control: the special orbits of so(5) to so(12) with the same rule;  the family (2^{2k},1^{N-4k}) with the evaluator ospdp.py
python3 rule.py 6 s 5,6,7,8,9,10,11 > logs/special_05_11.log &
python3 rule.py 6 s 12              > logs/special_12.log &
python3 family.py 5,1,6,6 7,1,6,6 9,1,6,6 9,2,6,6 11,2,6,6 13,2,6,6 15,2,6,6 13,3,6,6 15,3,6,6 17,3,5,5 19,3,5,5  > logs/family_odd_1.log &
python3 family.py 17,4,6,6 19,4,5,5 21,4,5,5 21,5,5,5 23,5,5,5 25,6,4,4                                            > logs/family_odd_2.log &
python3 family.py 6,1,6,6 8,1,6,6 10,2,6,6 12,2,6,6 14,3,6,6 16,3,5,5 18,3,5,5 18,4,5,5 20,4,5,5 22,5,5,5 24,5,4,4 > logs/family_even.log &
wait

# 3. the lattice: second program (whole lattice, whole Weyl group), flux by flux, allowed but unused fluxes, cutoff, double edges
for i in 0 1 2 3 4; do python3 second_program.py 4 5 17 5 $i/5 > logs/second_program_$i.log & done
for i in 0 1; do python3 flux_by_flux.py 4 5 15 5 $i/2 > logs/flux_by_flux_$i.log & done
wait
python3 lattice.py     > logs/lattice.log
python3 cutoff.py      > logs/cutoff.log
python3 double_edge.py > logs/double_edge.log
python3 alternate.py   > logs/alternate.log

# 4. the ranks and the boxes: block eigenvalues of a random matrix of every orbit of so(5) to so(17), balance of every node
python3 blocks.py 17   > logs/blocks.log
grep -h "agree through\|orbits, \|cases, \|change  \|cannot\|NOT\|DIFFER" logs/*.log
