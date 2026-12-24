#!/bin/sh
# Repeats the tree search of section 5 of the note (about a quarter of an hour on four cores).  Arguments of scan: D, largest rank of a node, largest over-balance of
# one node, total over-balance, number of double edges, target series, log.  Options: node types SO(2r), Sp(r), U(r) (SO(2r+1)[f] has the formula of Sp(r)[f+2]);
# ru: largest U(r); full, fullu: edges counted twice between Sp nodes and at U or SO(2) nodes; adj: U(r) with an adjoint; trip: triple edges;
# sameo: edges SO-SO and Sp-Sp; lmax=3: compare through t^6.  All survivors are then tested without a flux cutoff by forms.py.
cd "$(dirname "$0")" && g++ -O3 -march=native -fopenmp -std=c++17 -o scan scan.cpp || exit 1; mkdir -p logs
for a in "5 5 14 14 4 trip" "6 6 10 10 5 trip" "9 9 6 6 3" "10 10 4 4 2" "11 11 4 4 2" "12 12 4 4 1" "8 8 8 8 5 trip"; do set -- $a
 rm -f logs/scan_$1.txt; ./scan $1 $2 $3 $4 $5 S_$1.txt logs/scan_$1.txt types=dcu ru=$1 sameo full fullu adj lmax=3 $6 2>&1 | grep TOTAL; echo "survivors for D=$1: $(grep -c HIT logs/scan_$1.txt)"; done
cat logs/scan_*.txt | grep HIT > hits.txt
python3 forms.py hits.txt > forms.txt; python3 refined_hits.py hits.txt > refined.txt; python3 classes.py hits.txt forms.txt > classes.txt; tail -1 forms.txt; cat refined.txt
