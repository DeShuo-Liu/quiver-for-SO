#!/bin/sh
# the runs in the table of section 5 of the note.  scanE: R RMAX EMAX ETOT DMAX targets log [options]
#   R total rank, RMAX largest rank of an SO/Sp node, EMAX/ETOT over-balance per node/in total, DMAX number of double or triple edges,
#   ru= largest rank of a U node, sameo: edges between nodes of the same type, full: ordinary edges counted twice, trip: triple edges
cd "$(dirname "$0")" && g++ -O3 -march=native -fopenmp -o scanE scanE.cpp || exit 1
rm -f L_*.txt
./scanE 5 5 8 8 4 S_5.txt L_5.txt types=dcu ru=5 sameo full trip lmax=5 | grep TOTAL
./scanE 6 6 6 6 3 S_6.txt L_6.txt types=dcu ru=6 sameo full trip lmax=5 | grep TOTAL
./scanE 8 8 6 6 3 S_8.txt L_8.txt types=dcu ru=6 sameo full lmax=5 | grep TOTAL
./scanE 9 9 6 6 3 S_9.txt L_9.txt types=dcu ru=6 sameo full lmax=5 | grep TOTAL
./scanE 10 8 4 4 2 S_10.txt L_10.txt types=dcu ru=6 sameo full lmax=5 | grep TOTAL
./scanE 11 6 4 4 2 S_11.txt L_11.txt types=dcu ru=5 sameo lmax=5 | grep TOTAL
./scanE 12 6 4 4 1 S_12.txt L_12.txt types=dcu ru=5 sameo lmax=5 | grep TOTAL
cat L_*.txt | grep "HIT t10" > hits.txt
for r in 5 6 8 9 10 11 12; do echo "D = $r"; python3 canon.py L_$r.txt | grep "best: t10"; done > classes.txt
python3 forms.py hits.txt > forms.txt
