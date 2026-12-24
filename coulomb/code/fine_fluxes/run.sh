#!/bin/sh
# Repeats the search (about 35 minutes on four cores) and the tests of what it finds.  Needs GNU g++ with OpenMP, and numpy and python-flint for the tests.
# The arguments of scan_fine are explained in scan_fine.cpp.  D=4 to 10 with triple edges, D=11 to 13 with double edges only.
cd "$(dirname "$0")" && g++ -O3 -march=native -fopenmp -std=c++17 -o scan_fine scan_fine.cpp || exit 1
mkdir -p logs; O="sameo full fullu adj lmax=3"
for a in "4 20 20 3" "5 14 14 4" "6 10 10 5" "7 8 8 5" "8 8 8 5" "9 6 6 3" "10 4 4 2"; do set -- $a
 for n in "24" "36 skip=24" "48 skip=24,36" "54 skip=24,36,48" "rest=24,36,48,54"; do
  f=logs/$1_$(echo $n | sed 's/ .*//; s/=.*//').txt; rm -f $f; case $n in rest*) m="$n";; *) m="N=$n";; esac
  ./scan_fine $1 $1 $2 $3 $4 T_$1.txt $f types=dcu ru=$1 $O trip $m 2>/dev/null | grep TOTAL; done; done
for a in "11 4 4 2" "12 4 4 2" "13 4 4 3"; do set -- $a
 for n in "16" "24 skip=16"; do f=logs/$1_$(echo $n | sed 's/ .*//').txt; rm -f $f
  ./scan_fine $1 $1 $2 $3 $4 T_$1.txt $f types=dcu ru=$1 $O N=$n 2>/dev/null | grep TOTAL; done; done
python3 rest.py > rest.txt; python3 hits.py > hits.txt; tail -3 rest.txt hits.txt
