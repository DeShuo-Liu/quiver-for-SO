#!/bin/bash
# Repeats the searches of section 6 of the note, one after the other: several hours on four cores, and up to 13 GB of memory.  run.sh first | tree | loop does one part.
# Output in out/, summary of all runs in runs.txt, matches in matches.txt.
cd "$(dirname "$0")" && ../build.sh || exit 1; mkdir -p out; PART=${1:-all}
if [ $PART = all -o $PART = first ]; then       # first search (so8_all_orbits/search/scan.cpp): rank, largest node, over-balance of a node, total over-balance, double or triple edges
 for a in "2 2 40 40 1 trip" "3 3 30 30 2 trip" "4 4 20 20 3 trip" "5 5 14 14 4 trip" "6 6 10 10 5 trip" "7 7 8 8 5 trip" "8 8 8 8 5 trip" "9 9 6 6 3" "10 10 4 4 2" "11 11 4 4 2" "12 12 4 4 2" "13 13 4 4 1"; do set -- $a
  f=out/scan_$1_$3_$4_$5.txt; rm -f $f; ./scan $1 $2 $3 $4 $5 targets/T_$1.txt $f types=dcu ru=$1 sameo full fullu adj lmax=3 $6 2>/dev/null | grep TOTAL; done
fi
tree(){ n=$1_$2_$4_$5; ./tree $1 $2 $3 $5 targets/T_$1.txt out/c_$n.txt full adj $6 ru=6 > out/log_$n.txt 2>&1 || { echo "$n not finished"; return; }
 ./ser 4 targets/T_$1.txt < out/c_$n.txt > out/s_$n.txt 2> out/ser_$n.txt; echo "$n: $(grep -h 'trees of classes' out/log_$n.txt), $(tail -1 out/ser_$n.txt), $(python3 testout.py out/s_$n.txt | tail -1 | cut -d: -f2-)"; }
if [ $PART = all -o $PART = tree ]; then         # fast search (tree.cpp): rank, over-balance of a node, total over-balance, double edges
 for a in "2 60 60 2" "3 40 40 3" "4 24 24 4" "5 16 16 5" "6 14 14 5" "7 10 10 5" "8 8 8 5" "9 8 8 5" "10 6 6 4" "11 6 6 3" "12 4 4 2" "13 4 4 3" "14 4 4 2" "15 4 4 2" "16 4 4 1" "17 4 4 0" "18 4 4 0" "19 4 4 0" "20 4 4 0" \
          "16 2 2 3" "17 2 2 3" "18 2 2 2" "19 2 2 2" "20 2 2 2" "21 2 2 0" "22 2 2 0"; do set -- $a; tree $1 $2 $3 $3 $4; done
 # over-balance at one or two nodes only ("nod"): rank, over-balance of a node, number of such nodes, double edges
 for a in "10 8 2 2" "11 8 2 2" "12 8 2 1" "13 8 2 1" "14 8 1 1" "15 8 1 1" "17 8 1 1" "18 8 1 0" "19 8 1 0" "20 8 1 0"; do set -- $a; tree $1 $2 $((2*$3)) n$3 $4 nod; done
fi
if [ $PART = all -o $PART = loop ]; then         # one closed loop (loop.cpp): rank, over-balance of a node, total over-balance, double edges, options
 for a in "3 40 40 3 full adj" "4 20 20 3 full adj" "5 14 14 4 full adj" "6 10 10 3 full adj" "7 6 6 2 full adj" "8 6 6 1 full adj" "9 4 4 1" "9 6 6 0" "10 4 4 1" "11 4 4 0" "12 4 4 0" "13 2 2 1"; do set -- $a; n=$(echo $a | tr ' ' '_')
  ./loop $1 $2 $3 $4 targets/T_$1.txt out/o_$n.txt $5 $6 > out/l_$n.txt 2>&1 || { echo "$n not finished"; continue; }; echo "$n: $(grep TOTAL out/l_$n.txt), $(python3 looptest.py out/o_$n.txt | tee out/t_$n.txt | tail -1)"; done
fi
python3 collect.py
