#!/bin/bash
# Repeats the searches of section 7 of the note, one after the other: about two hours on four cores, and up to 14 GB of memory.  run.sh balanced | tree | first | loop does
# one part.  The programs are those of ../../so5_to_so11_all_orbits/search.  Output in out/, a summary of every run in out/done_*.txt, matches in matches.txt and loops.txt.  runs.txt lists all runs that I did.
cd "$(dirname "$0")" && ../build.sh || exit 1; mkdir -p out; S=../../so5_to_so11_all_orbits/search; PART=${1:-all}; part(){ [ $PART = all ] || [ $PART = $1 ]; }
# rank D, over-balance of a node, total over-balance (or nK: at most K over-balanced nodes), double edges, largest r of a U(r) node (6 if left out)
tree(){ n=$1_$2_$3_$4_r${5:-6}; s=$(date +%s); [ -s out/done_$n.txt ] && return; case $3 in n*) t=$((2*${3#n})); o=nod;; *) t=$3; o=;; esac
 ( ulimit -v 15000000; $S/tree $1 $2 $t $4 targets/T_$1.txt out/c_$n.txt full adj $o ru=${5:-6} > out/log_$n.txt 2>&1 ) || { echo "$n: not finished, out of memory"; rm -f out/c_$n.txt; return; }
 $S/ser 4 targets/T_$1.txt < out/c_$n.txt > out/s_$n.txt 2> out/ser_$n.txt
 echo "$n: $(grep -o 'tested at t^4.*' out/log_$n.txt | sed 's/  *[0-9.]*s$//'), $(cat out/ser_$n.txt), $(( $(date +%s)-s )) s" | tee out/done_$n.txt; }
if part balanced; then for D in $(seq 9 11) $(seq 14 36); do tree $D 0 0 6 8; done; fi
if part tree; then
  # up to six double edges (two for D = 20), then one, then none
  for a in "9 8 8 6" "10 6 6 6" "11 6 6 6" "14 4 4 6" "15 4 4 6" "16 2 2 6" "17 2 2 6" "18 2 2 6" "19 2 2 6" "20 2 2 2" \
           "16 4 4 1" "21 2 2 1" "17 4 4 0" "18 4 4 0" "19 4 4 0" "20 4 4 0" "22 2 2 0" "23 2 2 0" "24 2 2 0" "25 2 2 0" "26 2 2 0"; do tree $a; done
  # every node over-balanced by at most 2, at any number of nodes
  for a in "9 2 20 6" "10 2 20 6" "11 2 20 6"; do tree $a; done
  # a larger over-balance at one or two nodes
  for a in "10 8 n2 2" "11 8 n2 2" "14 8 n1 1" "15 8 n1 1" "17 8 n1 1" "18 8 n1 0" "19 8 n1 0" "20 8 n1 0"; do tree $a; done
fi
if part first; then                              # trees with a part that is short at one double edge and long at another, and triple edges: rank, largest node, over-balance, total, double or triple edges
 for a in "9 9 6 6 3" "10 10 4 4 2" "11 11 4 4 2"; do set -- $a; n=scan_$1_$3_$4_$5; rm -f out/$n.txt
  $S/scan $1 $2 $3 $4 $5 targets/T_$1.txt out/$n.txt types=dcu ru=$1 sameo full fullu adj lmax=3 trip 2>/dev/null | grep TOTAL | sed "s/^/$n: /" | tee out/done_$n.txt; done
fi
if part loop; then                               # one closed loop: rank, over-balance of a node, total over-balance, double edges, options
 for a in "9 4 4 0 full adj" "9 4 4 1" "9 6 6 0" "10 4 4 0 full adj" "10 4 4 1" "11 4 4 0" "14 2 2 0" "15 2 2 0"; do set -- $a; n=$(echo $a | tr ' ' '_')
  ( ulimit -v 15000000; $S/loop $1 $2 $3 $4 targets/T_$1.txt out/o_$n.txt $5 $6 > out/l_$n.txt 2>&1 ) || { echo "loop_$n: not finished, out of memory"; continue; }
  echo "loop_$n: $(grep TOTAL out/l_$n.txt)" | tee out/done_loop_$n.txt; done
fi
python3 collect12.py
