#!/bin/bash
# foldings.sh D hmin hmax [options of foldings.cpp]   all trees of rank D that are the folding of a larger quiver with the data of parents.py, for the cases with hmin <= h <= hmax of the larger quiver
# (cases.txt).  The candidates (agreement through t^4 with a closure or cover) go to x/NAME, the last line of the output to foldings.txt.  Environment: TL time limit in seconds
cd "$(dirname "$0")"; mkdir -p x; D=$1; A=$2; B=$3; shift 3; n=G${D}_${A}_$B
[ -s cases.txt ] || python3 parents.py all > cases.txt
awk -v d=$D -v a=$A -v b=$B '$2==d&&$4>=a&&$4<=b' cases.txt | sed 's/ #.*//' > x/cases_$n.txt
[ -s x/cases_$n.txt ] || { echo "$n: finished no cases" | tee -a foldings.txt; exit; }
OMP_NUM_THREADS=1 timeout $((${TL:-3000}+300)) ./foldings $D x/cases_$n.txt t/T$D.txt x/$n cy=0 rm=8 um=6 t=dcbueahklEAK tl=${TL:-3000} gm=100 cap=25 "$@" > x/$n.log 2>&1
r=$(tail -n 1 x/$n.log | cut -c1-200); grep -q "^finished\|^NOT" <<< "$r" || r="killed: $r"; echo "$n: $r" | tee -a foldings.txt
