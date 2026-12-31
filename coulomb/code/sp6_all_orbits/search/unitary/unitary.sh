#!/bin/bash
# all trees of U(r) nodes for sp(3) to sp(6): with a box or without, with ordinary and double or triple edges, and with half-odd fluxes on the long parts; the last lines go to unitary.txt
# usage: unitary.sh [n ...]      sp(6) takes about an hour, half of it for the half-odd fluxes, and up to 4 GB of memory
cd "$(dirname "$0")"; mkdir -p x; for p in unitary t4 copies; do [ -x $p ] || g++ -O3 -march=native -o $p $p.cpp; done
declare -A A=([3]="21 3 3 9" [4]="36 4 4 16" [5]="55 5 5 25" [6]="78 6 6 36")
for n in ${*:-3 4 5 6}; do C=${A[$n]%% *}
 for l in 2 3; do for f in 0 1; do o=x/sp${n}_${l}_$f
  r=$(./unitary ${A[$n]} $l 0 $o.txt free=$f | tail -n 1); grep -v "t^2 " $o.txt > $o.in; grep "t^2 $C " $o.txt >> $o.in
  s=$(./t4 $l < $o.in | tee $o.t4 | python3 compare.py $n $o.m); echo "$s" | grep "^D=" > $o.hits
  echo "sp($n) $([ $l = 2 ] && echo double || echo triple) edges, $([ $f = 0 ] && echo "with a box" || echo "without a box"): ${r%,*}, with t^2 = $C: $(echo "$s" | tail -n 1)"; done; done
 o=x/sp${n}_copies; r=$(./unitary ${A[$n]} 2 0 $o.in copies | tail -n 1); ./copies 2 $C < $o.in > $o.txt 2> $o.log
 s=$(python3 compare.py $n $o.m < $o.txt); echo "$s" | grep "^D=" > $o.hits; echo "sp($n) double edges, half-odd fluxes: ${r%,*}; $(tail -n 1 $o.log | sed 's/, .*, /, /'); $(echo "$s" | tail -n 1)"
done
