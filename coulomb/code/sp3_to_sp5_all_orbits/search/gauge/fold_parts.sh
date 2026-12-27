#!/bin/bash
# fold_parts.sh D case   the foldings of rank D for one case of parents.py, for example  fold_parts.sh 25 sl25_45_45_00_-10.0,  that are trees, with the grouped search (gr=1), in 48 slices.
#   For the three largest cases: larger quivers of rank 43 and 44 (D=24) and 45 (D=25).  First the exact number of foldings is computed (list=1), then NP processes (default 4) that share the
#   tables search one slice after the other.  About 2 GB for the tables and 1 to 4 GB more for every process, so take a smaller NP if there is less memory.  Some minutes to an hour for the
#   three cases.  A finished slice is not repeated
# log x/F<D>_<case>.log, candidates that agree through t^4 in the file without .log; the last lines also go to logs/folds.txt, as in fold.sh.  hit12.py tests the candidates of every slice
cd "$(dirname "$0")"; D=$1; C=$2; NP=${NP:-4}; NS=48; n=F${D}_$C; d=x/$n.d; mkdir -p $d logs
python3 parents.py all | sed 's/ #.*//' | grep -F "$C " > $d/case.txt; [ -s $d/case.txt ] || { echo "no case $C"; exit 1; }
O="cy=0 rm=8 um=6 t=dcbueahklEAK gm=200"
grep -qs "^finished" $d/list.log || OMP_NUM_THREADS=$NP ./foldings $D $d/case.txt t/T$D.txt $d/none $O list=1 > $d/list.log 2>&1
todo=$(for j in $(seq 0 $((NS-1))); do grep -qs "^finished" $d/a_s$j.log || echo $j; done | paste -sd,)
[ -z "$todo" ] || OMP_NUM_THREADS=1 ./foldings $D $d/case.txt t/T$D.txt $d/a $O gr=1 cap=${CAP:-28} ns=$NS sl=$todo pr=$NP > $d/a.log 2>&1
for j in $(seq 0 $((NS-1))); do [ -s $d/a_s$j.hits ] || echo $d/a_s$j; done | xargs -r -P $NP -I{} sh -c 'python3 hit12.py all {} > {}.hits'
python3 - $d x/$n $NS <<'PY'
import re,sys
d,out,ns=sys.argv[1:]; P=['%s/a_s%d'%(d,j) for j in range(int(ns))]; T=[open(p+'.log').read() for p in P]; bad=[p for p,t in zip(P,T) if '\nfinished' not in t]
if bad: sys.exit('not finished: '+' '.join(bad))
S=sorted({l for p in P for l in open(p)}); open(out,'w').writelines(S); s=[re.search(r'right t\^2 (\d+), .*right t\^4 (\d+)',t) for t in T]; c=re.search(r'^case \S+ trees (\d+) .*$',open(d+'/list.log').read(),re.M)
open(out+'.log','w').write('%s\nfinished trees %s with a loop in a branch 0 two loops 0 on the cycle 0 t2 %d t4 %d candidates %d\n'%(c[0],c[1],sum(int(m[1]) for m in s),sum(int(m[2]) for m in s),len(S)))
PY
[ -s x/$n.log ] || exit 1; touch logs/folds.txt; sed -i "/^$n /d" logs/folds.txt; sed "s/^/$n /" x/$n.log >> logs/folds.txt; tail -n 1 x/$n.log
cat $d/a_s*.hits | grep -v candidates; cat $d/a_s*.hits | awk '/ candidates, /{n+=$2; m+=$4} END{print n+0" candidates, "m+0" agree through t^8"}'
