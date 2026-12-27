#!/bin/bash
# fold.sh D [cy [kinds]]   all foldings of rank D for the cases of parents.py, compared with the orbits of rank D and their covers (t/T<D>.txt).   cy=0 (default): trees, 1: also with one closed loop
#   kinds: sl, sp, up or several of them (default: all).  The three largest cases of kind sl, larger quivers of rank 43 and 44 (D=24) and 45 (D=25), were done with fold_parts.sh
#   NT threads, TL time limit in seconds, CAP limit of the memory in units of 100 MB (0: none).  The runs for D > 20 were split by cases, with CAP=26 or more; CAP=1 throws the lists away as often as possible
# log x/F<D>.log (with loops: L<D>.log), quivers that agree through t^4 in the file without .log; the lines "case ..." of the log, with the numbers of foldings tested, also go to logs/folds.txt
cd "$(dirname "$0")"; mkdir -p x logs; D=$1; cy=${2:-0}; n=F$D; [ $cy = 1 ] && n=L$D; shift; shift; k=$(echo $* | tr ' ' '_'); n=$n${k:+_$k}; python3 parents.py all $* | sed 's/ #.*//' > x/cases_$n.txt; rm -f x/$n
OMP_NUM_THREADS=${NT:-2} timeout ${TMO:-7000} ./foldings $D x/cases_$n.txt t/T$D.txt x/$n cy=$cy rm=8 um=6 t=dcbueahklEAK tl=${TL:-6500} gm=200 cap=${CAP:-0} > x/$n.log 2>&1
touch logs/folds.txt; sed -i "/^$n /d" logs/folds.txt; grep "^case\|^finished\|^NOT" x/$n.log | sed "s/^/$n /" >> logs/folds.txt; tail -n 1 x/$n.log; [ -s x/$n ] && python3 hit12.py all x/$n | cut -c1-330
