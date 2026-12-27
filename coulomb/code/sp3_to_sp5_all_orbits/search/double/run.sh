#!/bin/bash
# run.sh kind target D EMAX ETOT DMAX slices   quivers with double, triple or quadruple edges compared with one orbit
#   kind    tree, loop (one closed loop), tree3, loop3 (triple edges), tree4 (quadruple edges)
#   target  a file of targets/ without the ending, for example sp4_2.2.2.1.1;  D its rank
#   EMAX ETOT DMAX  over-balance per node and in total, number of double edges;  slices: the two-dimensional singularities of the closure, for example A1 or none (python3 ../exact/local2.py)
cd "$(dirname "$0")"; k=$1; T=$2; D=$3; n=${k}_${T}_$4_$5_$6; export OMP_NUM_THREADS=${NT:-3}
case $k in tree) x=treeu; m=;; loop) x=loopu; m=;; tree3) x=treet; m=tri;; loop3) x=loopt; m=tri;; tree4) x=treet; m=qua;; esac
timeout ${TMO:-900} ./$x $D $4 $5 $6 targets/$T.t c_$n.txt full adj ext ru=${RU:-6} s=$7 am=1 $m > l_$n.txt 2>&1 || { echo "$n NOT FINISHED"; exit; }
echo "$n: $(tail -n 1 l_$n.txt)"
case $k in tree) ./serx 4 targets/$T.t < c_$n.txt > s_$n.txt 2> e_$n.txt; tail -n 1 e_$n.txt; [ -s s_$n.txt ] && python3 post2.py 4 s_$n.txt && cat s_$n.hit;;
 loop) [ -s c_$n.txt ] && python3 post2.py 4 c_$n.txt && cat c_$n.hit;; *) python3 post3.py c_$n.txt;; esac
