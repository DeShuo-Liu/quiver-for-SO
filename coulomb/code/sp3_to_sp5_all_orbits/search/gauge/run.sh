#!/bin/bash
# run.sh D h t1 a1 bg [options]   every quiver without double edges, tree or one closed loop, with rank D and a Higgs branch of dimension h with the given flavour algebra, compared with
#   the orbits of rank D and their covers (t/T<D>.txt).  python3 ../../dual_partitions.py runs   lists the 80 data that were used
#   t1 number of u(1), a1 number of su(2), bg=N a factor so(N) with N >= 5, bg=100+k a factor sp(k) with k >= 3, bg=0 none
#   options: um= rm= largest rank of U(r) and of the other nodes     ab= largest number of nodes U(r) or SO(2)     tl= seconds     gm= limit of the memory for the lists, in million entries
#     t= kinds of nodes: d SO(2r), b SO(2r+1), c Sp(r), u U(r);  a h k l the same with an adjoint, e Sp(r) with an antisymmetric, E A K two of them     part=, np=: one of np parts     only=1: only quivers rooted on a closed loop, only=2: only the others     su=N: exactly one node SU(N)     qp=, nq=: one of nq pieces of the closed loops, for long runs
# log x/R<D>_<h>_<t1><a1>_<bg>.log, quivers that agree through t^4 in the file without .log; the last line of the log also goes to logs/runs.txt
cd "$(dirname "$0")"; mkdir -p x logs; D=$1; H=$2; n=R${D}_${H}_$3$4_$5; o="t1=$3 a1=$4 bg=$5 rm=8 um=6 ab=5 t=dcbueahklEAK tl=6500 gm=200"; shift 5; rm -f x/$n
OMP_NUM_THREADS=${NT:-1} timeout ${TMO:-7000} ./exact12 $D $H t/T$D.txt x/$n $o "$@" > x/$n.log 2>&1; r=$(echo "$o $*" | grep -o "rm=[0-9]*" | tail -n 1)
touch logs/runs.txt; sed -i "/^$n /d" logs/runs.txt; echo "$n $r $(tail -n 1 x/$n.log)" | tee -a logs/runs.txt; [ -s x/$n ] && python3 hit12.py all x/$n | cut -c1-330
