#!/bin/bash
# gauge.sh D h t1 a1 bg [kids]   quivers without double edges with the data of one line of "python3 ../dual_data.py runs": rank D, h, number of u(1) and su(2), larger factor (N for so(N), 100+k for sp(k)).
# Trees and quivers with one closed loop, and with CY=2 also those with two.  Nodes SO, Sp up to rank 8, U(r) up to rank 6, at most six nodes U(r) or SO(2), with up to two hypermultiplets on a node;
# no bound on the over-balance.  The candidates (agreement through t^4 with a closure or cover) go to x/NAME, the last line of the output to runs.txt.  kids: number of child processes that share the tables
# Environment: TL time limit in seconds, PR processes at a time, TH threads, MMIN free memory in MB below which no new process starts, SU=N one more node SU(N) (the output then belongs into su.txt),
# X=1 only quivers with exactly six nodes U(r) or SO(2).  In runs.txt, su.txt and foldings.txt the first letter of the name is N for a run with the present limits, R for an earlier one with at most
# five nodes U(r) or SO(2), and X for exactly six.  R and X together are the same as N
cd "$(dirname "$0")"; mkdir -p x; P=N; [ -n "$X" ] && P=X; n=$P${1}_${2}_$3$4_$5${CY}${SU:+s$SU}
OMP_NUM_THREADS=${TH:-2} timeout $((${TL:-7200}+300)) ./exact12p $1 $2 t/T$1.txt x/$n t1=$3 a1=$4 bg=$5 rm=8 um=6 ab=6 ${X:+abx=1} ${SU:+su=$SU} ${CY:+cy=$CY} t=dcbueahklEAK tl=${TL:-7200} gm=400 kids=${6:-16} pr=${PR:-2} mmin=${MMIN:-3000} > x/$n.log 2>&1
r=$(tail -n 1 x/$n.log); grep -q "^finished" <<< "$r" || r="NOT: $r"; echo "$n $r" | tee -a runs.txt
