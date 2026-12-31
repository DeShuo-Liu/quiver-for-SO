#!/bin/bash
# loops.sh D EMAX ETOT UN EQ ND   quivers of SO and Sp nodes with one closed loop and at most ND double edges (loops.cpp), compared with all closures and covers of rank D
#   EMAX ETOT UN  over-balance per node, in total, number of nodes that are not balanced;  EQ  number of edges that count twice.  Nodes of rank up to RM (default 4), one box of 2 or 4, at most three branches
# The candidates go to y/loop_..., the last line of the output to loops.txt
cd "$(dirname "$0")"; mkdir -p y; n=loop_$1_$2_$3_$4_$5_$6
OMP_NUM_THREADS=${TH:-1} timeout ${TMO:-2100} ./loops $1 t/T$1.txt y/$n emax=$2 etot=$3 un=$4 eq=$5 nd=$6 rm=${RM:-4} tl=${TL:-1800} > y/$n.log 2>&1
echo "D=$1 $2/$3/$4/$5 nd=$6: $(tail -n 1 y/$n.log)" | tee -a loops.txt
