#!/bin/bash
# direct.sh kind ORBIT D EMAX ETOT DMAX slices   quivers with double, triple or quadruple edges, compared with one closure through t^4 (programs of ../../sp3_to_sp5_all_orbits/search/double)
#   kind    tree, loop (one closed loop), tree3, loop3 (triple edges), tree4 (quadruple edges), treeL (trees without hypermultiplets on the nodes and without double edges that count twice: less memory),
#           treeB, tree3B (as tree and tree3; used with EMAX = ETOT = 0, that is with balanced nodes only, slices '*' and RU=8)
#   ORBIT   for example 2.2.2.1.1.1.1.1.1;  D its rank;  EMAX ETOT DMAX  over-balance per node and in total, number of double edges;  slices: two-dimensional singularities of the closure (A1, A3, none, or '*': no assumption)
# The candidates go to y/c_NAME.txt, the last line of the output to direct.txt
cd "$(dirname "$0")"; mkdir -p y; P=../../sp3_to_sp5_all_orbits/search/double; k=$1; n=${k}_$2_$4_$5_$6; f="full adj ext"; am=1; export OMP_NUM_THREADS=${TH:-1}
case $k in tree|treeB) x=treeu; m=;; treeL) x=treeu; m=; f=full; am=0;; loop) x=loopu; m=;; tree3|tree3B) x=treet; m=tri;; loop3) x=loopt; m=tri;; tree4) x=treet; m=qua;; esac
timeout ${TMO:-2400} $P/$x $3 $4 $5 $6 d/sp6_$2.t y/c_$n.txt $f ru=${RU:-6} "s=$7" am=$am $m > y/l_$n.txt 2>&1; r=$?
echo "$n: code $r $([ $r = 0 ] && echo done) | $(tail -n 1 y/l_$n.txt | cut -c1-300) | $(wc -l < y/c_$n.txt 2>/dev/null) candidates" | tee -a direct.txt
