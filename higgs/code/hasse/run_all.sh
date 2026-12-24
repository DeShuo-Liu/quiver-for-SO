#!/bin/bash
# Runs every check of the note and rewrites the logs (under a minute).
cd "$(dirname "$0")" || exit 1
python3 kp.py > kp.log
python3 slices.py > slices.log
python3 closures.py > closures.log
for n in so9 so8; do python3 vacua.py $n > vacua_$n.log; done
python3 residual.py so8 0 1 > res_so8.log
for i in 0 1 2; do python3 residual.py so9 $i 3 > res_so9_$i.log; done
python3 check_tex.py ../../so9_so8_higgs_hasse.tex
if grep -lE 'FAIL|PROBLEM' *.log; then echo "a check failed in the logs above"; exit 1; fi
echo "all checks pass. In closures.log (3^2,1^2) of sp(4) is marked DIFFERENT, as expected: its closure is not normal."
