#!/bin/bash
# Runs every check of the note and rewrites the logs (seconds).
cd "$(dirname "$0")" || exit 1
python3 kp.py > kp_so7.log
python3 slices.py > slices_so7.log
python3 closures.py > closures_so7.log
python3 vacua.py so7 > vacua_so7.log
python3 residual.py so7 0 1 > residual_so7.log
python3 monopole.py 16 > monopole_so7.log
python3 check_tex.py ../../so7_higgs_hasse.tex
if grep -lE 'FAIL|PROBLEM|DIFFER' *.log; then echo "a check failed in the logs above"; exit 1; fi
echo "all checks pass"
