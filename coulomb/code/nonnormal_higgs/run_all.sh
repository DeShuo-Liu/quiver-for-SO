#!/bin/bash
# runs every check and collects the output in results.log
cd "$(dirname "$0")"; : > results.log
while read -r cmd; do { echo "\$ python3 $cmd"; python3 $cmd 2>&1; echo; } >> results.log; done <<'JOBS'
compare.py 8
integral.py 8
one_cone.py 7
baryons.py 8
normal_cases.py 5 B2 C2 B3 C3 B4 C4
degenerations.py
JOBS
