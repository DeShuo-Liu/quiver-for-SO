#!/bin/bash
# runs every check, four at a time, and collects the output in results.log
cd "$(dirname "$0")"; out=$(mktemp -d); export out
cat > "$out/jobs" <<'JOBS'
run_orbits.py 6 B2 B3 B4 B5 D3 D4 D5 D6 C2 C3 C4 C5 C6
run_orbits.py 5 B6 B7 D7 C7
run_orbits.py 5 C8 D8
run_orbits.py 5 B8
run_orbits.py 6 B8:13,2,2 B8:6,6,2,2,1 C7:6,3,3,1,1 C8:7,7,1,1 C8:6,3,3,1,1,1,1 C8:5,5,3,3 C8:4,4,3,3,1,1
run_orbits.py 8 C8:8,3,3,1,1
run_so.py criterion 17
run_so.py formula 8 7 9 10 11
run_so.py formula 6 12 13 14 15
run_so.py formula 5 16
run_so.py formula 5 17
run_so.py formula 6 17:13,2,2 17:6,6,2,2,1
run_two.py 6
run_lists.py
one_sum.py 4
JOBS
nl -ba -nrz -w2 -s' ' "$out/jobs" | xargs -P 4 -I{} bash -c 'set -- {}; i=$1; shift; { echo "\$ python3 $*"; python3 "$@" 2>&1; echo; } > "$out/$i"'
cat "$out"/[0-9][0-9] > results.log; rm -r "$out"
