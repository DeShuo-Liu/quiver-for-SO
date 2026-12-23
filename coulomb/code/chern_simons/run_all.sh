#!/bin/bash
# Repeats every check of this folder and rewrites its logs.  Needs python3 with numpy; about five minutes.
cd "$(dirname "$0")"
python3 table.py         > table.log
python3 same_as_chain.py > same_as_chain.log
python3 pair_integral.py > pair_integral.log
python3 brane.py         > brane.log
python3 lagrangian.py    > lagrangian.log
for f in table same_as_chain pair_integral brane lagrangian; do echo "$f: $(tail -n1 $f.log)"; done
