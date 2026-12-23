#!/bin/bash
# Repeats every check of this folder and rewrites its logs.  Needs python3 with numpy; about four minutes.
cd "$(dirname "$0")"
python3 table.py         > table.log
python3 same_as_chain.py > same_as_chain.log
python3 pair_integral.py > pair_integral.log
python3 brane.py 5 5     > brane.log
tail -qn1 table.log same_as_chain.log; grep -c "disagreements with the closed form: 0" pair_integral.log; grep -c "ok to" brane.log
