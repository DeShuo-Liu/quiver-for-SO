#!/bin/sh
# All checks of the list, about three minutes on four cores.  The search itself is repeated with search/run.sh (several hours).
cd "$(dirname "$0")" && ./build.sh || exit 1; mkdir -p logs
python3 chains.py > logs/chains.log; python3 final.py > logs/final.log; python3 check_series.py > logs/check_series.log
rm -f charges.txt; python3 check_charges.py 4 > logs/check_charges.log
python3 check_list.py > logs/check_list.log; python3 words.py 12 > logs/words.log; python3 partial_lattices.py > logs/partial_lattices.log; python3 earlier_notes.py > logs/earlier_notes.log
python3 textlists.py; tail -n 2 logs/chains.log logs/check_series.log logs/check_charges.log logs/check_list.log
