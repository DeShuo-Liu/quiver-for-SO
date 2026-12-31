#!/bin/sh
# All checks of the list, about half an hour on four cores, most of it for the charges.  The search itself is repeated with search/run.sh (about two hours).
cd "$(dirname "$0")" && ./build.sh || exit 1; mkdir -p logs
python3 orbits12.py test > logs/orbits.log; python3 orbits12.py >> logs/orbits.log; python3 search/targets.py >> logs/orbits.log
python3 final12.py > logs/list.log && python3 list12.py >> logs/list.log
python3 check_series12.py > logs/check_series.log; python3 rule12.py > logs/rule.log; python3 partial12.py > logs/partial.log
rm -f charges.txt; python3 charges12.py 4 > logs/check_charges.log; python3 check_list12.py > logs/check_list.log
python3 textlists12.py; tail -n 2 logs/orbits.log logs/check_series.log logs/check_charges.log logs/check_list.log
