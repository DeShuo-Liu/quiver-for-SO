#!/bin/bash
# steps D and D' of section 3 as series in t, for 72 and 50 background fluxes
set -e; cd "$(dirname "$0")"; d=$(mktemp -d); g++ -O2 -o $d/D check_D.cpp; g++ -O2 -o $d/D1 check_D1.cpp
for p in D D1; do $d/$p > $d/$p.txt; cat $d/$p.txt; echo "$p: $(grep -c ' equal' $d/$p.txt) equal, $(grep -c DIFFERENT $d/$p.txt || true) different"; done; rm -r $d
