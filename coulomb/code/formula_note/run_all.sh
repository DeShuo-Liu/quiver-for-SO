#!/bin/bash
# Reproduces every log in this folder (checks made for coulomb/monopole_formula_lattice.pdf).
# Needs python3 with numpy.  The scripts here are independent of the project code, except edgecheck.py and
# project_cutoffs.py, which import ospdp.py from the folder above, and the last block, which reruns scripts of the project.
# Arguments are: order N (the series is computed through t^N) and flux cutoff B.
# Total running time is roughly a quarter of an hour on one core; the sector scans take most of it.
cd "$(dirname "$0")"

# 1. formulas
python3 casimir_check.py      > casimir_check.log
python3 edgecheck.py          > edgecheck.log
python3 identities.py 20000   > identities.log
python3 balance_charges.py    > balance_charges.log

# 2. worked examples, each at the cutoffs quoted in section 8 of the note
#    A = Example 1, B = Example 2, C = Example 3, H = Example 4, D = Example 5, G = its so(11) relative,
#    E = Example 6, E1 = Example 6 with one lattice, I = Example 7, F = d1 ~ b1 ~ b1 ~ d1
for a in "A 8 4" "A 8 5" "B 8 5" "B 8 6" "C 8 4" "C 8 5" "H 4 2" "D 8 4" "D 8 5" "G 4 2" "G 6 3" "E 6 3" "E 6 4" "E1 6 3" "E1 6 4" "I 8 4" "I 8 5" "F 8 5"; do
    python3 examples.py $a
done > examples.log

# 3. every assignment of Z or Z+1/2 to the nodes (table of section 4)
python3 sectors.py row2 8 5 > scan_row2.log      # Example 2
python3 sectors.py row3 8 5 > scan_row3.log      # d2[c1] => c1 - d1
python3 sectors.py row4 8 5 > scan_row4.log      # d1 => c1 <= d2[c1]
python3 sectors.py row5 6 3 > scan_row5.log      # d1 <= c1 - d2 => c1 - d1
python3 sectors.py row6 8 4 > scan_row6.log      # Example 1
python3 sectors.py row1 6 3 > scan_row1.log      # Example 3
python3 sectors.py chain 8 5 > scan_chain.log    # d1 ~ b1 ~ b1 ~ d1 (reduced edges)
python3 sectors.py rowD 6 3 > scan_rowD.log      # Example 5
python3 mixed_sectors.py 6 3 > mixed_sectors_6_3.log    # Example 6 with one lattice
( python3 mixed_half.py 6 3; python3 mixed_half.py 6 4 ) > mixed_half.log

# 4. Examples 5 and 6 in both sectors to higher order (the table after Example 6)
( for a in "6 3" "6 4" "10 5" "10 6" "16 7" "16 8" "16 9" "16 10"; do python3 mixed_fast.py $a; done ) > mixed_fast.log
python3 project_cutoffs.py 16 > project_cutoffs.log     # uses ospdp.py from the folder above

# 5. scripts of the project, run again (higher orders of Examples 4 and 6, and the other rows used in the note)
( cd .. && for B in 5 6 7; do echo "== summary_checks.py so11 10 $B"; python3 summary_checks.py so11 10 $B; done
  for a in "b3star 8 5" "chain4 8 5" "b4simple 8 5" "minchain4 8 5"; do echo "== summary_checks.py $a"; python3 summary_checks.py $a; done
  for a in "5 5" "5 6"; do echo "== mixed.py $a"; python3 mixed.py $a; done
  for a in "1 1 8 4" "1 0 8 4"; do echo "== product_family/prodfold.py $a"; python3 product_family/prodfold.py $a; done
  echo "== product_family/foldid.py"; python3 product_family/foldid.py ) > project_reruns.log 2>&1
