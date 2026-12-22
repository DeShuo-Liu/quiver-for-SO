Checks made for coulomb/monopole_formula_lattice.pdf
====================================================

Everything here was written for that note.
run_all.sh repeats every check and rewrites every .log (about a quarter of an hour on one core).

Written from the formulas printed in the note, not from the project code:
  mf.py              brute-force monopole formula (lattice, Casimir degrees, vector multiplets, sum over fluxes, reflection)
  examples.py        the seven worked examples, 2*Delta typed in as printed          -> examples.log
  sectors.py         every assignment of Z or Z+1/2 to the nodes of eight quivers     -> scan_*.log
  mixed_sectors.py   the same for Example 6 in its form with one lattice              -> mixed_sectors_6_3.log
  mixed_half.py      Example 6 with one lattice, integer and half-odd sector          -> mixed_half.log
  mixed_fast.py      the same through t^16 (factorised sum)                           -> mixed_fast.log
  casimir_check.py   dressing factors against the Weyl group, also for O(2k) nodes    -> casimir_check.log
  identities.py      closed form of the edge, fold, Example 6, identities of section 6 -> identities.log
  balance_charges.py balance of every node, and the 18 root charges of Example 2      -> balance_charges.log

Using the project code in the folder above (ospdp.py):
  edgecheck.py       closed forms of the note against ospdp.edge_matrix / node_data   -> edgecheck.log
  project_cutoffs.py Example 5 in both sectors through t^16, and its so(11) relative  -> project_cutoffs.log
                     (there written with a node b2, which is c2[2]; see identities.py)
  project_reruns.log output of summary_checks.py, mixed.py, product_family/prodfold.py and foldid.py, run again

Names in the logs: row1 to row6 are rows 1 to 6 of the table in coulomb/new_quivers_summary.pdf (row1 at n = 4,
which is Example 3 of the note; row2 is Example 2 and row6 is Example 1); chain is d1~b1~b1~d1; rowD is
d1-c1-d2-d2-c1-d1 (Example 5), written with ~ for the edge between the two d2.
"Example 6 with one lattice": the edge u3 => c1 is replaced by sum_k |xi_k +- sigma| with xi_k = 2 x_k - (x_1+x_2+x_3)
and all fluxes are integers.  This is the same sum (identities.py).
A sector is written as one letter per node, Z for integer fluxes and h for half-odd fluxes.
Series are printed as coefficients of t^0, t^2, t^4, ... (t^2 <-> Delta = 1) unless odd powers are listed separately.
