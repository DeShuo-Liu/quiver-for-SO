N=4 quivers with Chern-Simons levels for non-special orbits of so(2n+1): scripts and output
===========================================================================================

They belong to section 2b of coulomb/new_quivers_summary.pdf and to sections 9 to 11 of coulomb/monopole_formula_lattice.pdf.
Python 3 with numpy.  run_all.sh repeats everything (about five minutes).

  table.py            every quiver of the table against the exact series of its orbit; (4,4,1) through t^20     -> table.log
  same_as_chain.py    each quiver has the same terms as the chain of section 2 for the same orbit               -> same_as_chain.log
  pair_integral.py    the rule for a pair Sp(r)_k ~ SO(2R)_{-2k}: the index with all massive modes, for every
                      pair of small fluxes, integer and half-odd, and one case in which the rule has to fail     -> pair_integral.log
  brane.py            the quivers from the brane system for all n <= 9 and k <= n, special orbits included       -> brane.log
  lagrangian.py       the Lagrangian of (4,4,1) on random fields: superpotential, N=3, N=4 as g -> infinity, the vacuum
                      equations of the twisted field, and control cases that have to fail                          -> lagrangian.log
  csm_quiver.py       the evaluator: Hilbert series from nodes, levels and edges, all fluxes integer

Notation: Sp(3)_2 is Sp(3) at level 2;  "-" is a half-hypermultiplet and "~" a twisted half-hypermultiplet in the bifundamental.
t^2 stands for Delta = 1.  The rule for a pair is derived in section 9 of the note.  The agreements with orbits are numerical, through
the order printed.
