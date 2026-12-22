A chain with ordinary edges for every non-special orbit of so(N): scripts and output
====================================================================================

They belong to section 2 of coulomb/new_quivers_summary.pdf and to the parts of its section 4 on these chains.
run_all.sh repeats everything and rewrites all_90_quivers.txt and logs/ (about seven minutes on eight cores; needs python3 with numpy).

The chains
  all_90_quivers.txt  the 90 non-special orbits of so(5) to so(17) and their chains          (list_quivers.py)
  rule.py             the rule, and every chain against the exact series of its orbit        -> logs/ns_*.log, special_*.log
  family.py           the family (2^{2k},1^{N-4k}), with the evaluator ../ospdp.py           -> logs/family_*.log
  chainhs.py          the monopole formula for a chain, with parities shared by several nodes
  jm.py               the exact series: functions on the orbit, no quiver

The flux lattice
  lattice.py          chains with and without a box, what the half-odd copy would add, number of parities   -> logs/lattice.log
  second_program.py   the same chains by a sum over the whole lattice and the whole Weyl group              -> logs/second_program_*.log
  flux_by_flux.py     the series at fixed flux of the first node against the weights of so(N) along e_1     -> logs/flux_by_flux_*.log
  cutoff.py           raising the flux cutoff changes nothing                                               -> logs/cutoff.log

Structure
  blocks.py           meaning of the ranks (eigenvalues of blocks of a matrix of the orbit), balance        -> logs/blocks.log
  alternate.py        which chains can be written with SO and Sp nodes alternating: exactly the special     -> logs/alternate.log
  double_edge.py      rows 8 and 9 of the note with their last node made long: Z_2 quotients, not new       -> logs/double_edge.log

Conventions: t^2 <-> Delta = 1; series are lists of the coefficients of t^0, t^2, t^4, ...  An ordinary edge adds (1/2) sum |w + w'| to
2 Delta, w and w' being the weights of its two nodes, also between two SO nodes or two Sp nodes.  [f] is a box of f half-hypermultiplets.
All agreements are numerical, through the order printed.
