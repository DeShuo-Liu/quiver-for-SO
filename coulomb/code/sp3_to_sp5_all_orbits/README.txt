Coulomb quivers for all nilpotent orbit closures of sp(3), sp(4), sp(5): programs, data and output
==================================================================================================

They belong to coulomb/sp3_to_sp5_all_orbits_quivers.pdf.  sp(n) = usp(2n).  Python 3 with numpy, networkx and python-flint is needed, and GNU g++ with OpenMP.

The lists
  all_quivers.txt       every quiver as a line of text, with the numbers of the note
  quivers.json          the same for programs; quivers.py reads it and explains the notation
  orbit_series.txt      the exact Hilbert series of all 43 orbits, computed without a quiver
  search_limits.txt     what was searched for every orbit, and with which bounds

The checks (run_checks.sh runs all of them, some minutes; output in logs/)
  check_series.py       every quiver, with the lattice copies stated in the list, against its orbit to all orders in t; the Z2 quotient for (4,2,1,1); the two double covers of section 5
  check_charges.py      topological charges at t^2, and the series with charges against the character of the orbit closure (charges.py, orbit_characters.py)
  partial_lattices.py   every lattice copy that is allowed, and what the larger sums give (section 4 of the note)
  check_list.py         every exact match of the searches (search/matches.txt) is one of the listed quivers, and no quiver is listed twice (same_quiver.py)
  quotients.py          the quivers that give a double cover (search/cover_matches.txt), divided by every Z2 symmetry that one can see: exchange of equal parts, reflections of SO nodes, signs
  orbit_series.py       computes the orbit series again from the resolution of the closure
  gauge_rules.py        the conditions of section 5 (dimension and flavour algebra of the Higgs branch) for every quiver without double or triple edges
  check_foldings.py     the quivers with double edges as foldings of larger quivers, and which case of the folding search covers them
  dual_partitions.py    all partitions rho of so(2n+1) and of sp(n), the dual orbit, h and the flavour algebra;  with the word runs: the 80 different data and their orbits
  cubic_vertex.py       the formula with cubic vertices for (4,1^6) and (4,2,1^4), which is not in the list

Used by them
  evaluate.cpp, evaluate.py   monopole formula of any quiver at two points of the field with 2^61-1 elements, without a cutoff on the fluxes
  numerators.json             numerators of the orbit series;  double_covers.json: values and series of the double covers (from search/exact/covers)
  textlists.py                writes all_quivers.txt and orbit_series.txt

search/                 build.sh compiles the programs
  gauge/                the searches of section 5 that use a given Higgs branch, without a bound on the over-balance.
                        exact12.cpp (run.sh): quivers without double edges, for one of the 80 data of dual_partitions.py runs
                        foldings.cpp (fold.sh, parents.py): quivers with double edges that are foldings of a larger quiver with given data
                        fold_parts.sh: the same for one large case, cut into slices, with the faster method of foldings.cpp (gr=1) that tests groups of quivers together
                        hit12.py tests the candidates through t^8 and t^10 and, with the word all, to all orders (hits.py).  exact8.cpp: older and slower program that counts the different quivers
                        logs/: last line of every run (runs.txt; su.txt with one node SU(N)), numbers of the foldings (folds.txt), candidates that agree through t^8 (hits_*.log).
                        The table that removes repeated quivers has a fixed size, so "different quivers" and "candidates" can count a quiver twice (about a tenth of the
                        candidates in the larger runs), and another compiler can give slightly different numbers.  No quiver is left out for this reason
  double/               quivers with double, triple and quadruple edges within bounds: treeu.cpp, loopu.cpp, treet.cpp, loopt.cpp (run.sh)
                        28 December 2026: treeu.cpp and treet.cpp now also work with six double or triple edges and with s=* (no assumption on the singularities).  With them all trees whose nodes are all
                        balanced were searched (section 5 of search_limits.txt).  The runs of table 2 have at most five double edges and are not affected
  exact/                evaluation and local structure used by both; covers/: series of the double covers
  matches.txt           all exact matches of these searches;  cover_matches.txt: the quivers that give a double cover

note/                   source of the PDF: python3 note/build.py ../../sp3_to_sp5_all_orbits_quivers.tex, then pdflatex twice.  searches.json holds the numbers of the table in section 5

The scripts also use programs from ../so8_all_orbits, ../fine_fluxes and ../so5_to_so11_all_orbits.
