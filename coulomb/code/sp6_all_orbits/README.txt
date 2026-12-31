Coulomb quivers for the nilpotent orbit closures of sp(6) = usp(12): programs, data and output
==============================================================================================

They belong to coulomb/sp6_all_orbits_quivers.pdf and continue ../sp3_to_sp5_all_orbits, whose programs they use.  Python 3 with numpy, networkx and python-flint is needed, and GNU g++ with OpenMP.

The lists
  all_quivers.txt       every quiver as a line of text, with the numbers of the note
  quivers.json          the same for programs; the notation is explained in ../sp3_to_sp5_all_orbits/quivers.py
  orbit_series.txt      the exact Hilbert series of all 39 orbits, computed without a quiver
  search_limits.txt     what was searched for every orbit, with which bounds, and what is not finished

The checks (run_checks.sh runs all of them, some minutes; output in logs/)
  check_series.py       every quiver, with the lattice copies stated in the list, against its orbit to all orders in t; the ring for the double cover of (4,2,1^6)
  check_charges.py      the topological charges at t^2, and the series with charges against the character of the orbit closure
  partial_lattices.py   the lattice copies that are allowed, and what the sum over all of them gives (section 4 of the note)
  check_list.py         every exact match of the searches (search/matches.txt) is one of the listed quivers in another form, and no quiver is listed twice
  equiv.py              the test for equal quivers: a linear map of the fluxes that takes weights to weights, roots to roots and lattice to lattice
  orbit_series.py       computes the series of all closures and covers again (orbit_series.cpp)
  cover_quotients.py    the quivers for double covers (search/cover_matches.txt), divided by every Z2 symmetry that one can see: exchange of equal parts, reflections of SO nodes, signs
  nonnormal.py          the closure of (3^2,1^6) itself, which is not normal, from the quiver for its normalisation and two more monopole formulas (the rule of ../nonnormal_closures)
  dual_data.py          the dual partitions rho of so(13) and sp(6), h, the flavour algebra, the chain T_rho[SO(13)] with its bad nodes;  with the word runs: the 67 different data and their orbits
  cubic_vertex.py       the formula with cubic vertices for (4,1^8) and (4,2,1^6), which is not in the list

Used by them
  sp6.py                paths, the list, the orbit series and the evaluator of ../sp3_to_sp5_all_orbits
  numerators.json       numerators of the orbit series;  covers.json: values and series of the closures and of all their covers

search/                 build.sh compiles the programs, targets.py writes their inputs
  gauge.sh              exact12p.cpp: quivers without double edges, for one of the 67 data.  It is exact12.cpp of ../sp3_to_sp5_all_orbits with child processes that share the tables, so that larger data fit
                        into the memory, with room for 48 nodes and with a limit for the number of nodes U(r) or SO(2) (ab=6: each of them gives the Coulomb branch a U(1), and sp(6) has rank six)
  foldings.sh           foldings.cpp: quivers with double edges that are foldings of a larger quiver with given data; parents.py writes the 980 cases (cases.txt)
  direct.sh             quivers with double, triple and quadruple edges within bounds, with the programs of ../sp3_to_sp5_all_orbits/search/double.  The kinds treeB and tree3B are the trees in which every
                        node is balanced, with up to six double or triple edges
  loops.sh              loops.cpp: quivers of SO and Sp nodes with one closed loop and some double edges, within bounds
  unitary/              unitary.sh: all trees of U(r) nodes for sp(3) to sp(6), with double or triple edges and any over-balance.  unitary.cpp finds those with the right t^2, t4.cpp and copies.cpp add t^4 and
                        the copies with half-odd fluxes, compare.py compares with the closures and covers, unitary.txt has the last lines of the runs
  unitary_trees.cpp     all trees of U(r) nodes without boxes and with ordinary edges, also with one node SU(N) or a quotient of it.  For sp(6): unitary_trees 78 7 6 36
  test_candidates.py    tests the candidates of these programs through t^10 and, with the word all, to all orders
  find_matches.py       writes the lines of matches.txt
  runs.txt, foldings.txt, direct.txt, loops.txt, su.txt      last line of every run: numbers of quivers tested, and which runs are not finished (su.txt: with one node SU(N))
                        The first letter in runs.txt and su.txt tells the limits of the run.  N: at most six nodes U(r) or SO(2) and at most 48 nodes.  R: an earlier run with at most five such nodes and at
                        most 27 nodes.  X: exactly six such nodes.  Up to rank 27 a run R and a run X together are the same as N.  For rank 28 and more the runs R are incomplete, and only N counts.
                        In foldings.txt, G is a run with at most five (for parents of sp) or as many such nodes as the parent allows, and X one with exactly six
  candidates.txt        result of the test of the candidates
  matches.txt           all exact matches;  cover_matches.txt: the quivers without double edges that give a double cover
                        The programs can count a quiver twice, because their table for repeats has a fixed size and is not shared between child processes.  So "different quivers" and "candidates" are
                        upper bounds and can change a little from run to run.  No quiver is left out for this reason

note/                   source of the PDF: python3 note/build6.py ../../sp6_all_orbits_quivers.tex, then pdflatex twice.  searches.json holds the numbers of section 5 (collect6.py)

The scripts also use programs from ../so8_all_orbits, ../fine_fluxes, ../so5_to_so11_all_orbits and ../nonnormal_closures.
