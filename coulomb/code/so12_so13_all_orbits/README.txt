Coulomb quivers for all nilpotent orbit closures of so(12) and so(13): scripts, data and output
==============================================================================================

They belong to coulomb/so12_so13_all_orbits_quivers.pdf and use the programs of ../so5_to_so11_all_orbits and ../nonspecial_orbits/rule.py.  Python 3 with numpy and
python-flint is needed, and GNU g++ with OpenMP.

The lists
  all_quivers.txt       every quiver as a line of text, with the numbers of the note
  quivers.json          the same for programs; quivers12.py reads it and explains the notation
  orbit_series.txt      the exact Hilbert series of all 61 orbits, computed without a quiver
  charges.txt           result of the symmetry check for every quiver

The checks (run_checks.sh runs all of them, about half an hour on four cores; output in logs/)
  orbits12.py           series of the orbits from the resolution G x_P n_2 (orbloc.cpp) -> numerators_12_13.json; with "test" the same for so(5) to so(11)
  check_series12.py     every quiver, with the lattice copies stated in the list, against its orbit to all orders in t
  charges12.py          topological charges at t^2, and the series with charges against the character of the orbit closure through t^6 (serz12.cpp)
  check_list12.py       the list is exactly what the search and the rules gave: no match is missing, no quiver is listed twice
  rule12.py             the rule for (2,2,1,...,1) and (3,1,...,1) (section 6)
  partial12.py          what the full lattice gives for the five quivers that sum only a part of it (section 5)

Used by them
  chains12.py           the chain of SO and Sp nodes for every orbit
  allords.cpp           monopole formula at two points of the field with 2^61-1 elements, without a cutoff on the fluxes, also for a sum over a part of the fluxes
  even12.py             the quiver of (3,2^2k,1^(2j+1)) whose fluxes on the short node have an even sum
  final12.py            groups the matches of the search and picks one form for each quiver                                            -> classes.json, classes.txt
  list12.py             builds the list: chain first, then the quivers from papers, then the others                                   -> quivers.json
  textlists12.py        writes the two text files above
  paths12.py            import path

search/
  runs.txt              bounds and numbers of trees of every run
  run.sh                repeats the runs (about two hours)
  collect12.py          tests the candidates of all runs to all orders in t, writes matches.txt (trees) and loops.txt (one closed loop)
  targets.py            writes targets/T_<D>.txt, the series of the orbits of rank D

note/                   source of the PDF.  python3 note/build12.py writes coulomb/so12_so13_all_orbits_quivers.tex from quivers.json, note.tex.in and search.tex.in; then
                        run pdflatex three times in coulomb/.
                        readback.py reads the drawings of the .tex file back into quivers and compares them with quivers.json
