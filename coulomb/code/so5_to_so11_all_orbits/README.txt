Coulomb quivers for all nilpotent orbit closures of so(5) to so(11): scripts, data and output
==============================================================================================

They belong to coulomb/so5_to_so11_all_orbits_quivers.pdf.  Python 3 with numpy and python-flint is needed, and GNU g++ with OpenMP.

The lists
  all_quivers.txt       every quiver as a line of text, with the numbers of the note
  quivers.json          the same for programs; quivers.py reads it and explains the notation
  orbit_series.txt      the exact Hilbert series of all 69 orbits, computed without a quiver
  charges.txt           result of the symmetry check for every quiver, and for the 46 that failed it

The checks (run_checks.sh runs all of them, about three minutes on four cores; output in logs/)
  check_series.py       every quiver, with the lattice copies stated in the list, against its orbit to all orders in t
  check_charges.py      topological charges at t^2, and the series with charges against the character of the orbit closure (refine.py, loopcharge.py)
  check_list.py         the list is exactly what the search found: no match is missing, no quiver is listed twice
  partial_lattices.py   what the full lattice gives for the quivers that sum only a part of it (section 4 of the note).  The chain of (3,2,2,1) of so(8), which has a common
                        reflection, is in ../so8_all_orbits/so8_second.log instead
  words.py              the rule for (2,2,1,...,1) and (3,1,...,1) (section 5), up to so(12)
  earlier_notes.py      the quivers of the notes on so(7), so(8) and so(9) are all in the list
  chains.py             the chain of SO and Sp nodes for every orbit

Used by them
  allord.cpp, ao.py     monopole formula of a tree quiver at two points of the field with 2^61-1 elements, without a cutoff on the fluxes
  allorders.py          the same in Python, and the series of the orbits (numerators.json; delete it to compute them again)
  cls.py, cls2.py       which quivers count as the same: rewritings, and other places where the overall U(1) is removed
  final.py              groups the matches of the search and picks one form for each quiver                                       -> classes.json, classes.txt
  serz.cpp              series with charges
  textlists.py          writes the two text files above
  paths.py              the scripts also use programs from ../so8_all_orbits, ../so7_all_orbits and ../fine_fluxes

search/
  runs.txt              bounds and numbers of trees of every run
  run.sh                repeats the runs (several hours).  build.sh compiles the programs
  tree.cpp, ser.cpp     fast search over tree quivers: agreement through t^4, then through t^8
  loop.cpp              quivers with one closed loop
  testout.py, looptest.py, collect.py    test of the candidates to all orders in t, all matches in matches.txt
  targets/T_<D>.txt     series of the orbits of rank D;  fine_logs/: runs with fluxes finer than half-odd for D = 2 and 3

note/                   source of the PDF.  python3 note/build.py writes coulomb/so5_to_so11_all_orbits_quivers.tex from quivers.json and note.tex.in; then run pdflatex three
                        times in coulomb/
