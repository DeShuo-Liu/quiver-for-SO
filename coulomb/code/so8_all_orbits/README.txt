Coulomb quivers for all nilpotent orbit closures of so(8): scripts and output
============================================================================

They belong to coulomb/so8_all_orbits_quivers.pdf.  Python 3 with numpy and python-flint is needed, and g++ with OpenMP for the search.

so8_all.py        34 of the 35 quivers of the note (TABLE = Table 1, MORE = Tables 2 and 3) and the monopole formula to all orders
                  in t, compared with the exact Hilbert series of the orbits                               -> so8_all.log
so8_second.py     independent check, python3 so8_second.py 5 goes through t^10: whole flux lattice, whole Weyl group.  It lists
                  every allowed copy with integer or half-odd fluxes and says which ones are summed        -> so8_second.log
so8_B_lattice.py  quiver B of (3,2^2,1) on all eight copies that it allows, those with fluxes in Z+1/4 and Z+3/4 included: two give
                  (3,2^2,1), four (2^4,1) of so(9), all eight the minimal orbit of F4.  python3 so8_B_lattice.py 8 4 -> so8_B_lattice.log
so8_fine.py       the last quiver of Table 2, U(3) =3> U(2)[1], with U(3) fluxes in Z, Z+1/3 and Z-1/3: to all orders in t, then
                  the two independent checks below through t^10 (whole lattice and Weyl group, symmetry).  With the option B
                  also the eight copies of quiver B to all orders.  python3 so8_fine.py 5 B (six minutes)    -> so8_fine.log
../so7_all_orbits/refined_so8_so9.py 5 3   symmetry check, for so(8) through t^10: the topological charges of the U(r) and SO(2)
                  nodes at t^2 must be the roots of so(8), and the series with charges must be the character of the orbit
                  closure                                                          -> ../so7_all_orbits/refined_so8_so9.log
so8_blocks.py     ranks and node types from the upper left blocks of a random matrix in the orbit (a test, not a proof)
                                                                                                           -> so8_blocks.log
so8_onedelta.py   the dimension formula of every chain is that of T[SO(8)] with the missing fluxes set to zero
                                                                                                           -> so8_onedelta.log
jm.py             exact Hilbert series of orbit closures of so(N)
signed_perm.py    Weyl group elements as signed permutations
note/             source of the PDF.  python3 note/build.py writes coulomb/so8_all_orbits_quivers.tex; the drawings are generated
                  from the nodes and edges that so8_all.py and so8_fine.py test.  Then run pdflatex three times in coulomb/

search/           the first run of the search of section 5 of the note, with integer and half-odd fluxes.  The second run, with all
                  fractions, is in ../fine_fluxes
  scan.cpp        enumerates tree quivers and compares their series with those of the orbits through t^6
  run.sh          repeats the seven runs (about a quarter of an hour on four cores) and the scripts below
  S_*.txt         the exact series of the orbits, one file for each rank D;  logs/: output of the runs
  hits.txt        all quivers that agree through t^6
  forms.py        tests every hit without a cutoff on the fluxes, and whether it sums all allowed copies with integer or half-odd
                  fluxes                                                                                  -> forms.txt
  refined_hits.py symmetry check of the quivers that agree, with ../so7_all_orbits/so7_refined.py                  -> refined.txt
  classes.py      groups them: a rewriting of the monopole formula (canon.py) or another place where the overall
                  U(1) is removed does not count as a new quiver                                                   -> classes.txt

Notation: d r, b r, c r, u r, a r = SO(2r), SO(2r+1), Sp(r), U(r), U(r) with an adjoint; a number in brackets is a box of
half-hypermultiplets (flavours for U).  Edges: - ordinary, = ordinary counted twice, > and < double, >> and << triple, open side
at the long node.
In so8_all.py the three quivers 'one to a flavour' have an ordinary box on a node with half-odd fluxes.  The note draws the box
at the end of a double edge, which gives the same exponent and allows these fluxes.  forms.txt marks the forms with such a box
NOT ALLOWED.
