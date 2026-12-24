Coulomb quivers for all nilpotent orbit closures of so(7): scripts and output
============================================================================

They belong to coulomb/so7_all_orbits_quivers.pdf.  Python 3 with numpy and python-flint is needed.

so7_all.py        the 40 quivers of the note (TABLE = Table 1; MORE = Table 2 and the 12 others of the so(8) note that give (3,2^2))
                  and the monopole formula to all orders in t, compared with the exact Hilbert series of the orbits    -> so7_all.log
so7_refined.py    independent check, python3 so7_refined.py 5 goes through t^10: whole flux lattice, whole Weyl group, and the
                  topological charges of the U(r) and SO(2) nodes.  The charges at t^2 must be the roots of so(7), and the
                  series with charges must be the character of the orbit closure                                       -> so7_refined.log
refined_so8_so9.py  the same check for the quivers of the so(8) and so(9) notes, python3 refined_so8_so9.py 5 3
                                                                                                                       -> refined_so8_so9.log
so7_blocks.py     ranks and node types of the chains from the upper left blocks of a random matrix in the orbit (a test, not a
                  proof)                                                                                               -> so7_blocks.log
so7_normal.py     Kraft-Procesi test: which orbit closures are not normal                                              -> so7_normal.log
jm.py             exact Hilbert series of orbit closures of so(N), of the normalisation where the closure is not normal
signed_perm.py    Weyl group elements as signed permutations
note/             source of the PDF.  python3 note/build.py writes coulomb/so7_all_orbits_quivers.tex; the drawings are generated
                  from the nodes and edges that so7_all.py tests.  Then run pdflatex three times in coulomb/

search/           the first run of the search of section 5 of the note, with integer and half-odd fluxes.  The second run, with all
                  fractions, is in ../fine_fluxes
  scan.cpp        enumerates tree quivers
  run.sh          repeats the six runs and the tests of the hits (a few minutes).  Needs GNU g++ with OpenMP
  S_*.txt         the exact series of the orbits, one file for each rank D
  logs/           output of the runs
  hits.txt        all hits that agree through t^6
  forms.txt       every hit checked to all orders, and whether its lattice is the full allowed one (forms.py)
  refined.txt     hits with the right series and the wrong topological charges (refined_hits.py)
  classes.txt     equal quivers grouped (classes.py, canon.py)

Notation: d r, b r, c r, u r, a r = SO(2r), SO(2r+1), Sp(r), U(r), U(r) with an adjoint; a number in brackets is a box of
half-hypermultiplets (flavours for U).  Edges: - ordinary, = ordinary counted twice, > and < double, open side at the long node.
In so7_all.py a box at the end of a double edge is written as an ordinary box with twice the number and half-odd fluxes on its
node.  This gives the same exponent, and the note draws it at the end of the double edge.
