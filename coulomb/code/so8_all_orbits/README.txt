Coulomb quivers for all nilpotent orbit closures of so(8): scripts and output
============================================================================

They belong to coulomb/so8_all_orbits_quivers.pdf.  Python 3 with numpy and python-flint is needed.

so8_all.py        the 28 quivers of the note (TABLE = Table 1, MORE = Table 2) and the monopole formula to all orders in t,
                  compared with the exact Hilbert series of the orbits                                     -> so8_all.log
so8_second.py     independent check, python3 so8_second.py 5 goes through t^10: whole flux lattice, whole Weyl group.  It lists
                  every allowed lattice copy and says which ones are summed                                -> so8_second.log
so8_blocks.py     ranks and node types from the upper left blocks of a random matrix in the orbit (a test, not a proof)
                                                                                                           -> so8_blocks.log
so8_onedelta.py   the dimension formula of every chain is that of T[SO(8)] with the missing fluxes set to zero
                                                                                                           -> so8_onedelta.log
jm.py             exact Hilbert series of orbit closures of so(N)
signed_perm.py    Weyl group elements as signed permutations
note/             source of the PDF.  python3 note/build.py writes coulomb/so8_all_orbits_quivers.tex; the drawings are generated
                  from the nodes and edges that so8_all.py tests.  Then run pdflatex three times in coulomb/

search/           the search of section 5 of the note
  scanE.cpp       enumerates tree quivers
  run.sh          repeats the seven runs (a few minutes).  Needs GNU g++ with OpenMP
  S_*.txt         the exact series of the orbits, one file for each rank D
  hits.txt        all hits that agree through t^10
  classes.txt     the hits grouped by equal monopole formula (canon.py)
  forms.txt       every hit checked to all orders, and whether its lattice is the full allowed one (forms.py)

Notation: d r, b r, c r, u r = SO(2r), SO(2r+1), Sp(r), U(r); a number in brackets is a box of half-hypermultiplets (flavours
for U).  Edges: - ordinary, = ordinary counted twice, > and < double, open side at the long node.
In so8_all.py the two quivers 'one to a flavour' have an ordinary box on a node with half-odd fluxes.  The note draws the box
at the end of a double edge, which gives the same exponent and allows these fluxes.  forms.txt marks the five forms with such a
box NOT ALLOWED.
