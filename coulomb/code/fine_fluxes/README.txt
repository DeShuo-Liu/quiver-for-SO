Quivers whose fluxes can be finer than half-odd, such as Z+1/4 or Z+1/3
=======================================================================

The first searches (so7_all_orbits/search, so8_all_orbits/search and the ones for (4^2,1) of so(9)) summed integer and half-odd fluxes only.  A U(r) or SO(2)
node at the long end of a double or triple edge allows finer ones.  These scripts repeat the search for all tree quivers where that happens, with every fraction.

Result: one more quiver, U(3) =3> U(2)[1] for the minimal orbit (2^2,1^4) of so(8), with the U(3) fluxes in Z, Z+1/3 and Z+2/3 (a known quiver, arXiv:2002.05716).
Nothing new for the other orbits of so(7) and so(8), in particular (2^2,1^3) and (3,2^2,1), and nothing for (4^2,1) of so(9).

scan_fine.cpp     the search.  Its first lines explain the classes, the split into runs and the filters
run.sh            all runs and the tests below (about 40 minutes on four cores)
T_<D>.txt         series of the orbits of so(5) to so(17) of rank D (t^0, t^2, t^4, t^6), written by targets.py; * marks non-special orbits
logs/             output of the runs, <D>_<N>.txt; the last line of each has the bounds and the numbers of trees
rest.py           the few trees with fractions smaller than 1/54, tested one by one                                          -> rest.txt
hits.py           sorts the matches: rewritings of quivers with integer and half-odd fluxes, all of which must be in the lists of the first searches, and the
                  others, which it tests to all orders in t                                                                  -> hits.txt
copies.py         the monopole formula for one lattice copy with any rational fluxes, to all orders, and all copies that a quiver allows; tested against a
                  direct sum                                                                                                 -> copies.log
full_lattice.py   all allowed copies of the 91 quivers in so7_all.py, so8_all.py and so9_all.py, next to the ones that are summed  -> full_lattice.log

../so8_all_orbits/so8_fine.py checks the new quiver with two more programs.
Python 3 with numpy and python-flint is needed, and g++ with OpenMP for the search.
