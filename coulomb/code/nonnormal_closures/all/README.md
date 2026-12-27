# One rule for all non-normal orbit closures

Scripts for `coulomb/nonnormal_closures_all.tex`. Python 3 with numpy. `run_lists.py` also needs g++ with OpenMP and the folder `../../sp3_to_sp5_all_orbits`.
`bash run_all.sh` runs everything (3 minutes on four cores) and writes `results.log`, which also lists the cut node and the reflected nodes of every closure up to so(17).

| file | what it does |
|---|---|
| `orbits.py` | closure (Kraft-Procesi quotient), normalisation, and odd functions on the double cover of the orbit below, as graded representations; no Coulomb branch |
| `chains.py` | chain of any orbit of so(N), tied and free strings, the cut, the reflected nodes, monopole formula |
| `run_orbits.py 6 B3 C4` | orbit side for all orbits of so(7) and sp(4) through t^12: closure = normalisation - odd functions |
| `run_so.py formula 6 12 13` | formula (1) on the chains of so(12) and so(13) through t^12 |
| `run_so.py criterion 17` | section 3: the chain criterion against Kraft-Procesi for so(5) to so(17) |
| `run_two.py 6` | section 4: (5,4^2,2^2) of so(17), (4^2,2^4) of so(16), and the very even orbits up to so(32) |
| `run_lists.py` | section 2: sp(4) and sp(5), and the quivers of the lists for so(7), so(10), so(11) that are not chains |
| `one_sum.py 4` | formula (2) as one direct sum over the fluxes, for (3,2^2) of so(7) and (3^2,1^2) of sp(4) |
