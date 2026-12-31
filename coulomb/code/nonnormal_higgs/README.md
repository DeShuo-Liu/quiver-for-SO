# Non-normal orbit closures on the Higgs side

Scripts for `coulomb/nonnormal_closures_Higgs.tex`. Python 3 with numpy. `bash run_all.sh` runs everything (20 seconds) and writes `results.log`.

| file | what it does |
|---|---|
| `higgs.py` | Higgs branch of the Kraft-Procesi chain of O(n) and Sp(k) nodes as graded representations, with O(n) or SO(n) at every node |
| `compare.py 8` | section 2: the seven closures through t^16, with O(n) and with SO(n) at the node marked sigma, against Q, L and Q_mu |
| `integral.py 8` | the same series through t^16 as explicit integrals over the gauge groups, independent of `higgs.py` |
| `one_cone.py 7` | section 4: one of the two cones alone gives the normalisation, through t^14; section 5: the theory [Sp(n)] - SU(2) x SU(2) - U(1) for sp(3) to sp(6) |
| `baryons.py 8` | section 4: the functions that the normalisation has and the closure lacks are baryons of SO(n), through t^16 |
| `normal_cases.py 5 B2 C2 B3 C3 B4 C4` | section 3: the two cones for normal closures of so(5), so(7), so(9), sp(2), sp(3), sp(4) through t^10 |
| `degenerations.py` | sections 3 and 5: which nodes lose rank, and which chains have an Sp(k) node with exactly 2k flavours |
| `orbits.py` | closures, normalisations and double covers on the orbit side; copy of `../nonnormal_closures/all/orbits.py` |
