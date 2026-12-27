# Non-normal orbit closures from orthosymplectic Coulomb branches

Scripts for `coulomb/nonnormal_closures_OSp.tex`. Python 3 with numpy (and python-flint for `rank_check.py`).
Every script prints what it compares. `results.log` holds the output of all of them.

| file | what it does |
|---|---|
| `osp.py` | monopole formula of chains of SO and Sp nodes, exact through t^T, with the modified dressing factor of formula (3) |
| `orbits.py` | series of the closure (Kraft-Procesi quotient) and of its normalisation (Borel-Weil-Bott), no Coulomb branch |
| `quivers.py` | usual chain of a special orbit, the cut node and the reflected nodes, the quiver L, the lower orbit mu |
| `so5_so7.py` | so(5); rule (1) for (3,2^2) of so(7) through t^44; O(2) and O(4) in Q |
| `general_rule.py 5,2,2 8` | formulas (2) and (3) for one closure, here (5,2^2) through t^16 |
| `criterion.py quiver` | when the modification is needed: 99 special orbits of so(5) to so(13) |
| `criterion.py 7 5` | closure against normalisation for all orbits of so(7) through t^10 |
| `ring_check.py` | the 28 currents from the abelianised monopole operators: M^2 = 0 and type (3,2^2) |
| `rank_check.py 3` | number of polynomials in A at random points of the orbit: 21, 230, 1722 |
| `signs.py` | which reflections of SO nodes are symmetries of Q and of L |
| `charges.py` | rule (1) and formula (3) with topological charges |

Each run takes less than a minute.
