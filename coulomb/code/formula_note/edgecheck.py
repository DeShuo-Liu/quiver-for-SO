"""Closed forms of the edge contributions (as printed in the note) against the generic rule of coulomb/code/ospdp.py,
   E = 1/2 sum_{w in W_a} sum_{w' in W_b} |kappa*w + w'|,  for every pair of node types, kappa = 1,2,3, and the reduced edge."""
import sys, os, itertools, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # coulomb/code, for ospdp.py
import numpy as np
import ospdp
from mf import pm, A
def z(tp): return 1 if tp == 'b' else 0
def closed(ta, m, tb, n, kappa):
    return sum(pm(kappa * x, y) for x in m for y in n) + z(ta) * A(n) + kappa * z(tb) * A(m)
def reduced(m, n):
    return sum(pm(x, y) for x in m for y in n)
bad = 0; cnt = 0
for ta, tb in itertools.product('dbc', repeat=2):
    for ka, kb in itertools.product((1, 2, 3), repeat=2):
        for sa, sb in itertools.product((0.0, 0.5), repeat=2):
            Aa = ospdp.node_data('%s%d' % (ta, ka), 2, sa); Bb = ospdp.node_data('%s%d' % (tb, kb), 2, sb)
            for kappa in (1, 2, 3):
                E = ospdp.edge_matrix(Aa, Bb, (0, 1, kappa))
                for i, m in enumerate(Aa['pts']):
                    for j, n in enumerate(Bb['pts']):
                        cnt += 1
                        if abs(E[i, j] - closed(ta, list(m), tb, list(n), kappa)) > 1e-9: bad += 1
            E = ospdp.edge_matrix(Aa, Bb, (0, 1, 1, 'nz'))
            for i, m in enumerate(Aa['pts']):
                for j, n in enumerate(Bb['pts']):
                    cnt += 1
                    if abs(E[i, j] - reduced(list(m), list(n))) > 1e-9: bad += 1
print('edge values compared', cnt, 'mismatches', bad)
# node data: V and one box, against mf.V and mf.A; Casimir degrees against mf.casimirs
from mf import V, casimirs
bad = 0; cnt = 0
for tp in 'dbcu':
    for k in (1, 2, 3, 4):
        for s in (0.0, 0.5):
            nd = ospdp.node_data('%s%d' % (tp, k), 3, s)
            for i, m in enumerate(nd['pts']):
                m2 = tuple(int(round(2 * x)) for x in m)            # doubled
                cnt += 1
                if abs(2 * nd['vec'][i] - V(tp, m2)) > 1e-9 or abs(2 * nd['F'][i] - A(m2)) > 1e-9 or tuple(nd['cas'][i]) != casimirs(tp, m2): bad += 1
print('node values compared', cnt, 'mismatches', bad)
# identities quoted in the note
random.seed(3); bad = 0
for _ in range(20000):
    k = random.randint(1, 5)
    Nn = [random.randint(-6, 6) for _ in range(k)]
    if V('b', [2 * x for x in Nn]) != V('c', Nn) + V('d', Nn): bad += 1          # V_b(2N) = V_c(N) + V_d(N)
    if V('b', Nn) != V('c', Nn) + 2 * A(Nn): bad += 1                             # V_b = V_c + 2A
    p = 2 * random.randint(-6, 6) + 1                                               # doubled half-odd flux
    if pm(p, 1) != 2 * abs(p): bad += 1                                             # |p +- 1/2| = 2|p| for p in Z+1/2
    x, y = random.randint(-9, 9), random.randint(-9, 9)
    if pm(x, y) != 2 * max(abs(x), abs(y)): bad += 1
print('identity mismatches', bad)
