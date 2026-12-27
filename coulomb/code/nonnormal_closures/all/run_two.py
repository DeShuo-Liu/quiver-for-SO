"""Very even orbits and two cuts.  (5,4^2,2^2) of so(17) is the first orbit with two steps: both odd parts are subtracted and the odd part of the doubly cut chain is added back.
(4^2,2^4) of so(16) is the first very even orbit with a non-normal closure: a single cut sets no string free, the two cuts together do.
At the end: which very even orbits have a string that two cuts set free, and a direct test that such closures are not normal.
Usage: python3 run_two.py K"""
import sys
from orbits import *
from chains import *
K = int(sys.argv[1])

N, la = 17, (5, 4, 4, 2, 2); Q = chain(la); a, b = 14, 12
H = [q-u-v+w for q, u, v, w in zip(monopole(Q, K), odd_part(N, Q, a, K), odd_part(N, Q, b, K), odd_part(N, Q, (a, b), K))]
print('so(17)', la, show(N, Q, (a, b)), '\n  reflected: cut %d %s, cut %d %s, both cuts %s' % (a, sorted(reflected(N, Q, a)[0]), b, sorted(reflected(N, Q, b)[0]), sorted(reflected(N, Q, (a, b))[0])))
print('  equal to the closure through t^%d: %s' % (2*K, H == dims('B', 8, closure('B', 8, la, K))), H, flush=True)

N, la = 16, (4, 4, 2, 2, 2, 2); Q = chain(la); a, b = 14, 10; nu = (3, 3, 3, 3, 1, 1, 1, 1)
print('so(16)', la, show(N, Q, (a, b)), '\n  reflected: cut %d %s, cut %d %s, both cuts %s' % (a, reflected(N, Q, a)[0], b, reflected(N, Q, b)[0], sorted(reflected(N, Q, (a, b))[0])))
q, o = monopole(Q, K), odd_part(N, Q, (a, b), K); n1, n2 = normal('D', 8, la, K), normal('D', 8, la, K, other=True)
print('  chain = normalisation for one orbit:', q == dims('D', 8, n1), '| odd part = odd functions on', nu, ':', o == dims('D', 8, odd('D', 8, nu, (2,), K)), o)
print('  closure of one orbit:', [x-y for x, y in zip(q, o)])
# independent check: the Kraft-Procesi quotient gives the union X of the two closures; C[X] maps onto the functions on one closure
X = closure('D', 8, la, K); r = rho2('D', 8); v = tuple(2*x+y for x, y in zip((1, 1, 1, 1, 0, 0, 0, 0), r))
glue = add((1, n1), (1, n2), (-1, normal('D', 8, (3, 3, 3, 3, 2, 2), K)), (-1, normal('D', 8, (4, 4, 2, 2, 1, 1, 1, 1), K)), (1, normal('D', 8, nu, K)))
print('  fourth antisymmetric power (1820) at t^8: %d on the normalisation, %d on the union, so one closure is not normal | union = gluing of the two normalisations: %s' % (n1[4][v], X[4][v], glue == X))

stat = {}
for N in range(4, 33, 4):
    for half in parts(N//4):
        la = tuple(2*p for p in half for _ in (0, 1)); d = sorted(set(la)); short = len(d) == 1 or len(d) == 2 and la.count(d[0]) == 2
        k = freed(N, chain(la))[0]; stat[k, short] = stat.get((k, short), 0)+1
print('very even orbits up to so(32): {(least number of cuts that sets a string free, form (a^2k) or (a^2k,b^2)): number of orbits} =', stat)
for la, k in ((la, 4) for la in ((4, 4, 2, 2, 2, 2, 2, 2), (2, 2, 2, 2), (4, 4, 2, 2), (4, 4, 4, 4), (6, 6, 2, 2))):
    n = sum(la)//2; a, X = normal('D', n, la, k), closure('D', n, la, k)
    print('  so(%d) %s: a representation with a higher multiplicity on the normalisation than on the union of the two closures, through t^%d: %s' % (2*n, la, 2*k, next(
        ('%d and %d at t^%d' % (a[i][v], X[i].get(v, 0), 2*i) for i in range(k+1) for v in a[i] if a[i][v] > X[i].get(v, 0)), 'none')), flush=True)
