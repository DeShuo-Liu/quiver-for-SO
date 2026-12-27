"""Quiver side for sp(4) and sp(5), and the quivers of the lists for so(7), so(10), so(11) that are not chains.  The monopole formula is summed without
a cutoff at two points of the field with 2^61-1 elements by evaluate.cpp of ../../sp3_to_sp5_all_orbits (needs g++ with OpenMP).
Quiver notation of that folder: d r = SO(2r), b r = SO(2r+1), c r = Sp(r), u r = U(r), [f] box, - edge, = edge counted twice, > double edge (open side at the long node),
last entry: lattice copies, 1 = half-odd fluxes on this node."""
import os
import shutil
import subprocess
import sys
import tempfile
from math import comb as binomial
from orbits import *
src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sp3_to_sp5_all_orbits')
tmp = tempfile.mkdtemp()
for f in ('evaluate.cpp', 'evaluate.py', 'quivers.py', 'quivers.json', 'numerators.json', 'double_covers.json'): shutil.copy(os.path.join(src, f), tmp)
subprocess.run(['g++', '-O3', '-march=native', '-fopenmp', '-o', 'evaluate', 'evaluate.cpp'], cwd=tmp, check=True)
sys.path.insert(0, tmp)
import evaluate as ev                                            # noqa: E402
from quivers import nodes, edges, copies                          # noqa: E402
P = ev.P; half = ev.inv(2)


def val(q, **k): a, b, c = [x.strip() for x in q.split('|')]; return ev.values(nodes(a), edges(b), copies(c), **k)
def combine(*t): return tuple(sum(c*v[i] for c, v in t) % P for i in (0, 1))


def closed_form(ty, n, ser, d):
    """numerator over (1-t^2)^d and the values at the two points"""
    D = dims(ty, n, ser); num = [sum((-1)**j*binomial(d, j)*D[k-j] for j in range(k+1)) for k in range(len(D))]
    assert not any(num[-2:])
    while not num[-1]: num.pop()
    pt = []
    for v in (ev.V1, ev.V2): x = pow(v, ev.MM, P); pt.append(sum(c*pow(x, i, P) for i, c in enumerate(num)) % P*ev.inv(pow(1-x, d, P)) % P)
    return num, tuple(pt)


print('sp(4) (3,3,1,1)')
num, C4 = closed_form('C', 4, closure('C', 4, (3, 3, 1, 1), 14), 22); print('  closure from Kraft-Procesi: numerator over (1-t^2)^22', num)
Q2 = val('d1 c1 d2 c1 c1 d2 c1 d1 c1 | 0-1 1-2 2-3 3=4 4-5 5-6 6-7 5-8 8-2 | 000000000 111111111')
L2 = val('d1 c1 d2 c1 d2 c1 d1 c1 | 0-1 1-2 2-3 3-4 4-5 5-6 4-7 7-2 | 00000000 11111111')
X2 = val('d1 c1 d2 c1 d2 c1 d1 | 0-1 1-2 2-3 3-4 4-5 5-6 | 0000000 1111111', k=[1, 1, 1, 2, 1, 1, 1], ek=[1, 1, 2, 2, 1, 1])   # nodes 3 and 7 of L2 exchanged
print('  no. 2: Q = normalisation %s, L = double cover of (2^4) %s, Q - L/2 + exchange/2 = closure: %s' % (
    Q2 == ev.orbit('sp4_3.3.1.1'), L2 == ev.cover('sp4_2.2.2.2~0'), combine((1, Q2), (-half, L2), (half, X2)) == C4))
Q1 = val('b1 c2[1] d3 c1 c2 d2[2] | 0-1 1-2 2-3 2-4 4-5 | 000000'); L1 = val('b1 c2[1] d3 c1 c2[1] b1 | 0-1 1-2 2-3 2-4 4-5 | 000000')
M1 = val('u4[2] u3 u2 u1 | 0>1 1-2 2-3 | 0000'); O1 = val('u4[2] u3 u2 u1 | 0>1 1-2 2-3 | 1000')
print('  no. 1: L = double cover %s, Q - L + (quiver of (2^4)) = closure: %s, L - (quiver of (2^4)) = its half-odd copy: %s' % (
    L1 == L2, combine((1, Q1), (-1, L1), (1, M1)) == C4, combine((1, L1), (-1, M1)) == O1))
print('sp(5) (3,3,1,1,1,1)')
num, C5 = closed_form('C', 5, closure('C', 5, (3, 3, 1, 1, 1, 1), 17), 30); print('  closure from Kraft-Procesi: numerator over (1-t^2)^30', num)
Q = val('c1 d3 c2 d2 c1 d1 c1 d2 c2 | 0-1 1-2 2-3 3-4 4-5 4=6 6-7 7-8 8-1 | 000000000 111111111')
L = val('c1 d3 c2 d2 c1 d1 d2 c2 | 0-1 1-2 2-3 3-4 4-5 4-6 6-7 7-1 | 00000000 11111111')
M = val('u4 u4[1] u3 u2 u1 | 0>1 1-2 2-3 3-4 | 00000'); O = val('u4 u4[1] u3 u2 u1 | 0>1 1-2 2-3 3-4 | 10000')
print('  Q = normalisation %s, L = double cover of (2^4,1^2) %s, Q - L + (quiver of (2^4,1^2)) = closure: %s, L - (quiver of (2^4,1^2)) = its half-odd copy: %s' % (
    Q == ev.orbit('sp5_3.3.1.1.1.1'), L == ev.cover('sp5_2.2.2.2.1.1~0'), combine((1, Q), (-1, L), (1, M)) == C5, combine((1, L), (-1, M)) == O))
print('the other quivers of the lists for the so(N) closures: a node U(r)[2] is cut to U(r-1) with one more flavour on each neighbour, a pair Sp(1)=Sp(1) to equal fluxes')


def side(N, la, K):
    """values of the closure of la, of the double cover of the orbit mu below, and of the closure of mu"""
    ty, n = ('B' if N % 2 else 'D'), N//2; (x, y, mu, J), = steps(ty, la); m = normal(ty, n, mu, K)
    d = (N*(N-1)-sum(sum(p > i for p in la)**2 for i in range(la[0]))+sum(p % 2 for p in la))//2       # dimension of the orbit, mu has 2 less
    return [closed_form(ty, n, s, e)[1] for s, e in ((closure(ty, n, la, K), d), (add((1, m), (1, odd(ty, n, mu, J, K))), d-2), (m, d-2))]


c, co, mu = side(7, (3, 2, 2), 10)
q, l = val('u2 u1 u1 u2[2] | 0-1 0-2 0-3 | 0000'), val('u2[1] u1 u1 u1 | 0-1 0-2 0-3 | 0000'); x = val('u2[1] u1 u1 | 0-1 0-2 | 000', k=[1, 1, 2], ek=[1, 2])
print('  so(7) (3,2,2) no. 2: L = double cover of (3,1^4) %s, sigma = exchange of the new U(1) with another U(1): %s' % (l == co, combine((1, q), (-half, l), (half, x)) == c))
for no, q, l in ((4, 'c1 d1 d1 c1 d1 d1 | 0-1 0-2 0=3 3-4 3-5 | 000000 111111', 'c1 d1 d1 d1 d1 | 0-1 0-2 0-3 0-4 | 00000 11111'),
                 (11, 'c1 d1 d1 c1 c1[2] d1 | 0-1 0-2 0=3 3>4 4-5 | 000000 111100', 'c1 d1 d1 c1[2] d1 | 0-1 0-2 0>3 3-4 | 00000 11100'),
                 (16, 'c1 c1[2] d1 c1 c1[2] d1 | 0>1 1-2 0=3 3>4 4-5 | 000000 100100', 'c1 c1[2] d1 c1[2] d1 | 0>1 1-2 0>3 3-4 | 00000 10000'),
                 (17, 'u2 u1 c1 c1 d1 | 0>1 0-2 2=3 3>4 | 00000 10110', 'u2 u1 c1 d1 | 0>1 0-2 2>3 | 0000 1010'),
                 (18, 'c1[2] c1[2] d1 c1 c1 d1 | 0-1 1-2 0<3 3=4 4>5 | 000000 000110', 'c1[2] c1[2] d1 c1 d1 | 0-1 1-2 0<3 3>4 | 00000 00010')):
    print('  so(7) (3,2,2) no. %d, pair: L = double cover of (3,1^4) %s, Q - L + (closure of mu) = closure: %s' % (no, val(l) == co, combine((1, val(q)), (-1, val(l)), (1, mu)) == c))
c, co, mu = side(11, (3, 2, 2, 2, 2), 18)
q, l = val('u4 u2 u3[2] u3 u2 u1 | 0-1 0-2 0-3 3-4 4-5 | 000000'), val('u4[1] u2 u2 u3 u2 u1 | 0-1 0-2 0-3 3-4 4-5 | 000000'); x = val('u4[1] u2 u3 u2 u1 | 0-1 0-2 2-3 3-4 | 00000', k=[1, 2, 1, 1, 1], ek=[2, 1, 1, 1])
print('  so(11) (3,2,2,2,2) no. 2: L = double cover of (3,2^2,1^4) %s, sigma = exchange of the two U(2) legs: %s' % (l == co, combine((1, q), (-half, l), (half, x)) == c))
c, co, mu = side(10, (3, 3, 2, 2), 17)
q, l = val('u4 u2 u3[2] u3 u2[1] | 0-1 0-2 0-3 3-4 | 00000'), val('u4[1] u2 u2 u3 u2[1] | 0-1 0-2 0-3 3-4 | 00000'); x = val('u4[1] u2 u3 u2[1] | 0-1 0-2 2-3 | 0000', k=[1, 2, 1, 1], ek=[2, 1, 1])
print('  so(10) (3,3,2,2) no. 2: L = double cover of (3^2,1^4) %s, Q - L + (closure of mu) = closure: %s, but the exchange of the two U(2) legs is not sigma: %s' % (
    l == co, combine((1, q), (-1, l), (1, mu)) == c, combine((half, l), (half, x)) != mu))
shutil.rmtree(tmp)
