"""Functions that are invariant under SO(n) at the node sigma and odd under its reflection (baryons of SO(n)), against the functions that the normalisation has and the closure lacks.
On one cone the even and the odd functions together give all functions on the normalisation, so every lacking function comes from a baryon.  Baryons that vanish where the two cones
meet are not lacking: on one cone they agree with even functions.
usage: baryons.py K    through t^(2K)"""
import sys
from higgs import *
from orbits import add, closure, dims, normal, rho2, steps


def content(ty, n, d):
    r = rho2(ty, n); return ' + '.join('%d %s' % (dims(ty, n, [{v: c}])[0], tuple((a-b)//2 for a, b in zip(v, r))) for v, c in sorted(d.items(), reverse=True))


K = int(sys.argv[1])
for ty, n, la in SEVEN:
    (x, y, mu, J), = steps(ty, la); s = x if ty != 'C' else y; C = closure(ty, n, la, K); Q, M = normal(ty, n, la, K), normal(ty, n, mu, K)
    b = graded(ty, n, la, K, (s,)); lack = add((1, Q), (-1, C)); k = min(i for i in range(K+1) if lack[i])
    assert b == add((1, Q), (-1, M)) and not any(b[:k]) and all(b[i].get(v, 0) >= c for i in range(K+1) for v, c in lack[i].items())
    print('%s %s: first baryons of SO(%d) at t^%d: %s; the closure lacks: %s | baryons %s | lacking %s' % (name(ty, n), la, ranks(la)[s], 2*k, content(ty, n, b[k]), content(ty, n, lack[k]),
          dims(ty, n, b), dims(ty, n, lack)))
