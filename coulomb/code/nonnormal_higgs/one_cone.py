"""One of the two cones alone gives the normalisation, that is the Coulomb branch of Q.
so(N): Sp(k) with 2k flavours has as classical Higgs branch two cones, the closures of the two orbits (2^2k) of so(4k).  Keep one of them, restrict so(4k) to so(N) x so(n) and gauge
       SO(n) together with the tail of the chain behind it.  The integral over SO(n) is a constant term, computed exactly modulo a prime.
sp(n): the bad node is Sp(1) with the two flavours of O(4).  One cone is the Higgs branch of U(1) with two flavours, a doublet of one SU(2) of SO(4), so that the theory is
       [Sp(n)] - SU(2) x SU(2) - U(1).  This has the normalisation of (3^2, 1^(2n-6)) as Higgs branch also for sp(3) and sp(6).
usage: one_cone.py K    through t^(2K)"""
import sys
from itertools import combinations, product
import numpy as np
from higgs import name
from orbits import dims, normal

P = 2013265921                                                             # prime, P-1 = 2^27 * 15


def power(a, e):
    o = np.ones_like(a); a = a % P
    while e:
        if e & 1: o = o*a % P
        a = a*a % P; e >>= 1
    return o


def inv(a): return power(a, P-2)


def vandermonde(v):
    o = 1
    for a, b in combinations(v, 2): o *= a*a-b*b
    return o


def character(l2, W):
    """character of the so(2n) representation 2(weight+rho) = l2 at the torus element (w_1, .., w_r, 1, .., 1), r = 1 or 2, from the Weyl formula with the limit to 1 taken by hand"""
    assert all(x % 2 == 0 for x in l2)
    l = [abs(x)//2 for x in l2]; n = len(l); r = len(W); m = n-r; V = [inv(w) for w in W]; u = [(w+v) % P for w, v in zip(W, V)]; den = np.ones_like(W[0]); tot = 0
    for x in u: den = den*power(x-2, m) % P
    if r == 2: den = den*((u[0]-u[1]) % P) % P
    def c(i, j): return (power(W[i], l[j])+power(V[i], l[j])) % P
    for J in combinations(range(n), r):
        d = c(0, J[0]) if r == 1 else (c(0, J[0])*c(1, J[1])-c(0, J[1])*c(1, J[0])) % P
        q, rest = divmod(vandermonde([l[j] for j in range(n) if j not in J]), vandermonde(range(m-1, -1, -1))); assert rest == 0
        tot = (tot+(-1)**(sum(J)-r*(r-1)//2)*(q % P)*d) % P
    return tot*inv(den) % P


def times(a, b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def orthogonal(k, d, K):
    """one cone (2^2k) of so(4k) with SO(d) and its tail gauged, d <= 5"""
    cone = normal('D', 2*k, (2,)*(2*k), K); r = d//2
    if r == 0: return dims('D', 2*k, cone)
    M = 32; assert M > K+4; om = pow(31, (P-1)//M, P); pw = np.array([pow(om, a, P) for a in range(M)], dtype=np.int64)
    pts = np.array(list(product(range(M), repeat=r)), dtype=np.int64); W = [g*pw[pts[:, i]] % P for i, g in zip(range(r), (7, 11))]; m = np.ones(len(pts), dtype=np.int64)
    if d % 2:
        for w in W: m = m*((1-w) % P) % P
    if r == 2: m = m*((1-W[0]*W[1]) % P) % P*((1-W[0]*inv(W[1])) % P) % P                    # one half of the Haar measure is enough for class functions
    h = [sum(c*int((character(l, W)*m % P).sum()) for l, c in v.items())*pow(len(pts), P-2, P) % P for v in cone]
    for c in {1: [], 2: [1], 3: [2], 5: [2, 4]}[d]: h = times(h, [1 if i == 0 else -1 if i == c else 0 for i in range(K+1)])
    return h                                                               # F-terms of SO(d) and the nilpotent cone of the tail leave prod (1-t^(2 deg)) over the Casimirs


def symplectic(n, K):
    T = 2*K; M = 2*T+8; z = np.exp(2j*np.pi*np.arange(M)/M); x, y = z[:, None], z[None, :]; a = np.zeros((M, M, T+1), complex)
    def p(u, m): return u**m+u**(-m)
    for m in range(1, T+1):
        a[..., m] += p(x, m)*p(y, m)*2*n/m                                 # half-hypermultiplets (2,2) x 2n
        if 2*m <= T: a[..., 2*m] -= (p(x, 2*m)+p(y, 2*m)+2)/m              # F-terms of SU(2) x SU(2)
        if 2*m <= T: a[..., 2*m] += (p(x, 2*m)+1)/m                        # U(1) with two flavours: C^2/Z_2
        if 4*m <= T: a[..., 4*m] -= 1/m
    o = np.zeros_like(a); o[..., 0] = 1
    for k in range(1, T+1): o[..., k] = sum(j*a[..., j]*o[..., k-j] for j in range(1, k+1))/k
    h = (o*((1-x**2)*(1-y**2))[..., None]).mean(axis=(0, 1)); s = [round(c.real) for c in h]; assert max(abs(h-np.array(s, float))) < 1e-2 and not any(s[1::2])
    return s[::2]


K = int(sys.argv[1])
for ty, n, la, k, d in (('B', 3, (3, 2, 2), 2, 1), ('B', 4, (5, 2, 2), 3, 3), ('D', 5, (3, 3, 2, 2), 3, 2), ('B', 5, (7, 2, 2), 4, 5), ('B', 5, (3, 2, 2, 2, 2), 3, 1)):
    h = orthogonal(k, d, K); q = dims(ty, n, normal(ty, n, la, K))
    print('%s %s: one cone (2^%d) of so(%d)%s = normalisation through t^%d: %s  %s' % (name(ty, n), la, 2*k, 4*k, '' if d == 1 else ', SO(%d) gauged%s' % (d, ' with its tail' if d > 2 else ''), 2*K,
          all((a-b) % P == 0 for a, b in zip(h, q)), q), flush=True)
for n in (3, 4, 5, 6):
    la = (3, 3)+(1,)*(2*n-6); h = symplectic(n, K); print('sp(%d) %s: [Sp(%d)] - SU(2) x SU(2) - U(1) = normalisation through t^%d: %s  %s' % (n, la, n, 2*K, h == dims('C', n, normal('C', n, la, K)), h), flush=True)
