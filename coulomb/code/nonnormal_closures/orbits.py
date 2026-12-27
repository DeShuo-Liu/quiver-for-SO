"""Hilbert series of nilpotent orbit closures of so_N, without any Coulomb branch. Series in q = t^2.

normal(N, la, K)   the normalisation: functions on G x_P n_2, by Borel-Weil-Bott.
closure(N, la, K)  the closure itself, from the quotient of Kraft and Procesi: remove the first column of the
                   partition and integrate over the last symplectic group. The inner closure must be normal,
                   which holds for all cases used here.
"""
from collections import defaultdict
from itertools import permutations, product
from math import comb
import numpy as np


def roots(ty, n):
    R = []
    for i in range(n):
        for j in range(i+1, n):
            for s in (1, -1):
                v = [0]*n; v[i] = 1; v[j] = s; R.append(tuple(v))
        if ty in 'BC':
            v = [0]*n; v[i] = 1 if ty == 'B' else 2; R.append(tuple(v))
    return R


def rho2(ty, n):                                        # 2 rho
    return tuple({'B': 2*(n-i)-1, 'C': 2*(n-i), 'D': 2*(n-i-1)}[ty] for i in range(n))


def weyl_dim(ty, n, v):                                 # v = 2(lambda + rho)
    num = den = 1
    r2 = rho2(ty, n)
    for a in roots(ty, n):
        num *= sum(x*y for x, y in zip(a, v))
        den *= sum(x*y for x, y in zip(a, r2))
    assert num % den == 0
    return num//den


def bott(ty, n, mu2):                                   # mu2 = 2(mu + rho): sign and dominant weight, or 0
    v = [abs(x) for x in mu2]
    if len(set(v)) < n or (ty in 'BC' and 0 in v): return 0, None
    neg = sum(1 for x in mu2 if x < 0) % 2
    s = -1 if (ty in 'BC' and neg) else 1
    if sum(1 for i in range(n) for j in range(i+1, n) if v[i] < v[j]) % 2: s = -s
    v.sort(reverse=True)
    if ty == 'D' and neg: v[-1] = -v[-1]
    return s, tuple(v)


def irreps(ty, n, la, K):
    """functions on G x_P n_2 through q^K: for each degree {2(lambda+rho): multiplicity}"""
    h = sorted((k for p in la for k in range(p-1, -p, -2)), reverse=True)[:n]
    n2 = [tuple(s*x for x in a) for a in roots(ty, n) for s in (1, -1) if s*sum(x*y for x, y in zip(a, h)) >= 2]
    P = [defaultdict(int) for _ in range(K+1)]
    P[0][(0,)*n] = 1
    for a in n2:
        for k in range(1, K+1):
            for w, c in P[k-1].items(): P[k][tuple(x+y for x, y in zip(w, a))] += c
    r2 = rho2(ty, n)
    out = []
    for k in range(K+1):
        d = defaultdict(int)
        for w, c in P[k].items():
            s, v = bott(ty, n, tuple(2*x+y for x, y in zip(w, r2)))
            if s: d[v] += s*c
        d = {v: c for v, c in d.items() if c}
        assert all(c > 0 for c in d.values())
        out.append(d)
    return out


def normal(N, la, K):
    ty, n = 'B' if N % 2 else 'D', N//2
    return [sum(c*weyl_dim(ty, n, v) for v, c in d.items()) for d in irreps(ty, n, la, K)]


def weyl_C(r):
    for p in permutations(range(r)):
        inv = sum(1 for i in range(r) for j in range(i+1, r) if p[i] > p[j])
        for s in product((1, -1), repeat=r): yield (-1)**(inv+s.count(-1)), p, s


def closure(N, la, K, eigenvalues=None, mod=None):
    """with `eigenvalues` (N numbers modulo the prime `mod`): the character at this element of SO(N)"""
    lp = [x-1 for x in la if x > 1]
    r, T = sum(lp)//2, 2*K
    red = (lambda x: x % mod) if mod else (lambda x: x)
    if eigenvalues is None:
        sym = [comb(N-1+a, a) for a in range(T+1)]
    else:                                               # complete symmetric functions
        sym = [1]+[0]*T
        for y in eigenvalues:
            for a in range(1, T+1): sym[a] = (sym[a]+y*sym[a-1]) % mod
    F = np.zeros((2*T+1, T+1), dtype=object)            # half-hypers, one variable x of Sp(r): x^(a-b) t^(a+b)
    for a in range(T+1):
        for b in range(T+1-a): F[a-b+T, a+b] = red(F[a-b+T, a+b]+sym[a]*sym[b])
    f = F
    for _ in range(r-1):
        g = np.zeros(f.shape[:-1]+(2*T+1, T+1), dtype=object)
        for i in range(T+1):
            for j in range(T+1-i):
                if F[..., j].any() and f[..., i].any(): g[..., i+j] += np.multiply.outer(f[..., i], F[..., j])
        f = red(g)

    def relation(f, w):                                 # moment map: times (1 - t^2 x^w)
        g = f.copy()
        src = [slice(None)]*r; dst = [slice(None)]*r
        for i, c in enumerate(w):
            if c > 0: dst[i] = slice(c, None); src[i] = slice(None, -c)
            if c < 0: dst[i] = slice(None, c); src[i] = slice(-c, None)
        g[tuple(dst)+(slice(2, None),)] -= f[tuple(src)+(slice(None, T-1),)]
        return red(g)
    for a in roots('C', r):
        for s in (1, -1): f = relation(f, tuple(s*x for x in a))
    for _ in range(r): f = relation(f, (0,)*r)
    r2, W, H, cache = rho2('C', r), list(weyl_C(r)), [0]*(T+1), {}
    for k, d in enumerate(irreps('C', r, lp, K)):       # integrate against the characters of the inner closure
        for v, c in d.items():
            if v not in cache:
                acc = np.zeros(T+1, dtype=object)
                for e, p, s in W:
                    u = [T-(s[i]*v[p[i]]-r2[i])//2 for i in range(r)]
                    if all(0 <= x <= 2*T for x in u): acc = acc+e*f[tuple(u)]
                cache[v] = red(acc)
            for i in range(T+1-2*k): H[i+2*k] = red(H[i+2*k]+c*int(cache[v][i]))
    assert not any(H[1::2])
    return H[::2]
