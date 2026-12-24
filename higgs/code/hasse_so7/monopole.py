"""Coulomb branch Hilbert series (monopole formula, exact integer coefficients) of the so(7) nilcone quiver and of the
theories left over on the leaves, compared with the closures of the nilpotent orbits of so(7)."""
import itertools, sys
import numpy as np
from collections import defaultdict
from higgsing import *

K = int(sys.argv[1]) if len(sys.argv) > 1 else 12        # all orders t^0 ... t^K, fluxes up to K/2

def mulinv(a, d):                                           # a / (1 - t^d)
    a = a.copy()
    for i in range(d, len(a)): a[i] += a[i - d]
    return a

def chamber(tp, m, R):
    """fluxes modulo Weyl group for SO(m) or Sp(m/2)"""
    r = m // 2
    for f in itertools.combinations_with_replacement(range(R, -1, -1), r):
        yield f
        if tp == 'O' and m % 2 == 0 and r and f[-1] > 0: yield f[:-1] + (-f[-1],)

def vec(tp, m, f):
    v = -2 * sum(abs(a - b) + abs(a + b) for a, b in itertools.combinations(f, 2))
    if tp == 'S': v -= 4 * sum(map(abs, f))
    elif m % 2: v -= 2 * sum(map(abs, f))
    return v

def P(tp, m, f):
    a = np.zeros(K + 1, dtype=object); a[0] = 1
    c = defaultdict(int)
    for x in f: c[abs(x)] += 1
    for x, k in c.items():
        if x: ds = [2 * j for j in range(1, k + 1)]
        elif tp == 'O' and m % 2 == 0: ds = [4 * j for j in range(1, k)] + [2 * k]
        else: ds = [4 * j for j in range(1, k + 1)]
        for d in ds: a = mulinv(a, d)
    return a

def edge(m1, f1, m2, f2):
    e = sum(abs(a - b) + abs(a + b) for a in f1 for b in f2)
    if m1 % 2: e += sum(map(abs, f2))
    if m2 % 2: e += sum(map(abs, f1))
    return e

def coulomb(W, w, ty, Oplus=()):
    """W, w from the flavour end; nodes with trivial group are left out. Series up to t^K.
    Nodes in Oplus are O(2r) instead of SO(2r): fluxes m_r >= 0 and Casimirs without the Pfaffian."""
    R = K // 2
    live = [i for i in range(len(W)) if W[i] > (1 if ty[i] == 'O' else 0)]
    if not live: return [1] + [0] * K
    S = 400                                                 # shift, because partial sums have negative powers
    state = None
    for i in live[::-1]:
        new = {}
        for f in chamber(ty[i], W[i], R):
            if i in Oplus and f and f[-1] < 0: continue
            own = vec(ty[i], W[i], f) + w[i] * sum(map(abs, f))
            pf = P('S' if i in Oplus else ty[i], W[i], f)
            acc = defaultdict(int)
            if state is None: acc[0] = 1
            else:
                for g, poly in state.items():
                    e = edge(W[i], f, W[i + 1], g)
                    for d, c in poly.items(): acc[d + e] += c
            res = defaultdict(int)
            for d, c in acc.items():
                for j, q in enumerate(pf):
                    if q: res[d + own + j] += c * int(q)
            new[f] = res
        # drop what cannot come back below t^K: the rest of the quiver lowers the power by a bounded amount
        state = new
    tot = defaultdict(int)
    for f, poly in state.items():
        for d, c in poly.items(): tot[d] += c
    assert min(tot) == 0
    return [tot[k] for k in range(K + 1)]

# ---- nilpotent orbits of so(2n+1): functions on the normalisation, by the Jacobson-Morozov resolution
def orbit(lam):
    N = sum(lam); n = N // 2
    h = sorted([a for p in lam for a in range(-(p - 1), p, 2)], reverse=True)[:n]
    pos = []
    for i in range(n):
        a = [0] * n; a[i] = 1; pos.append(tuple(a))
        for j in range(i + 1, n):
            for s in (1, -1): a = [0] * n; a[i] = 1; a[j] = s; pos.append(tuple(a))
    rho2 = [2 * (n - i) - 1 for i in range(n)]              # 2 rho
    big = [a for a in pos if sum(x * y for x, y in zip(a, h)) >= 2]
    def dim(mu):
        num = den = 1
        for a in pos:
            num *= sum((2 * m + r) * x for m, r, x in zip(mu, rho2, a)); den *= sum(r * x for r, x in zip(rho2, a))
        assert num % den == 0
        return num // den
    layers = [defaultdict(int) for _ in range(K // 2 + 1)]; layers[0][(0,) * n] = 1
    for a in big:
        for k in range(1, K // 2 + 1):
            for mu, c in list(layers[k - 1].items()): layers[k][tuple(x + y for x, y in zip(mu, a))] += c
    out = [0] * (K + 1)
    for k, l in enumerate(layers): out[2 * k] = sum(c * dim(mu) for mu, c in l.items())
    return out, len(big) + sum(1 for a in pos if sum(x * y for x, y in zip(a, h)) == 1) / 2

if __name__ == '__main__':
    th = THEORIES['so7']; ty = types(th['first'], len(th['d'])); N = th['N']
    orbits = [(7,), (5, 1, 1), (3, 3, 1), (3, 2, 2), (3, 1, 1, 1, 1), (2, 2, 1, 1, 1), (1,) * 7]
    H = {l: orbit(l)[0] for l in orbits}
    for l in orbits: print('orbit', show(l), 'dim_H', orbit(l)[1], H[l][0:13:2])
    # closed form of the nilpotent cone of so(7): (1-t^4)(1-t^8)(1-t^12)/(1-t^2)^21
    a = np.zeros(K + 1, dtype=object); a[0] = 1
    for _ in range(21): a = mulinv(a, 2)
    for d in (4, 8, 12): a = np.array([a[i] - (a[i - d] if i >= d else 0) for i in range(K + 1)], dtype=object)
    assert list(a) == H[(7,)]
    for r in sorted(leaves(th), key=lambda r: leaf_dim(r, N, ty)):
        W = tuple(x - y for x, y in zip(th['d'], r)); w = flavours(r, N)
        c = coulomb(W, w, ty)
        eq = [show(l) for l in orbits if H[l] == c]
        rank = sum(W[i] // 2 for i in range(len(W)))
        print(f'leaf {show(partition(r, N)):9s} {quiver(W, w, ty):48s} rank {rank}  H = {c[0:13:2]}  equal to the orbit(s) through t^{K}: {eq}', flush=True)
        if not eq:
            c = coulomb(W, w, ty, (0,)); eq = [show(l) for l in orbits if H[l] == c]
            print(f'     the same with O({W[0]}) instead of SO({W[0]}) next to the flavour end: H = {c[0:13:2]}  equal to {eq}', flush=True)
