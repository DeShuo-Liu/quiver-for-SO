"""Monopole formula of linear quivers of SO(n) and USp(2r) nodes, exact through t^T.

A quiver is a list of nodes (type, rank, box) from left to right:
  type 'D' = SO(2r), 'B' = SO(2r+1), 'C' = USp(2r);  box = number of half-hypermultiplets.
The sum over fluxes is a transfer matrix. A flux is kept only if it can still contribute at t^T.
"""
import numpy as np


def fluxes(ty, r, B):
    out = []

    def rec(pre, hi, k):
        if k == 0:
            out.append(tuple(pre))
            return
        for v in range(hi, -1, -1):
            rec(pre+[v], v, k-1)
    rec([], B, r)
    if ty == 'D':
        out += [m[:-1]+(-m[-1],) for m in out if r > 0 and m[-1] > 0]
    return out


def vec(ty, m):
    """vector multiplet part of 2 Delta"""
    s = 0
    for i in range(len(m)):
        for j in range(i+1, len(m)):
            s -= 2*(abs(m[i]+m[j])+abs(m[i]-m[j]))
    if ty == 'B': s -= 2*sum(map(abs, m))
    if ty == 'C': s -= 4*sum(map(abs, m))
    return s


def edge(t1, m, t2, q):
    """half-hypermultiplet between two neighbouring nodes, part of 2 Delta"""
    s = sum(abs(x+y)+abs(x-y) for x in m for y in q)
    if t1 == 'B': s += sum(map(abs, q))
    if t2 == 'B': s += sum(map(abs, m))
    return s


def dress(ty, m, T, reflect=False):
    """dressing factor as a series; with reflect=True times chi of the note, None if chi = 0"""
    if reflect and (len(m) == 0 or m[-1] != 0): return None
    p = np.zeros(T+1, dtype=object)
    p[0] = 1

    def div(k, s=1):                                    # times 1/(1 - s t^k)
        for i in range(k, T+1): p[i] += s*p[i-k]
    a = [abs(x) for x in m]
    for v in set(a):
        k = a.count(v)
        if v:
            for i in range(1, k+1): div(2*i)
        elif ty == 'D':
            for i in range(1, k): div(4*i)
            div(2*k, -1 if reflect else 1)              # the Pfaffian
        else:
            for i in range(1, k+1): div(4*i)
    return p


def mul(a, b):
    T = len(a)-1
    c = np.zeros(T+1, dtype=object)
    for i in range(T+1):
        if a[i]: c[i:] += a[i]*b[:T+1-i]
    return c


def series(Q, T, reflect=(), cut=None, eps=0, charge=None, mod=None):
    """Hilbert series through t^T as a list of T+1 coefficients.

    reflect     positions of SO(even) nodes with the factor chi (one common reflection)
    cut, eps    factor (1 + eps t^(2z)) on the node `cut` with z zero fluxes
    charge, mod weight charge^(flux of the first node), an SO(2); all numbers modulo the prime `mod`
    """
    B = T//2
    n = len(Q)
    S = [fluxes(ty, r, B) for ty, r, f in Q]
    W = [np.array([vec(ty, m)+f*sum(map(abs, m)) for m in S[i]]) for i, (ty, r, f) in enumerate(Q)]
    E = [np.array([[edge(Q[i][0], m, Q[i+1][0], q) for q in S[i+1]] for m in S[i]]) for i in range(n-1)]
    g = [W[0].copy()]                                   # least exponent from the left, up to node i
    for i in range(1, n): g.append((g[i-1][:, None]+E[i-1]).min(0)+W[i])
    h = [None]*n                                        # least exponent still to come from the right
    h[n-1] = np.zeros(len(S[n-1]), int)
    for i in range(n-2, -1, -1): h[i] = (E[i]+(W[i+1]+h[i+1])[None, :]).min(1)
    assert min((g[i]+h[i]).min() for i in range(n)) == 0, 'the quiver is not good'

    def node(i, m):
        p = dress(Q[i][0], m, T, i in reflect)
        if p is None: return None
        if i == cut:
            z = 2*m.count(0)
            s = p.copy()
            s[z:] += eps*p[:max(T+1-z, 0)]
            p = s
        if i == 0 and charge is not None:
            p = p*pow(charge, m[0], mod) % mod
        return p
    P = [{} for _ in range(n)]
    for i in range(n):
        for a in range(len(S[i])):
            if g[i][a]+h[i][a] <= T:
                p = node(i, S[i][a])
                if p is not None: P[i][a] = p
    cur = dict(P[0])                                    # exponents relative to g
    for i in range(1, n):
        new = {}
        for b, pb in P[i].items():
            acc = np.zeros(T+1, dtype=object)
            for a, pa in cur.items():
                s = g[i-1][a]+E[i-1][a, b]+W[i][b]-g[i][b]
                if s <= T: acc[s:] += pa[:T+1-s]
            new[b] = mul(acc, pb)
            if mod: new[b] = new[b] % mod
        cur = new
    tot = np.zeros(T+1, dtype=object)
    for a, pa in cur.items():
        s = g[n-1][a]
        if s <= T: tot[s:] += pa[:T+1-s]
    return [int(x) % mod if mod else int(x) for x in tot]


def even(h):
    """coefficients of t^0, t^2, t^4, ...; the odd ones must vanish"""
    assert not any(h[1::2])
    return h[::2]


def average(a, b):
    assert all((x+y) % 2 == 0 for x, y in zip(a, b))
    return [(x+y)//2 for x, y in zip(a, b)]
