"""Monopole formula for a chain of nodes joined by ordinary edges, integer fluxes, exact integers.

Node = (kind, r, f):  'd' SO(2r),  'o' O(2r),  'c' Sp(r),  'b' SO(2r+1);  f = number of half-hypermultiplets in its box.
'p' = SO(2r) with the parity inserted: only fluxes with m_r = 0 contribute, and a zero block of size k gives
prod_{i<k} 1/(1-x^{2i}) * 1/(1+x^k), x = t^2.  It is used for a parity shared by several nodes (see rule.py).
2 Delta = sum over the nodes of [vector multiplet + f sum|m|] + sum over the edges of (1/2) sum_{w,w'} |w + w'|.
The lists hold the coefficients of t^0, t^2, t^4, ..."""
import itertools
from functools import lru_cache
import numpy as np

@lru_cache(None)
def pts(kind, r, B):
    """fluxes in the Weyl chamber with entries up to B"""
    P = [p for p in itertools.product(range(B, -1, -1), repeat=r) if all(p[i] >= p[i + 1] for i in range(r - 1))]
    if kind == 'd': P = [q for p in P for q in ([p] if p[-1] == 0 else [p, p[:-1] + (-p[-1],)])]
    if kind == 'p': P = [p for p in P if p[-1] == 0]
    return np.array(P, dtype=np.int64)

def series_inv(den, num, K):
    """prod_d 1/(1-x^d) * prod_(d,s) (1 + s x^d) up to x^K"""
    c = [0] * (K + 1); c[0] = 1
    for d in den:
        for i in range(d, K + 1): c[i] += c[i - d]
    for d, s in num:
        for i in range(K, d - 1, -1): c[i] += s * c[i - d]
    return c

@lru_cache(None)
def data(kind, r, f, B, K):
    """fluxes, vector multiplet + box, dressing factor of one node"""
    P = pts(kind, r, B); n = len(P); V = np.zeros(n, dtype=np.int64); A = abs(P).sum(1)
    for i in range(r):
        for j in range(i + 1, r): V -= 2 * (abs(P[:, i] + P[:, j]) + abs(P[:, i] - P[:, j]))
    if kind == 'c': V -= 4 * A
    if kind == 'b': V -= 2 * A
    V = V + f * A
    C = []
    for p in P:
        a = [abs(x) for x in p]; den = []; num = []
        for v in set(a):
            k = a.count(v)
            if v: den += list(range(1, k + 1))
            elif kind == 'd': den += [2 * i for i in range(1, k)] + [k]
            elif kind == 'p': den += [2 * i for i in range(1, k)] + [2 * k]; num.append((k, -1))       # (1-x^k)/(1-x^2k) = 1/(1+x^k)
            else: den += [2 * i for i in range(1, k + 1)]
        C.append(series_inv(den, num, K))
    return P, V, np.array(C, dtype=object)

def edge(P, Q, kp, kq):
    """ordinary edge: (1/2) sum over the weights of both nodes, the zero weight of a b node included"""
    E = np.zeros((len(P), len(Q)), dtype=np.int64)
    for i in range(P.shape[1]):
        for j in range(Q.shape[1]): E += abs(P[:, i][:, None] + Q[:, j][None, :]) + abs(P[:, i][:, None] - Q[:, j][None, :])
    if kp == 'b': E += abs(Q).sum(1)[None, :]
    if kq == 'b': E += abs(P).sum(1)[:, None]
    return E

def chain_hs(nodes, K, B):
    """coefficients of t^0, t^2, ..., t^(2K) with |m| <= B, or None if odd or negative powers of t occur"""
    Pprev, V, C = data(*nodes[0], B, K); base, coef, kprev = V.copy(), C.copy(), nodes[0][0]
    for nd in nodes[1:]:
        P, V, C = data(*nd, B, K); T = base[:, None] + edge(Pprev, P, kprev, nd[0])      # previous node x new node
        nb = T.min(0); new = np.zeros((len(P), K + 1), dtype=object)
        for j in range(len(P)):
            for i in np.nonzero(T[:, j] - nb[j] <= 2 * K)[0]:
                d = int(T[i, j] - nb[j])
                if d % 2: return None
                d //= 2; new[j, d:] += coef[i, :K + 1 - d]
        out = np.zeros_like(new)
        for x in range(K + 1): out[:, x:] += C[:, [x]] * new[:, :K + 1 - x]
        base, coef, Pprev, kprev = nb + V, out, P, nd[0]
    if base.min() < 0: return None
    tot = [0] * (K + 1)
    for j in range(len(base)):
        e = int(base[j])
        if e > 2 * K: continue
        if e % 2: return None
        e //= 2
        for x in range(K + 1 - e): tot[x + e] += coef[j, x]
    return [int(x) for x in tot]

def group_hs(nodes, strings, K, B=None):
    """average over the parities: every tuple in `strings` lists the positions of d nodes that are flipped together"""
    B = B or K; els = {frozenset()}
    for st in strings: els |= {s ^ frozenset(st) for s in els}
    tot = [0] * (K + 1)
    for s in els:
        h = chain_hs([('p',) + x[1:] if i in s else x for i, x in enumerate(nodes)], K, B)
        if h is None: return None
        tot = [a + b for a, b in zip(tot, h)]
    return None if any(x % len(els) for x in tot) else [x // len(els) for x in tot]
