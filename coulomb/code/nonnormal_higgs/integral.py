"""The same series without representation theory: hypermultiplets minus F-terms, integrated over the gauge groups at the point 1 of the flavour group.
The components det = +1 and det = -1 of the O(n) node next to the bad node are kept apart, every other O node is averaged over its two components.
The integrals over the maximal tori are exact sums over roots of unity.  Nothing of higgs.sector is used.
usage: integral.py K    through t^(2K)"""
import sys
from itertools import combinations, product
import numpy as np
from higgs import SEVEN, is_o, name, ranks
from orbits import closure, dims, normal, odd, steps


def points(kind, d, T):
    """eigenvalues and weights of group elements: 'S' = Sp(d/2), '+' and '-' = the two components of O(d)"""
    r = d//2 if kind != '-' or d % 2 else d//2-1; M = 2*(T//2+2*r+2); E = []; W = []       # M exceeds twice the largest power of a fugacity
    if kind == 'S' or (kind == '-' and d % 2 == 0): grid = range(1, M//2); root = 2          # O(2r) with det = -1 has the measure of Sp(r-1)
    elif d % 2: grid = range(1, M//2+1); root = 1
    else: grid = range(0, M//2+1); root = 0
    for a in combinations(grid, r):
        x = 2*np.pi*np.array(a)/M; w = 1.0/M**r
        for i in range(r):
            if root: w *= abs(1-np.exp(1j*root*x[i]))**2
            for j in range(i): w *= abs((1-np.exp(1j*(x[i]-x[j])))*(1-np.exp(1j*(x[i]+x[j]))))**2
            if a[i] in (0, M//2): w /= 2
        if root == 0 and r: w *= 2
        z = np.exp(1j*x); e = np.concatenate([z, 1/z])
        if d % 2: e = np.append(e, 1)*(-1 if kind == '-' else 1)
        elif kind == '-': e = np.append(e, [1, -1])
        E.append(e); W.append(w)
    return np.array(E).reshape(len(W), d), np.array(W)


def exp_series(a):
    T = a.shape[-1]-1; o = np.zeros_like(a); o[..., 0] = 1
    for k in range(1, T+1): o[..., k] = sum(j*a[..., j]*o[..., k-j] for j in range(1, k+1))/k
    return o


def times(a, b):
    T = a.shape[-1]-1; o = np.zeros(np.broadcast(a, b).shape, complex)
    for i in range(T+1): o[..., i:] += a[..., [i]]*b[..., :T+1-i]
    return o


def chain(kinds, d, T):
    A = None; prev = np.full((1, T+1), float(d[0]), complex)                               # power sums of the previous group element
    for k, n in zip(kinds[1:], d[1:]):
        E, W = points(k, n, T); p = np.stack([(E**m).sum(1) for m in range(2*T+1)], 1); s = 1 if k == 'S' else -1
        e = np.zeros((len(prev), len(W), T+1), complex); f = np.zeros((len(W), T+1), complex)
        for m in range(1, T+1):
            e[..., m] = prev[:, None, m]*p[None, :, m]/m                                   # half-hypermultiplets between neighbours
            if 2*m <= T: f[:, 2*m] = -(p[:, m]**2+s*p[:, 2*m])/2/m                         # F-terms: symmetric or antisymmetric square
        B = times(exp_series(e), exp_series(f)[None])*W[None, :, None]
        A = B.sum(0) if A is None else times(A[:, None, :], B).sum(0)
        prev = p[:, :T+1]
    return A.sum(0).real


K = int(sys.argv[1]); T = 2*K
for ty, n, la in SEVEN:
    (x, y, mu, J), = steps(ty, la); d = ranks(la); node = x if ty != 'C' else y; free = [i for i in range(1, len(d)) if is_o(ty, i) and i != node]; res = {}
    for c in '+-':
        h = 0
        for s in product('+-', repeat=len(free)):
            k = ['O' if is_o(ty, i) else 'S' for i in range(len(d))]; k[node] = c
            for i, v in zip(free, s): k[i] = v
            h = h+chain(k, d, T)/2**len(free)
        res[c] = [round(v) for v in h[::2]]; assert abs(h[1::2]).max() < 1e-2 and max(abs(h[::2]-np.array(res[c], float))) < 1e-2
    q, m = dims(ty, n, normal(ty, n, la, K)), dims(ty, n, normal(ty, n, mu, K)); l = [u+v for u, v in zip(m, dims(ty, n, odd(ty, n, mu, J, K)))]
    print('%s %s through t^%d: det = +1 is 2Q-L: %s, det = -1 is 2Q_mu-L: %s, average = closure: %s  %s' % (name(ty, n), la, T, res['+'] == [2*a-b for a, b in zip(q, l)],
          res['-'] == [2*a-b for a, b in zip(m, l)], [(a+b)//2 for a, b in zip(res['+'], res['-'])] == dims(ty, n, closure(ty, n, la, K)), res['+']), flush=True)
