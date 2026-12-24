"""Higgs branch of the residual quiver at every leaf, with SO nodes and with O nodes, compared with the
Hilbert series of the transverse slice (Slodowy slice to the orbit, intersected with the nilpotent cone)."""
import sys
from higgsing import *
from hs_fast import HS
import numpy as np

def slodowy(lam, eps):
    """prod(1-t^{2 d_i}) / prod over sl2-irreps of the adjoint of (1 - t^{highest weight + 2})"""
    V = {}
    for p in lam:
        for a in range(-(p - 1), p, 2): V[a] = V.get(a, 0) + 1
    def pw(f, k): return {a * k: c for a, c in f.items()}
    sq = {}
    for a, c in V.items():
        for b, e in V.items(): sq[a + b] = sq.get(a + b, 0) + c * e
    two = {2 * a: c for a, c in V.items()}
    adj = {a: (sq.get(a, 0) + (1 if eps == -1 else -1) * two.get(a, 0)) // 2 for a in sq}
    mult = {n: adj.get(n, 0) - adj.get(n + 2, 0) for n in adj if n >= 0}
    N = sum(lam); r = N // 2
    deg = [2 * i for i in range(1, r + 1)] if eps == -1 else [2 * i for i in range(1, r)] + [r]
    def H(t):
        num = np.prod([1 - t ** (2 * d) for d in deg])
        den = np.prod([(1 - t ** (n + 2)) ** m for n, m in mult.items() if m])
        return num / den
    return H, mult

if __name__ == '__main__':
    name = sys.argv[1]; part = int(sys.argv[2]); nparts = int(sys.argv[3])
    th = THEORIES[name]; ty = types(th['first'], len(th['d'])); N = th['N']; eps = -1 if th['first'] == 'O' else 1
    L = sorted(leaves(th), key=lambda r: leaf_dim(r, N, ty))
    for j, r in enumerate(L):
        if j % nparts != part: continue
        W = tuple(a - b for a, b in zip(th['d'], r)); w = flavours(r, N)
        H, mult = slodowy(partition(r, N), eps)
        out = []
        for t, M in ((.2, 40), (.3, 52)):
            for fo in (False, True):
                out.append(HS(W, ty, w, t, M, fo) / H(t) - 1)
        print(f'{name} {show(partition(r, N)):12s} {quiver(W, w, ty):75s} H(0.3)={H(.3):.10g}  rel.dev. SO,O at t=.2: {out[0]:.0e} {out[1]:.0e}  at t=.3: {out[2]:.0e} {out[3]:.0e}',
              'OK' if max(abs(o) for o in out) < 1e-9 else 'FAIL', flush=True)
