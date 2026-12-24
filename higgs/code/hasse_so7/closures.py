"""Closure of every leaf = Higgs branch of the chain with nodes O(r_i), Sp(r_i) and all flavours on node 1.
Refined Hilbert series at a random flavour torus element, compared with the Jacobson-Morozov formula for the orbit."""
import numpy as np, itertools, sys
from higgsing import *
import hs_fast
from hs_fast import node
rng = np.random.default_rng(3)

def HS_ref(dims, ty, x, M, y, full_O=True):
    """as hs_fast.HS with flavours only on node 1 and fugacities y (list of eigenvalues of the flavour element)"""
    h = M // 2; th = 2 * np.pi * (np.arange(h) + .5) / M; z = np.exp(1j * th)
    fl = {}
    lF1 = np.zeros(h)          # log prod_b (1 - x e^{+-ia} y_b): real because y is closed under inversion
    v = np.ones(h, complex)
    for b in y: v = v * (1 - x * z * b) * (1 - x * z.conj() * b)
    assert np.abs(v.imag).max() < 1e-12
    sgn = np.sign(v.real); assert (sgn > 0).all()
    lF1 = np.log(v.real)
    fix = {s: np.prod([1 - s * x * b for b in y]).real for s in (1, -1)}
    # reuse the unrefined code with w=0 and multiply node 1 by hand: small re-implementation
    keep = hs_fast.node
    def node2(tp, m, M_, fo):
        out = keep(tp, m, M_, fo)
        if node2.level == 0 and m:
            out = [(I, f, w * np.exp(-(I @ lF1)) / np.prod([fix[s] for s in f])) for I, f, w in out]
        return out
    # hs_fast walks from the last node to node 1
    order = list(range(len(dims) - 1, -1, -1)); cnt = {'i': 0}
    def nodew(tp, m, M_, fo):
        node2.level = order[cnt['i']]; cnt['i'] += 1
        return node2(tp, m, M_, fo)
    hs_fast.node = nodew
    try: r = hs_fast.HS(dims, ty, (0,) * len(dims), x, M, full_O)
    finally: hs_fast.node = keep
    return r

def weyl(n, typ):
    for p in itertools.permutations(range(n)):
        for s in itertools.product((1, -1), repeat=n):
            if typ == 'D' and np.prod(s) < 0: continue
            yield p, s

def JM(lam, typ, x, yy):
    """sum over W of 1/prod_{a>0}(1-e^-a) 1/prod_{a(h)>=2}(1-x^2 e^a), at e_i -> yy[i]"""
    n = sum(lam) // 2
    h = sorted([a for p in lam for a in range(-(p - 1), p, 2)], reverse=True)[:n]
    pos = []
    for i in range(n):
        for j in range(i + 1, n):
            for s in (1, -1):
                a = [0] * n; a[i] = 1; a[j] = s; pos.append(a)
        if typ == 'C': a = [0] * n; a[i] = 2; pos.append(a)
    pos = np.array(pos); hv = pos @ np.array(h)
    assert (hv >= 0).all()
    big = pos[hv >= 2]
    tot = 0
    for p, s in weyl(n, typ):
        y = np.array([yy[p[i]] ** s[i] for i in range(n)])
        e = np.prod(y[None, :] ** pos, axis=1); eb = np.prod(y[None, :] ** big, axis=1) if len(big) else np.ones(0)
        tot += 1 / (np.prod(1 - 1 / e) * np.prod(1 - x * x * eb))
    assert abs(tot.imag) < 1e-7 * abs(tot)
    return tot.real

if __name__ == '__main__':
    for name, th in THEORIES.items():
        typ = 'C' if th['first'] == 'O' else 'D'; ty = types(th['first'], len(th['d'])); N = th['N']
        L = sorted(leaves(th), key=lambda r: leaf_dim(r, N, ty))
        ph = rng.uniform(.3, 2.8, N // 2); yy = np.exp(1j * ph); y = np.concatenate([yy, yy.conj()])
        for r in L:
            lam = partition(r, N); res = []
            for x, M in ((.25, 44), (.35, 60)):
                q = HS_ref(r, ty, x, M, y)
                if typ == 'D' and all(p % 2 == 0 for p in lam):
                    y2 = yy.copy(); y2[3] = y2[3].conj()
                    below = {(4, 4): (3, 3, 1, 1), (2, 2, 2, 2): (2, 2, 1, 1, 1, 1)}[lam]
                    j = JM(lam, 'D', x, yy) + JM(lam, 'D', x, y2) - JM(below, 'D', x, yy); tag = 'union of two orbit closures'
                else: j = JM(lam, typ, x, yy); tag = ''
                res.append((q, j))
            ok = max(abs(a / b - 1) for a, b in res) < 1e-9
            print(f'{name} {show(lam):12s} O/Sp ranks {str(r):24s} t=.35: quiver {res[1][0]:.12g}  orbit {res[1][1]:.12g}  rel.dev. {max(abs(a / b - 1) for a, b in res):.0e}', 'equal' if ok else 'DIFFERENT', tag, flush=True)
