"""Hilbert series of the gauge theory of every minimal Higgsing, compared with the closed form of the slice."""
import sys
from higgsing import *
from hilbert import *

def classify(v, w, ty):
    """name of the slice from the shape of the small quiver (rules derived in the note)"""
    S = [i for i in range(len(v)) if ty[i] == 'S' and v[i]]
    O = [i for i in range(len(v)) if ty[i] == 'O' and v[i]]
    if not S:
        assert len(O) == 1 and v[O[0]] == 1
        n = w[O[0]] // 2
        return ('A1' if n == 1 else f'c{n}'), Hc(n)
    k = len(S)
    assert all(v[i] == 2 for i in S) and S == list(range(S[0], S[0] + 2 * k, 2))
    ends = sum(1 for i in O if v[i] == 1)                    # O(1) nodes at the ends
    assert all(v[i] == 2 for i in O if S[0] < i < S[-1]) and all(v[i] == 1 for i in O if not S[0] < i < S[-1])
    if k == 1 and w[S[0]] + ends > 4:
        assert ends == 0
        m = w[S[0]]; return (f'd{m//2}' if m % 2 == 0 else f'b{m//2}'), Hmin_so(m)
    assert sum(w[i] for i in S) + ends == 4
    return [(f'2A{2*k-1}', H2A(2 * k - 1)), (f'A{2*k-1}', HA(2 * k - 1)), (f'D{k+2}', HD(k + 2))][ends]

if __name__ == '__main__':
    ts = (.3, .5, .7)
    for name, th in THEORIES.items():
        ty = types(th['first'], len(th['d'])); N = th['N']
        L = sorted(leaves(th), key=lambda r: -leaf_dim(r, N, ty))
        for r in L:
            st, w, W = minimal_steps(r, th)
            for v in st:
                r2 = tuple(a + b for a, b in zip(r, v))
                nm, H = classify(v, w, ty)
                i0, i1 = min(i for i in range(len(v)) if v[i]), max(i for i in range(len(v)) if v[i])
                a = (v[i0:i1 + 1], ty[i0:i1 + 1], tuple(w[i] if v[i] else 0 for i in range(i0, i1 + 1)))
                res = []
                for t in ts:
                    M = {.3: 80, .5: 120, .7: 240}[t]
                    h = HS(*a, t, M, True); res.append(abs(h / H(t) - 1))
                print(f'{name} {show(partition(r, N)):12s} -> {show(partition(r2, N)):12s} {smallquiver(v, w, ty):50s} {nm:4s} rel.dev. at t={ts}: ' + ' '.join(f'{x:.0e}' for x in res), 'OK' if max(res) < 1e-9 else 'FAIL', flush=True)
    print('chains with k Sp(1) nodes and e gauged ends')
    for k in (1, 2, 3, 4):
        for e in (0, 1, 2):
            # O(1)/[O(2)] - Sp(1) - O(2) - ... - Sp(1)
            v = []; ty = []; w = []
            if e >= 1: v.append(1); ty.append('O'); w.append(0)
            for j in range(k):
                v.append(2); ty.append('S'); f = 0
                if j == 0: f += 1 if e >= 1 else 2
                if j == k - 1: f += 1 if e == 2 else 2
                w.append(f)
                if j < k - 1: v.append(2); ty.append('O'); w.append(0)
            if e == 2: v.append(1); ty.append('O'); w.append(0)
            nm, H = [(f'2A{2*k-1}', H2A(2 * k - 1)), (f'A{2*k-1}', HA(2 * k - 1)), (f'D{k+2}', HD(k + 2))][e]
            res = [abs(HS(tuple(v), ty, tuple(w), t, {.3: 80, .5: 120, .7: 240}[t], True) / H(t) - 1) for t in ts]
            print(f'k={k} e={e} {smallquiver(v, w, ty):60s} {nm:4s} ' + ' '.join(f'{x:.0e}' for x in res), 'OK' if max(res) < 1e-9 else 'FAIL')
