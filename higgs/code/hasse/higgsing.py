"""Partial Higgsing of the chains whose Coulomb branches are the nilpotent cones of so(9) and so(8).

A chain is [N] - G_1 - G_2 - ... - G_n, node 1 next to the N flavour half-hypers, alternately SO and Sp.
Dimensions of the fundamental representations: d = (d_1,...,d_n).

Vacuum with ranks r = (r_1,...,r_n): node i is broken G(d_i) -> G(d_i - r_i).
Counting of fields (derived in the note):
  half-hypers in the fundamental of the unbroken G(d_i-r_i):  w_i = r_{i-1} - 2 r_i + r_{i+1},  r_0 = N, r_{n+1} = 0
  neutral hypers = quaternionic dimension of the leaf      :  sum r_{i-1} r_i / 2 - sum dim G(r_i)
A vacuum exists iff all w_i >= 0 and r_i is even on the Sp nodes.
"""
from itertools import product

THEORIES = {
    'so9': dict(N=8, first='O', d=(8, 6, 6, 4, 4, 2, 2)),   # SO(2)-Sp(1)-SO(4)-Sp(2)-SO(6)-Sp(3)-SO(8)[8]
    'so8': dict(N=8, first='S', d=(6, 6, 4, 4, 2, 2)),      # SO(2)-Sp(1)-SO(4)-Sp(2)-SO(6)-Sp(3)[8]
}

def types(first, n):
    a, b = ('O', 'S') if first == 'O' else ('S', 'O')
    return [a if i % 2 == 0 else b for i in range(n)]

def dimG(t, m):
    return m * (m - 1) // 2 if t == 'O' else m * (m + 1) // 2

def flavours(r, N):
    R = (N,) + tuple(r) + (0,)
    return tuple(R[i - 1] - 2 * R[i] + R[i + 1] for i in range(1, len(r) + 1))

def leaf_dim(r, N, ty):
    R = (N,) + tuple(r)
    two = sum(R[i] * R[i + 1] for i in range(len(r)))
    assert two % 2 == 0
    return two // 2 - sum(dimG(t, m) for t, m in zip(ty, r))

def allowed(r, w0, ty):
    """can the theory with flavours w0 (half-hypers) be Higgsed with broken ranks r ?"""
    n = len(r)
    for i in range(n):
        if ty[i] == 'S' and r[i] % 2:
            return False
        left = r[i - 1] if i else 0
        right = r[i + 1] if i + 1 < n else 0
        if w0[i] + left + right - 2 * r[i] < 0:
            return False
    return True

def leaves(th):
    N, d = th['N'], th['d']
    ty = types(th['first'], len(d))
    w0 = (N,) + (0,) * (len(d) - 1)
    return [r for r in product(*[range(x + 1) for x in d]) if allowed(r, w0, ty)]

def partition(r, N):
    """Jordan type of the meson M: r_i = rank M^i, so the columns are r_{i-1}-r_i"""
    R = (N,) + tuple(r) + (0,)
    cols = [R[i] - R[i + 1] for i in range(len(R) - 1)]
    cols = [c for c in cols if c]
    return tuple(sum(1 for c in cols if c > k) for k in range(cols[0]))

def minimal_steps(r, th):
    """all minimal further Higgsings of the residual theory at the leaf r, found from that theory alone"""
    N, d = th['N'], th['d']
    ty = types(th['first'], len(d))
    W = tuple(a - b for a, b in zip(d, r))
    w = flavours(r, N)
    cand = [v for v in product(*[range(x + 1) for x in W]) if any(v) and allowed(v, w, ty)]
    return [v for v in cand if not any(u != v and all(a <= b for a, b in zip(u, v)) for u in cand)], w, W

def show(lam):
    out = []
    for p in sorted(set(lam), reverse=True):
        m = lam.count(p)
        out.append(str(p) + (f'^{m}' if m > 1 else ''))
    return '(' + ','.join(out) + ')'

def group(W, ty):
    """unbroken group from left (far end) to right (flavour end)"""
    s = []
    for t, m in list(zip(ty, W))[::-1]:
        if t == 'O' and m >= 2: s.append(f'SO({m})')
        if t == 'S' and m >= 2: s.append(f'Sp({m//2})')
    return ' x '.join(s) if s else '1'

def quiver(W, w, ty):
    s = []
    for t, m, f in list(zip(ty, W, w))[::-1]:
        if m == 0: s.append('.' + (f'[{f}]' if f else '')); continue
        s.append((f'SO({m})' if t == 'O' else f'Sp({m//2})') + (f'[{f}]' if f else ''))
    return ' - '.join(s)

def smallquiver(v, w, ty):
    """the theory that is Higgsed completely in one step: O(v_i) and Sp(v_i/2) with flavours w_i"""
    idx = [i for i, x in enumerate(v) if x]
    s = []
    for i in range(max(idx), min(idx) - 1, -1):
        s.append((f'O({v[i]})' if ty[i] == 'O' else f'Sp({v[i]//2})') + (f'[{w[i]}]' if w[i] else ''))
    return ' - '.join(s)

if __name__ == '__main__':
    for name, th in THEORIES.items():
        ty = types(th['first'], len(th['d']))
        L = leaves(th)
        L.sort(key=lambda r: (-leaf_dim(r, th['N'], ty), partition(r, th['N'])))
        print(f'==== {name}: d={th["d"]} types={ty}  number of rank vectors: {len(L)}')
        for r in L:
            W = tuple(a - b for a, b in zip(th['d'], r))
            w = flavours(r, th['N'])
            print(f'{show(partition(r, th["N"])):14s} dimH={leaf_dim(r, th["N"], ty):3d} r={r} W={W} w={w}')
            print(f'      unbroken: {group(W, ty)}')
            print(f'      residual: {quiver(W, w, ty)}')
        print('---- minimal Higgsings (lower leaf -> upper leaf)')
        E = []
        for r in L:
            st, w, W = minimal_steps(r, th)
            for v in st:
                r2 = tuple(a + b for a, b in zip(r, v))
                assert r2 in L
                E.append((r, r2, v, w))
        for r, r2, v, w in E:
            dd = leaf_dim(r2, th['N'], ty) - leaf_dim(r, th['N'], ty)
            wv = tuple(a if any(v[j] for j in (i - 1, i, i + 1) if 0 <= j < len(v) and j == i) else 0 for i, a in enumerate(w))
            print(f'{show(partition(r, th["N"])):12s} -> {show(partition(r2, th["N"])):12s} dim {dd}  v={v} w={w}   {smallquiver(v, w, ty)}')
        # the poset by componentwise order of r must have the same covers
        cov = set()
        for a in L:
            up = [b for b in L if b != a and all(x <= y for x, y in zip(a, b))]
            for b in up:
                if not any(c != b and all(x <= y for x, y in zip(c, b)) for c in up):
                    cov.add((a, b))
        assert cov == {(a, b) for a, b, _, _ in E}, 'covers differ'
        print('edges:', len(E), ' = covers of the componentwise order')
