"""Monopole formula for (possibly non-simply-laced) orthosymplectic quivers, any node ranks.

Nodes:  'dK' = SO(2K), 'bK' = SO(2K+1), 'cK' = Sp(K), 'uK' = U(K).
Edges:  (a, b)            ordinary half-hyper in (vector/fund of a) x (vector/fund of b)
        (a, b, k)         non-simply-laced edge of multiplicity k, node a is the LONG node:
                          2*Delta = 1/2 * sum_{w in W_a, w' in W_b} | k*w + w' |
        (a, b, k, 'uu')   unitary-unitary bifundamental: sum_{i,j} | k*m_i - n_j |
        (a, b, k, 'nz')   as the ordinary edge but dropping the zero weight of b nodes
Flavours: flav[i] = number of half-hypers in the fundamental/vector of node i (flux-less).
Conventions: t^2 <-> Delta = 1.  All exponents are stored in units of t^(1/2) (i.e. 4*Delta) so that
half-integer sectors can be detected.  Quiver may contain loops: nodes listed in `cut` are summed
explicitly, the rest must then be a forest (handled by dynamic programming).
"""
import numpy as np, itertools, sys
from collections import defaultdict

def lattice(tp, B, shift=0.0):
    T, k = tp[0], int(tp[1:])
    if T == 'u':
        vals = [v + shift for v in range(-B, B + 1 - (1 if shift else 0))]
        pts = [p for p in itertools.product(vals, repeat=k) if all(p[i] >= p[i + 1] for i in range(k - 1))]
    else:
        vals = [v + shift for v in range(0, B + 1)]
        pts = []
        for p in itertools.product(vals, repeat=k):
            if all(p[i] >= p[i + 1] for i in range(k - 1)):
                pts.append(p)
                if T == 'd' and p[-1] > 0:
                    pts.append(p[:-1] + (-p[-1],))
    return np.array(pts, dtype=float).reshape(len(pts), k)

def node_data(tp, B, shift=0.0):
    T, k = tp[0], int(tp[1:])
    pts = lattice(tp, B, shift)
    n = len(pts)
    vec = np.zeros(n)
    for i in range(k):
        for j in range(i + 1, k):
            if T == 'u':
                vec -= 2 * abs(pts[:, i] - pts[:, j])
            else:
                vec -= 2 * (abs(pts[:, i] + pts[:, j]) + abs(pts[:, i] - pts[:, j]))
    if T == 'b': vec -= 2 * abs(pts).sum(1)
    if T == 'c': vec -= 4 * abs(pts).sum(1)
    F = abs(pts).sum(1)                      # one half-hyper in the fundamental / vector
    if T == 'u':
        W = [pts[:, i] for i in range(k)] + [-pts[:, i] for i in range(k)]
        Wnz = W
    else:
        W = [pts[:, i] for i in range(k)] + [-pts[:, i] for i in range(k)]
        Wnz = list(W)
        if T == 'b': W = W + [np.zeros(n)]
    cas = []
    for p in pts:
        degs = []
        if T == 'u':
            for v in set(p): degs += list(range(1, list(p).count(v) + 1))
        else:
            a = [abs(x) for x in p]
            for v in set(a):
                r = a.count(v)
                if v != 0: degs += list(range(1, r + 1))
                elif T == 'd': degs += [2 * j for j in range(1, r)] + [r]
                else: degs += [2 * j for j in range(1, r + 1)]
        cas.append(tuple(sorted(degs)))
    return dict(tp=tp, pts=pts, n=n, vec=vec, F=F, W=np.array(W), Wnz=np.array(Wnz), cas=cas, U=np.array([pts[:, i] for i in range(k)]))

def edge_matrix(A, Bn, ed):
    k = ed[2] if len(ed) > 2 else 1
    kind = ed[3] if len(ed) > 3 else 'std'
    E = np.zeros((A['n'], Bn['n']))
    if kind == 'uu':
        for x in A['U']:
            for y in Bn['U']: E += abs(k * x[:, None] - y[None, :])
        return E
    Wa = A['Wnz'] if kind == 'nz' else A['W']
    Wb = Bn['Wnz'] if kind == 'nz' else Bn['W']
    for wa in Wa:
        for wb in Wb: E += abs(k * wa[:, None] + wb[None, :])
    return 0.5 * E

def geom(arr, step):
    # multiply polynomial(s) (last axis) by 1/(1-x^step)
    out = arr.copy()
    L = out.shape[-1]
    for i in range(step, L): out[..., i] += out[..., i - step]
    return out

def hs(types, edges, flav=None, N=4, B=2, shifts=None, cut=(), Bs=None, verbose=False):
    """Return list c[0..N] with HS = sum c[j] t^j  (t^2 <-> Delta=1), or None if the sector is inconsistent."""
    n = len(types)
    flav = flav or [0] * n
    shifts = shifts or [0.0] * n
    Bs = Bs or [B] * n
    nd = [node_data(types[i], Bs[i], shifts[i]) for i in range(n)]
    # exponents in units of t^(1/2): 2 * (2 Delta)
    V = [np.rint(2 * (nd[i]['vec'] + flav[i] * nd[i]['F'])).astype(int) for i in range(n)]
    for i in range(n):
        if abs(2 * (nd[i]['vec'] + flav[i] * nd[i]['F']) - V[i]).max() > 1e-9: return None
    Em = {}
    adj = defaultdict(list)
    for ed in edges:
        a, b = ed[0], ed[1]
        E = edge_matrix(nd[a], nd[b], ed)
        Ei = np.rint(2 * E).astype(int)
        if abs(2 * E - Ei).max() > 1e-9: return None
        key = (a, b)
        if key in Em: Em[key] = Em[key] + Ei
        elif (b, a) in Em: Em[(b, a)] = Em[(b, a)] + Ei.T
        else:
            Em[key] = Ei; adj[a].append(b); adj[b].append(a)
    def E_of(a, b):
        return Em[(a, b)] if (a, b) in Em else Em[(b, a)].T
    vneg = [max(0, -int(V[i].min())) for i in range(n)]
    Otot = sum(vneg)
    L = 2 * N + Otot + 1
    # dressing polynomials per node per class
    dress = []
    for i in range(n):
        classes = sorted(set(nd[i]['cas']))
        cid = np.array([classes.index(c) for c in nd[i]['cas']])
        dress.append((classes, cid))
    cut = list(cut)
    rest = [i for i in range(n) if i not in cut]
    # forest structure on rest
    radj = {i: [j for j in adj[i] if j in rest] for i in rest}
    seen = set(); roots = []; order = []; parent = {}
    for r in rest:
        if r in seen: continue
        roots.append(r); parent[r] = None; stack = [r]; seen.add(r)
        while stack:
            x = stack.pop(); order.append(x)
            for y in radj[x]:
                if y == parent[x]: continue
                if y in seen: raise ValueError('loop among non-cut nodes; add a node to cut')
                seen.add(y); parent[y] = x; stack.append(y)
    children = {i: [j for j in radj[i] if parent.get(j) == i] for i in rest}
    total = np.zeros(L, dtype=object)
    cut_ranges = [range(nd[c]['n']) for c in cut]
    for combo in itertools.product(*cut_ranges):
        # extra background contributions on rest nodes from cut nodes
        extra = {i: np.zeros(nd[i]['n'], dtype=int) for i in rest}
        base = 0; cdeg = []
        for ci, c in enumerate(cut):
            base += V[c][combo[ci]] + vneg[c]
            cdeg += list(nd[c]['cas'][combo[ci]])
            for cj in range(ci + 1, len(cut)):
                c2 = cut[cj]
                if (c, c2) in Em or (c2, c) in Em: base += E_of(c, c2)[combo[ci], combo[cj]]
            for i in rest:
                if (c, i) in Em or (i, c) in Em: extra[i] = extra[i] + E_of(c, i)[combo[ci], :]
        Fsub = {}
        for i in reversed(order):
            ni = nd[i]['n']
            prod = None
            for ch in children[i]:
                Fc = Fsub[ch]                      # (n_ch, L)
                E = E_of(i, ch)                    # (ni, n_ch)
                G = np.zeros((ni, L), dtype=np.int64)
                nz = np.nonzero(Fc)
                rows, cols, vals = nz[0], nz[1], Fc[nz]
                for a in range(ni):
                    idx = cols + E[a, rows]
                    ok = idx < L
                    np.add.at(G[a], idx[ok], vals[ok])
                if prod is None: prod = G
                else:
                    P2 = np.zeros((ni, L), dtype=np.int64)
                    for a in range(ni):
                        P2[a] = np.convolve(prod[a], G[a])[:L]
                    prod = P2
            if prod is None:
                prod = np.zeros((ni, L), dtype=np.int64); prod[:, 0] = 1
            sh = V[i] + vneg[i] + extra[i]
            Fi = np.zeros((ni, L), dtype=np.int64)
            for a in range(ni):
                s = int(sh[a])
                if s < L: Fi[a, s:] = prod[a, :L - s]
            classes, cid = dress[i]
            for ci_, cl in enumerate(classes):
                sel = np.nonzero(cid == ci_)[0]
                if len(sel) == 0: continue
                blk = Fi[sel]
                for d in cl: blk = geom(blk, 4 * d)
                Fi[sel] = blk
            Fsub[i] = Fi
        poly = np.zeros(L, dtype=object); poly[0] = 1
        for r in roots:
            pr = Fsub[r].sum(0).astype(object)
            poly = np.convolve(poly, pr)[:L]
        if base < L:
            sh = np.zeros(L, dtype=object); sh[base:] = poly[:L - base]
            for d in cdeg: sh = geom(sh, 4 * d)
            total += sh
    res = total[Otot:Otot + 2 * N + 1]
    if any(total[:Otot]): return ('negative', [int(x) for x in total[:Otot] if x])
    if any(res[1::2]): return ('half-odd powers', [int(x) for x in res])
    return [int(x) for x in res[0::2]]

def add(*series):
    out = None
    for s in series:
        if s is None or isinstance(s, tuple): continue
        out = list(s) if out is None else [x + y for x, y in zip(out, s)]
    return out
