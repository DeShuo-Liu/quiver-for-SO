"""Recomputation of rows 1 to 12 (section 3) and of the product family (section 6) of coulomb/new_quivers_summary.
The chains of section 2 of that note have their own folder, nonspecial_orbits/.

Only ordinary edges and non-simply laced (double) edges occur.  The engine is ospdp.hs (same directory):
an edge (a, b) is ordinary, an edge (a, b, 2) is a double edge with a the long node; flav[i] is the number
of half-hypermultiplets in the fundamental/vector of node i (a box b0 on a c node is 1, a box b1 is 3,
a box c1 on a d or b node is 2).  A sector is the set of nodes whose fluxes are half-odd.

usage:  python3 newquivers_checks.py            rows 1 to 12, the controls and remark 2 (half a minute)
        python3 newquivers_checks.py NAME ...   selected checks (the names are printed in the log)
        python3 newquivers_checks.py products   the product family (about a quarter of an hour, 4 processes)

Rows 1 to 12 and the controls are run at two flux cutoffs, B and B+1.  'stable' means that both give the same
series to the order shown, so the agreement is not an artefact of the cutoff.  row9_same is row 9 written with
integer fluxes only, computed by a separate function; row9_f4 is row 9 with the two copies of the lattice added
that the note leaves out.  The controls are quivers with ordinary edges only (unfolded stars, ordinary chains).
The last block checks remark 2: rows 1, 10 and 12 are the chains of section 2 for (2^2,1^(N-4)) and (3,1^(N-3)),
read with a long c1.  2 Delta of the two readings is compared at random fluxes, with a separate evaluation of
2 Delta (two_delta below, not ospdp).
Output of both runs: newquivers_checks.log
"""
import sys, time, itertools
from fractions import Fraction as Fr
import numpy as np
from ospdp import hs

# ------------------------------------------------------------------------------------------ targets
def dimB(n, lam):
    rho = [Fr(2 * (n - i) - 1, 2) for i in range(n)]; l = [Fr(x) for x in lam]; num = 1; den = 1
    for i in range(n):
        num *= (l[i] + rho[i]); den *= rho[i]
        for j in range(i + 1, n):
            num *= (l[i] + rho[i] - l[j] - rho[j]) * (l[i] + rho[i] + l[j] + rho[j])
            den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    return int(num / den)

def dimD(n, lam):
    rho = [Fr(n - 1 - i) for i in range(n)]; l = [Fr(x) for x in lam]; num = 1; den = 1
    for i in range(n):
        for j in range(i + 1, n):
            num *= (l[i] + rho[i] - l[j] - rho[j]) * (l[i] + rho[i] + l[j] + rho[j])
            den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    return int(num / den)

def dim_so(N, lam):
    """dimension of the representation of so(N) with highest weight lam (padded with zeros)"""
    n = N // 2
    lam = list(lam) + [0] * (n - len(lam))
    return dimB(n, lam) if N % 2 else dimD(n, lam)

def minimal(N, K):
    """closure of the minimal orbit of so(N): sum_k dim V_(k theta) t^(2k); coefficients of t^0, t^2, ..., t^(2K)"""
    return [dim_so(N, [k, k]) for k in range(K + 1)]

def next_to_minimal(N, K):
    """closure of the orbit [3,1^(N-3)] of so(N): sum over k >= j >= 0 with j = k mod 2 of dim V_(k,j) t^(2k)"""
    return [sum(dim_so(N, [k, j]) for j in range(k % 2, k + 1, 2)) for k in range(K + 1)]

def next_to_minimal_bis(N, K):
    """the same orbit as the hypersurface tr X^2 = 0 in the cone of decomposable bivectors of C^N:
       (1 - t^4) sum_k dim S_(k,k)(C^N) t^(2k).  An independent formula, used as a cross-check."""
    def s(k):
        if k < 0: return 0
        num = 1; den = 1
        for j in range(k):
            num *= (N + j) * (N - 1 + j); den *= (k - j + 1) * (k - j)
        return int(Fr(num, den))
    return [s(k) - s(k - 2) for k in range(K + 1)]

def parts(total, k, mx=None):
    if k == 0:
        if total == 0: yield ()
        return
    mx = total if mx is None else min(mx, total)
    for a in range(mx, -1, -1):
        for rest in parts(total - a, k - 1, a): yield (a,) + rest

def height_two(N, k, K):
    """closure of the orbit (2^(2k),1^(N-4k)) of so(N), N >= 4k+1:
       sum over a1 >= ... >= ak >= 0 of dim V_(a1,a1,...,ak,ak) t^(2(a1+...+ak))"""
    out = []
    for d in range(K + 1):
        s = 0
        for a in parts(d, k):
            lam = []
            for x in a: lam += [x, x]
            s += dim_so(N, lam)
        out.append(s)
    return out

def mul(a, b):
    K = min(len(a), len(b)) - 1
    return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(K + 1)]

def interleave(ev):
    """coefficients of t^0, t^2, ... -> coefficients of t^0, t^1, t^2, ..."""
    out = []
    for x in ev: out += [x, 0]
    return out

# ------------------------------------------------------------------------------------------ running a quiver
def series(t, e, f, N, Bs, half):
    sh = [0.5 if i in half else 0.0 for i in range(len(t))]
    r = hs(t, e, f, N=N, B=max(Bs), Bs=Bs, shifts=sh)
    if not isinstance(r, list): raise SystemExit('sector %s of %s is not consistent: %r' % (half, t, r))
    return r                                      # coefficients of t^0, t^1, ..., t^N

def show(v, even_only):
    return str(v[0::2]) if even_only else str(v)

SELECT = set(sys.argv[1:])
LOG = []

def check(name, text, t, e, f, sectors, target, N, cut, tname, even_only=True):
    """sectors: {label: nodes with half-odd fluxes}; cut(B): flux cutoff of every node;
       target: coefficients of t^0 .. t^N (all powers of t)"""
    if SELECT and name not in SELECT: return
    t0 = time.time(); B = N // 2 + 1; res = {}
    for BB in (B, B + 1):
        res[BB] = {nm: series(t, e, f, N, cut(BB), half) for nm, half in sectors.items()}
    stable = all(res[B][nm] == res[B + 1][nm] for nm in sectors)
    tot = [sum(x) for x in zip(*res[B + 1].values())]
    ok = tot == target[:N + 1]
    print('%s   %s' % (name, text))
    print('   nodes %s  edges %s  flavours %s' % (t, e, f))
    for nm in sectors: print('   sector %-34s %s' % (nm, show(res[B + 1][nm], even_only)))
    print('   sum    %s' % show(tot, even_only))
    print('   target %s   (%s)' % (show(target[:N + 1], even_only), tname))
    print('   %s through t^%d, %s under the cutoff (B = %d and %d), %.0f s' %
          ('MATCH' if ok else 'DIFFERENT', N, 'stable' if stable else 'NOT STABLE', B, B + 1, time.time() - t0), flush=True)
    LOG.append((name, ok, stable, N))

def chain_tail(n):
    """d1 - c1[b0] - (b1 - c1)^(n-3), second box b0 on the last c1 (both on the one c1 for n = 3)"""
    t = ['d1', 'c1']; e = [(0, 1)]; f = [0, 1]
    for i in range(n - 3):
        t += ['b1', 'c1']; m = len(t); e += [(m - 3, m - 2), (m - 2, m - 1)]; f += [0, 0]
    f[-1] += 1
    return t, e, f

def row1_quiver(n):
    """d1 - c1[b0] - (b1 - c1)^(n-3)[b0] <= c1 => d1; node len-2 is the long c1"""
    t, e, f = chain_tail(n); last = len(t) - 1; L = last + 1
    return t + ['c1', 'd1'], e + [(L, last, 2), (L, L + 1, 2)], f + [0, 0]

def row10_quiver(n):
    """d1 <= c1 => c1[b0] - (b1 - c1)^(n-2), box b1 (three b0) on the last c1; node 1 is the long c1"""
    t = ['d1', 'c1', 'c1']; e = [(1, 0, 2), (1, 2, 2)]; f = [0, 0, 1]
    for i in range(n - 2):
        t += ['b1', 'c1']; m = len(t); e += [(m - 3, m - 2), (m - 2, m - 1)]; f += [0, 0]
    f[-1] += 3
    return t, e, f

def row12_quiver(n):
    """d1 <= c1 => c1[b0] - (b1 - c1)^(n-4)[b0] <= c1 => d1; nodes 1 and len-2 are the long c1"""
    t = ['d1', 'c1', 'c1']; e = [(1, 0, 2), (1, 2, 2)]; f = [0, 0, 1]
    for i in range(n - 4):
        t += ['b1', 'c1']; m = len(t); e += [(m - 3, m - 2), (m - 2, m - 1)]; f += [0, 0]
    f[-1] += 1
    last = len(t) - 1; R = last + 1
    t += ['c1', 'd1']; e += [(R, last, 2), (R, R + 1, 2)]; f += [0, 0]
    return t, e, f

def ordinary_min_chain(M):
    """d1 - c1[b0] - (b1 - c1)^(M-3)[b0] - d1, ordinary edges: minimal orbit of so(2M)"""
    t, e, f = chain_tail(M)
    return t + ['d1'], e + [(len(t) - 1, len(t))], f + [0]

def ordinary_ntm_chain(N):
    """d1 - c1[b0] - b1 - c1 - ... with N-3 nodes after d1, ordinary edges: orbit [3,1^(N-3)] of so(N).
       The last node carries a box b1 (three half-hypers) if it is c1, and a box c1 (two half-hypers) if it is b1."""
    t = ['d1'] + ['c1' if i % 2 == 0 else 'b1' for i in range(N - 3)]
    e = [(i, i + 1) for i in range(N - 3)]
    f = [0, 1] + [0] * (N - 4)
    f[-1] += 3 if t[-1] == 'c1' else 2
    return t, e, f

def equal_type_chain(N, orbit):
    """the chains of section 2 with ordinary edges between nodes c1:  d1 - c1[2] - ... - c1[2] - d1  (N-5 nodes c1) for the
       minimal orbit of so(N), and  d1 - c1[2] - ... - c1[2] - c1[4]  (N-3 nodes c1) for [3,1^(N-3)].  The last node of the
       second one is O(2) in the note: O(2) without a box and c1 with four half-hypers are the same term by term."""
    if orbit == 'min': t = ['d1'] + ['c1'] * (N - 5) + ['d1']; f = [0] + [2] * (N - 5) + [0]
    else: t = ['d1'] + ['c1'] * (N - 3); f = [0] + [2] * (N - 4) + [4]
    return t, [(i, i + 1) for i in range(len(t) - 1)], f

def two_delta(t, e, f, flux):
    """2 Delta of a quiver of nodes d1, b1, c1 at given fluxes, by the rules of section 1 of the note"""
    W = lambda i: [flux[i], -flux[i]] + ([0] if t[i] == 'b1' else [])
    s = sum(({'d1': 0, 'b1': -2, 'c1': -4}[t[i]] + f[i]) * abs(flux[i]) for i in range(len(t)))
    for ed in e:
        k = ed[2] if len(ed) > 2 else 1
        s += Fr(1, 2) * sum(abs(k * w + w2) for w in W(ed[0]) for w2 in W(ed[1]))
    return s

def same_formula(name, text, A, Bq, longA, longB=(), trials=20000, seed=1):
    """A and Bq: two readings of one chain, with the same number of nodes in the same order; longA and longB
       are the positions of their long c1 nodes.  The same integer f is put on the same node of both, as the flux f
       of a node c1 or b1 and as the flux f/2 of a long c1.  The nodes c1, b1 and long c1 have the same dressing
       factor, and f in Z is f/2 in Z or Z + 1/2."""
    if SELECT and name not in SELECT: return
    import random
    rnd = random.Random(seed)
    tA, eA, fA = A; tB, eB, fB = Bq
    assert len(tA) == len(tB) and [x == 'd1' for x in tA] == [x == 'd1' for x in tB]
    bad = 0
    for _ in range(trials):
        fl = [rnd.randint(-9, 9) if x == 'd1' else rnd.randint(0, 9) for x in tB]
        flA = [Fr(v, 2) if i in longA else v for i, v in enumerate(fl)]
        flB = [Fr(v, 2) if i in longB else v for i, v in enumerate(fl)]
        if two_delta(tA, eA, fA, flA) != two_delta(tB, eB, fB, flB): bad += 1
    print('%s   %s' % (name, text))
    print('   first reading:  nodes %s  edges %s  flavours %s  long c1 at %s' % (tA, eA, fA, list(longA)))
    print('   second reading: nodes %s  edges %s  flavours %s  long c1 at %s' % (tB, eB, fB, list(longB) or 'none'))
    print('   %s: 2 Delta of the two readings at %d random fluxes, %d mismatches' % ('EQUAL' if bad == 0 else 'DIFFERENT', trials, bad), flush=True)
    LOG.append((name, bad == 0, True, None))

def mixed_u3(N, B, half=False):
    """Row 9,  u1 - u2 - u3 => c1 - d1,  written with one lattice instead of two.  Subtract (x1 + x2 + x3)/2 from all six fluxes
       of the unitary nodes: Z^6 goes to Z^6 + (Z + 1/2)^6, one to one, the edges |m - n| do not change, and the double edge
       sum_k |2 x_k + s| + |2 x_k - s| becomes  sum_k |xi_k + s| + |xi_k - s|,  xi_k = 2 x_k - (x1 + x2 + x3).
       half = False: all eight fluxes integer, which is row 9;  half = True: all eight half-odd, which is the part of row 9
       with fluxes in Z + 1/4 and Z + 3/4 on the unitary nodes and in Z + 1/2 on c1 and d1 (row9_f4).
       Fluxes of the unitary nodes run over [-B, B], those of c1 and d1 up to 4B + 2.
       All fluxes are stored doubled (even numbers for half = False, odd numbers for half = True)."""
    Lm = N + 8 * B + 1
    h = 1 if half else 0
    def half_of(n):
        if n % 2: raise SystemExit('2 Delta is not an integer in row 9')
        return n // 2
    def geom(v, d):
        v = list(v)
        for i in range(d, len(v)): v[i] += v[i - d]
        return v
    def blocks(fl):
        degs = []
        for val in set(fl): degs += list(range(1, fl.count(val) + 1))
        return degs
    rng = range(-2 * B + h, 2 * B + 1, 2)          # doubled fluxes of the unitary nodes
    A = {}                                         # u1 summed, with the dressing factors of u1 and u2
    for b1 in rng:
        for b2 in rng:
            if b2 > b1: continue
            v = [0] * Lm
            for a in rng:
                ex = half_of(abs(a - b1) + abs(a - b2))
                if ex < Lm: v[ex] += 1
            v = geom(v, 2)
            for d in blocks([b1, b2]): v = geom(v, 2 * d)
            A[(b1, b2)] = np.array(v, dtype=np.int64)
    Bs = 2 * (4 * B + 2)                           # doubled cutoff of c1 and d1
    R = {}                                         # d1 summed, with the dressing factors of d1 and c1
    for s in range(h, Bs + 1, 2):
        v = [0] * Lm
        for r in range(-Bs + h, Bs + 1, 2):
            ex = half_of(abs(s + r) + abs(s - r))
            if ex < Lm: v[ex] += 1
        v = geom(geom(v, 2), 2 if s > 0 else 4)
        R[s] = np.array(v, dtype=np.int64)
    tot = [0] * (N + 1)
    for x in itertools.product(rng, repeat=3):
        if not (x[0] >= x[1] >= x[2]): continue
        tail = np.zeros(Lm, dtype=np.int64)
        for (b1, b2), v in A.items():
            ex = -abs(b1 - b2) + half_of(sum(abs(bi - xk) for bi in (b1, b2) for xk in x))
            if ex < Lm: tail[ex:] += v[:Lm - ex]
        xi = [2 * xk - sum(x) for xk in x]                                # doubled xi_k
        leg = np.zeros(Lm, dtype=np.int64)
        for s in R:
            ex = half_of(sum(abs(q + s) + abs(q - s) for q in xi)) - 2 * s
            if ex < Lm: leg[ex:] += R[s][:Lm - ex]
        O = abs(x[0] - x[1]) + abs(x[0] - x[2]) + abs(x[1] - x[2])       # minus the vector multiplet of u3
        big = np.convolve(tail.astype(object), leg.astype(object))
        if any(big[:O]): raise SystemExit('negative power of t in row 9')
        seg = [int(c) for c in big[O:O + N + 1]]; seg += [0] * (N + 1 - len(seg))
        for d in blocks(list(x)): seg = geom(seg, 2 * d)
        tot = [p + q for p, q in zip(tot, seg)]
    return tot

def minimal_f4(K):
    """closure of the minimal orbit of f4: sum_k dim V_(k theta) t^(2k), by the Weyl dimension formula.
       Roots in the orthonormal basis, entries doubled: e_i, e_i +- e_j, (e1 +- e2 +- e3 +- e4)/2; theta = e1 + e2."""
    pos = []
    for i in range(4):
        e = [0] * 4; e[i] = 2; pos.append(tuple(e))
        for j in range(i + 1, 4):
            for sg in (1, -1):
                e = [0] * 4; e[i] = 2; e[j] = 2 * sg; pos.append(tuple(e))
    for sg in itertools.product((1, -1), repeat=3): pos.append((1,) + sg)
    rho = [Fr(sum(r[i] for r in pos), 2) for i in range(4)]
    out = []
    for k in range(K + 1):
        lam = [2 * k, 2 * k, 0, 0]; d = Fr(1)
        for r in pos:
            d *= Fr(sum((lam[i] + rho[i]) * r[i] for i in range(4))) / sum(rho[i] * r[i] for i in range(4))
        assert d.denominator == 1
        out.append(int(d))
    return out

def product_quiver(sign, k, m):
    """F+(k,m) = d1 - c1 - ... - d_2k - c_2k[b0] - (b_2k - c_2k)^(m-1) - b_2k => c_k[b0]   (m = 0: d_2k => c_k[2 b0])
       F-(k,m) = d1 - c1 - ... - d_2k - c_2k - (b_2k - c_2k)^(m-1) => c_k[2 b0], one box b0 on the first and on the last c_2k"""
    t = []
    if sign > 0:
        for j in range(1, 2 * k): t += ['d%d' % j, 'c%d' % j]
        t += ['d%d' % (2 * k)]; f = [0] * len(t)
        if m >= 1:
            t += ['c%d' % (2 * k)]; f += [1]
            for q in range(m - 1): t += ['b%d' % (2 * k), 'c%d' % (2 * k)]; f += [0, 0]
            t += ['b%d' % (2 * k)]; f += [0]
        t += ['c%d' % k]; f += [1 if m >= 1 else 2]
    else:
        for j in range(1, 2 * k + 1): t += ['d%d' % j, 'c%d' % j]
        first = len(t) - 1
        for q in range(m - 1): t += ['b%d' % (2 * k), 'c%d' % (2 * k)]
        last = len(t) - 1
        t += ['c%d' % k]; f = [0] * len(t); f[first] += 1; f[last] += 1; f[-1] = 2
    n = len(t)
    e = [(i, i + 1) for i in range(n - 2)] + [(n - 2, n - 1, 2)]
    return t, e, f

def product_case(args):
    sign, k, m, N, both = args
    t0 = time.time()
    t, e, f = product_quiver(sign, k, m); n = len(t)
    M = 4 * k + 2 * m + 1
    tg = interleave(mul(height_two(M, k, N // 2), height_two(M + sign, k, N // 2)))[:N + 1]
    B = N // 2
    r = series(t, e, f, N, [B] * (n - 1) + [2 * B], [])
    stable = ', one cutoff (B = %d)' % B
    if both:
        r2 = series(t, e, f, N, [B + 1] * (n - 1) + [2 * B + 2], [])
        stable = ', stable under the cutoff (B = %d and %d)' % (B, B + 1) if r == r2 else ', NOT STABLE under the cutoff'
    name = 'F%s_k%d_m%d_t%d' % ('+' if sign > 0 else '-', k, m, N)
    txt = '%s   (2^%d,1^%d) of so(%d) times (2^%d,1^%d) of so(%d), rank %d\n' % (
        name, 2 * k, M - 4 * k, M, 2 * k, M + sign - 4 * k, M + sign, sum(int(x[1:]) for x in t))
    txt += '   nodes %s  flavours %s  (a chain; the last edge is double and the last node is short)\n' % (' '.join(t), f)
    txt += '   integer sector %s\n   target         %s\n' % (show(r, True), show(tg, True))
    txt += '   %s through t^%d%s, %.0f s' % ('MATCH' if r == tg else 'DIFFERENT', N, stable, time.time() - t0)
    return name, r == tg, 'NOT' not in stable, N, txt

if __name__ == '__main__':
    if 'products' in SELECT:
        import multiprocessing
        print('=== section 6: the product family (every node balanced, one double edge, all fluxes integer) ===')
        cases = [(+1, 1, 0, 12, True), (+1, 1, 1, 12, True), (+1, 1, 2, 12, True), (+1, 1, 3, 10, True),
                 (-1, 1, 1, 12, True), (-1, 1, 2, 12, True), (-1, 1, 3, 10, True),
                 (+1, 2, 0, 12, True), (+1, 2, 1, 12, True), (+1, 2, 2, 10, True), (-1, 2, 1, 10, True), (-1, 2, 2, 10, True),
                 (+1, 3, 0, 10, True), (+1, 3, 1, 10, True), (+1, 3, 2, 10, True),
                 (-1, 3, 1, 8, True), (-1, 3, 2, 8, True), (-1, 3, 3, 8, True),
                 (+1, 4, 0, 10, False), (+1, 4, 0, 8, True), (+1, 4, 1, 10, False), (+1, 4, 2, 8, False),
                 (-1, 4, 1, 8, True), (-1, 4, 2, 8, False)]
        with multiprocessing.Pool(4) as pool:
            for name, ok, stable, N, txt in pool.imap(product_case, cases):
                print(txt, flush=True); LOG.append((name, ok, stable, N))
    else:
        print('=== section 3: rows 1 to 12, orbit closures of so(N) ===')
        # row 1   minimal orbit of so(2n+1):  d1 - c1[b0] - (b1 - c1)^(n-3)[b0] <= c1 => d1
        for n, N in ((3, 12), (4, 12), (5, 12), (6, 12), (7, 10), (8, 10)):
            t, e, f = row1_quiver(n); L = len(t) - 2
            check('row1_n%d' % n, 'min so(%d): chain with a long c1 and two double edges' % (2 * n + 1), t, e, f,
                  {'all integer': [], 'long c1 half-odd': [L]}, interleave(minimal(2 * n + 1, N // 2)), N,
                  lambda B, L=L, m=len(t): [B if i == L else 2 * B for i in range(m)], 'minimal orbit of so(%d)' % (2 * n + 1))
        # row 2   minimal orbit of so(7): c1 with legs d1, d1 and => d1
        check('row2', 'min so(7): c1 with two ordinary legs d1 and a double edge to a short d1',
              ['c1', 'd1', 'd1', 'd1'], [(0, 1), (0, 2), (0, 3, 2)], [0, 0, 0, 0],
              {'all integer': [], 'c1 and its two long d1 half-odd': [0, 1, 2]}, interleave(minimal(7, 6)), 12,
              lambda B: [B, B, B, 2 * B], 'minimal orbit of so(7)')
        # row 3   minimal orbit of so(7): d2[c1] => c1 - d1
        check('row3', 'min so(7): d2[c1] => c1 - d1', ['c1', 'd2', 'd1'], [(1, 0, 2), (0, 2)], [0, 2, 0],
              {'all integer': [], 'd2 half-odd': [1]}, interleave(minimal(7, 6)), 12,
              lambda B: [2 * B, B, 2 * B], 'minimal orbit of so(7)')
        check('row3_int', 'row 3, integer sector alone', ['c1', 'd2', 'd1'], [(1, 0, 2), (0, 2)], [0, 2, 0],
              {'all integer': []}, interleave(next_to_minimal(6, 6)), 12, lambda B: [2 * B, B, 2 * B], 'orbit [3,1^3] of so(6)')
        # row 4   minimal orbit of so(7): d1 => c1 <= d2[c1]
        check('row4', 'min so(7): d1 => c1 <= d2[c1]', ['c1', 'd1', 'd2'], [(1, 0, 2), (2, 0, 2)], [0, 0, 2],
              {'all integer': [], 'd1 half-odd': [1], 'd2 half-odd': [2], 'd1 and d2 half-odd': [1, 2]},
              interleave(minimal(7, 6)), 12, lambda B: [2 * B, B, B], 'minimal orbit of so(7)')
        check('row4_std', 'row 4, the two sectors with d2 integer', ['c1', 'd1', 'd2'], [(1, 0, 2), (2, 0, 2)], [0, 0, 2],
              {'all integer': [], 'd1 half-odd': [1]}, interleave(next_to_minimal(6, 6)), 12, lambda B: [2 * B, B, B], 'orbit [3,1^3] of so(6)')
        # row 5   minimal orbit of so(9): d1 <= c1 - d2 => c1 - d1
        check('row5', 'min so(9): d1 <= c1 - d2 => c1 - d1', ['c1', 'd2', 'c1', 'd1', 'd1'],
              [(0, 3, 2), (0, 1), (1, 2, 2), (2, 4)], [0, 0, 0, 0, 0],
              {'all integer': [], 'left c1 and d2 half-odd': [0, 1]}, interleave(minimal(9, 6)), 12,
              lambda B: [B, B, 2 * B, 2 * B, 2 * B], 'minimal orbit of so(9)')
        # row 6   minimal orbit of so(9), ordinary edges only: d1 - c1 - d2[c1] - c1 - d1
        t6 = ['d1', 'c1', 'd2', 'c1', 'd1']; e6 = [(0, 1), (1, 2), (2, 3), (3, 4)]; f6 = [0, 0, 2, 0, 0]
        check('row6', 'min so(9), ordinary edges only: d1 - c1 - d2[c1] - c1 - d1', t6, e6, f6,
              {'all integer': [], 'all half-odd': [0, 1, 2, 3, 4]}, interleave(minimal(9, 6)), 12,
              lambda B: [B] * 5, 'minimal orbit of so(9)')
        check('row6_int', 'row 6, integer sector alone', t6, e6, f6, {'all integer': []},
              interleave(next_to_minimal(8, 6)), 12, lambda B: [B] * 5, 'orbit [3,1^5] of so(8)')
        # row 7   (known) minimal orbit of so(11): d2 with legs c1 - d1, c1 - d1, c1 => d1
        check('row7', 'min so(11), known star: d2 with legs c1 - d1, c1 - d1, c1 => d1',
              ['d2', 'c1', 'd1', 'c1', 'd1', 'c1', 'd1'], [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6, 2)], [0] * 7,
              {'all integer': [], 'all but the short d1 half-odd': [0, 1, 2, 3, 4, 5]}, interleave(minimal(11, 6)), 12,
              lambda B: [B] * 6 + [2 * B], 'minimal orbit of so(11)')
        # row 8   orbit (2^4,1^3) of so(11): d1 - c1 - d2 - c2 - d3(- c1) => c1 - d1
        check('row8', 'orbit (2^4,1^3) of so(11): d1 - c1 - d2 - c2 - d3 (- c1) => c1 - d1',
              ['d1', 'c1', 'd2', 'c2', 'd3', 'c1', 'c1', 'd1'], [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6, 2), (6, 7)], [0] * 8,
              {'all integer': [], 'the six nodes up to d3 half-odd': [0, 1, 2, 3, 4, 5]}, interleave(height_two(11, 2, 6)), 12,
              lambda B: [B] * 6 + [2 * B, 2 * B], 'orbit (2^4,1^3) of so(11)')
        # row 9   orbit (2^4,1) of so(9): u1 - u2 - u3 => c1 - d1, standard double edge
        t9 = ['u1', 'u2', 'u3', 'c1', 'd1']; e9 = [(0, 1, 1, 'uu'), (1, 2, 1, 'uu'), (2, 3, 2), (3, 4)]; cut9 = lambda B: [B] * 3 + [2 * B] * 2
        check('row9', 'orbit (2^4,1) of so(9): u1 - u2 - u3 => c1 - d1', t9, e9, [0] * 5, {'all integer': [], 'u1, u2, u3 half-odd': [0, 1, 2]},
              interleave(height_two(9, 2, 6)), 12, cut9, 'orbit (2^4,1) of so(9)')
        if not SELECT or 'row9_same' in SELECT:
            N = 12; t0 = time.time(); r1 = mixed_u3(N, N // 2 + 1); r2 = mixed_u3(N, N // 2 + 2); tg = interleave(height_two(9, 2, N // 2))[:N + 1]
            print('row9_same   row 9 with all fluxes integer and the double edge sum_k |xi_k +- s|, xi_k = 2 x_k - (x1 + x2 + x3)')
            print('   sum    %s' % show(r2, True))
            print('   target %s   (orbit (2^4,1) of so(9))' % show(tg, True))
            print('   %s through t^%d, %s under the cutoff (B = %d and %d), %.0f s' %
                  ('MATCH' if r2 == tg else 'DIFFERENT', N, 'stable' if r1 == r2 else 'NOT STABLE', N // 2 + 1, N // 2 + 2, time.time() - t0), flush=True)
            LOG.append(('row9_same', r2 == tg, r1 == r2, N))
        # row 9 with the two further copies of the lattice on which all weights are integers: minimal orbit of f4
        if not SELECT or 'row9_f4' in SELECT:
            N = 12; t0 = time.time(); res = {}
            four = {'all integer': [0] * 5, 'u in Z + 1/2': [.5] * 3 + [0] * 2, 'u in Z + 1/4, c1 and d1 in Z + 1/2': [.25] * 3 + [.5] * 2,
                    'u in Z + 3/4, c1 and d1 in Z + 1/2': [.75] * 3 + [.5] * 2}
            for B in (N // 2 + 1, N // 2 + 2): res[B] = {nm: hs(t9, e9, [0] * 5, N=N, B=B, Bs=cut9(B), shifts=sh) for nm, sh in four.items()}
            tot = [sum(x) for x in zip(*res[B].values())]; tg = interleave(minimal_f4(N // 2))[:N + 1]; h = mixed_u3(N, N // 2 + 1, True)
            half = [a + b for a, b in zip(*list(res[B].values())[2:])]
            print('row9_f4   row 9 with two more copies of the lattice: u1 - u2 - u3 => c1 - d1')
            for nm in four: print('   sector %-34s %s' % (nm, show(res[B][nm], True)))
            print('   sum    %s' % show(tot, True))
            print('   target %s   (minimal orbit of f4)' % show(tg, True))
            print('   the last two sectors together, written with all eight fluxes half-odd (mixed_u3): %s' % ('the same' if h == half else 'DIFFERENT'))
            print('   %s through t^%d, %s under the cutoff (B = %d and %d), %.0f s' %
                  ('MATCH' if tot == tg else 'DIFFERENT', N, 'stable' if res[B] == res[B - 1] else 'NOT STABLE', B - 1, B, time.time() - t0), flush=True)
            LOG.append(('row9_f4', tot == tg and h == half, res[B] == res[B - 1], N))
        # row 10  orbit [3,1^(2n-2)] of so(2n+1): d1 <= c1 => c1[b0] - (b1 - c1)^(n-2), box b1 (three b0) on the last c1
        for n, N in ((2, 12), (3, 12), (4, 12), (5, 12), (6, 10)):
            t, e, f = row10_quiver(n)
            tg = next_to_minimal(2 * n + 1, N // 2)
            assert tg == next_to_minimal_bis(2 * n + 1, N // 2)
            check('row10_n%d' % n, 'orbit [3,1^%d] of so(%d): d1 <= c1 => c1[b0] - (b1 - c1)^%d[b1]' % (2 * n - 2, 2 * n + 1, n - 2),
                  t, e, f, {'all integer': [], 'long c1 half-odd': [1]}, interleave(tg), N,
                  lambda B, m=len(t): [B if i == 1 else 2 * B for i in range(m)], 'orbit [3,1^%d] of so(%d)' % (2 * n - 2, 2 * n + 1))
        # row 11  minimal orbit of so(2n+2): d1 - c1[b0] - (b1 - c1)^(n-3)[b0] <= c1 - (d1, d1)
        for n, N in ((3, 12), (4, 12), (5, 12), (6, 10), (7, 10)):
            t, e, f = chain_tail(n); last = len(t) - 1; L = last + 1
            t = t + ['c1', 'd1', 'd1']; e = e + [(L, last, 2), (L, L + 1), (L, L + 2)]; f = f + [0, 0, 0]
            check('row11_n%d' % n, 'min so(%d): chain, long c1 with two ordinary legs d1' % (2 * n + 2), t, e, f,
                  {'all integer': [], 'long c1 and its two d1 half-odd': [L, L + 1, L + 2]},
                  interleave(minimal(2 * n + 2, N // 2)), N,
                  lambda B, L=L, m=len(t): [B if i >= L else 2 * B for i in range(m)], 'minimal orbit of so(%d)' % (2 * n + 2))
        # row 12  minimal orbit of so(2n): d1 <= c1 => c1[b0] - (b1 - c1)^(n-4)[b0] <= c1 => d1
        for n, N in ((4, 12), (5, 12), (6, 12), (7, 10), (8, 10)):
            t, e, f = row12_quiver(n); R = len(t) - 2
            check('row12_n%d' % n, 'min so(%d): chain with a long c1 at each end' % (2 * n), t, e, f,
                  {'all integer': [], 'left long c1 half-odd': [1], 'right long c1 half-odd': [R], 'both long c1 half-odd': [1, R]},
                  interleave(minimal(2 * n, N // 2)), N,
                  lambda B, R=R, m=len(t): [B if i in (1, R) else 2 * B for i in range(m)], 'minimal orbit of so(%d)' % (2 * n))

        print('=== controls: quivers with ordinary edges only ===')
        # the star of so(8), whose fold is row 2: c1 with four legs d1
        check('ctrl_star_so8', 'min so(8), known star (row 2 unfolded): c1 with four legs d1', ['c1', 'd1', 'd1', 'd1', 'd1'],
              [(0, 1), (0, 2), (0, 3), (0, 4)], [0] * 5, {'all integer': [], 'all half-odd': [0, 1, 2, 3, 4]},
              interleave(minimal(8, 6)), 12, lambda B: [B] * 5, 'minimal orbit of so(8)')
        # ordinary chains of the minimal orbit of so(2M): d1 - c1[b0] - (b1 - c1)^(M-3)[b0] - d1
        for M, N in ((4, 12), (5, 12), (6, 12), (7, 10), (8, 10), (9, 10)):
            t, e, f = ordinary_min_chain(M)
            check('ctrl_min_so%d' % (2 * M), 'min so(%d), ordinary chain: d1 - c1[b0] - (b1 - c1)^%d[b0] - d1' % (2 * M, M - 3), t, e, f,
                  {'all integer': []}, interleave(minimal(2 * M, N // 2)), N, lambda B, m=len(t): [2 * B] * m, 'minimal orbit of so(%d)' % (2 * M))
        # ordinary chains of the orbit [3,1^(N-3)] of so(N): d1 - c1[b0] - b1 - c1 - ..., N-3 nodes after d1,
        # ending on c1[b1] for even N and on b1[c1] for odd N
        for NN, N in ((5, 12), (6, 12), (7, 12), (8, 12), (9, 12), (10, 12), (11, 12), (12, 12), (13, 10)):
            t, e, f = ordinary_ntm_chain(NN)
            tg = next_to_minimal(NN, N // 2)
            assert tg == next_to_minimal_bis(NN, N // 2)
            check('ctrl_ntm_so%d' % NN, 'orbit [3,1^%d] of so(%d), ordinary chain of %d nodes after d1, ending on %s' %
                  (NN - 3, NN, NN - 3, 'c1[b1]' if NN % 2 == 0 else 'b1[c1]'),
                  t, e, f, {'all integer': []}, interleave(tg), N, lambda B, m=len(t): [2 * B] * m, 'orbit [3,1^%d] of so(%d)' % (NN - 3, NN))
        # the star of so(12), whose fold is row 8: d1 - c1 - d2 - c2 - d3 with legs c1, c1 - d1, c1 - d1
        check('ctrl_star_so12', 'orbit (2^4,1^4) of so(12), known star (row 8 unfolded): d3 with legs c1, c1 - d1, c1 - d1',
              ['d1', 'c1', 'd2', 'c2', 'd3', 'c1', 'c1', 'd1', 'c1', 'd1'],
              [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6), (6, 7), (4, 8), (8, 9)], [0] * 10,
              {'all integer': [], 'all half-odd': list(range(10))}, interleave(height_two(12, 2, 5)), 10, lambda B: [B] * 10,
              'orbit (2^4,1^4) of so(12)')

        print('=== remark 2: rows 1, 10 and 12 are chains of section 2, read with a long c1 ===')
        for n in (3, 4, 5, 6, 7, 8):
            A = row1_quiver(n)
            same_formula('same_row1_n%d' % n, 'row 1 for so(%d) and the chain d1 - c1[2] - ... - c1[2] - d1 with %d nodes c1' % (2 * n + 1, 2 * n - 4),
                         A, equal_type_chain(2 * n + 1, 'min'), [len(A[0]) - 2])
        for n in (2, 3, 4, 5, 6):
            A = row10_quiver(n)
            same_formula('same_row10_n%d' % n, 'row 10 for so(%d) and the chain d1 - c1[2] - ... - c1[2] - c1[4] with %d nodes c1' % (2 * n + 1, 2 * n - 2),
                         A, equal_type_chain(2 * n + 1, 'ntm'), [1])
            same_formula('same_row10_n%d_alt' % n, 'row 10 for so(%d) and the chain of [3,1^%d] with b1 and c1 alternating' % (2 * n + 1, 2 * n - 2),
                         A, ordinary_ntm_chain(2 * n + 1), [1])
        for n in (4, 5, 6, 7, 8):
            A = row12_quiver(n)
            same_formula('same_row12_n%d' % n, 'row 12 for so(%d) and the chain d1 - c1[2] - ... - c1[2] - d1 with %d nodes c1' % (2 * n, 2 * n - 5),
                         A, equal_type_chain(2 * n, 'min'), [1, len(A[0]) - 2])
            same_formula('same_row12_n%d_alt' % n, 'row 12 for so(%d) and the chain of the minimal orbit with b1 and c1 alternating' % (2 * n),
                         A, ordinary_min_chain(n), [1, len(A[0]) - 2])

        # a piece c1 - b1 - c1 read as c1[b0] <= c1 => c1[b0]: row 1 for so(9) becomes d1 - c1[2b0] <= c1 => c1[2b0] <= c1 => d1
        alt = (['d1', 'c1', 'c1', 'c1', 'c1', 'd1'], [(0, 1), (2, 1, 2), (2, 3, 2), (4, 3, 2), (4, 5, 2)], [0, 2, 0, 2, 0, 0])
        check('alt_row1_n4', 'min so(9), row 1 with its node b1 read as a long c1: d1 - c1[2b0] <= c1 => c1[2b0] <= c1 => d1', *alt,
              {'all integer': [], 'first long c1 half-odd': [2], 'second long c1 half-odd': [4], 'both long c1 half-odd': [2, 4]},
              interleave(minimal(9, 6)), 12, lambda B: [B if i in (2, 4) else 2 * B for i in range(6)], 'minimal orbit of so(9)')
        same_formula('same_alt_row1_n4', 'the quiver alt_row1_n4 and row 1 for so(9)', alt, row1_quiver(4), [2, 4], [4])

    print('=== summary ===')
    for name, ok, stable, N in LOG:
        if N is None: print('%-19s %s' % (name, 'EQUAL     2 Delta of the two readings' if ok else 'DIFFERENT'))
        else: print('%-19s %s through t^%-2d %s' % (name, 'MATCH    ' if ok else 'DIFFERENT', N, '' if stable else 'CUTOFF NOT STABLE'))
    print('all %d checks agree' % len(LOG) if all(ok and st for _, ok, st, _ in LOG) else 'SOME CHECKS FAIL')
