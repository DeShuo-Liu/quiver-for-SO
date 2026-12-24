"""Rows 8 and 9 of the note, and what happens when their last node d1 is made long as well.  Coset by coset, with the method of
second_program.py: the whole lattice and the whole Weyl group, here for trees with unitary nodes and double edges.

A coset gives Z or Z + 1/2 to every set of nodes joined by ordinary edges.  It is allowed if every weight 2w + w' of a double edge is an
integer, w on the long node.  Rows 8 and 9 are the sum over the two allowed cosets.  With the last node long there are four allowed
cosets; summing only two of them gives (3,2^2,1^3) of so(10) and (3,2^2,1) of so(8), all four give rows 8 and 9 again.  So these two are
Z_2 quotients of rows 8 and 9.
The two quivers with unitary nodes allow more, which this script leaves out: unitary fluxes in Z + 1/4 or Z + 3/4 with half-odd fluxes on
c1.  These are two more cosets for row 9 (../lattice_rows.py) and four more with the last node long
(../so8_all_orbits/so8_B_lattice.py)."""
import itertools, time
from fractions import Fraction
from functools import lru_cache
import numpy as np
from jm import hseries
from second_program import signed_perms, cycles, inv_series

@lru_cache(None)
def node(kind, r, B, K, half):
    """fluxes (doubled, one representative for each |m| or each set m), vector multiplet, dressing sums, order of the Weyl group"""
    vals = [x for x in range(-2 * B, 2 * B + 1) if x % 2 == half]
    M = np.array(list(itertools.product(vals, repeat=r)), dtype=np.int64); n = len(M); V = np.zeros(n, dtype=np.int64); C = np.zeros((n, K + 1), dtype=object); W = 0
    for i in range(r):
        for j in range(i + 1, r): V -= 2 * abs(M[:, i] - M[:, j]) + (0 if kind == 'u' else 2 * abs(M[:, i] + M[:, j]))
    if kind == 'c': V -= 4 * abs(M).sum(1)
    for p, s in signed_perms(r):
        if (kind == 'u' and -1 in s) or (kind == 'd' and sum(x < 0 for x in s) % 2): continue
        W += 1; fix = np.ones(n, dtype=bool)
        for i in range(r): fix &= (M[:, p[i]] == s[i] * M[:, i])
        if fix.any(): C[fix] += np.array(inv_series(cycles(p, s), K), dtype=object)
    A, inv = np.unique(np.sort(M if kind == 'u' else abs(M), axis=1), axis=0, return_inverse=True); inv = np.asarray(inv).reshape(-1)
    CC = np.zeros((len(A), K + 1), dtype=object); np.add.at(CC, inv, C); VV = np.zeros(len(A), dtype=np.int64); VV[inv] = V
    return A, VV, CC, W

def edge(P, Q, typ):
    """'uu': |m - q|;  1: ordinary;  2: double, first node long"""
    E = np.zeros((len(P), len(Q)), dtype=np.int64)
    for a in range(P.shape[1]):
        for b in range(Q.shape[1]):
            x = P[:, a][:, None]; y = Q[:, b][None, :]
            E += abs(x - y) if typ == 'uu' else abs(typ * x + y) + abs(typ * x - y)
    return E

def coset(ty, ed, sh, K, Bs):
    n = len(ty); D = [node(ty[i][0], int(ty[i][1:]), Bs[i], K, sh[i]) for i in range(n)]; norm = Fraction(1); nb = {i: [] for i in range(n)}
    for d in D: norm /= d[3]
    for i, j, t in ed: nb[i].append((j, t, False)); nb[j].append((i, t, True))
    def up(i, parent):
        M, V, C, W = D[i]; base = V.copy(); co = C.copy()
        for j, t, i_is_second in nb[i]:
            if j == parent: continue
            b2, c2 = up(j, i); E = edge(D[j][0], M, t) if i_is_second else edge(M, D[j][0], t).T
            T = b2[:, None] + E; m = T.min(0); new = np.zeros((len(M), K + 1), dtype=object); out = np.zeros_like(new)
            for e in range(0, 4 * K + 1):
                jj, ii = np.nonzero((T == m[None, :] + e).T)
                if not len(jj): continue
                assert e % 4 == 0
                s = np.zeros((len(M), K + 1), dtype=object); np.add.at(s, jj, c2[ii]); new[:, e // 4:] += s[:, :K + 1 - e // 4]
            for x in range(K + 1): out[:, x:] += co[:, [x]] * new[:, :K + 1 - x]
            base = base + m; co = out
        return base, co
    base, co = up(0, None); tot = [Fraction(0)] * (K + 1)
    for b, c in zip(base, co):
        for x in range(K + 1):
            e = int(b) + 4 * x
            if c[x] and e <= 4 * K: assert e % 4 == 0; tot[e // 4] += c[x] * norm
    return [int(x) for x in tot]

def audit(title, ty, ed, orbit, summed, every, K):
    """summed: the cosets of the sum (bits of the parts); orbit: what they give; every: what all allowed cosets give"""
    n = len(ty); part = list(range(n)); t0 = time.time()
    for i, j, t in ed:
        if t != 2: part = [part[i] if c == part[j] else c for c in part]
    parts = sorted(set(part)); short = {part[j] for i, j, t in ed if t == 2}; one = [0] * (K + 1); tot = [0] * (K + 1); allowed = 0
    print(title); print('   nodes', ' '.join(ty))
    for bits in itertools.product((0, 1), repeat=len(parts)):
        sh = [bits[parts.index(c)] for c in part]
        if any(b and c in short for b, c in zip(bits, parts)): continue
        allowed += 1; h = coset(ty, ed, sh, K, [2 * K if c in short else K for c in part]); u = bits in summed
        tot = [a + b for a, b in zip(tot, h)]; one = [a + b for a, b in zip(one, h)] if u else one
        print('   half-odd: %-28s %s%s' % (', '.join(ty[i] for i in range(n) if sh[i]) or 'none', h, '' if u else '   not summed'))
    x = hseries('so', orbit, K); y = hseries('so', every, K)
    print('   summed %d of the %d allowed with fluxes in Z or Z+1/2: %s, %s %s of so(%d) through t^%d' % (len(summed), allowed, one, 'equal to' if one == x else 'NOT', orbit, sum(orbit), 2 * K))
    if len(summed) < allowed: print('   all %d of these: %s, %s %s of so(%d)' % (allowed, tot, 'equal to' if tot == y else 'NOT', every, sum(every)))
    print('   %.0fs' % (time.time() - t0), flush=True)

if __name__ == '__main__':
    U = [(0, 1, 'uu'), (1, 2, 'uu')]; L = [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1)]; K = 5
    a8 = (2, 2, 2, 2, 1, 1, 1); a9 = (2, 2, 2, 2, 1)
    audit('row 9:  u1 - u2 - u3 => c1 - d1', ['u1', 'u2', 'u3', 'c1', 'd1'], U + [(2, 3, 2), (3, 4, 1)], a9, [(0, 0), (1, 0)], a9, K)
    audit('row 9 with the last node long:  u1 - u2 - u3 => c1 <= u1', ['u1', 'u2', 'u3', 'c1', 'u1'], U + [(2, 3, 2), (4, 3, 2)], (3, 2, 2, 1), [(0, 0, 0), (1, 0, 1)], a9, K)
    audit('row 8:  d1 - c1 - d2 - c2 - d3(- c1) => c1 - d1', ['d1', 'c1', 'd2', 'c2', 'd3', 'c1', 'c1', 'd1'], L + [(4, 6, 2), (6, 7, 1)], a8, [(0, 0), (1, 0)], a8, K)
    audit('row 8 with the last node long:  d1 - c1 - d2 - c2 - d3(- c1) => c1 <= d1', ['d1', 'c1', 'd2', 'c2', 'd3', 'c1', 'c1', 'd1'], L + [(4, 6, 2), (7, 6, 2)],
          (3, 2, 2, 1, 1, 1), [(0, 0, 0), (1, 0, 1)], a8, K)
