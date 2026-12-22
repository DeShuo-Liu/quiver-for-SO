"""A second program for the chains, written without a Weyl chamber, a list of Casimir degrees or a rule for zero blocks:

   H(t) = 1/|W| sum_{w in W} sum_{m in Lambda, w m = m} t^{2 Delta(m)} / det(1 - t^2 w)

Lambda = Z^rank ('integer') or (Z + 1/2)^rank ('half-odd'), every point of it in a box |m_i| <= B, and W is the Weyl group of the gauge
group written as signed permutations.  Sp(r), O(2r), SO(2r+1): all signs;  SO(2r): an even number of sign changes;  O nodes that share
one parity: the numbers of sign changes on these nodes are all even or all odd.
2 Delta = - 2 sum over the positive roots |a(m)| + (1/2) sum over the weights of all half-hypermultiplets |w(m)|.

usage:  python3 second_program.py K LO HI RANK [i/n]    all non-special orbits of so(LO) to so(HI) whose chain has node ranks <= RANK,
                                                        against the exact series through t^(2K);  i/n: part i of n"""
import itertools, sys, time
from fractions import Fraction
from functools import lru_cache
import numpy as np

def signed_perms(r):
    for p in itertools.permutations(range(r)):
        for s in itertools.product((1, -1), repeat=r): yield p, s

def cycles(p, s):
    """det(1 - x w) = product over the cycles of (1 - sign x^length)"""
    r = len(p); seen = [0] * r; out = []
    for i in range(r):
        if seen[i]: continue
        j = i; L = 0; sg = 1
        while not seen[j]: seen[j] = 1; sg *= s[j]; j = p[j]; L += 1
        out.append((L, sg))
    return out

def inv_series(cyc, K):
    c = [0] * (K + 1); c[0] = 1
    for L, sg in cyc:
        for i in range(L, K + 1): c[i] += sg * c[i - L]
    return c

@lru_cache(None)
def node(kind, r, f, B, K, half):
    """all fluxes (doubled), vector multiplet + box (doubled), and the sums over the w that fix m, with even and with odd sign number"""
    vals = [x for x in range(-2 * B, 2 * B + 1) if x % 2 == half]
    M = np.array(list(itertools.product(vals, repeat=r)), dtype=np.int64); n = len(M); V = np.zeros(n, dtype=np.int64)
    for i in range(r):
        for j in range(i + 1, r): V -= 2 * (abs(M[:, i] + M[:, j]) + abs(M[:, i] - M[:, j]))
    if kind == 'c': V -= 4 * abs(M).sum(1)
    if kind == 'b': V -= 2 * abs(M).sum(1)
    V += f * abs(M).sum(1)
    even = np.zeros((n, K + 1), dtype=object); odd = np.zeros((n, K + 1), dtype=object); W = 0
    for p, s in signed_perms(r):
        W += 1; fix = np.ones(n, dtype=bool)
        for i in range(r): fix &= (M[:, p[i]] == s[i] * M[:, i])
        if fix.any(): (odd if sum(x < 0 for x in s) % 2 else even)[fix] += np.array(inv_series(cycles(p, s), K), dtype=object)
    return M, V, even, odd, W

def chain(nodes, K, B=None, half=0, strings=(), grade=None):
    """nodes: (kind, rank, box), kind d, o, c or b.  strings: tuples of positions of d nodes that share one parity.
       grade = (i, q): keep only flux q of the SO(2) node i.  Returns {power of t: coefficient}."""
    B = B or K; label = {i: a for a, st in enumerate(strings) for i in st}; total = {}
    for mask in itertools.product((0, 1), repeat=len(strings)):
        base = None; norm = Fraction(1)
        for i, (k, r, f) in enumerate(nodes):
            M, V, ev, od, W = node(k, r, f, B, K, half)
            if k in 'cbo': C = ev + od; norm /= W
            else: C = od if i in label and mask[label[i]] else ev; norm /= W // 2
            if grade is not None and i == grade[0]:
                sel = (M[:, 0] == 2 * grade[1]); M = M[sel]; V = V[sel]; C = C[sel]
            A, inv = np.unique(np.sort(abs(M), axis=1), axis=0, return_inverse=True); inv = np.asarray(inv).reshape(-1)      # Delta sees |m| only
            CC = np.zeros((len(A), K + 1), dtype=object); np.add.at(CC, inv, C); VV = np.zeros(len(A), dtype=np.int64); VV[inv] = V; M, V, C = A, VV, CC
            if base is None: base, co = V.copy(), C.copy()
            else:
                E = np.zeros((len(Mp), len(M)), dtype=np.int64)
                for a in range(Mp.shape[1]):
                    for b in range(M.shape[1]): E += abs(Mp[:, a][:, None] + M[:, b][None, :]) + abs(Mp[:, a][:, None] - M[:, b][None, :])
                if kp == 'b': E += abs(M).sum(1)[None, :]
                if k == 'b': E += abs(Mp).sum(1)[:, None]
                T = base[:, None] + E; nb = T.min(0); new = np.zeros((len(M), K + 1), dtype=object)
                for e in range(0, 4 * K + 1):
                    jj, ii = np.nonzero((T == nb[None, :] + e).T)
                    if not len(jj): continue
                    if e % 4: raise ArithmeticError('steps of t inside one class of fluxes')
                    s = np.zeros((len(M), K + 1), dtype=object); np.add.at(s, jj, co[ii]); new[:, e // 4:] += s[:, :K + 1 - e // 4]
                out = np.zeros_like(new)
                for x in range(K + 1): out[:, x:] += C[:, [x]] * new[:, :K + 1 - x]
                base, co = nb + V, out
            Mp, kp = M, k
        for j in range(len(base)):
            for x in range(K + 1):
                e = int(base[j]) + 4 * x
                if co[j, x] and e <= 4 * K: total[e] = total.get(e, 0) + co[j, x] * norm
    return {Fraction(e, 2): v / 2 ** len(strings) for e, v in sorted(total.items()) if v}

def even_powers(d, K):
    """{power: coefficient} -> coefficients of t^0, t^2, ..., t^(2K); anything else is an error"""
    assert all(e.denominator == 1 and e % 2 == 0 and e >= 0 and v.denominator == 1 for e, v in d.items())
    return [int(d.get(Fraction(2 * i), 0)) for i in range(K + 1)]

if __name__ == '__main__':
    from jm import hseries, dimorb
    from rule import predicted, text, orbits, show
    K, lo, hi, rank = map(int, sys.argv[1:5]); i, m = map(int, (sys.argv[5] if len(sys.argv) > 5 else '0/1').split('/')); n = bad = 0
    L = [p for N in range(lo, hi + 1) for p in orbits(N) if max(x[1] for x in predicted(p)[1]) <= rank]; L.sort(key=lambda p: dimorb('so', p))
    for p in L[i::m]:
        t0 = time.time(); ns, nodes, strings = predicted(p); h = even_powers(chain(nodes, K, strings=strings), K); e = hseries('so', p, K); n += 1; bad += h != e
        print('so(%d) %s : %s\n   %s %s  %.0fs' % (sum(p), show(p), text(nodes, strings), h, 'agrees with the exact series through t^%d' % (2 * K) if h == e else 'DIFFERS from %s' % e, time.time() - t0), flush=True)
    print('second program, so(%d) to so(%d), node ranks <= %d, part %d of %d: %d orbits, %d differ' % (lo, hi, rank, i, m, n, bad), flush=True)
