"""A pair Sp(r)_k ~ SO(2R)_{-2k} joined by a twisted half-hypermultiplet: the superconformal index, flux by flux, in the limit that keeps
the branch of section 2b of coulomb/new_quivers_summary.  The derivation is in section 9 of coulomb/monopole_formula_lattice.

The index counts H^(2(Delta-R_C)) C^(2(Delta-R_H)), and the limit is H -> 0.  Nothing is assumed about the two fluxes (m;n): the bare monopole
carries the power cost(m,n) of H, which can be negative, and the gauge integral is done on a grid with every mode that can bring the
total power of H down to 0 or below, massive modes and W-bosons included.  Two half-hypermultiplets of flavour can be added on each node.
The rule to be tested:  no negative power of H;  the power 0 comes only from fluxes that are equal up to zeros and signs, and it is
C^(2k sum|m_i|) times the dressing factor of SO(2R) if R <= r, of Sp(r) if R > r.   It should hold if |2(r-R)+1| <= 2k.
The second table does the same for the copy that the quivers leave out, all fluxes half-odd:  for r = R the same rule holds, and for
different ranks nothing has the power 0, so there the copy would not change the branch."""
import itertools
import numpy as np
from collections import Counter

def roots(m, typ):
    """sum of |alpha(m)| over the positive roots"""
    return sum(abs(m[i] - m[j]) + abs(m[i] + m[j]) for i in range(len(m)) for j in range(i)) + (2 * sum(map(abs, m)) if typ == 'c' else 0)

def cost(m, n):
    """power of H of the bare monopole"""
    return sum(abs(x - y) + abs(x + y) for x in m for y in n) - roots(m, 'c') - roots(n, 'd')

def by_layers(m, n):
    """the same number as the integral of F^2 - (2(r-R)+1) F,  F(x) = #{|m_i| > x} - #{|n_j| > x}"""
    a = 2 * (len(m) - len(n)) + 1; F = [sum(abs(v) > x for v in m) - sum(abs(v) > x for v in n) for x in range(int(max(map(abs, m + n))))]
    return sum(f * f - a * f for f in F)

def weyl(m, typ):
    """order of the stabiliser of m in the Weyl group"""
    o = 1
    for v, q in Counter(map(abs, m)).items():
        for j in range(1, q + 1): o *= j
        if not v: o *= 2 ** (q if typ == 'c' else q - 1)
    return o

def dressing(m, typ, K):
    d = []
    for v, q in Counter(map(abs, m)).items(): d += [2 * j for j in range(1, q + 1)] if v else [4 * j for j in range(1, q + (typ == 'c'))] + ([2 * q] if typ == 'd' else [])
    s = [1] + [0] * K
    for e in d:
        for i in range(e, K + 1): s[i] += s[i - e]
    return s

def integral(m, n, k, K, flavour):
    """gauge integral for the orders H^0..H^h of the modes, h = -cost(m,n), and C^0..C^K;  returns an array [order of H][order of C]"""
    r, R = len(m), len(n); h = int(-cost(m, n)); B = max(map(abs, m + n)); N = int(2 * k * B) + K + 2 * r + h + 1        # larger than every charge
    g = np.exp(2j * np.pi * np.arange(N) / N); out = np.zeros((h + 1, K + 1), complex)
    for first in g:                                                                                        # one slice of the grid at a time
        x = [np.full((1,) * (r + R - 1), first)] + list(np.meshgrid(*([g] * (r + R - 1)), indexing='ij', sparse=True)); z, w = x[:r], x[r:]; f = m + n
        S = np.zeros((h + 1, K + 1) + (N,) * (r + R - 1), complex); S[0, 0] = 1
        for i in range(r): S[0, 0] *= z[i] ** int(2 * k * m[i])
        for j in range(R): S[0, 0] *= w[j] ** int(-2 * k * n[j])
        def boson(y, a, b):
            for p in range(a, h + 1):
                for q in range(b, K + 1): S[p, q] += y * S[p - a, q - b]
        def fermion(y, a, b):
            for p in range(h, a - 1, -1):
                for q in range(K, b - 1, -1): S[p, q] -= y * S[p - a, q - b]
        def vector(u, fl, typ):
            for i in range(len(u)):
                for s in (1, -1):
                    for j in range(i):
                        for e in (1, -1): q = int(abs(fl[i] + s * fl[j])); fermion((u[i] * u[j] ** s) ** e, q, q)
                    if typ == 'c': q = int(abs(2 * fl[i])); fermion(u[i] ** (2 * s), q, q)
        vector(z, m, 'c'); vector(w, n, 'd')
        for i, j, a, b in itertools.product(range(r), range(R), (1, -1), (1, -1)):                          # twisted half-hyper
            q = int(abs(a * m[i] + b * n[j])); y = z[i] ** a * w[j] ** b
            for l in range(q, h + 1, 2): boson(y, l, l + 1); fermion(y, l + 2, l + 1)
        for v, fl in list(zip(z, m)) + list(zip(w, n)):                                                     # flavour: ordinary half-hypers
            for a in (1, -1):
                for l in range(int(abs(fl)), h, 2):
                    for _ in range(flavour): boson(v ** a, l + 1, l); fermion(v ** a, l + 1, l + 2)
        out += S.reshape(h + 1, K + 1, -1).sum(-1)
    out /= N ** (r + R) * weyl(m, 'c') * weyl(n, 'd'); assert abs(out.imag).max() < 1e-6 and abs(out.real - out.real.round()).max() < 1e-4, (m, n, out)
    return out.real.round().astype(int)

def fluxes(r, B, typ):
    for m in itertools.combinations_with_replacement(range(B, -1, -1) if B == int(B) else [B - i for i in range(int(B) + 1)], r):
        yield m
        if typ == 'd' and m[-1]: yield m[:-1] + (-m[-1],)

if __name__ == '__main__':
    tot = bad = 0
    for r, R in itertools.product(range(1, 5), repeat=2):
        for m in fluxes(r, 3, 'c'):
            for n in fluxes(R, 3, 'd'): tot += 1; bad += cost(m, n) != by_layers(m, n)
    print('power of H of the bare monopole = integral of F^2 - (2(r-R)+1) F: %d flux pairs, %d mismatches' % (tot, bad))
    cases = [(1, 1, 1, 3, 6, 2), (1, 1, 2, 2, 8, 2), (2, 2, 1, 2, 8, 0), (2, 2, 2, 1, 8, 0), (1, 2, 1, 2, 6, 2), (1, 2, 2, 2, 8, 2), (2, 1, 2, 3, 8, 2), (2, 1, 3, 2, 12, 2),
             (2, 3, 1, 1, 6, 0), (3, 2, 2, 1, 4, 0), (1, 3, 2, 1, 6, 0), (3, 1, 3, 1, 8, 0), (2, 1, 1, 2, 6, 2), None,
             (1, 1, 1, 2.5, 6, 0), (1, 1, 2, 1.5, 8, 0), (2, 2, 1, 1.5, 8, 0), (2, 2, 2, 0.5, 8, 0), (1, 2, 1, 1.5, 6, 0), (1, 2, 2, 1.5, 8, 0), (2, 3, 1, 0.5, 6, 0), (2, 1, 3, 1.5, 12, 0), (3, 2, 3, 0.5, 6, 0)]
    for case in cases:
        if case is None: print('half-odd fluxes, not summed in section 2b'); continue
        r, R, k, B, K, fl = case; a = 2 * (r - R) + 1; done = equal = negative = below = wrong = zero = 0
        for m in fluxes(r, B, 'c'):
            for n in fluxes(R, B, 'd'):
                c = cost(m, n)
                if c > 0: continue                                                                          # only positive powers of H
                s = min(r, R); same = sorted(map(abs, m)) == sorted(list(map(abs, n)) + [0] * (r - s)) if R <= r else sorted(map(abs, n)) == sorted(list(m) + [0] * (R - s))
                I = integral(m, n, k, K, fl); done += 1; equal += same; negative += c < 0; below += bool(I[:-1].any()); zero += bool(I[-1].any())
                P = dressing(n if R <= r else m, 'd' if R <= r else 'c', K); lead = int(2 * k * sum(m))
                wrong += list(I[-1]) != ([0] * lead + P)[:K + 1] if same else bool(I[-1].any())
        print('Sp(%d)_%d ~ SO(%d)_%d, |2(r-R)+1| = %d %s 2k = %d: %d flux pairs up to %s, %d equal, %d with a negative power for the bare monopole;  total power below 0: %d;  power 0: %d pairs, %d not as in the rule'
              % (r, k, 2 * R, -2 * k, abs(a), '<=' if abs(a) <= 2 * k else '>', 2 * k, done, B, equal, negative, below, zero, wrong), flush=True)
