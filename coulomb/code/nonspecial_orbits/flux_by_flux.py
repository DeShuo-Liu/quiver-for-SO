"""The lattice tested flux by flux.  The flux m of the first SO(2) node of a chain is a topological charge and should be the weight along
e_1 of so(N).  For every value q of that flux:
   left    the monopole sum of second_program.py with m = q fixed
   right   the exact series of the orbit graded by e_1:  sum over the highest weights of (multiplicity in t) x (number of weights with e_1 = q)
A missing or an extra piece of the lattice would show at once in one of the charges.

usage:  python3 flux_by_flux.py K LO HI RANK [i/n]"""
import sys, time
from functools import lru_cache
from math import comb
from jm import roots, hseries, dimorb
from rule import predicted, text, orbits, show
from second_program import chain, even_powers

def dominant(N, v):
    """v = 2(mu + rho): sign of the reflection that makes it dominant, and the dominant vector (0 if v is singular)"""
    w = list(v); r = len(w); s = 1
    for i in range(r):
        for j in range(r - 1 - i):
            if abs(w[j]) < abs(w[j + 1]): w[j], w[j + 1] = w[j + 1], w[j]; s = -s
    neg = sum(x < 0 for x in w); a = [abs(x) for x in w]
    if len(set(a)) < r or (N % 2 and 0 in a): return 0, None
    if N % 2: s *= (-1) ** neg
    elif neg % 2: a[-1] = -a[-1]
    return s, tuple(a)

@lru_cache(None)
def e1_weights(N, lam2):
    """{q: number of weights with e_1 = q} for the representation with 2(lambda + rho) = lam2 (Weyl formula specialised on the other directions)"""
    r = N // 2; pos = roots('so', N); rho2 = [sum(v[i] for v in pos) for i in range(r)]; sub = [v for v in pos if v[0] == 0]; den = 1; num = {}
    for v in sub: den *= sum(a * b for a, b in zip(v, rho2))
    for i in range(r):
        for sg in (1, -1):
            rest = list(lam2[:i] + lam2[i + 1:]); d = (-1) ** i
            if N % 2: d *= sg
            elif sg == -1 and r > 1: rest[-1] = -rest[-1]
            w = [sg * lam2[i]] + rest
            for v in sub: d *= sum(a * b for a, b in zip(v, w))
            assert d % den == 0 and (w[0] - rho2[0]) % 2 == 0
            q = (w[0] - rho2[0]) // 2; num[q] = num.get(q, 0) + d // den
    q = max(num); low = min(num); out = {}                     # divide by (1 - 1/z)^(N-2), the roots with e_1 = 1
    while q >= low:
        c = num.get(q, 0)
        if c:
            out[q] = c
            for j in range(1, N - 1): num[q - j] = num.get(q - j, 0) - c * (-1) ** j * comb(N - 2, j)
        q -= 1
    return out

def graded_exact(p, K):
    N = sum(p); r = N // 2; pos = roots('so', N); rho2 = [sum(v[i] for v in pos) for i in range(r)]
    h = sorted([a - 1 - 2 * i for a in p for i in range(a)], reverse=True)[:r]
    g2 = [v for v in pos + [tuple(-x for x in v) for v in pos] if sum(x * y for x, y in zip(v, h)) >= 2]
    D = [{(0,) * r: 1}] + [{} for _ in range(K)]; res = []
    for v in g2:
        for d in range(1, K + 1):
            for m, c in list(D[d - 1].items()):
                q = tuple(a + b for a, b in zip(m, v)); D[d][q] = D[d].get(q, 0) + c
    for d in range(K + 1):
        mult = {}; out = {}
        for m, c in D[d].items():
            s, w = dominant(N, [2 * a + b for a, b in zip(m, rho2)])
            if s: mult[w] = mult.get(w, 0) + s * c
        assert all(c >= 0 for c in mult.values())
        for w, c in mult.items():
            if c:
                for q, x in e1_weights(N, w).items(): out[q] = out.get(q, 0) + c * x
        res.append(out)
    assert [sum(x.values()) for x in res] == hseries('so', p, K)
    return res

if __name__ == '__main__':
    K, lo, hi, rank = map(int, sys.argv[1:5]); i, m = map(int, (sys.argv[5] if len(sys.argv) > 5 else '0/1').split('/')); n = bad = 0
    L = [p for N in range(lo, hi + 1) for p in orbits(N) if max(x[1] for x in predicted(p)[1]) <= rank]; L.sort(key=lambda p: dimorb('so', p))
    for p in L[i::m]:
        t0 = time.time(); ns, nodes, strings = predicted(p); ex = graded_exact(p, K); good = True
        print('so(%d) %s : %s' % (sum(p), show(p), text(nodes, strings)))
        for q in range(K + 2):
            a = even_powers(chain(nodes, K, K + 1, strings=strings, grade=(0, q)), K); b = [ex[d].get(q, 0) for d in range(K + 1)]; good &= a == b
            print('   flux %d of the first SO(2): %s%s' % (q, a, '' if a == b else '   exact %s' % b))
        n += 1; bad += not good
        print('   every flux %s, through t^%d  %.0fs' % ('agrees' if good else 'DOES NOT AGREE', 2 * K, time.time() - t0), flush=True)
    print('flux by flux, so(%d) to so(%d), node ranks <= %d, part %d of %d: %d orbits, %d differ' % (lo, hi, rank, i, m, n, bad), flush=True)
