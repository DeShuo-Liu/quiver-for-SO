"""Formula (2) of the note as one direct sum over the fluxes of Q, with no use of L:  P -> P (1 - 1/2 (1-t^(2z)) (1-chi)),  chi = prod (1-t^(2j))/(1+t^(2j)).
(3,2^2) of so(7):  SO(2) - Sp(1) - SO(4)[2] - Sp(1) - SO(2),  z = zeros on SO(4), j = zeros on the last SO(2).
(3^2,1^2) of sp(4), quiver no. 2 of the list, fluxes a, b on the pair Sp(1)=Sp(1) and c on the third Sp(1):  z = zeros among a+-b, j = zeros among a+-c.
Usage: python3 one_sum.py K"""
import sys
from collections import defaultdict
from fractions import Fraction
from orbits import closure, dims, normal
K = int(sys.argv[1])
pm = lambda x, y: abs(x+y)+abs(x-y)


def mul(*f):
    r = [1]+[0]*K
    for g in f: r = [sum(r[i]*g[k-i] for i in range(k+1)) for k in range(K+1)]
    return r


def geo(d, s=1): return [s**(k//d) if k % d == 0 else 0 for k in range(K+1)]              # 1/(1 - s t^(2d)), coefficients of t^0, t^2, ...
def one(d, s): return [(k == 0)+s*(k == d) for k in range(K+1)]                            # 1 + s t^(2d)
def sp1(a): return geo(1) if a else geo(2)


def so4(m):
    a, b = abs(m[0]), abs(m[1])
    return mul(geo(2), geo(2)) if a == b == 0 else mul(geo(1), geo(2)) if a == b else mul(geo(1), geo(1))


def factor(z, j):
    if z == 0: return geo(K+1)
    chi = mul(one(j, -1), geo(j, -1)) if j else [0]*(K+1)
    u = mul(one(z, -1), [x-y for x, y in zip(geo(K+1), chi)])
    return [x-Fraction(y, 2) for x, y in zip(geo(K+1), u)]


def result(name, H, H0, ty, n, la):
    print('%s through t^%d: with the factor %s = closure: %s, without it %s = normalisation: %s' % (
        name, 2*K, [int(x) for x in H], H == dims(ty, n, closure(ty, n, la, K)), [int(x) for x in H0], H0 == dims(ty, n, normal(ty, n, la, K))), flush=True)


def tail(m, vals, pos):
    """Sp(1) - SO(2) next to an SO(4) with fluxes m: {(exponent, zeros on the SO(2)): dressing}"""
    d = defaultdict(lambda: [0]*(K+1))
    for n in pos:
        for v in vals:
            key = pm(n, m[0])+pm(n, m[1])+pm(n, v)-4*n, int(v == 0)
            d[key] = [x+y for x, y in zip(d[key], mul(sp1(n), geo(1)))]
    return d


B = 2*K; vals = range(-B, B+1); pos = range(B+1); H, H0 = [0]*(K+1), [0]*(K+1)
for m in ((x, y) for x in pos for y in vals if abs(y) <= x):
    T = tail(m, vals, pos); z = m.count(0)
    for (e, _), p in T.items():
        for (f, j), q in T.items():
            d = e+f+2*abs(m[0])+2*abs(m[1])-2*pm(*m)
            if d > 2*K: continue
            w = mul([0]*(d//2)+geo(K+1)[:K+1-d//2], p, q, so4(m))
            H0 = [x+y for x, y in zip(H0, w)]; H = [x+y for x, y in zip(H, mul(w, factor(z, j)))]
result('so(7) (3,2,2)', H, H0, 'B', 3, (3, 2, 2))

H, H0 = [0]*(K+1), [0]*(K+1)
for odd in (0, 1):                                                                         # all fluxes integer, or all half-odd; the variables are 2 x flux
    vals = [x for x in range(-2*K-1, 2*K+2) if x % 2 == odd]; pos = [x for x in vals if x >= 0]
    M = [(x, y) for x in pos for y in vals if abs(y) <= x]; T = {}
    for m in M:
        T[m] = defaultdict(lambda: [0]*(K+1))
        for (e, _), p in tail(m, vals, pos).items(): T[m][e] = [x+y for x, y in zip(T[m][e], p)]
    low = {m: min(T[m]) for m in M}; link = {(m, x): pm(m[0], x)+pm(m[1], x) for m in M for x in pos}
    for m in M:
        for q in M:
            for a in pos:
                for b in pos:
                    for c in pos:
                        d = link[m, a]+2*pm(a, b)+link[q, b]+link[m, c]+link[q, c]-4*(a+b+c)-2*pm(*m)-2*pm(*q)
                        if d+low[m]+low[q] > 4*K: continue
                        w = mul(so4(m), so4(q), sp1(a), sp1(b), sp1(c)); g = mul(w, factor([a+b, a-b].count(0), [a+c, a-c].count(0)))
                        for e, u in T[m].items():
                            for f, v in T[q].items():
                                k = d+e+f
                                if k > 4*K: continue
                                assert k % 4 == 0
                                s = mul([0]*(k//4)+geo(K+1)[:K+1-k//4], u, v)
                                H0 = [x+y for x, y in zip(H0, mul(s, w))]; H = [x+y for x, y in zip(H, mul(s, g))]
result('sp(4) (3,3,1,1)', H, H0, 'C', 4, (3, 3, 1, 1))
