"""Exact Hilbert series of a nilpotent orbit of so(N) or sp(N): the functions on the orbit, i.e. the normalisation of its closure.
Graded by t^2 per moment-map entry; the lists hold the coefficients of t^0, t^2, t^4, ...

Method: the Jacobson-Morozov resolution of the closure, a vector bundle with fibre g_{>=2} over a flag variety, and the vanishing of
its higher cohomology:  coefficient of t^(2d) = sum over the weights mu of S^d(g_{>=2}) of the signed Weyl dimension of mu.
No quiver enters.  python3 jm.py prints a few known series and the non-special orbits of so(5) to so(13)."""
from collections import Counter

def partitions(n, mx=None):
    mx = mx or n
    if n == 0: yield (); return
    for a in range(min(n, mx), 0, -1):
        for p in partitions(n - a, a): yield (a,) + p

def ok(alg, p):
    """is p the partition of a nilpotent orbit?  so: even parts, sp: odd parts, occur an even number of times"""
    c = Counter(p)
    return all(m % 2 == 0 for a, m in c.items() if (a % 2 == 0) == (alg == 'so'))

def transpose(p): return tuple(sum(1 for a in p if a > i) for i in range(p[0])) if p else ()

def special(alg, p):
    """Collingwood and McGovern, 6.3.7"""
    t = transpose(p)
    return ok('so', t) if alg == 'so' and sum(p) % 2 == 1 else ok('sp', t)

def dimorb(alg, p):
    """complex dimension of the orbit"""
    N = sum(p); t = transpose(p); odd = sum(1 for a in p if a % 2)
    if alg == 'so': return N * (N - 1) // 2 - (sum(a * a for a in t) - odd) // 2
    return N * (N + 1) // 2 - (sum(a * a for a in t) + odd) // 2

def roots(alg, N):
    """positive roots in the orthonormal basis"""
    r = N // 2; R = []
    for i in range(r):
        for j in range(i + 1, r):
            for s in (1, -1):
                v = [0] * r; v[i] = 1; v[j] = s; R.append(tuple(v))
        if alg == 'so' and N % 2 == 1: v = [0] * r; v[i] = 1; R.append(tuple(v))
        if alg == 'sp': v = [0] * r; v[i] = 2; R.append(tuple(v))
    return R

def hseries(alg, p, K):
    N = sum(p); r = N // 2; pos = roots(alg, N)
    h = sorted([a - 1 - 2 * i for a in p for i in range(a)], reverse=True)[:r]          # weights of the sl2 element h
    g2 = [v for v in pos + [tuple(-x for x in v) for v in pos] if sum(x * y for x, y in zip(v, h)) >= 2]
    rho2 = [sum(v[i] for v in pos) for i in range(r)]                                   # 2 rho
    D = [{(0,) * r: 1}] + [{} for _ in range(K)]                                        # weights of S^d(g_{>=2})
    for v in g2:
        for d in range(1, K + 1):
            for m, c in list(D[d - 1].items()):
                q = tuple(a + b for a, b in zip(m, v)); D[d][q] = D[d].get(q, 0) + c
    den = 1
    for v in pos: den *= sum(x * y for x, y in zip(v, rho2))
    out = []
    for d in range(K + 1):
        s = 0
        for m, c in D[d].items():
            w = c; mm = [2 * a + b for a, b in zip(m, rho2)]
            for v in pos:
                w *= sum(x * y for x, y in zip(v, mm))
                if w == 0: break
            s += w
        assert s % den == 0; out.append(s // den)
    return out

if __name__ == '__main__':
    for alg, p, known, name in (('so', (2, 2, 1, 1, 1), [1, 21, 168, 825, 3003], 'minimal orbit of so(7)'),
                                ('so', (2, 2, 2, 2, 1), [1, 36, 621, 6776, 53160], '(2^4,1) of so(9), sum of Weyl dimensions'),
                                ('sp', (2, 1, 1), [1, 10, 35, 84, 165], 'C^4/Z_2')):
        h = hseries(alg, p, 4); print(alg, p, h, name, 'agrees' if h == known else 'DIFFERS')
    for N in range(5, 14):
        print('so(%d), non-special orbits and quaternionic dimensions:' % N,
              [(''.join(map(str, p)), dimorb('so', p) // 2) for p in partitions(N) if ok('so', p) and not special('so', p)])
