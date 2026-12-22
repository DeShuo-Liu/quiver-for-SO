"""Example 6,  u1(a) - u2(b) - u3(x) => c1(sigma) - d1(rho),  in the integer sector and in the sector with all
eight fluxes half-odd, to higher order than the brute force of mixed_half.py reaches.

For fixed x the sum factorises into the tail (a, b) and the leg (sigma, rho), as in mixed.py of the project,
but this is written independently, with every flux stored doubled (an even integer in the integer sector, an
odd integer in the half-odd sector), so that all arithmetic is exact.

    2 Delta = sum_i |a-b_i| - 2|b_1-b_2| + sum_{i,k} |b_i-x_k| - 2 sum_{k<l} |x_k-x_l|
              + sum_k |xi_k +- sigma| - 4|sigma| + |sigma +- rho|,      xi_k = 2 x_k - (x_1+x_2+x_3)

Usage: python3 mixed_fast.py N B      (series through t^N; |a|,|b_i|,|x_k| <= B or B+1/2; |sigma|,|rho| <= 4B+2)
"""
import sys, itertools
import numpy as np

N = int(sys.argv[1]); B = int(sys.argv[2])
F4 = [1, 52, 1053, 12376, 100776, 627912, 3187041, 13748020, 51949755]    # minimal orbit of f4: dim V(k theta), Weyl dimension formula
SO9 = [1, 36, 621, 6776, 53160, 324648, 1628913, 6977828, 26250939]        # orbit (2^4,1) of so9: refs.orbit(9,2,8) of the project

def pm(x, y):
    return abs(x + y) + abs(x - y)

def geom(p, d):
    """multiply the truncated series p by 1/(1 - t^d)"""
    p = p.copy()
    for i in range(d, len(p)):
        p[i] += p[i - d]
    return p

def udress(m):
    """Casimir degrees of the stabiliser of the flux m of a unitary node"""
    degs = []
    for v in set(m):
        degs += list(range(1, m.count(v) + 1))
    return degs

def sector(half):
    s = 1 if half else 0
    vals = [2 * v + s for v in range(-B - s, B + 1)]                 # doubled fluxes of the unitary nodes
    l1 = [(v,) for v in vals]
    l2 = [p for p in itertools.product(vals, repeat=2) if p[0] >= p[1]]
    l3 = [p for p in itertools.product(vals, repeat=3) if p[0] >= p[1] >= p[2]]
    S = 4 * B + 2
    sig = [2 * v + s for v in range(0, S + 1)]                        # sigma >= 0 (Weyl chamber of c1)
    rho = [2 * v + s for v in range(-S - s, S + 1)]
    L = N + 8 * B + 12                                                 # the vector multiplet of u3 lowers the power by at most 8B+8
    # tail: for each b, the series over a, with the dressing of a and b (the vector multiplet of u2 is added below)
    Ab = []
    for b in l2:
        p = np.zeros(L, dtype=object)
        for a in l1:
            e2 = sum(abs(a[0] - bi) for bi in b)
            assert e2 % 2 == 0
            e = e2 // 2
            if e < L: p[e] += 1
        for d in udress(list(b)) + [1]:
            p = geom(p, 2 * d)
        Ab.append(p)
    # leg: for each sigma, the series over rho, with the vector multiplet of c1 and the dressing of both
    Rs = []
    for sg in sig:
        p = np.zeros(L, dtype=object)
        for r in rho:
            e2 = pm(sg, r)
            e = e2 // 2
            if e < L: p[e] += 1
        p = geom(p, 2)                                                # d1
        p = geom(p, 4 if sg == 0 else 2)                              # c1
        Rs.append(p)
    tot = np.zeros(N + 1, dtype=object)
    for x in l3:
        X = sum(x)
        tail = np.zeros(L, dtype=object)
        for b, p in zip(l2, Ab):
            e2 = sum(abs(bi - xk) for bi in b for xk in x) - 2 * abs(b[0] - b[1])     # >= |b_1-b_2| >= 0
            assert e2 % 2 == 0 and e2 >= 0
            e = e2 // 2
            if e < L: tail[e:] += p[:L - e]
        xi = [2 * xk - X for xk in x]                                 # doubled xi_k
        leg = np.zeros(L, dtype=object)
        for sg, p in zip(sig, Rs):
            e2 = sum(pm(k, sg) for k in xi) - 4 * sg
            assert e2 % 2 == 0 and e2 >= 0
            e = e2 // 2
            if e < L: leg[e:] += p[:L - e]
        v2 = -2 * (abs(x[0] - x[1]) + abs(x[0] - x[2]) + abs(x[1] - x[2]))
        off = -v2 // 2                                                # the vector multiplet of u3 lowers the power by off
        big = np.convolve(tail, leg)
        if any(big[:off]): raise SystemExit('negative total power')
        seg = big[off:off + N + 1]
        full = np.zeros(N + 1, dtype=object); full[:len(seg)] = seg
        for d in udress(list(x)):
            full = geom(full, 2 * d)
        tot += full
    return [int(c) for c in tot]

ci = sector(False); ch = sector(True)
ev = lambda c: c[0::2]
od = lambda c: [x for x in c[1::2] if x]
print('u1-u2-u3=>c1-d1   N=%d B=%d' % (N, B))
print('   all in Z      ', ev(ci), 'odd powers', od(ci), ' (2^4,1) of so9:', 'MATCH' if ev(ci) == SO9[:N // 2 + 1] and not od(ci) else 'DIFFERENT')
print('   all in Z+1/2  ', ev(ch), 'odd powers', od(ch))
sm = [x + y for x, y in zip(ev(ci), ev(ch))]
print('   sum           ', sm, ' min F4:', 'MATCH' if sm == F4[:N // 2 + 1] and not od(ci) and not od(ch) else 'DIFFERENT', flush=True)
