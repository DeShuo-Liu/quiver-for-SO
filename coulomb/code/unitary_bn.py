"""Row 13 of coulomb/new_quivers_summary: the balanced unitary quiver of shape B_n for (2^{2k},1^{N-4k}) of so(N), N = 2n+1,
   u_1 - u_2 - ... - u_{2k}[1] - u_{2k} - ... - u_{2k} => u_k          (n nodes; the box is on node number 2k, for N = 4k+1 on the last node u_k)
The double edge adds sum |2 m_i - q_j| to 2 Delta, m on the long node.  Two programs: hs below, and ospdp.py.  All fluxes are integers.
For N = 4k+1 half-odd fluxes on all long nodes are allowed too.  They are not summed; the last lines show what they would add.  About two minutes."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, 'nonspecial_orbits')]
from collections import Counter
from jm import hseries
import ospdp

def points(r, B):
    """non-increasing integer r-tuples with |m_i| <= B and sum |m_i| <= B + 2"""
    def rec(k, top, rem):
        if k == 0: yield (); return
        for v in range(min(top, rem), -min(B, rem) - 1, -1):
            for w in rec(k - 1, v, rem - abs(v)): yield (v,) + w
    return rec(r, B, B + 2)

def dressing(m, K):
    p = [1] + [0] * K
    for q in Counter(m).values():
        for j in range(1, q + 1):
            for i in range(j, K + 1): p[i] += p[i - j]
    return p

def hs(ranks, box, K, B):
    """coefficients of t^0, t^2, ..., t^(2K)"""
    M = 2 * K; cur = None
    for i, r in enumerate(ranks):
        new = []
        for m in points(r, B):
            e = -2 * sum(abs(m[a] - m[b]) for a in range(r) for b in range(a)) + box[i] * sum(map(abs, m)); acc = {}
            if cur is None: acc[0] = [1] + [0] * M
            else:
                L = 2 if i == len(ranks) - 1 else 1
                for q, lo, p in cur:
                    w = lo + sum(abs(L * x - y) for x in q for y in m); t = acc.setdefault(w, [0] * (M + 1))
                    for z, v in enumerate(p): t[z] += v
            lo = min(acc); tot = [0] * (M + 1)
            for x, p in acc.items():
                for z in range(M + 1 - (x - lo)): tot[z + x - lo] += p[z]
            c = dressing(m, K); out = [0] * (M + 1)
            for z, v in enumerate(tot):
                if v:
                    for j in range((M - z) // 2 + 1): out[z + 2 * j] += v * c[j]
            new.append((m, lo + e, out))
        cur = new
    H = [0] * (M + 1)
    for m, lo, p in cur:
        assert lo >= 0
        for z in range(M + 1 - lo): H[z + lo] += p[z]
    assert not any(H[1::2])
    return H[0::2]

def quiver(N, k):
    n = (N - 1) // 2; box = [0] * n; box[2 * k - 1] = 1
    return [min(i, 2 * k) for i in range(1, n)] + [k], box

def second(N, k, K, B, half=False):
    r, box = quiver(N, k); n = len(r); E = [(i, i + 1, 1, 'uu') for i in range(n - 2)] + [(n - 2, n - 1, 2, 'uu')]
    return list(ospdp.hs(['u%d' % x for x in r], E, box, N=K, B=B, Bs=[B] * (n - 1) + [2 * B], shifts=[.5] * (n - 1) + [0] if half else None))

if __name__ == '__main__':
    good = tot = 0
    for N, k, K in ((9, 2, 5), (11, 2, 5), (13, 3, 4), (15, 3, 4), (17, 4, 4), (19, 4, 4)):
        t = time.time(); r, box = quiver(N, k); h = hs(r, box, K, 2 * K); ok = h == list(hseries('so', (2,) * (2 * k) + (1,) * (N - 4 * k), K)); good += ok; tot += 1
        print('so(%d) (2^%d,1^%d): %s' % (N, 2 * k, N - 4 * k, ' - '.join('u%d%s' % (x, '[1]' if b else '') for x, b in zip(r[:-1], box)) + ' => u%d%s' % (r[-1], '[1]' if box[-1] else '')))
        print('   %s %s through t^%d  %.0fs' % (h, 'agrees with the exact series' if ok else 'DIFFERS', 2 * K, time.time() - t), flush=True)
    print('second program (ospdp.py)')
    for N, k, K, B in ((9, 2, 8, 5), (11, 2, 8, 4), (13, 3, 8, 4), (15, 3, 8, 4), (17, 4, 6, 3)):
        h = second(N, k, K, B); ok = h[0::2] == list(hseries('so', (2,) * (2 * k) + (1,) * (N - 4 * k), K // 2)) and not any(h[1::2]); good += ok; tot += 1
        print('   so(%d) (2^%d,1^%d): %s %s through t^%d' % (N, 2 * k, N - 4 * k, h[0::2], 'agrees' if ok else 'DIFFERS', K), flush=True)
        if N == 4 * k + 1: print('      half-odd fluxes on the long nodes would add, for t^0, t^1, t^2, ...: %s' % second(N, k, K, B, True), flush=True)
    print('%d of %d agree' % (good, tot))
