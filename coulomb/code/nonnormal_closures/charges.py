"""The same comparisons with topological charges, at random values of the fugacities modulo a prime.

(a) rule (1) for (3,2^2) with the charges of both SO(2) nodes, through t^12, against the character of the closure;
(b) formula (3) for the five closures up to so(11) with the charge of the first SO(2)."""
import random
import sys
from osp import series, fluxes, vec, edge, dress
from orbits import closure
from quivers import chain, cut_nodes, reflected_nodes

p = 2147483629
random.seed(7)
inv = lambda a: pow(a, p-2, p)
z, w = random.randrange(2, p), random.randrange(2, p)


def rule1(T, modify):
    """direct sum over u, n, (m1,m2), n', v"""
    B, H, S = T//2, [0]*(T+1), {}
    D, C, O = fluxes('D', 1, T//2), fluxes('C', 1, T//2), fluxes('D', 2, T//2)

    def end(n, y):                                      # one Sp(1) and its SO(2), as {exponent: weight}
        d = {}
        for u, in D: e = edge('D', (u,), 'C', (n,)); d[e] = (d.get(e, 0)+pow(y, u, p)) % p
        return d
    left, right = {n: end(n, z) for n, in C}, {n: end(n, w) for n, in C}
    for m in O:
        for n, in C:
            for k, in C:
                e0 = vec('D', m)+2*sum(map(abs, m))+edge('C', (n,), 'D', m)+edge('C', (k,), 'D', m)+vec('C', (n,))+vec('C', (k,))
                if modify and (n+m[0]) % 2: e0 += 2*m.count(0)
                key = (n == 0, k == 0, m.count(0), m[0] == abs(m[1]))
                if key not in S:
                    s = [1]+[0]*T
                    for q in (dress('D', (0,), T), dress('D', (0,), T), dress('C', (n,), T), dress('C', (k,), T), dress('D', m, T)):
                        s = [sum(s[a]*int(q[c-a]) for a in range(c+1)) for c in range(T+1)]
                    S[key] = s
                for e1, x in left[n].items():
                    for e2, y in right[k].items():
                        for a in range(T+1-e0-e1-e2): H[e0+e1+e2+a] = (H[e0+e1+e2+a]+x*y*S[key][a]) % p
    return H[::2]


if __name__ == '__main__':
    c = closure(7, (3, 2, 2), 6, [z, inv(z), w, inv(w), 1, 1, 1], p)
    print('(3,2,2), both charges through t^12: rule (1)', rule1(12, True) == c, '| usual formula', rule1(12, False) == c)
    for la, K in [((3, 2, 2), 5), ((5, 2, 2), 5), ((3, 3, 2, 2), 5), ((3, 2, 2, 2, 2), 5), ((7, 2, 2), 4)]:
        N, Q = sum(la), chain(la)
        j, = cut_nodes(Q)
        G = set(reflected_nodes(Q, j))
        a = series(Q, 2*K, cut=j, eps=1, charge=z, mod=p)
        b = series(Q, 2*K, reflect=G, cut=j, eps=-1, charge=z, mod=p)
        h = [(x+y)*inv(2) % p for x, y in zip(a, b)][::2]
        c = closure(N, la, K, [z, inv(z)]+[1]*(N-2), p)
        print(la, 'charge of the first SO(2) through t^%d: formula (3)' % (2*K), h == c, flush=True)
