"""(3,2^2): which reflections of SO nodes are symmetries of the Coulomb branches of Q and of L?

Through t^8. A reflection is taken as in the usual formula for O(2r), or with the sign (-1)^flux on every Sp(1) node
that sees an odd number of reflected neighbours. Only a symmetry gives the trace of an element of O(8)."""
from itertools import combinations
from osp import fluxes, vec, edge, dress

T, B = 8, 4
Q = [('D', 1, 0), ('C', 1, 0), ('D', 2, 2), ('C', 1, 0), ('D', 1, 0)]
L = [('D', 1, 0), ('C', 1, 1), ('B', 1, 0), ('C', 1, 1), ('D', 1, 0)]


def trace(quiver, reflect=(), sign=lambda m: 0):
    """sum over fluxes of (-1)^sign t^(2 Delta) P, with chi on the reflected nodes"""
    H = [0]*(T+1)

    def rec(i, ms, d):
        if i == len(quiver):
            if d > T: return
            s = [(-1)**sign(ms)]+[0]*T
            for k, m in enumerate(ms):
                p = dress(quiver[k][0], m, T, k in reflect)
                if p is None: return
                s = [sum(s[a]*p[c-a] for a in range(c+1)) for c in range(T+1)]
            for a in range(T+1-d): H[d+a] += int(s[a])
            return
        ty, r, f = quiver[i]
        for m in fluxes(ty, r, B):
            e = vec(ty, m)+f*sum(map(abs, m))
            if i: e += edge(quiver[i-1][0], ms[-1], ty, m)
            if i == len(quiver)-1 and d+e > T: continue
            rec(i+1, ms+[m], d+e)
    rec(0, [], 0)
    return H[::2]


if __name__ == '__main__':
    print('Q: rotation by pi, (-1)^v:', trace(Q, sign=lambda m: m[4][0]))
    for r in (1, 2, 3):
        for R in combinations((0, 2, 4), r):
            odd = [c for c in (1, 3) if ((c-1 in R)+(c+1 in R)) % 2]
            print('Q: reflect nodes', [i+1 for i in R], ' usual formula', trace(Q, R), ' with signs of nodes', [c+1 for c in odd],
                  trace(Q, R, lambda m: sum(m[c][0] for c in odd)))
    print('L: series                         ', trace(L))
    print('L: (-1)^(n+m1)                    ', trace(L, sign=lambda m: m[1][0]+m[2][0]))
    print('L: reflect node 5, usual formula  ', trace(L, (4,)))
