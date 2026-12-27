"""Formulas (2) and (3) of the note for one closure, against the closure itself.

Usage: python3 general_rule.py 3,2,2,2,2 8   (partition, K: through t^(2K))
"""
import sys
from osp import series, even, average
from orbits import normal, closure
from quivers import chain, cut_nodes, reflected_nodes, quiver_L, lower, show


def modified(Q, j, G, T):
    """formula (3): dressing factor P * 1/2 [ 1 + t^(2z) + (1 - t^(2z)) prod chi ]"""
    return average(series(Q, T, cut=j, eps=1), series(Q, T, reflect=G, cut=j, eps=-1))


if __name__ == '__main__':
    la, K = tuple(int(x) for x in sys.argv[1].split(',')), int(sys.argv[2])
    N, T, mu = sum(la), 2*K, lower(la)
    Q = chain(la)
    j, = cut_nodes(Q)
    assert j == next(i for i, x in enumerate(Q) if x[2])            # the first node with a box
    G, L = set(reflected_nodes(Q, j)), quiver_L(Q, j)
    q, l = series(Q, T), series(L, T)
    lo = average(l, series(L, T, reflect=G))
    h, c = even(modified(Q, j, G, T)), closure(N, la, K)
    out = ['so(%d) %s: %s | cut node %d, reflected nodes %s' % (N, la, show(Q), j+1, sorted(g+1 for g in G)),
           '   P     %s = normalisation: %s' % (even(q), even(q) == normal(N, la, K)),
           '   P~    %s = closure through t^%d: %s' % (h, T, h == c),
           '   (2) gives the same: %s | L_O = closure of %s: %s' % ([x-y+z for x, y, z in zip(even(q), even(l), even(lo))] == h, mu, even(lo) == normal(N, mu, K))]
    print('\n'.join(out), flush=True)
