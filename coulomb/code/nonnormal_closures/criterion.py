"""When the modification is needed: the reading of the quiver against Kraft and Procesi, for all special orbits of
so(5) to so(13) that are not very even; and closure against normalisation for all orbits of so(5) to so(10)."""
import sys
from osp import series, even
from orbits import normal, closure
from quivers import parts, is_so, special, very_even, chain, cut_nodes, kraft_procesi, show


def orbits(N): return [la for la in parts(N) if is_so(la) and la[0] > 1 and not very_even(la)]


if sys.argv[1] == 'quiver':
    tot = bad = 0
    for N in range(5, 14):
        for la in orbits(N):
            if kraft_procesi(la) and not special(la): print('so(%d)' % N, la, 'is not normal and not special')
            if not special(la): continue
            Q = chain(la)
            b, k = cut_nodes(Q), kraft_procesi(la)
            tot += 1; bad += len(b) != len(k)
            if b or k: print('so(%d)' % N, la, 'cut node', [j+1 for j in b], 'even parts in a row', k, '|', show(Q))
    print('special orbits, not very even:', tot, '| mismatches:', bad)
else:
    N, K = int(sys.argv[1]), int(sys.argv[2])
    for la in orbits(N):
        same = normal(N, la, K) == closure(N, la, K)
        if same == bool(kraft_procesi(la)): print('DISAGREEMENT', N, la)
        if not same: print('so(%d)' % N, la, 'is not normal')
    print('so(%d): %d orbits compared through t^%d' % (N, len(orbits(N)), 2*K))
