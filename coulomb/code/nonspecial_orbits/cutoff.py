"""Raising the flux cutoff changes nothing.  All terms of the sum are positive, so an agreement at a small cutoff could hide missing terms.
Non-special orbits of so(5) to so(13): cutoff 3 against 6 through t^6.  Four members of the family: cutoff 4 against 7 through t^8."""
import time
from chainhs import chain_hs, group_hs
from rule import predicted, orbits, show

t0 = time.time(); n = bad = 0
for N in range(5, 14):
    for p in orbits(N):
        ns, nodes, st = predicted(p); a = group_hs(nodes, st, 3, 3); b = group_hs(nodes, st, 3, 6); n += 1; bad += a != b
        if a != b: print('so(%d) %s changes: %s %s' % (N, show(p), a, b))
print('so(5) to so(13): %d non-special orbits, cutoff 3 against 6 through t^6: %d change  %.0fs' % (n, bad, time.time() - t0), flush=True)
for N, k in ((13, 3), (15, 3), (17, 4), (19, 4)):
    side = [x for r in range(1, k) for x in (('d', r, 0), ('c', r, 0))] + [('d', k, 0)]; nodes = side + [('c', k, 2)] * (N - 4 * k - 1) + side[::-1]
    a = chain_hs(nodes, 4, 4); b = chain_hs(nodes, 4, 7)
    print('so(%d), k = %d, cutoff 4 against 7 through t^8: %s  %s  %.0fs' % (N, k, 'the same' if a == b else 'DIFFERENT', b, time.time() - t0), flush=True)
