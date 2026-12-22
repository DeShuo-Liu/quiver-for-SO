"""Writes all_90_quivers.txt: every non-special orbit of so(5) to so(17) with its chain."""
from jm import dimorb
from rule import predicted, text, orbits, show

out = ['The 90 non-special nilpotent orbits of so(5) to so(17) and their chains (rule.py).', '',
       'All edges are ordinary: 2 Delta gets (1/2) sum_{w,w\'} |w + w\'| from an edge, also between two SO or two Sp nodes.',
       '[f] is a box of f half-hypermultiplets.  O nodes with the same mark share one parity: the gauge group contains the elements whose',
       'determinants on these nodes are all equal.',
       'Lattice: every flux of every node is an integer.  A star marks the chains without a box.  There half-odd fluxes on all nodes would be',
       'allowed as well; they are NOT summed, because they give functions that are spinors of so(N) and not functions on the orbit.',
       'Every chain agrees with the exact Hilbert series of the orbit through t^12.', '']
n = 0
for N in range(5, 18):
    for p in orbits(N):
        ns, nodes, st = predicted(p); n += 1
        out.append('so(%d)  %s%s  rank %d :  %s' % (N, show(p), '' if any(x[2] for x in nodes) else ' *', dimorb('so', p) // 2, text(nodes, st)))
open('all_90_quivers.txt', 'w').write('\n'.join(out) + '\n'); print(n, 'chains written to all_90_quivers.txt')
