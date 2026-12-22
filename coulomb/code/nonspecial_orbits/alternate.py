"""Which chains can be written with orthogonal and symplectic nodes alternating, as in a theory with half-hypermultiplets in the
bifundamental of SO x Sp?  Two ways to read a node differently change nothing in the formula, term by term:

   Sp(r)[2]  = SO(2r+1), if each neighbour gives up one half-hyper:  V(SO(2r+1)) = V(Sp(r)) + 2 sum|m|, same Weyl chamber and Casimirs,
               and the zero weight of SO(2r+1) adds sum|n| to an ordinary edge with a node of flux n
   O(2r)[f]  = Sp(r)[f+4], for an O node whose parity is not shared:  V(O(2r)) = V(Sp(r)) + 4 sum|m|, same Weyl chamber and Casimirs

All readings of every chain are tried.  A chain passes if in one of them orthogonal and symplectic nodes alternate and no box is negative.
If none passes, an ordinary edge between two nodes of the same type remains.  All orbits of so(5) to so(17).  For the special orbits of
so(5) to so(11) the alternating reading is also summed and compared with the exact series through t^8."""
import collections, itertools
from jm import special, hseries
from chainhs import group_hs
from rule import predicted, orbits, show

def readings(nodes, strings):
    """for every node a list of (type 'O' or 'S', kind, box, half-hypers taken from each neighbour)"""
    own = {st[0] for st in strings if len(st) == 1}; out = []
    for i, (t, r, f) in enumerate(nodes):
        if t == 'c': out.append([('S', 'c', f, 0)] + ([('O', 'b', 0, 1)] if f == 2 else []))
        elif i in own: out.append([('O', 'o', f, 0), ('S', 'c', f + 4, 0), ('O', 'b', f + 2, 1)])
        else: out.append([('O', 'd', f, 0)])
    return out

def alternating(nodes, strings):
    R = readings(nodes, strings); n = len(nodes)
    for first in (0, 1):
        for ch in itertools.product(*[[x for x in R[i] if (x[0] == 'O') == ((i + first) % 2 == 0)] for i in range(n)]):
            box = [ch[i][2] - sum(ch[j][3] for j in (i - 1, i + 1) if 0 <= j < n) for i in range(n)]
            if min(box) >= 0: return [(ch[i][1], nodes[i][1], box[i]) for i in range(n)]
    return None

if __name__ == '__main__':
    c = collections.Counter(); ex = []; summed = bad = 0
    for N in range(5, 18):
        for p in orbits(N, 'all'):
            ns, nodes, st = predicted(p); a = alternating(nodes, st); sp = special('so', p); c[sp, a is not None] += 1
            if sp != (a is not None): ex.append(show(p))
            if a and N <= 11:
                h = group_hs(a, [s for s in st if len(s) > 1], 4); summed += 1; bad += h != hseries('so', p, 4)
    for sp in (True, False): print('%-12s orbits: %3d chains can be written with orthogonal and symplectic nodes alternating, %3d cannot' % ('special' if sp else 'non-special', c[sp, True], c[sp, False]))
    print('so the chain alternates exactly for the special orbits' if not ex else 'exceptions: %s' % ex)
    print('alternating reading of the special orbits of so(5) to so(11) summed: %d orbits, %d differ from the exact series through t^8' % (summed, bad))
