"""The family (2^{2k},1^{N-4k}) of so(N), N >= 4k+1:
   d1 - c1 - d2 - ... - d_k - (N-4k-1 nodes c_k with 2 half-hypers each) - d_k - ... - d2 - c1 - d1,  ordinary edges, integer fluxes.
Checked with the evaluator ospdp.hs against  sum over a_1 >= ... >= a_k >= 0 of dim V_(a_1,a_1,...,a_k,a_k) t^(2(a_1+...+a_k)).
Here d_r = SO(2r), c_r = Sp(r) and [2] is a box of 2 half-hypers.

usage:  python3 family.py N,k,K,B ...      through t^(2K) with fluxes up to B"""
import os, sys, time
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from ospdp import hs
from newquivers_checks import height_two

def quiver(N, k):
    side = []
    for r in range(1, k): side += ['d%d' % r, 'c%d' % r]
    side.append('d%d' % k); m = N - 4 * k - 1; t = side + ['c%d' % k] * m + side[::-1]
    return t, [(i, i + 1) for i in range(len(t) - 1)], [0] * len(side) + [2] * m + [0] * len(side)

if __name__ == '__main__':
    bad = 0
    for a in sys.argv[1:]:
        N, k, K, B = map(int, a.split(',')); t0 = time.time(); t, e, f = quiver(N, k)
        r = hs(t, e, f, N=2 * K, B=B); g = r[0::2] if isinstance(r, list) and not any(r[1::2]) else r; x = height_two(N, k, K); bad += g != x
        print('so(%d) (2^%d%s), k = %d, N %s : %s\n   %s %s through t^%d, fluxes up to %d  %.0fs' % (N, 2 * k, ',1^%d' % (N - 4 * k) if N > 4 * k + 1 else ',1', k, 'odd, non-special' if N % 2 else 'even, special',
              ' - '.join(y + ('[2]' if z else '') for y, z in zip(t, f)), g, 'agrees' if g == x else 'DIFFERS from %s' % x, 2 * K, B, time.time() - t0), flush=True)
    print('%d cases, %d differ' % (len(sys.argv) - 1, bad))
