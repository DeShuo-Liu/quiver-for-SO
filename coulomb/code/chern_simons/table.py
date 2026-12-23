"""The table of section 2b of coulomb/new_quivers_summary: every quiver against the exact series of its orbit, all fluxes integer.
Through t^12 for the 17 orbits;  (4,4,1) of so(9) through t^20 and with a larger flux cutoff.  About four minutes with 4 processes."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'nonspecial_orbits')]
from multiprocessing import Pool
from brane import pick, largest, special
from csm_quiver import hilbert, text
from jm import hseries

def job(a):
    n, k, K = a; lam = largest(2 * n + 1, 2 * k); q = pick(n, k); t = time.time()
    h = hilbert(q, K); return 2 * n + 1, lam, K, text(q), h, h == list(hseries('so', lam, K)), time.time() - t

if __name__ == '__main__':
    todo = [(4, 2, 10)] + [(n, k, 6) for n in range(2, 9) for k in range(1, n + 1) if not special(largest(2 * n + 1, 2 * k))] + [(9, 1, 6)]
    good = 0
    with Pool(4) as p:
        for N, lam, K, q, h, ok, dt in p.imap(job, todo):
            good += ok; print('so(%d) (%s)\n   %s\n   %s %s through t^%d  %.0fs' % (N, ','.join(map(str, lam)), q, h, 'agrees with the exact series' if ok else 'DIFFERS', 2 * K, dt), flush=True)
    q = pick(4, 2); print('(4,4,1), flux cutoff raised from 7 to 10: the series through t^14 %s' % ('does not change' if hilbert(q, 7, B=10) == hilbert(q, 7) else 'CHANGES'))
    print('%d of %d agree' % (good, len(todo)))
