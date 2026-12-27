"""Orbit side.  For every orbit of the given algebras: closure (Kraft-Procesi quotient) against the normalisation and, if there is a step, against
normalisation - odd functions on the double cover of the orbit below.  All comparisons are between graded representations, not only dimensions.
Usage: python3 run_orbits.py K B3 D5 C4 ...            all orbits, through t^(2K)
       python3 run_orbits.py K C8:5,5,3,3 ...           single orbits"""
import sys
import time
from orbits import *


def compare(ty, n, la, K):
    C, N, st = closure(ty, n, la, K), normal(ty, n, la, K), steps(ty, la)
    D = add((1, N), *[(-1, odd(ty, n, mu, J, K)) for x, y, mu, J in st])
    first = next((k for k in range(K+1) if N[k] != C[k]), None)
    return st, C == N, C == D, first, add((1, N), (-1, C))


if __name__ == '__main__':
    K = int(sys.argv[1])
    for a in sys.argv[2:]:
        a, _, one = a.partition(':'); ty, n = a[0], int(a[1:]); N = 2*n+(ty == 'B'); name = ('sp(%d)' % n) if ty == 'C' else 'so(%d)' % N
        t = time.time(); normal_ok = normal_all = bad_ok = bad_all = 0; double = []
        for la in ([tuple(int(x) for x in one.split(','))] if one else parts(N)):
            if not allowed(ty, la) or la[0] == 1 or very_even(ty, la): continue
            st, same, diff, first, lost = compare(ty, n, la, K)
            if not st: normal_all += 1; normal_ok += same; continue
            if len(st) > 1: double.append(la); continue
            bad_all += 1; bad_ok += diff
            print('  %s %s%s -> %s: closure = normalisation - odd functions: %s, first missing: %s' % (name, la, '' if special(ty, la) else ' (non-special)', st[0][2], diff,
                  '%d at t^%d' % (dims(ty, n, lost)[first], 2*first) if first is not None else 'above t^%d' % (2*K)), flush=True)
        print('%s through t^%d: %d of %d normal closures agree with the normalisation, %d of %d non-normal ones with the formula%s, %.0fs' % (
            name, 2*K, normal_ok, normal_all, bad_ok, bad_all, ', two steps: %s' % double if double else '', time.time()-t), flush=True)
