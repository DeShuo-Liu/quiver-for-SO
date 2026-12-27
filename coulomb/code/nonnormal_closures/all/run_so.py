"""Quiver side for so(N): H[closure] = H[Q] - H[L] + H[L/sigma] with the chain Q of the orbit, against the closure from the Kraft-Procesi quotient.
Usage: python3 run_so.py formula K N1 N2 ...     every orbit with exactly one step, not very even, through t^(2K)
       python3 run_so.py formula K 17:13,2,2      a single orbit
       python3 run_so.py criterion Nmax           the chain alone (is a string set free by a cut?) against Kraft-Procesi, for all orbits"""
import sys
import time
from orbits import *
from chains import *


def algebra(N): return ('B' if N % 2 else 'D'), N//2


def cut_node(la, x): return sum(la)-sum(1 for p in la if p >= x)


if sys.argv[1] == 'criterion':
    good = tot = 0; chains_ok = 0; cuts = 0
    for N in range(5, int(sys.argv[2])+1):
        ty, n = algebra(N)
        for la in parts(N):
            if not is_so(la) or la[0] == 1 or very_even(ty, la): continue
            Q = chain(la); st = steps(ty, la)
            k, found = freed(N, Q)                               # one cut sets a string free, or not even three do
            tot += 1; good += k in (0, 1) and {m for m, in found} == {cut_node(la, x) for x, y, mu, J in st}
            for x, y, mu, J in st:                               # L with the string reflected is the chain of mu, and the box is x - y
                m = cut_node(la, x); g, L = reflected(N, Q, m); M = chain(mu); cuts += 1
                same = all((L[k][1], L[k][2]) == (M[k][1], M[k][2]+(4 if M[k][0] == 'D' else 0)) if L[k][0] != M[k][0] else L[k] == M[k] for k in L if L[k][1] or M[k][1])
                chains_ok += same and Q[m][2] == x-y
    print('chain criterion = Kraft-Procesi criterion for %d of %d orbits of so(5) to so(%s); chain of mu = L and box = x-y for %d of %d steps' % (good, tot, sys.argv[2], chains_ok, cuts))
else:
    K = int(sys.argv[2]); count = ok = 0
    for a in sys.argv[3:]:
        a, _, one = a.partition(':'); N = int(a); ty, n = algebra(N)
        for la in ([tuple(int(v) for v in one.split(','))] if one else parts(N)):
            if not is_so(la) or la[0] == 1 or very_even(ty, la) or len(steps(ty, la)) != 1: continue
            t = time.time(); (x, y, mu, J), = steps(ty, la); Q = chain(la); m = cut_node(la, x); g, L = reflected(N, Q, m)
            q = average(Q, group(loose(N, Q)), K); o = odd_part(N, Q, m, K); H = [u-v for u, v in zip(q, o)]
            C = dims(ty, n, closure(ty, n, la, K)); first = next((k for k in range(K+1) if o[k]), None); good = H == C and q == dims(ty, n, normal(ty, n, la, K))
            count += 1; ok += good and first is not None
            print('so(%d) %s%s: %s | cut at node %d, reflected %s | first missing %s | equal to the closure through t^%d: %s  %s  %.0fs' % (
                N, la, '' if special(ty, la) else ' (non-special)', show(N, Q, (m,)), m, sorted(g), '%d at t^%d' % (o[first], 2*first) if first is not None else 'above t^%d' % (2*K), 2*K, good, H, time.time()-t), flush=True)
    print('%d of %d closures reproduced beyond the first missing function' % (ok, count))
