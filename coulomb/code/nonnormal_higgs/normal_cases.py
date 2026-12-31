"""Bad nodes in the chains of normal closures.  Every missing part p < la[0] of the right parity (odd for so, even for sp) gives an Sp(k) node with exactly 2k flavours, so with SO(n)
instead of O(n) at the O nodes next to it there are two cones.  For normal closures the reflection fixes every point where the cones meet:
  (closure of la) - (part with det = -1) = functions on the intersection, all with sign +, and in most cases this is the closure of a lower orbit.
usage: normal_cases.py K B2 C2 ..."""
import sys
from higgs import *
from orbits import add, allowed, closure, dims, parts, steps, very_even

K = int(sys.argv[1])
for A in sys.argv[2:]:
    ty, n = A[0], int(A[1:]); Ps = [la for la in parts(2*n+(ty == 'B')) if allowed(ty, la)]; C = {la: closure(ty, n, la, K) for la in Ps}
    for la in Ps:
        if la[0] == 1 or very_even(ty, la): continue
        for p in range(1, la[0]):
            if is_o(ty, p) or p in la: continue
            S = tuple(i for i in (p-1, p+1) if 1 <= i < la[0]); D = add((1, C[la]), (-1, graded(ty, n, la, K, S)))
            sign = all(c > 0 for d in D for c in d.values()); split = any(y < p < x for x, y, mu, J in steps(ty, la)); hit = [nu for nu in Ps if C[nu] == D and nu != la]
            print('%s %s: node Sp(%d) at position %d, %s, intersection %s%s' % (name(ty, n), la, ranks(la)[p]//2, p, 'non-normal, both signs occur' if split else 'all signs +',
                  dims(ty, n, D) if not split else '', ' = closure of %s' % (hit[0],) if hit else ' (differs from the closure of %s only at higher order)' % (la,) if D == C[la] else ''))
            assert sign != split
