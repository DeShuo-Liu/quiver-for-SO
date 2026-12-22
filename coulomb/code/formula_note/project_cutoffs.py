"""Cutoff stability, with the evaluator of the project (coulomb/code/ospdp.py), of two series that the
brute-force script examples.py reaches at one cutoff only:
  - the so(11) relative of Example 5:  d1 - c1 - d2 - c2[b0] - b2 ~ d2 - c1 - d1   (integer fluxes)
  - Example 5 itself, d1 - c1 - d2 ~ d2 - c1 - d1, in both sectors, to higher order than the brute force reaches
The series is printed as coefficients of t^0, t^2, t^4, ...  (t^2 <-> Delta = 1)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # coulomb/code
from ospdp import hs

def ev(r):
    """ospdp.hs returns the coefficients of t^0, t^1, ..., t^N, or a flagged tuple / None.
    Keep the even powers; refuse a series with an odd power."""
    if not isinstance(r, list): return r
    assert not any(r[1::2]), 'odd powers of t'
    return r[0::2]

T11 = [1, 55, 1474, 25233, 310970, 2965710]
t = ['d1', 'c1', 'd2', 'c2', 'b2', 'd2', 'c1', 'd1']
e = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5, 1, 'nz'), (5, 6), (6, 7)]
f = [0, 0, 0, 1, 0, 0, 0, 0]
print('d1-c1-d2-c2[b0]-b2~d2-c1-d1, integer fluxes; target (2^4,1^3) of so11:', T11[:4])
for B in (3, 4, 5):
    r = ev(hs(t, e, f, N=6, B=B))
    print('   B=%d' % B, r, 'MATCH' if r == T11[:4] else 'DIFFERENT', flush=True)

T9 = [1, 36, 621, 6776, 53160, 324648, 1628913, 6977828, 26250939]          # refs.orbit(9, 2, 8) of the project
F4 = [1, 52, 1053, 12376, 100776, 627912, 3187041, 13748020, 51949755]       # dim V(k theta) of f4, Weyl dimension formula
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 16          # order in t for the second quiver
T9 = T9[:NN // 2 + 1]; F4 = F4[:NN // 2 + 1]
t = ['d1', 'c1', 'd2', 'd2', 'c1', 'd1']
e = [(0, 1), (1, 2), (2, 3, 1, 'nz'), (3, 4), (4, 5)]
print('d1-c1-d2~d2-c1-d1; targets (2^4,1) of so9:', T9, ' and min F4:', F4)
for B in (7, 8, 9, 10):
    ri = ev(hs(t, e, None, N=NN, B=B)); rh = ev(hs(t, e, None, N=NN, B=B, shifts=[0.5] * 6))
    s = [x + y for x, y in zip(ri, rh)] if isinstance(ri, list) and isinstance(rh, list) else None
    print('   B=%d  all in Z' % B, ri, 'MATCH so9' if ri == T9 else 'DIFFERENT from so9')
    print('        all in Z+1/2', rh)
    print('        sum', s, 'MATCH F4' if s == F4 else 'DIFFERENT from F4', flush=True)
