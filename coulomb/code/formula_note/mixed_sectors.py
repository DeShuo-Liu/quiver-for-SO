"""u1 - u2 - u3 => c1 - d1: all assignments of Z or Z+1/2 to the five nodes (independent brute force)."""
import sys, itertools
from mf import pm, brute, even, odd_part
N = int(sys.argv[1]); B = int(sys.argv[2])
nodes = [('u',1),('u',2),('u',3),('c',1),('d',1)]
def D2(a, b, x, s, r):
    a, = a; s, = s; r, = r; X = sum(x)
    # with doubled fluxes: xi_k (doubled) = 2*x_k - X, where x_k, X are the doubled values
    return (sum(abs(a - bi) for bi in b) - 2*abs(b[0] - b[1]) + sum(abs(bi - xk) for bi in b for xk in x)
            - 2*(abs(x[0]-x[1]) + abs(x[0]-x[2]) + abs(x[1]-x[2]))
            + sum(pm(2*xk - X, s) for xk in x) - 4*abs(s) + pm(s, r))
Bs = [B, B, B, 2*B+2, 2*B+2]
for sh in itertools.product((0, 1), repeat=5):
    c, fl = brute(nodes, D2, list(sh), Bs, N)
    print(''.join('h' if s else 'Z' for s in sh), even(c) if not fl else fl, ('odd t-powers ' + str(odd_part(c))) if not fl and any(odd_part(c)) else '', flush=True)
