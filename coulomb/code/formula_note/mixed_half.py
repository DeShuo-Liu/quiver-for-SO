"""u1 - u2 - u3 => c1 - d1: the integer sector and the sector with all five nodes half-odd."""
import sys
from mf import pm, brute, even, odd_part, add
N = int(sys.argv[1]); B = int(sys.argv[2])
nodes = [('u',1),('u',2),('u',3),('c',1),('d',1)]
def D2(a, b, x, s, r):
    a, = a; s, = s; r, = r; X = sum(x)
    return (sum(abs(a - bi) for bi in b) - 2*abs(b[0] - b[1]) + sum(abs(bi - xk) for bi in b for xk in x)
            - 2*(abs(x[0]-x[1]) + abs(x[0]-x[2]) + abs(x[1]-x[2]))
            + sum(pm(2*xk - X, s) for xk in x) - 4*abs(s) + pm(s, r))
Bs = [B, B, B, 2*B+2, 2*B+2]
ci, f1 = brute(nodes, D2, [0]*5, Bs, N); ch, f2 = brute(nodes, D2, [1]*5, Bs, N)
print('N=%d B=%d' % (N, B)); print('  all in Z    ', even(ci), odd_part(ci), f1); print('  all in Z+1/2', even(ch), odd_part(ch), f2)
print('  sum         ', even(add(ci, ch)), ' min F4: [1, 52, 1053, 12376, 100776]', flush=True)
