"""The 28 currents of SO(2)_u - Sp(1)_n - SO(4)_(m1,m2)[2] - Sp(1)_n' - SO(2)_v built from the abelianised monopole
operators, at a random point modulo a prime.

The scalars U, V of the two SO(2) nodes and the five operators of unit flux on a single node are the entries
M01, M67 and M12, M23, M34, M45, M56 of an antisymmetric 8x8 matrix M; Poisson brackets give the others.
Found: M^2 = 0; M^M is self-dual or anti-self-dual, and the sign of the last term of V_n or of V_n' decides which;
without the entries of row 3 (n+m1 odd) the 7x7 block A has ranks 4, 1, 0 for A, A^2, A^3, so its type is (3,2^2);
without the last terms the brackets do not close.
"""
import random
import sys
from itertools import combinations_with_replacement

p = 2147483629
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
NV, ORD = 12, 3                                         # phi_0..5 and y_0..5 ; Taylor expansions to order 3
mons = [m for d in range(ORD+1) for m in combinations_with_replacement(range(NV), d)]
idx = {m: i for i, m in enumerate(mons)}
pairs = [(i, j, idx[tuple(sorted(a+b))]) for i, a in enumerate(mons) for j, b in enumerate(mons) if len(a)+len(b) <= ORD]


class Jet:
    """Taylor expansion of a function at the random point, modulo p"""
    __slots__ = 'c'

    def __init__(self, c): self.c = c
    def __add__(self, o): return Jet([(a+b) % p for a, b in zip(self.c, lift(o).c)])
    __radd__ = __add__
    def __neg__(self): return Jet([-a % p for a in self.c])
    def __sub__(self, o): return self+(-lift(o))
    def __rsub__(self, o): return lift(o)-self

    def __mul__(self, o):
        if isinstance(o, int): return Jet([a*o % p for a in self.c])
        r = [0]*len(mons)
        a, b = self.c, o.c
        for i, j, k in pairs:
            if a[i] and b[j]: r[k] = (r[k]+a[i]*b[j]) % p
        return Jet(r)
    __rmul__ = __mul__

    def inv(self):
        c0 = pow(self.c[0], p-2, p)
        e = Jet([0]+[-x*c0 % p for x in self.c[1:]])
        r = t = lift(1)
        for _ in range(ORD): t = t*e; r = r+t
        return r*c0

    def __truediv__(self, o): return self*lift(o).inv()

    def d(self, v):
        r = [0]*len(mons)
        for m, i in idx.items():
            if len(m) < ORD:
                t = tuple(sorted(m+(v,))); r[i] = self.c[idx[t]]*t.count(v) % p
        return Jet(r)


def lift(x): return x if isinstance(x, Jet) else Jet([x % p]+[0]*(len(mons)-1))


X = []
for v in range(NV):
    c = [0]*len(mons); c[0] = random.randrange(1, p); c[idx[(v,)]] = 1
    X.append(Jet(c))
U, x, a1, a2, y, V = X[:6]
Y = X[6:]


def pb(f, g):                                           # {phi_a, y_b} = delta_ab y_b
    r = lift(0)
    for a in range(6): r = r+f.d(a)*(Y[a]*g.d(6+a))-(Y[a]*f.d(6+a))*g.d(a)
    return r


# abelian monopoles; every half-hypermultiplet between two nodes is polarised once
W = a1*a1-a2*a2
u_p, u_m = Y[0]*((U+x)*(U-x)), lift(1)/Y[0]
v_p, v_m = Y[5]*((V+y)*(V-y)), lift(1)/Y[5]
n_p, n_m = Y[1]*((U+x)*(a1+x)*(a2+x))/(x*x), lift(1)/Y[1]*((U-x)*(a1-x)*(a2-x))/(x*x)
k_p, k_m = Y[4]*((V+y)*(a1+y)*(a2+y))/(y*y), lift(1)/Y[4]*((V-y)*(a1-y)*(a2-y))/(y*y)
m1p, m1m = Y[2]*((a1+x)*(a1-x)*(a1+y)*(a1-y))*a1/W, lift(1)/Y[2]*a1/W
m2p, m2m = Y[3]*((a2+x)*(a2-x)*(a2+y)*(a2-y))*a2/W, lift(1)/Y[3]*a2/W
half = pow(2, p-2, p)


def simple(s1, s2, t):
    """s1, s2: coefficients of the last terms of V_n, V_n' ; t: relative sign of the two fluxes of SO(4)"""
    return {(1, 2): (u_p+u_m)*half, (2, 3): (n_p+n_m)*half+U*a1*a2/(x*x)*s1, (3, 4): (m1p+m1m+(m2p+m2m)*t)*half,
            (4, 5): (k_p+k_m)*half+V*a1*a2/(y*y)*s2, (5, 6): (v_p+v_m)*half}


def sqrt(a):
    """the smaller square root modulo p (Cipolla), None if there is none"""
    a %= p
    if pow(a, (p-1)//2, p) != 1: return None
    b = next(b for b in range(1, p) if pow(b*b-a, (p-1)//2, p) == p-1)
    w = (b*b-a) % p
    r, q, e = (1, 0), (b, 1), (p+1)//2

    def mul(s, t): return (s[0]*t[0]+s[1]*t[1]*w) % p, (s[0]*t[1]+s[1]*t[0]) % p
    while e:
        if e & 1: r = mul(r, q)
        q = mul(q, q); e >>= 1
    return min(r[0], p-r[0])


def ratio(f, g):
    """the constant f/g if f is proportional to g to first order, else None"""
    l = f.c[0]*pow(g.c[0], p-2, p) % p
    return l if all((f.c[i]-l*g.c[i]) % p == 0 for i in range(1+NV)) else None


def currents(s1, s2, t):
    A, i = simple(s1, s2, t), sqrt(-1)
    M = {(0, 1): U*i, (6, 7): V*i}
    for k in [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]:  # normalise each so that it rotates its neighbour
        g = M[k[0]-1, k[1]-1]
        l = ratio(pb(A[k], pb(A[k], g)), g)
        if l is None: return None
        r = sqrt(-pow(l, p-2, p))
        assert r is not None
        M[k] = A[k]*r
    assert ratio(pb(M[5, 6], pb(M[5, 6], M[6, 7])), M[6, 7]) == p-1
    for d in range(2, 8):
        for i in range(8-d): j = i+d//2; M[i, i+d] = pb(M[i, j], M[j, i+d])
    N = [[0]*8 for _ in range(8)]
    for (i, k), v in M.items(): N[i][k] = v.c[0]; N[k][i] = -v.c[0] % p
    return N


def matmul(A, B): return [[sum(a*b for a, b in zip(r, c)) % p for c in zip(*B)] for r in A]


def rank(A):
    A, r = [q[:] for q in A], 0
    for c in range(len(A[0])):
        q = next((i for i in range(r, len(A)) if A[i][c] % p), None)
        if q is None: continue
        A[r], A[q] = A[q], A[r]
        iv = pow(A[r][c], p-2, p)
        for i in range(r+1, len(A)):
            f = A[i][c]*iv % p
            A[i] = [(s-f*t) % p for s, t in zip(A[i], A[r])]
        r += 1
    return r


def duality(N):
    """+1 or -1 if M^M is self-dual or anti-self-dual, 0 if neither (all 70 components)"""
    from itertools import combinations
    pf = lambda a, b, c, d: (N[a][b]*N[c][d]-N[a][c]*N[b][d]+N[a][d]*N[b][c]) % p
    sgn = lambda q: (-1)**sum(1 for i in range(8) for j in range(i+1, 8) if q[i] > q[j])
    for e in (1, -1):
        if all((pf(*q)-e*sgn(q+r)*pf(*r)) % p == 0 for q in combinations(range(8), 4)
               for r in [tuple(i for i in range(8) if i not in q)]): return e
    return 0


if __name__ == '__main__':
    print('V_n: v+ v- x^4 = (U^2-x^2)(a1^2-x^2)(a2^2-x^2):', (n_p*n_m*(x*x*x*x)-(U*U-x*x)*(a1*a1-x*x)*(a2*a2-x*x)).c[0] == 0)
    for s1 in (1, -1, 0):
        for s2 in (1, -1):
            for t in (1, -1):
                N = currents(s1, s2, t)
                if N is None: print('last terms %2d %2d, SO(4) sign %2d: the brackets do not close' % (s1, s2, t)); continue
                A = [[N[i][j] for j in range(8) if j != 3] for i in range(8) if i != 3]
                A2 = matmul(A, A)
                print('last terms %2d %2d, SO(4) sign %2d: M^2 = 0 %s, M^M %s, ranks of M %d and of A, A^2, A^3 %s' % (
                    s1, s2, t, not any(map(any, matmul(N, N))), {1: 'self-dual', -1: 'anti-self-dual', 0: 'neither'}[duality(N)],
                    rank(N), (rank(A), rank(A2), rank(matmul(A2, A)))))
