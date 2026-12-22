"""Identities of sections 3, 4 and 6 of monopole_formula_lattice, checked on random fluxes.

Everything is exact: fluxes are Fractions (integers or half-odd integers).
The edge is computed from its definition  (1/2) sum_{w in W_X} sum_{w' in W_Y} |kappa*w + w'|.
Usage: python3 identities.py [number of random samples, default 20000]
"""
import sys, random, itertools
from fractions import Fraction as Fr
from mf import V as V2, casimirs

random.seed(20261220)
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
H = Fr(1, 2)

def pm(x, y):
    return abs(x + y) + abs(x - y)

def A(m):
    return sum(abs(x) for x in m)

def V(tp, m):
    """vector multiplet; mf.V is homogeneous of degree one, so it can be used on Fractions directly."""
    return V2(tp, tuple(m))

def weights(tp, m):
    if tp == 'u':
        return list(m)
    w = [s * x for x in m for s in (1, -1)]
    if tp == 'b':
        w.append(Fr(0))
    return w

def E(tpX, m, tpY, n, kappa=1):
    """edge from its definition; X is the long node when kappa = 2."""
    return sum(abs(kappa * w + w2) for w in weights(tpX, m) for w2 in weights(tpY, n)) / 2

def red(m, n):
    """reduced edge: the normal rule without the zero weights."""
    return sum(pm(x, y) for x in m for y in n)

def rnd(k, half=None, top=6):
    """random flux of rank k: integer, half-odd, or either (half=None)."""
    if half is None:
        half = random.random() < 0.5
    return tuple(Fr(random.randint(-top, top)) + (H if half else 0) for _ in range(k))

def check(name, f, samples=None):
    bad = 0
    n = samples or NS
    for _ in range(n):
        if not f():
            bad += 1
    print('%-88s %7d samples, %d mismatches' % (name, n, bad))
    return bad

total = 0

# ---- section 1 / 3: notation and closed forms ------------------------------------------------------
def f():
    x, = rnd(1); y, = rnd(1)
    return pm(x, y) == 2 * max(abs(x), abs(y))
total += check('|x +- y| = 2 max(|x|,|y|)', f)

def f():
    k = random.randint(1, 3); l = random.randint(1, 3); kap = random.choice([1, 2, 3])
    tx = random.choice('dbc'); ty = random.choice('dbc')
    m = rnd(k); n = rnd(l)
    zx = 1 if tx == 'b' else 0; zy = 1 if ty == 'b' else 0
    return E(tx, m, ty, n, kap) == sum(pm(kap * a, b) for a in m for b in n) + zx * A(n) + kap * zy * A(m)
total += check('E_kappa(X=>Y) = sum|kappa m_i +- n_j| + z_X A(n) + kappa z_Y A(m)', f)

# ---- section 3: the double edge as a fold ----------------------------------------------------------
def f():
    k = random.randint(1, 3); l = random.randint(1, 2)
    tx = random.choice('dbc'); ty = random.choice('dc')
    m = rnd(k); nu = rnd(l); n = tuple(2 * x for x in nu)
    return 2 * E(tx, m, ty, nu, 1) == E(tx, m, ty, n, 2) and 2 * V(ty, nu) == V(ty, n)
total += check('fold: 2 E_1(m,nu) = E_2(m,2nu) and 2 V(nu) = V(2nu)', f)

# ---- section 4: remark on rule 5 --------------------------------------------------------------------
def f():
    k = random.randint(1, 3); p = rnd(k, half=True)
    return sum(pm(x, H) for x in p) == 2 * A(p) and E('d', p, 'd', (H,), 1) == 2 * A(p)
total += check('box c1 on d_k = node d1 frozen at u = 1/2 (half-odd p): sum|p_i +- 1/2| = 2A(p)', f)

def f():
    k = random.randint(1, 3); p = rnd(k, half=False)
    return E('d', p, 'd', (Fr(0),), 1) == 2 * A(p)
total += check('box c1 on d_k = node d1 frozen at u = 0 (integer p)', f)

# ---- section 6: b1 and the long c1 --------------------------------------------------------------------
def f():
    N, = rnd(1); u, = rnd(1, half=False); n, = rnd(1, half=False); T = 2 * N
    return (V('b', (T,)) == V('c', (N,)) and red((T,), (u,)) == E('c', (N,), 'd', (u,), 2)
            and E('b', (T,), 'c', (n,), 1) == E('c', (N,), 'c', (n,), 2) + abs(n)
            and casimirs('b', (T,)) == casimirs('c', (N,)))
total += check('b1(T=2N) with reduced edges = long c1(N); normal b1-c1 = double edge + one box b0', f)

def ex3(a, n1, T, n2, N, u):
    return (-4 * abs(n1) - 2 * abs(T) - 4 * abs(n2) - 4 * abs(N) + abs(n1) + abs(n2)
            + pm(n1, a) + (pm(T, n1) + abs(n1)) + (pm(T, n2) + abs(n2)) + pm(2 * N, n2) + pm(2 * N, u))
def f():
    a, = rnd(1, False); n1, = rnd(1, False); T, = rnd(1, False); n2, = rnd(1, False); N, = rnd(1); u, = rnd(1, False)
    chain = (V('b', (n1,)) + V('b', (T,)) + V('b', (n2,)) + V('b', (2 * N,))
             + red((a,), (n1,)) + red((n1,), (T,)) + red((T,), (n2,)) + red((n2,), (2 * N,)) + red((2 * N,), (u,)))
    other = (V('c', (n1,)) + abs(n1) + E('d', (a,), 'c', (n1,)) + V('b', (T,)) + E('b', (T,), 'c', (n1,))
             + E('b', (T,), 'c', (n2,)) + V('c', (n2,)) + V('b', (2 * N,)) + E('b', (2 * N,), 'c', (n2,)) + red((2 * N,), (u,)))
    return ex3(a, n1, T, n2, N, u) == chain == other
total += check('Example 3 = d1~b1~b1~b1~b1~d1 = d1-c1[b0]-b1-c1-b1~d1, term by term', f)

# ---- section 6: this fails for k >= 2, and b_k as c_k with two boxes -------------------------------------
def f():
    k = random.randint(2, 4); N = rnd(k); T = tuple(2 * x for x in N)
    return V('b', T) == V('c', N) + V('d', N)
total += check('V_bk(2N) = V_ck(N) + V_dk(N), k = 2,3,4', f)

def f():
    k = random.randint(1, 4); m = tuple(abs(x) for x in rnd(k, False))
    m = tuple(sorted(m, reverse=True))
    mm = tuple(int(2 * x) for x in m)
    return V('b', m) == V('c', m) + 2 * A(m) and casimirs('b', mm) == casimirs('c', mm)
total += check('V_bk = V_ck + 2A, and b_k, c_k have the same factor P', f)

def f():
    k = random.randint(1, 3); s = rnd(k, False); T = rnd(k, False); q = rnd(k, False)
    lhs = V('c', s) + E('b', T, 'c', s) + V('b', T) + red(T, q) + V('d', q)
    rhs = (V('c', s) + A(s)) + sum(pm(x, y) for x in s for y in T) + (V('c', T) + 2 * A(T)) + E('c', T, 'd', q) + V('d', q)
    return lhs == rhs
total += check("c_k - b_k ~ d_k  =  c_k[+b0] - c'_k[2 b0] - d_k", f)

# ---- section 6: the reduced edge as a fold -----------------------------------------------------------
def f():
    k = random.randint(1, 3); T = rnd(k, False); q = rnd(k, False)
    ok = True
    for s in (T, q):
        ok = ok and V('c', s) + E('b', T, 'c', s) + A(s) + E('c', s, 'd', q) == red(T, q)
    return ok
total += check('b_k(T) - c_k(s)[b0] - d_k(q) at s = T and at s = q gives the reduced edge', f)

# ---- section 6: the normal edge between two d2 -----------------------------------------------------
def f():
    half = random.random() < 0.5
    p = rnd(2, half); q = rnd(2, half)
    Pp, Pm = (p[0] + p[1]) / 2, (p[0] - p[1]) / 2
    Qp, Qm = (q[0] + q[1]) / 2, (q[0] - q[1]) / 2
    eight = sum(abs(Pp + e1 * Pm + e2 * Qp + e3 * Qm) for e1 in (1, -1) for e2 in (1, -1) for e3 in (1, -1))
    sixteen = sum(abs(e0 * Pp + e1 * Pm + e2 * Qp + e3 * Qm) for e0 in (1, -1) for e1 in (1, -1) for e2 in (1, -1) for e3 in (1, -1))
    return red(p, q) == eight == sixteen / 2
total += check('d2 - d2: sum|p_i +- q_j| = eight terms |P+ +- P- +- Q+ +- Q-| = half of (2,2,2,2)', f)

# ---- section 6: the mixed edge and d3 ---------------------------------------------------------------
def f():
    half = random.random() < 0.5
    x = rnd(3, half); sg, = rnd(1, half)
    X = sum(x); y = tuple(xk - X / 2 for xk in x)
    mixed = sum(pm(2 * xk - X, sg) for xk in x)
    xi_half = all((2 * xk - X).denominator == 2 for xk in x)
    return mixed == E('d', y, 'c', (sg,), 2) and xi_half == half
total += check('mixed edge = double edge d3(y) => c1 with y = x - (x1+x2+x3)/2; xi half-odd iff x is', f)

# the map x -> y is a bijection from Z^3 onto Z^3 u (Z+1/2)^3: check on a box
R = 4
img = set()
for x in itertools.product(range(-3 * R, 3 * R + 1), repeat=3):
    X = sum(x); y = tuple(Fr(xk) - Fr(X, 2) for xk in x)
    assert len({v.denominator for v in y}) == 1
    img.add(y)
want = set(itertools.product([Fr(v) for v in range(-R, R + 1)], repeat=3)) | \
       set(itertools.product([Fr(v) + H for v in range(-R, R)], repeat=3))
missing = len(want - img)
print('%-88s %7d points,  %d missing' % ('x -> y maps Z^3 onto Z^3 u (Z+1/2)^3 (all y with |y_k| <= %d)' % R, len(want), missing))
total += missing

# ---- Example 6: two sectors with the double edge = one lattice with the mixed edge ----------------------
def ex6(a, b, x, s, r, edge):
    return (sum(abs(a - y) for y in b) - 2 * abs(b[0] - b[1]) + sum(abs(y - z) for y in b for z in x)
            - 2 * (abs(x[0] - x[1]) + abs(x[0] - x[2]) + abs(x[1] - x[2])) + edge(x, s) - 4 * abs(s) + pm(s, r))
double = lambda x, s: sum(pm(2 * z, s) for z in x)
mixed = lambda x, s: sum(pm(2 * z - sum(x), s) for z in x)
Q = Fr(1, 4)
def f():
    """(a,b,x) all in Z + c with c = 0, 1/2, 1/4 or 3/4 go one to one to (a,b,x) - Y with Y = x1+x2+x3: integers for c = 0, 1/2, half-odd for c = 1/4, 3/4"""
    c = random.choice([0, H, Q, 3 * Q]); a, *b_x = [v + c for v in rnd(6, False)]; b, x = b_x[:2], b_x[2:]
    s, = rnd(1); r, = rnd(1); Y = sum(x); back = [v - Y for v in [a] + b + x]; X = sum(back[3:])
    return (all(v.denominator == (1 if c in (0, H) else 2) for v in back) and [v - X / 2 for v in back] == [a] + b + x
            and ex6(a, b, x, s, r, double) == ex6(back[0], back[1:3], back[3:], s, r, mixed))
total += check('Example 6: double edge on Z u (Z+1/2), Z+1/4 u Z+3/4 = mixed edge on Z, Z+1/2', f)

print('TOTAL mismatches: %d' % total)
