"""Independent brute-force monopole formula, written from the formulas of the summary note
(not from coulomb/code/ospdp.py).  Fluxes are stored doubled (integers), and 2*Delta is homogeneous of
degree one in the fluxes, so  D2(doubled fluxes) = 4*Delta  exactly.

brute(nodes, D2, shifts, Bs, N) -> coefficients of t^0..t^N  (t^2 <-> Delta = 1)
   nodes  : list of (type, rank), type in 'd','b','c','u'
   D2     : function of the flux tuples (one tuple per node) returning 2*Delta
   shifts : 0 (fluxes in Z) or 1 (fluxes in Z+1/2) for each node
   Bs     : flux cutoff for each node
"""
import itertools
from collections import defaultdict

def pm(x, y):
    return abs(x + y) + abs(x - y)

def lattice(tp, k, B, half):
    """Weyl chamber, doubled fluxes."""
    if tp == 'u':
        vals = [2 * v + (1 if half else 0) for v in range(-B, B + 1 - (1 if half else 0))]
        return [p for p in itertools.product(vals, repeat=k) if all(p[i] >= p[i + 1] for i in range(k - 1))]
    vals = [2 * v + (1 if half else 0) for v in range(0, B + 1)]
    out = []
    for p in itertools.product(vals, repeat=k):
        if all(p[i] >= p[i + 1] for i in range(k - 1)):
            out.append(p)
            if tp == 'd' and p[-1] > 0:
                out.append(p[:-1] + (-p[-1],))
    return out

def casimirs(tp, m):
    """Casimir degrees of the stabiliser of the flux m."""
    degs = []
    if tp == 'u':
        for v in set(m):
            degs += list(range(1, m.count(v) + 1))
        return tuple(sorted(degs))
    a = [abs(x) for x in m]
    for v in set(a):
        r = a.count(v)
        if v != 0:
            degs += list(range(1, r + 1))            # U(r)
        elif tp == 'd':
            degs += [2 * j for j in range(1, r)] + [r]   # SO(2r): 2,4,..,2r-2 and the Pfaffian r
        else:
            degs += [2 * j for j in range(1, r + 1)]     # SO(2r+1), Sp(r): 2,4,..,2r
    return tuple(sorted(degs))

def V(tp, m):
    k = len(m)
    if tp == 'u':
        return -2 * sum(abs(m[i] - m[j]) for i in range(k) for j in range(i + 1, k))
    v = -2 * sum(pm(m[i], m[j]) for i in range(k) for j in range(i + 1, k))
    if tp == 'b':
        v -= 2 * sum(abs(x) for x in m)
    if tp == 'c':
        v -= 4 * sum(abs(x) for x in m)
    return v

def A(m):
    """sum of |m_i|: one half-hypermultiplet in the vector / fundamental."""
    return sum(abs(x) for x in m)

def brute(nodes, D2, shifts, Bs, N):
    lats = [lattice(tp, k, B, s) for (tp, k), B, s in zip(nodes, Bs, shifts)]
    cas = [{m: casimirs(tp, m) for m in lat} for (tp, k), lat in zip(nodes, lats)]
    counts = defaultdict(int)
    odd = False
    neg = False
    for ms in itertools.product(*lats):
        x = D2(*ms)                      # = 4*Delta
        if x > 2 * N:
            continue
        if x < 0:
            neg = True
            continue
        if x & 1:
            odd = True
            continue
        key = (x // 2,) + tuple(sorted(sum((cas[i][m] for i, m in enumerate(ms)), ())))
        counts[key] += 1
    out = [0] * (N + 1)
    for key, c in counts.items():
        e, degs = key[0], key[1:]
        ser = [0] * (N + 1)
        ser[e] = c
        for d in degs:
            for i in range(2 * d, N + 1):
                ser[i] += ser[i - 2 * d]
        out = [a + b for a, b in zip(out, ser)]
    flags = []
    if odd: flags.append('2Delta not an integer at some flux')
    if neg: flags.append('negative 2Delta at some flux')
    return out, flags

def brute_minus(nodes, D2, refl, Bs, N):
    """The integer sector with a reflection inserted on every node listed in refl (nodes of type 'd'): only fluxes whose
    last entry vanishes on these nodes contribute, and there the Casimir of degree r of a block of r zeros, the Pfaffian,
    gives 1/(1 + t^(2r)) instead of 1/(1 - t^(2r)).  The average with brute(...) is the sum with one parity shared by refl."""
    lats = [[m for m in lattice(tp, k, B, 0) if i not in refl or m[-1] == 0] for i, ((tp, k), B) in enumerate(zip(nodes, Bs))]
    out = [0] * (N + 1)
    for ms in itertools.product(*lats):
        x = D2(*ms)                      # = 4*Delta, a multiple of 2 on integer fluxes
        if x > 2 * N:
            continue
        ser = [0] * (N + 1); ser[x // 2] = 1
        for i, m in enumerate(ms):
            degs = list(casimirs(nodes[i][0], m))
            if i in refl:
                r = m.count(0); degs.remove(r)
                for j in range(2 * r, N + 1):
                    ser[j] -= ser[j - 2 * r]
            for d in degs:
                for j in range(2 * d, N + 1):
                    ser[j] += ser[j - 2 * d]
        out = [a + b for a, b in zip(out, ser)]
    return out, []

def even(c):
    return c[0::2]
def odd_part(c):
    return c[1::2]
def add(*cs):
    return [sum(x) for x in zip(*cs)]
