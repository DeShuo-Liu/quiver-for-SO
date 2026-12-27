"""The chain of an orbit of so_N, the cut of the note, and the monopole formula.

Nodes are numbered n = 2,...,N-1 and written {n: (type, r, f)} with type 'D' = SO(2r) and 'C' = Sp(r), box f = number of half-hypermultiplets.
Neighbours are joined by ordinary edges, all fluxes are integers.  SO(2r+1)[f] is written as Sp(r)[f+2] with one more half-hypermultiplet on each
neighbour, which is the same monopole formula; O(2r)[f] is Sp(r)[f+4] or an SO(2r)[f] with a reflection.
"""
from itertools import combinations, product
import numpy as np
from orbits import transpose


def chain(la):
    """the rule of section 2 of coulomb/new_quivers_summary.pdf (code/nonspecial_orbits/rule.py); for special orbits it is the usual chain T_rho[SO(N)]"""
    N = sum(la); T = transpose(la)
    R = lambda n: (la[0]-1)*(N-n)-sum(max(0, N-n-c) for c in T)
    r = {n: R(n)//2 if 2 <= n < N else 0 for n in range(1, N+1)}
    z = {n: n//2-r[n] for n in r}; Q = {}
    for n in range(2, N):
        f = 2*z[n-1]+2*z[n+1]-4*z[n]-(4 if n % 2 else 0)
        Q[n] = ('D', r[n], f) if f >= 0 and r[n] else ('C', r[n], f+4)
    return Q


def strings(N, Q):
    """the SO nodes, grouped: two of them are tied if one Sp node without a box is all that lies between them.
    Second entry True: the string is tied to an end (it contains SO(2) = node 2, or only an Sp node without a box comes after it)"""
    free = lambda n: n in Q and Q[n][0] == 'C' and Q[n][2] == 0
    out = []
    for n in sorted(Q):
        if Q[n][0] != 'D': continue
        if out and out[-1][0][-1] == n-2 and free(n-1): out[-1][0].append(n)
        else: out.append([[n], n == 2])
        if n+2 == N and free(n+1): out[-1][1] = True
    return [(frozenset(s), e) for s, e in out]


def loose(N, Q): return [s for s, e in strings(N, Q) if not e]


def group(gens):
    """all products of the common reflections"""
    S = {frozenset()}
    for g in gens: S |= {s ^ g for s in S}
    return S


def cut(Q, n):
    """one flux of the SO(2r) node n is 0: SO(2r)[f] -> SO(2r-1)[f-2], one more half-hypermultiplet on each neighbour"""
    t, r, f = Q[n]; assert t == 'D' and r and f >= 2
    L = dict(Q); L[n] = ('C', r-1, f)
    for m in (n-1, n+1):
        if m in L: a, b, c = L[m]; L[m] = (a, b, c+2)
    return L


def reflected(N, Q, n):
    """the string that the cut sets free: a reflection of L that Q does not have (None if there is none)"""
    if isinstance(n, int): n = (n,)
    L = Q
    for k in n: L = cut(L, k)
    old = group([s-set(n) for s in loose(N, Q)])
    new = [s for s in loose(N, L) if s not in old]
    return (max(new, key=min), L) if new else (None, L)


def freed(N, Q, most=3):
    """least number of cuts (up to `most`) that sets a string free, with all such cuts; 0 if there is none"""
    nodes = [n for n in sorted(Q) if Q[n][0] == 'D' and Q[n][1] and Q[n][2] >= 2]
    for k in range(1, most+1):
        c = [s for s in combinations(nodes, k) if reflected(N, Q, s)[0]]
        if c: return k, c
    return 0, []


def show(N, Q, marked=()):
    lo = set().union(*loose(N, Q)) if loose(N, Q) else set()
    name = lambda n: ('Sp(%d)' % Q[n][1] if Q[n][0] == 'C' else ('O(%d)' if n in lo else 'SO(%d)') % (2*Q[n][1]))+('[%d]' % Q[n][2] if Q[n][2] else '')
    return ' - '.join(('*%s*' if n in marked else '%s') % name(n) for n in sorted(Q) if Q[n][1])


# --- monopole formula ---------------------------------------------------------------------------------------------------------------------------
def fluxes(t, r, K):
    P = [p for p in product(range(K, -1, -1), repeat=r) if all(p[i] >= p[i+1] for i in range(r-1))]
    if t == 'D': P += [p[:-1]+(-p[-1],) for p in P if r and p[-1]]
    return P


def dressing(t, p, K, reflect):
    """P as a series in t^2; with reflect the trace of the reflection, None if there is no zero flux"""
    a = [abs(x) for x in p]; z = a.count(0); c = [0]*(K+1); c[0] = 1; deg = []
    if reflect and not z: return None
    for v in set(a):
        k = a.count(v)
        deg += [(i, 1) for i in range(1, k+1)] if v else [(2*i, 1) for i in range(1, k)]+[(k, -1 if reflect else 1)] if t == 'D' else [(2*i, 1) for i in range(1, k+1)]
    for d, s in deg:
        for i in range(d, K+1): c[i] += s*c[i-d]
    return c


def table(t, r, f, K, reflect, cache={}):
    key = (t, r, f, K, reflect)
    if key not in cache:
        P = []; C = []
        for p in fluxes(t, r, K):
            c = dressing(t, p, K, reflect)
            if c is not None: P.append(p); C.append(c)
        P = np.array(P, dtype=np.int64).reshape(len(P), r); A = abs(P).sum(1); V = (f-(4 if t == 'C' else 0))*A
        for i in range(r):
            for j in range(i+1, r): V = V-2*(abs(P[:, i]+P[:, j])+abs(P[:, i]-P[:, j]))
        cache[key] = P, V, np.array(C, dtype=object)
    return cache[key]


def monopole(Q, K, reflect=frozenset()):
    """coefficients of t^0, t^2, ..., t^(2K), with the common reflection of the nodes in `reflect` inserted"""
    ns = [n for n in sorted(Q) if Q[n][1]]; P0 = None
    for n in ns:
        t, r, f = Q[n]; P, V, C = table(t, r, f, K, n in reflect)
        if P0 is None: e, c, P0 = V.copy(), C.copy(), P; continue
        E = np.zeros((len(P0), len(P)), dtype=np.int64)
        for i in range(P0.shape[1]):
            for j in range(r): E += abs(P0[:, i, None]+P[None, :, j])+abs(P0[:, i, None]-P[None, :, j])
        E += e[:, None]; lo = E.min(0); new = np.zeros((len(P), K+1), dtype=object)
        for j in range(len(P)):
            for i in np.nonzero(E[:, j]-lo[j] <= 2*K)[0]:
                d = int(E[i, j]-lo[j]); assert d % 2 == 0
                new[j, d//2:] += c[i, :K+1-d//2]
        c = np.zeros_like(new)
        for x in range(K+1): c[:, x:] += C[:, [x]]*new[:, :K+1-x]
        e, P0 = lo+V, P
    assert e.min() >= 0
    H = [0]*(K+1)
    for j in np.nonzero(e <= 2*K)[0]:
        d = int(e[j]); assert d % 2 == 0
        for x in range(K+1-d//2): H[x+d//2] += c[j, x]
    return [int(x) for x in H]


def average(Q, S, K, extra=frozenset()):
    """average over the group S of reflections, with one more reflection inserted"""
    H = [sum(v) for v in zip(*[monopole(Q, K, s ^ extra) for s in S])]
    assert not any(x % len(S) for x in H)
    return [x//len(S) for x in H]


def odd_part(N, Q, n, K):
    """H[L]-H[L/sigma] = 1/2 (H[L]-H[L with sigma inserted]) for the cut at the node(s) n"""
    n = (n,) if isinstance(n, int) else tuple(n)
    g, L = reflected(N, Q, n); S = group([s-set(n) for s in loose(N, Q)])
    d = [a-b for a, b in zip(average(L, S, K), average(L, S, K, g))]
    assert not any(x % 2 for x in d)
    return [x//2 for x in d]
