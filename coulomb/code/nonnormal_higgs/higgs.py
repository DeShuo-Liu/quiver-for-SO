"""Higgs branch (classical quotient) of the Kraft-Procesi chain [G0] - G1 - G2 - ... of an orbit la of so_N or sp_n, as graded representations.

Gi alternates between O and Sp, dim V_i = rank X^i for X in the orbit, so that the O(n) nodes are the even i for so_N and the odd i for sp_n.
  sector(ty, la, T, tw)       functions invariant under all Sp(k) and SO(n) nodes that change by det under exactly the O(n) nodes i in tw, powers t^0 .. t^T
  graded(ty, n, la, K, tw)    the same as representations of so_N or sp_n at t^0, t^2, .., t^(2K); tw = () is the quotient by the full O(n) groups, that is the closure
  one_node(ty, n, la, K, i)   the two halves of the node O(n) at position i: the part with det = +1, that is SO(n) at this node, and the part with det = -1
"""
from collections import defaultdict
from functools import lru_cache
from orbits import add, associate, branch, modify, rho2, up_to

SEVEN = [('B', 3, (3, 2, 2)), ('B', 4, (5, 2, 2)), ('D', 5, (3, 3, 2, 2)), ('B', 5, (7, 2, 2)), ('B', 5, (3, 2, 2, 2, 2)), ('C', 4, (3, 3, 1, 1)), ('C', 5, (3, 3, 1, 1, 1, 1))]


def ranks(la): return [sum(max(p-i, 0) for p in la) for i in range(la[0])]                  # dim V_0, V_1, ...
def name(ty, n): return 'sp(%d)' % n if ty == 'C' else 'so(%d)' % (2*n+(ty == 'B'))
def is_o(ty, i): return (i % 2 == 0) == (ty != 'C')


def show(ty, la, marks={}):
    return ' - '.join(('[%s]' if i == 0 else '%s')%('O(%d)' % d if is_o(ty, i) else 'Sp(%d)' % (d//2))+marks.get(i, '') for i, d in enumerate(ranks(la)))


@lru_cache(None)
def sector(ty, la, T, tw):
    """ty = 'O' or 'S' is the type of G0"""
    N = sum(la); lp = tuple(x-1 for x in la if x > 1); N1 = sum(lp)
    if not lp: assert not tw; return [{(): 1}]+[{} for _ in range(T)]
    t1 = 'S' if ty == 'O' else 'O'; assert 1 not in tw or t1 == 'O'
    inner = sector(t1, lp, T, tuple(i-1 for i in tw if i > 1)); out = [defaultdict(int) for _ in range(T+1)]
    for mu in up_to(T):
        m = sum(mu)
        if len(mu) > N1: continue
        s, l = modify(ty, N, mu)
        if not s: continue
        b = branch(t1, N1, mu)
        for e in range(T-m+1):
            c = sum(x*inner[e].get(associate(N1, nu) if 1 in tw else nu, 0) for nu, x in b.items())
            if c: out[e+m][l] += s*c
    out = [{l: c for l, c in d.items() if c} for d in out]
    assert all(c > 0 for d in out for c in d.values())
    return out


def graded(ty, n, la, K, tw=()):
    N = sum(la); r = rho2(ty, n); out = []; R = sector('S' if ty == 'C' else 'O', la, 2*K, tw)
    assert not any(R[1::2])
    for d in R[::2]:
        o = defaultdict(int)
        for l, c in d.items():
            if 2*len(l) > N: l = associate(N, l)
            v = list(l)+[0]*(n-len(l)); o[tuple(2*x+y for x, y in zip(v, r))] += c
            if ty == 'D' and v[-1]: v[-1] *= -1; o[tuple(2*x+y for x, y in zip(v, r))] += c
        out.append(dict(o))
    return out


def one_node(ty, n, la, K, i):
    a, b = graded(ty, n, la, K), graded(ty, n, la, K, (i,)); return add((1, a), (1, b)), add((1, a), (-1, b))
