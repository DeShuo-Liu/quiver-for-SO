"""A chain of ordinary edges for every nilpotent orbit of so(N): the rule of section 2 of coulomb/new_quivers_summary.

For a partition p of N with column lengths p^T_1 >= p^T_2 >= ..., and n = 2, ..., N-1:
   R(n) = (p_1 - 1)(N - n) - sum_i max(0, N - n - p^T_i),     r_n = floor(R(n)/2),     r_1 = r_N = 0
2 r_n is the number of non-zero eigenvalues of the n x n block of a generic matrix of the orbit (blocks.py).
   f_n = 4 r_n - 2 - 2 r_{n-1} - 2 r_{n+1}                    the number of half-hypers that balances SO(2 r_n)
Node n, if r_n > 0:   f_n >= 0: SO(2 r_n) with f_n half-hypers;   f_n = -2: Sp(r_n) with 2 half-hypers;   f_n = -4: Sp(r_n).
So every node is balanced.  Consecutive nodes are joined by ordinary edges; all fluxes are integers.
SO or O: follow the orthogonal nodes n, n+2, n+4, ... as long as the node between them is an Sp node without a box.  This cuts the
orthogonal nodes into strings.  The string that starts at n = 2, and the string that ends at n = N-2 if f_{N-1} = -4 (also when
r_{N-1} = 0), consist of SO(2r) nodes.  In every other string the nodes are O(2r) and share one parity: the gauge group contains the
elements whose determinants on the nodes of the string are all equal.

usage:  python3 rule.py K ns 5,6,7        all non-special orbits of so(5), so(6), so(7) against the exact series through t^(2K)
        python3 rule.py K s 5,6           the special orbits;    python3 rule.py K ns 17:0/2   the first half of so(17)"""
import sys, time
from jm import partitions, ok, special, transpose, dimorb, hseries
from chainhs import group_hs

def chain(p):
    N = sum(p); cols = transpose(p)
    r = [0] * (N + 1)
    for n in range(2, N): r[n] = ((p[0] - 1) * (N - n) - sum(max(0, N - n - c) for c in cols)) // 2
    f = {n: 4 * r[n] - 2 - 2 * r[n - 1] - 2 * r[n + 1] for n in range(2, N)}
    return N, r, f

def predicted(p):
    """returns the list of n, the nodes (kind, rank, box) and the strings of O nodes (tuples of positions)"""
    N, r, f = chain(p); ns = [n for n in range(2, N) if r[n]]
    assert all(f[n] >= 0 or f[n] in (-2, -4) for n in ns)
    so = [n for n in ns if f[n] >= 0]; par = {x: x for x in so + ['left', 'right']}
    def find(x):
        while par[x] != x: x = par[x]
        return x
    def union(a, b): par[find(a)] = find(b)
    if 2 in so: union(2, 'left')
    for n in so:
        if n + 2 in so and f[n + 1] == -4: union(n, n + 2)
        if n + 2 == N and f[n + 1] == -4: union(n, 'right')
    strings = {}
    for n in so:
        if find(n) not in (find('left'), find('right')): strings.setdefault(find(n), []).append(ns.index(n))
    nodes = [('d', r[n], f[n]) if f[n] >= 0 else ('c', r[n], f[n] + 4) for n in ns]
    return ns, nodes, [tuple(v) for v in strings.values()]

def text(nodes, strings):
    mark = {i: "'" * k for k, st in enumerate(strings) for i in st}; out = []
    for i, (t, r, f) in enumerate(nodes):
        name = 'Sp(%d)' % r if t == 'c' else ('O(%d)%s' % (2 * r, mark[i]) if i in mark else 'SO(%d)' % (2 * r))
        out.append(name + ('[%d]' % f if f else ''))
    return ' - '.join(out)

def orbits(N, which='ns'):
    """partitions of the non-zero orbits of so(N): 'ns' non-special, 's' special, 'all'"""
    return [p for p in partitions(N) if ok('so', p) and p[0] > 1 and (which == 'all' or (which == 's') == special('so', p))]

def show(p): return '(%s)' % ','.join(map(str, p))

if __name__ == '__main__':
    K = int(sys.argv[1]); which = sys.argv[2]; good = bad = 0; t00 = time.time()
    for a in sys.argv[3].split(','):
        a, part = (a.split(':') + ['0/1'])[:2]; i, m = map(int, part.split('/'))
        for p in orbits(int(a), which)[i::m]:
            t0 = time.time(); ns, nodes, strings = predicted(p); assert sum(x[1] for x in nodes) == dimorb('so', p) // 2
            h = group_hs(nodes, strings, K); e = hseries('so', p, K); good += h == e; bad += h != e
            print('so(%s) %s rank %d : %s\n   %s %s%s  %.0fs' % (a, show(p), sum(x[1] for x in nodes), text(nodes, strings), h,
                  'agrees with the exact series through t^%d' % (2 * K) if h == e else 'DIFFERS from', '' if h == e else ' %s' % e, time.time() - t0), flush=True)
    print('N = %s, %s orbits: %d agree through t^%d, %d differ, %.0fs' % (sys.argv[3], {'ns': 'non-special', 's': 'special'}[which], good, 2 * K, bad, time.time() - t00), flush=True)
