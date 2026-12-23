"""Nilpotent orbits of so(N): closure order, minimal degenerations and their transverse slices.

python3 orbits.py          checks everything for N = 5..17 and writes slices.txt (seconds)
python3 orbits.py 22       the same checks up to another N, writes nothing

An orbit is a partition of N whose even parts have even multiplicity.  A partition with even parts only is two orbits of SO(N).
A slice is (letter, k, copies): ('A',3,1) = A_3, ('A',3,2) = 2A_3, ('b',2,1) = b_2, ...
Reference: H. Kraft, C. Procesi, Comment. Math. Helv. 57 (1982) 539-602."""
import sys, os, re
from collections import Counter
from itertools import permutations

HERE = os.path.dirname(os.path.abspath(__file__))

def partitions(n, largest=None):
    largest = n if largest is None else largest
    if n == 0: yield (); return
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k): yield (k,) + rest
def orthogonal(p): return all(k % 2 or v % 2 == 0 for k, v in Counter(p).items())
def symplectic(p): return all(k % 2 == 0 or v % 2 == 0 for k, v in Counter(p).items())
def transpose(p): return tuple(sum(x > i for x in p) for i in range(p[0]))
def very_even(p): return all(x % 2 == 0 for x in p)
def special(p): return (orthogonal if sum(p) % 2 else symplectic)(transpose(p))
def dominates(p, q):
    s = 0
    for i in range(max(len(p), len(q))):
        s += (p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
        if s < 0: return False
    return True
def dimension(p):
    """quaternionic dimension of the orbit"""
    n = sum(p); return (n * (n - 1) - sum(x * x for x in transpose(p)) + sum(x % 2 for x in p)) // 4
def covers(N):
    """the partitions, and all pairs p > q with no partition in between"""
    P = [p for p in partitions(N) if orthogonal(p)]; below = {p: [q for q in P if q != p and dominates(p, q)] for p in P}
    return P, [(p, q) for p in P for q in below[p] if not any(q in below[r] for r in below[p] if r != q)]

def slice_by_reduction(p, q):
    """the procedure of Kraft and Procesi: remove common rows and columns, then look up what is left.
    Every removed column exchanges orthogonal (eps = 1) and symplectic (eps = -1)."""
    p, q, eps = list(p), list(q), 1
    while p[0] == q[0]: p.pop(0); q.pop(0)
    while len(p) == len(q): p = [x - 1 for x in p if x > 1]; q = [x - 1 for x in q if x > 1]; eps = -eps
    p, q, n = tuple(p), tuple(q), sum(p); h = n // 2; ones = lambda k: (1,) * k
    if eps == -1:
        if (p, q) == ((2,), (1, 1)): return 'A', 1, 1
        if n >= 4 and (p, q) == ((n,), (n - 2, 2)): return 'D', h + 1, 1
        if n % 4 == 2 and (p, q) == ((h, h), (h - 1, h - 1, 2)): return 'A', h - 2, 1
        if n >= 4 and (p, q) == ((2,) + ones(n - 2), ones(n)): return 'c', h, 1
    else:
        if n % 2 and (p, q) == ((n,), (n - 2, 1, 1)): return 'A', n - 2, 1
        if n % 4 == 0 and (p, q) == ((h, h), (h - 1, h - 1, 1, 1)): return 'A', h - 1, 2
        if n >= 5 and (p, q) == ((2, 2) + ones(n - 4), ones(n)): return 'b' if n % 2 else 'd', h, 1
    raise ValueError((p, q, eps))
def slice_by_rows(p, q):
    """the table of the note so_hasse_diagrams: only the rows that change"""
    L = max(len(p), len(q)) + 2; p, q = p + (0,) * (L - len(p)), q + (0,) * (L - len(q)); ch = [i for i in range(L) if p[i] != q[i]]
    u, v = p[ch[0]:ch[-1] + 1], q[ch[0]:ch[-1] + 1]; P, Q, m, odd = u[0], u[-1], len(u), (u[0] % 2, u[-1] % 2); d = P - Q
    if odd == (1, 1) and d == 2 and (u, v) == ((P, Q), (P - 1, Q + 1)): return 'A', 1, 1
    if odd == (1, 1) and d >= 4 and (u, v) == ((P, Q), (P - 2, Q + 2)): return 'D', d // 2 + 1, 1
    if odd == (1, 0) and d >= 3 and (u, v) == ((P, Q, Q), (P - 2, Q + 1, Q + 1)): return 'A', d - 2, 1
    if odd == (0, 1) and d >= 3 and (u, v) == ((P, P, Q), (P - 1, P - 1, Q + 2)): return 'A', d - 2, 1
    if odd == (0, 0) and (u, v) == ((P, P, Q, Q), (P - 1, P - 1, Q + 1, Q + 1)): return 'A', d - 1, 2
    if odd == (1, 1) and d == 2 and m >= 4 and v == (P - 1,) * m and u == (P,) + v[2:] + (Q,): return 'c', m // 2, 1
    if odd == (0, 0) and d == 2 and m >= 5 and v == (P - 1,) * m and u == (P, P) + v[4:] + (Q, Q): return 'b' if m % 2 else 'd', m // 2, 1
    raise ValueError((p, q))
def slice_dimension(s): return {'A': 1, 'D': 1, 'b': 2 * s[1] - 2, 'c': s[1], 'd': 2 * s[1] - 3}[s[0]]

def diagram(N):
    """orbits of SO(N) as (partition, 0) or (partition, 1), (partition, 2), and the lines (upper, lower, slice)"""
    P, C = covers(N); two = lambda p: (1, 2) if very_even(p) else (0,); lines = []
    for p, q in C:
        s = slice_by_rows(p, q)
        if very_even(p): s = s[:2] + (1,)                      # one of the two copies for each of the orbits I and II
        lines += [((p, a), (q, b), s) for a in two(p) for b in two(q)]
    return [(p, a) for p in P for a in two(p)], lines
def text(p, a=0): return '(' + ','.join(str(k) if v == 1 else '%d^%d' % (k, v) for k, v in sorted(Counter(p).items(), reverse=True)) + ')' + ['', ' I', ' II'][a]
def slice_text(s): return ('2' if s[2] == 2 else '') + s[0] + '_%d' % s[1]

def check(N):
    P, C = covers(N)
    for p, q in C:
        s = slice_by_reduction(p, q); assert s == slice_by_rows(p, q); assert slice_dimension(s) == dimension(p) - dimension(q); assert not (very_even(p) and very_even(q))
    rule = set()                                               # conversely, every pair that fits the table is a pair of neighbours
    for p in P:
        for q in P:
            if p != q and dominates(p, q):
                try: slice_by_rows(p, q); rule.add((p, q))
                except ValueError: pass
    assert rule == set(C); orbits, lines = diagram(N); non = sum(not special(p) for p in P)
    print('so(%d): %3d orbits, %2d non-special; %3d pairs of partitions, %3d lines; both rules and all dimensions agree' % (N, len(orbits), non, len(C), len(lines)), flush=True)
    return len(orbits), non, len(C), len(lines)

def triality():
    """so(8): triality permutes (4^2)I, (4^2)II, (5,1^3) and (2^4)I, (2^4)II, (3,1^5); the lines with their slices must not change (D_3 = A_3, c_2 = b_2)"""
    same = {'D_3': 'A_3', 'c_2': 'b_2'}; E = {(text(*a), text(*b), same.get(slice_text(s), slice_text(s))) for a, b, s in diagram(8)[1]}
    three = [('(4^2) I', '(2^4) I'), ('(4^2) II', '(2^4) II'), ('(5,1^3)', '(3,1^5)')]
    for q in permutations(three):
        f = {a: b for u, v in zip(three, q) for a, b in zip(u, v)}; assert {(f.get(a, a), f.get(b, b), s) for a, b, s in E} == E
    print('so(8): invariant under triality')
def stars():
    """the non-special orbits are those of the list of quivers"""
    with open(os.path.join(HERE, '..', 'nonspecial_orbits', 'all_90_quivers.txt')) as f: found = re.findall(r'^so\((\d+)\)\s+\(([\d,]+)\)', f.read(), re.M)
    assert {(int(N), tuple(map(int, p.split(',')))) for N, p in found} == {(N, p) for N in range(5, 18) for p in covers(N)[0] if not special(p)} and len(found) == 90
    print('the non-special orbits are the 90 orbits of nonspecial_orbits/all_90_quivers.txt')

if __name__ == '__main__':
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 17; tot = [sum(z) for z in zip(*(check(N) for N in range(5, top + 1)))]
    print('so(5) to so(%d): %d orbits, %d non-special; %d pairs of partitions, %d lines' % ((top,) + tuple(tot)))
    triality()
    if len(sys.argv) == 1:
        stars()
        with open(os.path.join(HERE, 'slices.txt'), 'w') as f:
            f.write('Minimal degenerations of the nilpotent orbits of so(N) and their transverse slices, N = 5..17 (written by orbits.py).\n'
                    'Each line: orbit, its quaternionic dimension > orbit below it, its dimension : slice.  * = non-special.  I, II = the two orbits of a partition with even parts only.\n')
            for N in range(5, 18):
                f.write('\nso(%d)\n' % N); star = lambda p: '' if special(p) else ' *'
                for (p, a), (q, b), s in diagram(N)[1]: f.write('%s%s, %d > %s%s, %d : %s\n' % (text(p, a), star(p), dimension(p), text(q, b), star(q), dimension(q), slice_text(s)))
