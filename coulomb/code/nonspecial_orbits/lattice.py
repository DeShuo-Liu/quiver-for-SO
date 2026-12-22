"""The magnetic lattice of the chains: which fluxes are allowed, which are summed, and what the other choices would give.
Four parts, each printed with its own heading:
 1  boxes: which of the 90 chains have one.  There half-odd fluxes are not standard: the hypermultiplets of the box would get half-odd charges.
 2  chains without a box: the half-odd copy (Z + 1/2)^rank is standard too.  What it would add (second_program.py, not used in the chains).
 3  parities: the number of independent parities of the O nodes against the component group of the orbit in SO(N), Z_2^(a-1) for a >= 1
    different odd parts.  All orbits of so(5) to so(17).
 4  (3,2^2,1) of so(8): no parity, one shared parity, two separate parities."""
import collections
from fractions import Fraction
from math import comb
from jm import hseries, special
from chainhs import chain_hs, group_hs
from rule import predicted, text, orbits, show
from second_program import chain, even_powers

def minimal_f4(K):
    """dim V_(k theta) of f4, k = 0..K, Weyl dimension formula"""
    e = lambda i: [Fraction(int(j == i)) for j in range(4)]; pos = [e(i) for i in range(4)]
    for i in range(4):
        for j in range(i + 1, 4): pos += [[a + b for a, b in zip(e(i), e(j))], [a - b for a, b in zip(e(i), e(j))]]
    for s in range(8): pos.append([Fraction(1, 2)] + [Fraction(1 - 2 * (s >> b & 1), 2) for b in range(3)])
    rho = [sum(p[i] for p in pos) / 2 for i in range(4)]; dot = lambda a, b: sum(x * y for x, y in zip(a, b)); out = []
    for k in range(K + 1):
        d = Fraction(1)
        for p in pos: d *= dot([k * t + r for t, r in zip((1, 1, 0, 0), rho)], p) / dot(rho, p)
        out.append(int(d))
    return out

def poly(d): return ' + '.join('%s t^%s' % (v, e) for e, v in d.items())

ns = [p for N in range(5, 18) for p in orbits(N)]; free = [p for p in ns if not any(x[2] for x in predicted(p)[1])]
print('=== 1  boxes ===')
print('%d non-special orbits of so(5) to so(17); %d chains have a box, %d have none:' % (len(ns), len(ns) - len(free), len(free)))
print('   ' + ', '.join('so(%d) %s' % (sum(p), show(p)) for p in free))
print('   box numbers that occur:', sorted({x[2] for p in ns for x in predicted(p)[1]}), ' (half-hypers on one node)')
print('=== 2  chains without a box: the half-odd copy, which is standard but not summed ===')
for p in free:
    nodes, st = predicted(p)[1:]; rank = max(x[1] for x in nodes)
    if rank > 4: print('so(%d) %s : not run (node rank %d)' % (sum(p), show(p), rank)); continue
    K = 6 if rank <= 2 else 4
    a = chain(nodes, K, strings=st); h = chain(nodes, K, half=1, strings=st); e = hseries('so', p, K)
    print('so(%d) %s : %s, through t^%d' % (sum(p), show(p), text(nodes, st), 2 * K))
    print('   integer  %s : %s' % (even_powers(a, K), 'the orbit' if even_powers(a, K) == e else 'NOT THE ORBIT'))
    print('   half-odd %s' % poly(h), flush=True)
    if p == (2, 2, 1):
        c4 = {Fraction(n): comb(n + 3, 3) for n in range(2 * K + 1)}; s = {k: a.get(k, 0) + h.get(k, 0) for k in sorted({*a, *h})}
        print('   both together: %s C^4, 1/(1-t)^4' % ('equal to' if s == c4 else 'NOT'))
    if p == (2, 2, 2, 2, 1):
        s = [x + y for x, y in zip(even_powers(a, K), even_powers(h, K))]; print('   both together: %s, %s the minimal orbit of f4' % (s, 'equal to' if s == minimal_f4(K) else 'NOT'))
print('=== 3  parities ===')
c = collections.Counter(); withO = collections.Counter()
for N in range(5, 18):
    for p in orbits(N, 'all'):
        st = predicted(p)[2]; a = len({x for x in p if x % 2}); sp = 'special' if special('so', p) else 'non-special'
        c[sp, len(st) == max(0, a - 1)] += 1; withO[sp, len(st)] += 1
for sp in ('special', 'non-special'):
    print('%-12s number of parities = rank of the component group: yes %d, no %d;  by number of parities: %s' % (sp, c[sp, True], c[sp, False], {k[1]: v for k, v in sorted(withO.items()) if k[0] == sp}))
print('=== 4  (3,2^2,1) of so(8) ===')
nodes, st = predicted((3, 2, 2, 1))[1:]; K = 6; i, j = st[0]
print(text(nodes, st), '   exact', hseries('so', (3, 2, 2, 1), K))
print('   both nodes SO              ', chain_hs(nodes, K, K), ' ((2^4,1) of so(9): %s)' % (chain_hs(nodes, K, K) == hseries('so', (2, 2, 2, 2, 1), K)))
print('   parity inserted, H_-       ', chain_hs([('p',) + x[1:] if k in (i, j) else x for k, x in enumerate(nodes)], K, K))
print('   one parity on both nodes   ', group_hs(nodes, [(i, j)], K), ' (the chain)')
print('   parity on the left one only', group_hs(nodes, [(i,)], K))
print('   parity on the right one only', group_hs(nodes, [(j,)], K))
print('   two separate parities      ', group_hs(nodes, [(i,), (j,)], K))
