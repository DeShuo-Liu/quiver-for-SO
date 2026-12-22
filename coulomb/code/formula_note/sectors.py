"""For a few quivers: run through every assignment of Z or Z+1/2 to the nodes, and record
 (i) whether 2*Delta is an integer and non-negative on that sector,
 (ii) whether the sector obeys the lattice rules of the note,
 (iii) the series.  Then list the subsets (containing the integer sector) whose sum is the target."""
import sys, itertools
from mf import pm, V, A, brute, even, odd_part, add

def rules_ok(nodes, shifts, ordinary, double, reduced, boxes):
    """ordinary: list of (a,b); double: list of (long,short); reduced: list of (a,b);
       boxes: dict node -> ('b0', number) or ('c1', number)."""
    for i, (tp, k) in enumerate(nodes):
        if tp == 'b' and shifts[i]: return False                      # b_k is integer
    for a, b in ordinary + reduced:
        if shifts[a] != shifts[b]: return False                       # same sector across an ordinary / reduced edge
    for a, b in ordinary:
        if (nodes[a][0] == 'b' or nodes[b][0] == 'b') and (shifts[a] or shifts[b]): return False
    for a, b in double:
        if shifts[b]: return False                                     # short side integer
    for i, (kind, num) in boxes.items():
        if kind == 'b0' and num % 2 and shifts[i]: return False        # odd number of boxes b0: integer
    return True

def scan(name, nodes, D2, Bs, N, target, ordinary=(), double=(), reduced=(), boxes=None, labels=None):
    boxes = boxes or {}; n = len(nodes); labels = labels or [tp + str(k) for tp, k in nodes]
    print(name, ' nodes:', ' '.join(labels), ' N=%d' % N, 'cutoffs', Bs)
    good = {}
    for sh in itertools.product((0, 1), repeat=n):
        c, fl = brute(nodes, D2, list(sh), Bs, N)
        ok = rules_ok(nodes, sh, list(ordinary), list(double), list(reduced), boxes)
        integral = not fl
        tag = ('rules:yes' if ok else 'rules:no ') + (' 2Delta integer' if integral else ' ' + '; '.join(fl))
        if integral: good[sh] = c
        print('   ', ''.join('h' if s else 'Z' for s in sh), tag, even(c) if integral else '', ('odd t-powers ' + str(odd_part(c))) if integral and any(odd_part(c)) else '')
    z = (0,) * n
    K = len(target)
    # all coefficients are non-negative, so a sector with odd powers of t, or exceeding the target, can never be part of a sum
    others = [s for s in good if s != z and not any(odd_part(good[s]))]
    hits = []
    def rec(j, tot, cur):
        ev = even(tot)[:K]
        if any(x > y for x, y in zip(ev, target)): return
        if ev == target[:len(ev)]: hits.append(tuple(cur))
        for i in range(j, len(others)):
            cur.append(others[i]); rec(i + 1, add(tot, good[others[i]]), cur); cur.pop()
    if not any(odd_part(good[z])): rec(0, good[z], [])
    print('   sectors with integer 2Delta and only even powers of t:', [''.join('h' if s else 'Z' for s in x) for x in [z] + others])
    print('   sectors with integer 2Delta: %d of %d;  obeying the rules: %d' % (len(good), 2 ** n, sum(rules_ok(nodes, s, list(ordinary), list(double), list(reduced), boxes) for s in itertools.product((0, 1), repeat=n))))
    print('   subsets (with the integer sector) that sum to the target through t^%d:' % N)
    for h in hits: print('      Z..Z +', [''.join('h' if s else 'Z' for s in x) for x in h])
    sys.stdout.flush()

which = sys.argv[1]; N = int(sys.argv[2]); B = int(sys.argv[3])
MIN7 = [1, 21, 168, 825, 3003]; MIN9 = [1, 36, 495, 4004, 22932]
if which == 'row2':
    nodes = [('c',1),('d',1),('d',1),('d',1)]
    def D2(n, a, b, f): return -4*abs(n[0]) + pm(n[0], a[0]) + pm(n[0], b[0]) + pm(2*n[0], f[0])
    scan('row 2: c1(n) - d1(a), - d1(b), => d1(f)', nodes, D2, [B, B, B, 2*B], N, MIN7[:N//2+1], ordinary=[(0,1),(0,2)], double=[(0,3)], labels=['c1(n)','d1(a)','d1(b)','d1(f)'])
if which == 'row3':
    nodes = [('d',2),('c',1),('d',1)]
    def D2(p, n, a): return V('d', p) + 2*A(p) + sum(pm(2*x, n[0]) for x in p) - 4*abs(n[0]) + pm(n[0], a[0])
    scan('row 3: d2[c1] => c1 - d1', nodes, D2, [B, 2*B, 2*B], N, MIN7[:N//2+1], ordinary=[(1,2)], double=[(0,1)], boxes={0:('c1',1)})
if which == 'row4':
    nodes = [('d',1),('c',1),('d',2)]
    def D2(a, n, p): return pm(2*a[0], n[0]) - 4*abs(n[0]) + sum(pm(2*x, n[0]) for x in p) + V('d', p) + 2*A(p)
    scan('row 4: d1 => c1 <= d2[c1]', nodes, D2, [B, 2*B, B], N, MIN7[:N//2+1], double=[(0,1),(2,1)], boxes={2:('c1',1)})
if which == 'row5':
    nodes = [('d',1),('c',1),('d',2),('c',1),('d',1)]
    def D2(a, n, p, n2, a2): return (pm(2*n[0], a[0]) - 4*abs(n[0]) + sum(pm(n[0], x) for x in p) + V('d', p)
                                     + sum(pm(2*x, n2[0]) for x in p) - 4*abs(n2[0]) + pm(n2[0], a2[0]))
    scan('row 5: d1 <= c1 - d2 => c1 - d1', nodes, D2, [2*B, B, B, 2*B, 2*B], N, MIN9[:N//2+1], ordinary=[(1,2),(3,4)], double=[(1,0),(2,3)])
if which == 'row6':
    nodes = [('d',1),('c',1),('d',2),('c',1),('d',1)]
    def D2(a, n, p, n2, a2): return (pm(n[0], a[0]) - 4*abs(n[0]) + sum(pm(n[0], x) for x in p) + V('d', p) + 2*A(p)
                                     + sum(pm(n2[0], x) for x in p) - 4*abs(n2[0]) + pm(n2[0], a2[0]))
    scan('row 6: d1 - c1 - d2[c1] - c1 - d1', nodes, D2, [B]*5, N, MIN9[:N//2+1], ordinary=[(0,1),(1,2),(2,3),(3,4)], boxes={2:('c1',1)})
if which == 'row1':
    nodes = [('d',1),('c',1),('b',1),('c',1),('c',1),('d',1)]
    def D2(a, n1, T, n2, NN, u):
        a, = a; n1, = n1; T, = T; n2, = n2; NN, = NN; u, = u
        return (pm(n1, a) + abs(n1) + abs(n2) - 4*(abs(n1) + abs(n2)) + (-2*abs(T) + pm(T, n1) + pm(T, n2) + abs(n1) + abs(n2))
                - 4*abs(NN) + pm(2*NN, n2) + pm(2*NN, u))
    scan('row 1, n=4: d1 - c1[b0] - b1 - c1[b0] <= c1 => d1', nodes, D2, [2*B]*4 + [B, 2*B], N, MIN9[:N//2+1],
         ordinary=[(0,1),(1,2),(2,3)], double=[(4,3),(4,5)], boxes={1:('b0',1),3:('b0',1)})
if which == 'chain':
    nodes = [('d',1),('b',1),('b',1),('d',1)]
    def D2(u, T1, T2, v): return pm(T1[0], u[0]) - 2*abs(T1[0]) + pm(T1[0], T2[0]) - 2*abs(T2[0]) + pm(T2[0], v[0])
    scan('d1 ~ b1 ~ b1 ~ d1, target min so7', nodes, D2, [B]*4, N, MIN7[:N//2+1], reduced=[(0,1),(1,2),(2,3)])
if which == 'rowD':
    nodes = [('d',1),('c',1),('d',2),('d',2),('c',1),('d',1)]
    def D2(a, n, p, q, n2, a2):
        return (pm(n[0], a[0]) - 4*abs(n[0]) + sum(pm(n[0], x) for x in p) + V('d', p)
                + sum(pm(x, y) for x in p for y in q) + V('d', q)
                + sum(pm(n2[0], y) for y in q) - 4*abs(n2[0]) + pm(n2[0], a2[0]))
    scan('d1 - c1 - d2 ~ d2 - c1 - d1, target (2^4,1) of so9', nodes, D2, [B]*6, N, [1, 36, 621, 6776, 53160, 324648][:N//2+1], ordinary=[(0,1),(1,2),(3,4),(4,5)], reduced=[(2,3)])
    scan('same, target min F4', nodes, D2, [B]*6, N, [1, 52, 1053, 12376, 100776, 627912][:N//2+1], ordinary=[(0,1),(1,2),(3,4),(4,5)], reduced=[(2,3)])
