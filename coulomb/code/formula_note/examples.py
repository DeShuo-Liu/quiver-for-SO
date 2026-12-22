"""Worked examples of the note, each with 2*Delta typed in exactly as printed there."""
import sys, time
from mf import pm, V, A, brute, brute_minus, even, odd_part, add

def show(name, res, target=None):
    tot = None
    print(name)
    for lab, (c, fl) in res.items():
        print('   %-34s %s %s%s' % (lab, even(c), ('odd powers of t: %s ' % odd_part(c)) if any(odd_part(c)) else '', ' '.join(fl)))
        tot = c if tot is None else add(tot, c)
    print('   %-34s %s' % ('sum', even(tot)))
    if target is not None:
        print('   %-34s %s  %s' % ('target', target, 'MATCH' if even(tot)[:len(target)] == target[:len(even(tot))] and not any(odd_part(tot)) else 'DIFFERENT'))
    sys.stdout.flush()

which = sys.argv[1]; N = int(sys.argv[2]); B = int(sys.argv[3])

if which == 'A':   # d1 - c1 - d2[box c1] - c1 - d1 : normal edges only
    nodes = [('d',1),('c',1),('d',2),('c',1),('d',1)]
    def D2(a, n, p, n2, a2):
        a, = a; n, = n; n2, = n2; a2, = a2
        return (pm(n, a) - 4*abs(n) + pm(n, p[0]) + pm(n, p[1]) - 2*pm(p[0], p[1]) + 2*(abs(p[0]) + abs(p[1]))
                + pm(n2, p[0]) + pm(n2, p[1]) - 4*abs(n2) + pm(n2, a2))
    res = {'all in Z': brute(nodes, D2, [0]*5, [B]*5, N), 'all in Z+1/2': brute(nodes, D2, [1]*5, [B]*5, N)}
    show('A  d1-c1-d2[c1]-c1-d1   N=%d B=%d' % (N, B), res, [1, 36, 495, 4004, 22932])

if which == 'B':   # star c1 with legs d1, d1 and => d1
    nodes = [('c',1),('d',1),('d',1),('d',1)]
    def D2(n, a, b, f):
        n, = n; a, = a; b, = b; f, = f
        return -4*abs(n) + pm(n, a) + pm(n, b) + pm(2*n, f)
    Bs = [B, B, B, 2*B]
    res = {'all in Z': brute(nodes, D2, [0,0,0,0], Bs, N), 'n,a,b in Z+1/2, f in Z': brute(nodes, D2, [1,1,1,0], Bs, N)}
    show('B  d1-c1(d1)=>d1   N=%d B=%d' % (N, B), res, [1, 21, 168, 825, 3003])

if which == 'C':   # chain for so9: d1 - c1[b0] - b1 - c1[b0] <= c1 => d1
    nodes = [('d',1),('c',1),('b',1),('c',1),('c',1),('d',1)]
    def D2(a, n1, T, n2, NN, u):
        a, = a; n1, = n1; T, = T; n2, = n2; NN, = NN; u, = u
        return (pm(n1, a) + abs(n1) + abs(n2) - 4*(abs(n1) + abs(n2))
                + (-2*abs(T) + pm(T, n1) + pm(T, n2) + abs(n1) + abs(n2))
                - 4*abs(NN) + pm(2*NN, n2) + pm(2*NN, u))
    Bs = [2*B, 2*B, 2*B, 2*B, B, 2*B]
    res = {'N in Z': brute(nodes, D2, [0]*6, Bs, N), 'N in Z+1/2': brute(nodes, D2, [0,0,0,0,1,0], Bs, N)}
    show('C  d1-c1[b0]-b1-c1[b0]<=c1=>d1   N=%d B=%d' % (N, B), res, [1, 36, 495, 4004, 22932])

if which == 'D':   # d1 - c1 - d2 - d2 - c1 - d1 : a normal edge between two nodes d2
    nodes = [('d',1),('c',1),('d',2),('d',2),('c',1),('d',1)]
    def D2(a, n, p, q, n2, a2):
        a, = a; n, = n; n2, = n2; a2, = a2
        return (pm(n, a) - 4*abs(n) + pm(n, p[0]) + pm(n, p[1]) - 2*pm(p[0], p[1])
                + sum(pm(x, y) for x in p for y in q) - 2*pm(q[0], q[1])
                + pm(n2, q[0]) + pm(n2, q[1]) - 4*abs(n2) + pm(n2, a2))
    res = {'all in Z': brute(nodes, D2, [0]*6, [B]*6, N), 'all in Z+1/2': brute(nodes, D2, [1]*6, [B]*6, N)}
    show('D  d1-c1-d2-d2-c1-d1   N=%d B=%d' % (N, B), res)
    print('   targets: (2^4,1) of so9 [1, 36, 621, 6776, 53160, 324648];  min F4 [1, 52, 1053, 12376, 100776, 627912]')

if which == 'E':   # u1 - u2 - u3 => c1 - d1 : double edge with a unitary long node, two sectors
    nodes = [('u',1),('u',2),('u',3),('c',1),('d',1)]
    def D2(a, b, x, s, r):
        a, = a; s, = s; r, = r
        return (sum(abs(a - bi) for bi in b) - 2*abs(b[0] - b[1]) + sum(abs(bi - xk) for bi in b for xk in x)
                - 2*(abs(x[0]-x[1]) + abs(x[0]-x[2]) + abs(x[1]-x[2]))
                + sum(pm(2*xk, s) for xk in x) - 4*abs(s) + pm(s, r))
    Bs = [B, B, B, 2*B, 2*B]
    res = {'all in Z': brute(nodes, D2, [0]*5, Bs, N), 'a,b,x in Z+1/2; sigma,rho in Z': brute(nodes, D2, [1,1,1,0,0], Bs, N)}
    show('E  u1-u2-u3=>c1-d1   N=%d B=%d' % (N, B), res, [1, 36, 621, 6776, 53160, 324648])

if which == 'E1':  # Example 6 with one lattice: the edge is sum_k |xi_k +- s| with xi_k = 2 x_k - (x_1 + x_2 + x_3), all fluxes in Z
    nodes = [('u',1),('u',2),('u',3),('c',1),('d',1)]
    def D2(a, b, x, s, r):
        a, = a; s, = s; r, = r; X = sum(x)
        return (sum(abs(a - bi) for bi in b) - 2*abs(b[0] - b[1]) + sum(abs(bi - xk) for bi in b for xk in x)
                - 2*(abs(x[0]-x[1]) + abs(x[0]-x[2]) + abs(x[1]-x[2]))
                + sum(pm(2*xk - X, s) for xk in x) - 4*abs(s) + pm(s, r))
    Bs = [B, B, B, 2*B+2, 2*B+2]
    res = {'all in Z': brute(nodes, D2, [0]*5, Bs, N)}
    show('E1 Example 6 with one lattice   N=%d B=%d' % (N, B), res, [1, 36, 621, 6776, 53160, 324648])

if which == 'F':   # d1 ~ b1 ~ b1 ~ d1  (so7) and with T=2N
    nodes = [('d',1),('b',1),('b',1),('d',1)]
    def D2(u, T1, T2, v):
        u, = u; T1, = T1; T2, = T2; v, = v
        return pm(T1, u) - 2*abs(T1) + pm(T1, T2) - 2*abs(T2) + pm(T2, v)
    res = {'all in Z': brute(nodes, D2, [0]*4, [B]*4, N)}
    show('F  d1~b1~b1~d1   N=%d B=%d' % (N, B), res, [1, 21, 168, 825, 3003])

if which == 'G':   # the so(11) relative of Example 5: d1 - c1 - d2 - c2[2] - c2[2] - d2 - c1 - d1
    nodes = [('d',1),('c',1),('d',2),('c',2),('c',2),('d',2),('c',1),('d',1)]
    def D2(a, n, p, s, T, q, n2, a2):
        a, = a; n, = n; n2, = n2; a2, = a2
        return (pm(n, a) - 4*abs(n) + sum(pm(n, x) for x in p) + V('d', p)
                + sum(pm(x, y) for x in p for y in s) + V('c', s) + 2*A(s)
                + sum(pm(x, y) for x in s for y in T) + V('c', T) + 2*A(T)
                + sum(pm(x, y) for x in T for y in q) + V('d', q)
                + sum(pm(n2, y) for y in q) - 4*abs(n2) + pm(n2, a2))
    res = {'all in Z': brute(nodes, D2, [0]*8, [B]*8, N)}
    show('G  d1-c1-d2-c2[2]-c2[2]-d2-c1-d1   N=%d B=%d' % (N, B), res, [1, 55, 1474, 25233, 310970, 2965710])

if which == 'H':   # d1 - c1 - d2 - c2 - d3 (- c1) => c1 - d1 : double edge with a long node of rank 3
    nodes = [('d',1),('c',1),('d',2),('c',2),('d',3),('c',1),('c',1),('d',1)]
    def D2(a, n, p, q, x, r, s, rho):
        a, = a; n, = n; r, = r; s, = s; rho, = rho
        return (pm(n, a) - 4*abs(n) + sum(pm(n, pi) for pi in p) - 2*pm(p[0], p[1]) + sum(pm(pi, qj) for pi in p for qj in q)
                - 2*pm(q[0], q[1]) - 4*(abs(q[0]) + abs(q[1])) + sum(pm(qj, xk) for qj in q for xk in x)
                - 2*(pm(x[0], x[1]) + pm(x[0], x[2]) + pm(x[1], x[2])) + sum(pm(xk, r) for xk in x) - 4*abs(r)
                + sum(pm(2*xk, s) for xk in x) - 4*abs(s) + pm(s, rho))
    Bs = [B]*6 + [2*B, 2*B]
    res = {'all in Z': brute(nodes, D2, [0]*8, Bs, N), 'long part in Z+1/2': brute(nodes, D2, [1]*6 + [0, 0], Bs, N)}
    show('H  d1-c1-d2-c2-d3(-c1)=>c1-d1   N=%d B=%d' % (N, B), res, [1, 55, 1474, 25233, 310970, 2965710])

if which == 'I':   # d1 - c1 - d2 - o2 - c1 - o1, the nodes o2 and o1 share one parity
    nodes = [('d',1),('c',1),('d',2),('d',2),('c',1),('d',1)]
    def D2(a, n, p, q, n2, a2):
        a, = a; n, = n; n2, = n2; a2, = a2
        return (pm(n, a) - 4*abs(n) + pm(n, p[0]) + pm(n, p[1]) - 2*pm(p[0], p[1])
                + sum(pm(x, y) for x in p for y in q) - 2*pm(q[0], q[1])
                + pm(n2, q[0]) + pm(n2, q[1]) - 4*abs(n2) + pm(n2, a2))
    plus = brute(nodes, D2, [0]*6, [B]*6, N); minus = brute_minus(nodes, D2, (3, 5), [B]*6, N)
    left = brute_minus(nodes, D2, (3,), [B]*6, N); right = brute_minus(nodes, D2, (5,), [B]*6, N)
    half = lambda *cs: [sum(x) // len(cs) if sum(x) % len(cs) == 0 else sum(x) / len(cs) for x in zip(*cs)]
    print('I  d1-c1-d2-o2-c1-o1   N=%d B=%d' % (N, B))
    for name, c in (('H_+ (both nodes SO)', plus[0]), ('H_- (reflection on o2 and o1)', minus[0]), ('one shared parity', half(plus[0], minus[0])),
                    ('parity on o2 only', half(plus[0], left[0])), ('parity on o1 only', half(plus[0], right[0])),
                    ('two separate parities', half(plus[0], minus[0], left[0], right[0]))):
        print('   %-34s %s %s' % (name, even(c), 'odd powers of t: %s' % odd_part(c) if any(odd_part(c)) else ''))
    T = [1, 28, 405, 3976, 29352, 173016, 849849]; c = even(half(plus[0], minus[0]))
    print('   %-34s %s  %s' % ('target (3,2^2,1) of so8', T, 'MATCH' if c[:len(T)] == T[:len(c)] else 'DIFFERENT'))
